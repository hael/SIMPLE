"""Stream job data structure and lifecycle/control helpers."""

# global imports
import copy
import json
import os
import time

from django.utils import timezone

# local imports
from ..helpers import *
from ..models import JobModel
from .batchjob import BatchJob
from .job import Job
from .project import Project
from .simple import SIMPLEStream
from .workspace import Workspace


# A stream particle set's snapshot type, and the stage folder its snapshots/<name>/ lives in.
SNAPSHOT_STAGE_DIRS = {
    "snapshot2D": "classification_2D",
    "snapshot3D": "solve3D_multistate",
}


def snapshot_stage_dir(set_type):
    """Return the stage folder of a snapshot particle-set type, or None for any other type."""
    return SNAPSHOT_STAGE_DIRS.get(set_type)


def apply_snapshot_report(particle_set, snapshot):
    """Fill a snapshot particle set from the stage's report, once.

    The set keeps the bare file name NICE gave it (linking resolves the folder from its type);
    the written project's absolute path goes to 'path'. A snapshot the stage could not write
    (no particles, no file) loses its file name, so nothing offers to link it.
    """
    if particle_set is None or "time" in particle_set:
        return
    particle_set["nptcls"] = snapshot.get("snapshot_nptcls", 0)
    particle_set["time"]   = snapshot.get("snapshot_time", 0)
    reported = snapshot.get("snapshot_filename") or ""
    if reported:
        particle_set["path"]     = reported
        particle_set["filename"] = os.path.basename(reported)
    else:
        particle_set.pop("filename", None)


def find_particle_set(particle_sets_stats, set_id):
    """Return the particle set with id set_id from a job's particle_sets_stats, or None."""
    particle_sets = particle_sets_stats.get("particle_sets") if isinstance(particle_sets_stats, dict) else None
    if not isinstance(particle_sets, list):
        return None
    return next((x for x in particle_sets if isinstance(x, dict) and x.get("id") == set_id), None)


class StreamJob(Job):
    """
    Represents a single SIMPLE stream processing job within a workspace.

    A stream job orchestrates a multi-stage cryo-EM pipeline (preprocessing,
    optics assignment, picking, 2D classification, etc.). Each stage runs as a
    separate subprocess managed by SIMPLEStream and communicates its status back
    via heartbeat updates written to the DB.

    The job directory sits inside the workspace directory and is named
    <jcnt>_simple_stream/, where jcnt is a per-workspace counter.

    Lifecycle:
      - Create  : StreamJob().new(workspace, args)
      - Load    : StreamJob(id)
      - Delete  : job.delete()          — moves directory to workspace TRASH
      - Control : terminate_master(), terminate_process(), restart_process()
      - Updates : update_stats()        — called by the running job via the API
                  update()              — called by the GUI to adjust thresholds
    """

    def __init__(self, id=None):
        super().__init__(id=id)

    # ------------------------------------------------------------------
    # Accessors
    # ------------------------------------------------------------------

    # Override base status accessor to enforce stream heartbeat timeout handling.
    def get_status(self):
        """
        Return the master status string for this job.
        If the job has been running or unknown for more than 60 seconds without
        a heartbeat, it is automatically marked as failed.
        """
        if self.jobmodel is None:
            return "unknown"
        if self.jobmodel.master_status in ["running", "unknown", "error", "queued"] and self.jobmodel.master_heartbeat > 0:
            if self.jobmodel.master_heartbeat < int(time.time()) - 60:
                print_error("heartbeat from job " + str(self.jobmodel.id) + " not heard for 60 seconds. Failing job")
                self.jobmodel.master_status = "failed"
                self.jobmodel.save()
        if self.jobmodel.master_status != self.jobmodel.status:
            self.jobmodel.status = self.jobmodel.master_status
            self.jobmodel.save()
        return self.jobmodel.master_status

    # ------------------------------------------------------------------
    # Lifecycle
    # ------------------------------------------------------------------

    def new(self, workspace, args):
        """
        Create a new stream job inside the given workspace.

        Validates the UI JSON from args, creates the job directory, initialises
        all stage statuses to 'queued', saves the DB record, then launches the
        SIMPLEStream subprocess.
        Returns True on success, False on any failure.
        """
        if workspace is None:
            print_error("workspace is none")
            return False

        workspacemodel = workspace.get_workspacemodel()
        disp = workspacemodel.jcnt + 1
        workspacemodel.jcnt = disp
        dirc = str(disp) + "_simple_stream"
        absdir = os.path.join(workspace.get_absdir(), dirc)

        # validate the UI JSON before touching the filesystem or DB
        simplestream = SIMPLEStream(copy.deepcopy(args))
        if not simplestream.loadUIJSON():
            return False

        if not ensure_directory(absdir):
            return False

        # initialise all stage statuses and heartbeats
        jobmodel = JobModel(dset=workspacemodel, disp=disp, dirc=dirc, cdat=timezone.now(), args=args)
        jobmodel.master_status                = "queued"
        jobmodel.preprocessing_status         = "queued"
        jobmodel.optics_assignment_status     = "queued"
        jobmodel.initial_picking_status       = "queued"
        jobmodel.generate_pickrefs_status     = "queued"
        jobmodel.reference_picking_status     = "queued"
        jobmodel.particle_sieving_status      = "queued"
        jobmodel.classification_2D_status     = "queued"
        jobmodel.solve3D_multistate_status = "queued"
        jobmodel.master_heartbeat                = 0
        jobmodel.preprocessing_heartbeat         = 0
        jobmodel.optics_assignment_heartbeat     = 0
        jobmodel.initial_picking_heartbeat       = 0
        jobmodel.generate_pickrefs_heartbeat     = 0
        jobmodel.reference_picking_heartbeat     = 0
        jobmodel.particle_sieving_heartbeat      = 0
        jobmodel.classification_2D_heartbeat     = 0
        jobmodel.solve3D_multistate_heartbeat = 0
        jobmodel.desc = simplestream.autoDescription()
        jobmodel.save()
        workspacemodel.save()

        self.id     = jobmodel.id
        self.absdir = absdir

        if not simplestream.start(absdir, self.id, disp):
            return False
        return True

    # ------------------------------------------------------------------
    # GUI parameter updates
    # ------------------------------------------------------------------

    def update(self, ctfres=None, astigmatism=None, icescore=None):
        """
        Push GUI-driven parameter changes into the master_update dict so the
        running job picks them up on its next poll.

        master_update is sent whole in every heartbeat answer: the stream
        master forwards to each stage only what changed (the contract is
        AI_notes/policies/stream/ipc_policy.md, sections 5 and 6, in SIMPLE).

        ctfres         — CTF resolution threshold (Angstroms)
        astigmatism    — astigmatism threshold
        icescore       — ice fraction threshold
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        master_update           = self.jobmodel.master_update
        preprocessing_stats     = self.jobmodel.preprocessing_stats
        generate_pickrefs_stats = self.jobmodel.generate_pickrefs_stats
        if ctfres is not None:
            master_update["ctfresthreshold"]      = ctfres
            preprocessing_stats["cutoff_ctf_res"] = ctfres
        if astigmatism is not None:
            master_update["astigthreshold"]           = astigmatism
            preprocessing_stats["cutoff_astigmatism"] = astigmatism
        if icescore is not None:
            master_update["icefracthreshold"]       = icescore
            preprocessing_stats["cutoff_ice_score"] = icescore
        self.jobmodel.master_update           = master_update
        self.jobmodel.preprocessing_stats     = preprocessing_stats
        self.jobmodel.generate_pickrefs_stats = generate_pickrefs_stats
        self.jobmodel.save()

    def select_pickrefs(self, selection, cycle=None):
        """Write the user's selected class indices into master_update for the job to consume."""
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        
        if isinstance(selection, str):
            try:
                selection = json.loads(selection)
            except (TypeError, ValueError, json.JSONDecodeError):
                print_error("select_pickrefs: invalid selection JSON payload")
                return False

        if not isinstance(selection, list) or not all(isinstance(idx, int) and not isinstance(idx, bool) for idx in selection):
            print_error("select_pickrefs: selection must be a list of integers")
            return False

        master_update = self.jobmodel.master_update
        master_update["pickrefs_selection"] = selection
        if cycle is not None:
            master_update["pickrefs_cycle"] = cycle
        self.jobmodel.master_update = master_update
        stats = self.jobmodel.generate_pickrefs_stats
        stats["user_input"] = False
        stats["stage"]      = "saving selection"
        self.jobmodel.generate_pickrefs_stats = stats
        self.jobmodel.save()
        return True

    # UNUSED - called on Job, not StreamJob
    # def select_moldiam_initial_pick(self, diameter):
    # def update_moldiam_refine_initial_pick(self, diameter):
    # def select_refs_generate_pickrefs(self, final_selection, final_selection_source):
    # def snapshot_classification_2D(self, snapshot_selection, snapshot_iteration):
    # def selection_classification_2D(self, final_deselection, project, workspace, final_selection_ptcls):

    # ------------------------------------------------------------------
    # Stage heartbeat / stats ingestion (called by the running job via API)
    # ------------------------------------------------------------------

    def update_stats(self, stats_json):
        """
        Ingest a stats payload from the running SIMPLEStream process.

        The payload may contain any combination of:
          - "stream_heartbeat" : dict of per-stage heartbeat entries
          - "preprocessing"    : preprocessing stats dict
          - "optics_assignment": optics assignment stats dict
          - "initial_picking"  : initial picking stats dict
          - "opening2D"        : pickrefs generation stats dict
          - "reference_picking": reference picking stats dict

        When a stage transitions to "running", any pending restart command for
        that stage is cleared from master_update. When opening2D is not running,
        any pending nmics/pickref-selection commands are also cleared.

        Returns True on success, False if the job is not loaded.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False

        updated = False

        if "stream_heartbeat" in stats_json:
            updated       = True
            heartbeat     = stats_json["stream_heartbeat"]
            master_update = self.jobmodel.master_update
            self.jobmodel.master_heartbeat = int(time.time())
            self.jobmodel.master_stats     = heartbeat
            if "master" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["master"])
                self.jobmodel.status        = status
                self.jobmodel.master_status = status
            if "preprocessing" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["preprocessing"])
                self.jobmodel.preprocessing_status = status
                if status == "running":
                    master_update.pop("restart_preprocess", None)
            if "assign_optics" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["assign_optics"])
                self.jobmodel.optics_assignment_status = status
                if status == "running":
                    master_update.pop("restart_optics_assignment", None)
            if "initial_picking" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["initial_picking"])
                self.jobmodel.initial_picking_status = status
                if status == "running":
                    master_update.pop("restart_opening2D", None)
            if "opening2D" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["opening2D"])
                self.jobmodel.generate_pickrefs_status = status
                if status == "running":
                    master_update.pop("restart_opening2D", None)
                else:
                    # clear pending user inputs once the stage is no longer running
                    master_update.pop("pickrefs_selection", None)
                    master_update.pop("pickrefs_cycle",  None)
            if "reference_picking" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["reference_picking"])
                self.jobmodel.reference_picking_status = status
                if status == "running":
                    master_update.pop("restart_reference_picking", None)
            if "particle_sieving" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["particle_sieving"])
                self.jobmodel.particle_sieving_status = status
                if status == "running":
                    master_update.pop("restart_particle_sieving", None)
            if "pool2D" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["pool2D"])
                self.jobmodel.classification_2D_status = status
                if status == "running":
                    master_update.pop("restart_pool2D", None)
            if "solve3D_multistate" in heartbeat:
                status, _ = analyse_heartbeat(heartbeat["solve3D_multistate"])
                self.jobmodel.solve3D_multistate_status = status
                if status == "running":
                    master_update.pop("restart_solve3D_multistate", None)
            self.jobmodel.master_update = master_update

        if "preprocessing" in stats_json:
            updated = True
            self.jobmodel.preprocessing_stats = stats_json["preprocessing"]
        if "optics_assignment" in stats_json:
            updated = True
            self.jobmodel.optics_assignment_stats = stats_json["optics_assignment"]
        if "initial_picking" in stats_json:
            updated = True
            self.jobmodel.initial_picking_stats = stats_json["initial_picking"]
        if "opening2D" in stats_json:
            updated = True
            self.jobmodel.generate_pickrefs_stats = stats_json["opening2D"]
        if "reference_picking" in stats_json:
            updated = True
            self.jobmodel.reference_picking_stats = stats_json["reference_picking"]
        if "particle_sieving" in stats_json:
            updated = True
            self.jobmodel.particle_sieving_stats = stats_json["particle_sieving"]
        if "pool2D" in stats_json:
            updated = True
            if "snapshot" in stats_json["pool2D"]:
                snapshot     = stats_json["pool2D"]["snapshot"]
                particle_set = find_particle_set(self.jobmodel.particle_sets_stats, snapshot.get("id"))
                if particle_set is not None and "time" not in particle_set:
                    apply_snapshot_report(particle_set, snapshot)
                    particle_set["cls2D"] = snapshot.get("cls2D", [])
            pool2D_stats = {k: v for k, v in stats_json["pool2D"].items() if k != "snapshot"}
            self.jobmodel.classification_2D_stats = pool2D_stats
        if "solve3D_multistate" in stats_json:
            updated = True
            if "snapshot" in stats_json["solve3D_multistate"]:
                snapshot     = stats_json["solve3D_multistate"]["snapshot"]
                particle_set = find_particle_set(self.jobmodel.particle_sets_stats, snapshot.get("id"))
                if particle_set is not None and "time" not in particle_set:
                    apply_snapshot_report(particle_set, snapshot)
                    particle_set["states"] = snapshot.get("states", particle_set.get("states", []))
            solve3D_stats = {k: v for k, v in stats_json["solve3D_multistate"].items() if k != "snapshot"}
            self.jobmodel.solve3D_multistate_stats = solve3D_stats
        if updated:
            self.jobmodel.save()
        return True

    # ------------------------------------------------------------------
    # Process control
    # ------------------------------------------------------------------

    def terminate_master(self):
        """Signal the master process to terminate cleanly."""
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        if self.jobmodel.master_status != "running" and self.jobmodel.master_status != "error":
            print_error("master is not running")
            return False
        self.jobmodel.master_status = "terminating"
        master_update = self.jobmodel.master_update
        master_update["terminate"] = True
        self.jobmodel.master_update = master_update
        self.jobmodel.save()
        return True

    def restart(self):
        """
        Relaunch this job in place by re-submitting its existing master script.

        Clears any pending terminate signal from master_update, resets the
        master/status to 'queued', then re-submits the on-disk
        stream_master.script without regenerating it.
        Returns True on success, False on any failure.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        master_update = self.jobmodel.master_update
        master_update.pop("terminate", None)
        self.jobmodel.master_update    = master_update
        self.jobmodel.master_status    = "queued"
        self.jobmodel.status           = "queued"
        self.jobmodel.master_heartbeat = 0
        self.jobmodel.save()

        simplestream = SIMPLEStream()
        if not simplestream.restart_master(self.absdir):
            print_error("failed to restart master script for job " + str(self.id))
            return False
        return True

    def terminate_process(self, term_preprocess, term_optics_assignment, term_generate_pickrefs, term_reference_picking, term_particle_sieving, term_pool2D, term_solve3D_multistate):
        """
        Signal one or more sub-processes to terminate.
        Flags are boolean; only flagged processes are affected.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        master_update = self.jobmodel.master_update
        if term_preprocess:
            master_update["terminate_preprocess"] = True
        if term_optics_assignment:
            master_update["terminate_optics_assignment"] = True
        if term_generate_pickrefs:
            master_update["terminate_opening2D"] = True
        if term_reference_picking:
            master_update["terminate_reference_picking"] = True
        if term_particle_sieving:
            master_update["terminate_particle_sieving"] = True
        if term_pool2D:
            master_update["terminate_pool2D"] = True
        if term_solve3D_multistate:
            master_update["terminate_solve3D_multistate"] = True
        self.jobmodel.master_update = master_update
        self.jobmodel.save()
        return True

    def restart_process(self, restart_preprocess, restart_optics_assignment, restart_generate_pickrefs, restart_reference_picking, restart_particle_sieving, restart_pool2D, restart_solve3D_multistate):
        """
        Signal one or more terminated sub-processes to restart.
        Clears the corresponding terminate flag before setting the restart flag.
        Flags are boolean; only flagged processes are affected.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        master_update = self.jobmodel.master_update
        if restart_preprocess:
            master_update.pop("terminate_preprocess", None)
            master_update["restart_preprocess"] = True
        if restart_optics_assignment:
            master_update.pop("terminate_optics_assignment", None)
            master_update["restart_optics_assignment"] = True
        if restart_generate_pickrefs:
            master_update.pop("terminate_opening2D", None)
            master_update["restart_opening2D"] = True
            master_update.pop("pickrefs_selection", None)
            master_update.pop("pickrefs_cycle", None)
        if restart_reference_picking:
            master_update.pop("terminate_reference_picking", None)
            master_update["restart_reference_picking"] = True
        if restart_particle_sieving:
            master_update.pop("terminate_particle_sieving", None)
            master_update["restart_particle_sieving"] = True
        if restart_pool2D:
            master_update.pop("terminate_pool2D", None)
            master_update["restart_pool2D"] = True
        if restart_solve3D_multistate:
            master_update.pop("terminate_solve3D_multistate", None)
            master_update["restart_solve3D_multistate"] = True
        self.jobmodel.master_update = master_update
        self.jobmodel.save()
        return True
    
    def update_mskdiam(self, mskdiam):
        """Store the mask diameter for 2D classification.
        Writes mskdiam2D into master_update so the stream picks it up.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        master_update = self.jobmodel.master_update
        master_update["mskdiam2D"] = mskdiam
        self.jobmodel.master_update = master_update
        self.jobmodel.save()
        return True

    def snapshot_classification_2D(self, snapshot_selection, snapshot_iteration):
        """Record a 2D-classification snapshot particle set and queue it for the stream.

        Appends a new snapshot entry to particle_sets_stats and writes the
        snapshot2D key into master_update so the stream picks it up on the
        next cycle.

        snapshot_selection: list of class indices included in the snapshot.
        snapshot_iteration: the 2D classification iteration to snapshot.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        master_update = self.jobmodel.master_update
        particle_sets_stats = self.jobmodel.particle_sets_stats
        if "particle_sets" not in particle_sets_stats:
            particle_sets_stats["particle_sets"] = []
        setid = len(particle_sets_stats["particle_sets"]) + 1
        projfile = "snapshot_" + str(setid) + ".simple"
        newset = {
            "id"       : setid,
            "name"     : "particle set " + str(setid),
            "type"     : "snapshot2D",
            "filename" : projfile
        }
        particle_sets_stats["particle_sets"].insert(0, newset)
        master_update["snapshot2D"] = {
            "id"        : setid,
            "iteration" : snapshot_iteration,
            "selection" : snapshot_selection,
            "filename"  : projfile
        }
        self.jobmodel.master_update = master_update
        self.jobmodel.particle_sets_stats = particle_sets_stats
        self.jobmodel.save()
        return True

    def snapshot_solve3D(self, selected_states):
        """Record a 3D snapshot particle set and queue it for the stream.

        Appends a new snapshot3D entry to particle_sets_stats and writes the
        snapshot3D key into master_update so multistate 3D picks it up on the
        next cycle: the particles of the selected states of its latest result,
        merged into one state.

        selected_states: list of the state numbers the snapshot holds.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        if not selected_states:
            print_error("snapshot_solve3D: no state selected")
            return False
        master_update = self.jobmodel.master_update
        particle_sets_stats = self.jobmodel.particle_sets_stats
        if "particle_sets" not in particle_sets_stats:
            particle_sets_stats["particle_sets"] = []
        setid = len(particle_sets_stats["particle_sets"]) + 1
        projfile = "snapshot_" + str(setid) + ".simple"
        newset = {
            "id"       : setid,
            "name"     : "particle set " + str(setid),
            "type"     : "snapshot3D",
            "filename" : projfile,
            "states"   : sorted(selected_states),
        }
        particle_sets_stats["particle_sets"].insert(0, newset)
        master_update["snapshot3D"] = {
            "id"        : setid,
            "selection" : sorted(selected_states),
            "filename"  : projfile
        }
        self.jobmodel.master_update = master_update
        self.jobmodel.particle_sets_stats = particle_sets_stats
        self.jobmodel.save()
        return True

    def selection_solve3D(self, selected_states):
        """Create and launch a state-selection ('selection') batch job on multistate 3D's final project.

        After the stream has finished, multistate 3D no longer answers snapshot
        requests: the selection runs as a batch job, as the batch 3D viewer's
        does (BatchJob.createStateSelection), on this stream's own
        solve3D_multistate project, rather than recording a particle set.

        selected_states: list of the state numbers to keep, merged into one.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        if not selected_states:
            print_error("selection_solve3D: no state selected")
            return False
        parent_proj = os.path.join(
            self.absdir, "solve3D_multistate", "solve3D_multistate.simple"
        )
        if not os.path.isfile(parent_proj):
            print_error(f"selection_solve3D: no multistate 3D project {parent_proj}")
            return False
        project = Project(id=self.jobmodel.dset.proj.id)
        workspace = Workspace(self.jobmodel.dset.id)
        selectionjob = BatchJob()
        return selectionjob.createStateSelection(
            project, workspace, parent_proj, selected_states, parent_job_id=self.jobmodel.id
        )

    def selection_classification_2D(self, final_deselection):
        """Create and launch a cls2D-deselection ('selection') batch job from the final 2D-classification selection.

        Mirrors BatchJob.createClassDeselection, run against this stream's own
        classification_2D project, rather than recording a particle set.

        final_deselection: list of class indices rejected by the user.
        """
        if self.jobmodel is None:
            print_error("jobmodel is none")
            return False
        project = Project(id=self.jobmodel.dset.proj.id)
        workspace = Workspace(self.jobmodel.dset.id)
        parent_proj = os.path.join(
            self.absdir, "classification_2D", "classification_2D.simple"
        )
        selectionjob = BatchJob()
        return selectionjob.createClassDeselection(
            project, workspace, parent_proj, final_deselection, parent_job_id=self.jobmodel.id
        )


