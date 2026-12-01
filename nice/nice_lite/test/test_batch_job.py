import os
import signal
import subprocess
import tempfile
import time
from types import SimpleNamespace
from unittest.mock import ANY, Mock, patch

from django.test import TestCase
from django.utils import timezone
from PIL import Image

from ..data_structures import batchjob as batchjob_module
from ..data_structures import simple as simple_module
from ..data_structures.batchjob import BatchJob
from ..data_structures.simple import SIMPLEBatch
from ..data_structures.workspace import Workspace
from ..models import JobModel, ProjectModel, WorkspaceModel
from ..views import job_builder_views


def _batch_heartbeat(jobid, status, stoptime=0):
    """The payload SIMPLE posts for a batch job (assemble_batch_heartbeat in
    src/utils/gui/simple_gui_assembler.f90); status None leaves the key out."""
    heartbeat = {
        "timestamp": int(time.time()),
        "starttime": 1700000000,
        "stoptime": stoptime,
        "pid": 4242,
    }
    if status is not None:
        heartbeat["status"] = status
    return {"version": 1.0, "jobid": jobid, "batch_heartbeat": heartbeat}


class BatchJobLifecycleTests(TestCase):
    PARENT_JOB_CREATORS = (
        ("createMicrographDeselection", ([2], 3)),
        ("createClassDeselection", ([2],)),
        ("createStateSelection", ([1, 3],)),
        ("linkParticleSet", ()),
        ("linkParticleSetFinal", ("deselected.txt",)),
    )

    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tempdir.cleanup)
        # resolved, as BatchJob resolves the paths it returns (/var is a symlink on macOS)
        self.root_dir = os.path.realpath(self.tempdir.name)
        self.project = ProjectModel.objects.create(
            name="project",
            dirc=self.root_dir,
            date=timezone.now(),
        )
        self.workspace_dir = os.path.join(self.root_dir, ".workspace_1")
        os.mkdir(self.workspace_dir)
        with open(os.path.join(self.workspace_dir, "workspace.simple"), "w", encoding="utf-8"):
            pass
        self.workspace_model = WorkspaceModel.objects.create(
            proj=self.project,
            dirc=".workspace_1",
            user="tester",
        )
        self.workspace = Workspace(self.workspace_model.id)

    def test_selection_creators_persist_parent_before_dispatch(self):
        parent = JobModel.objects.create(
            dset=self.workspace_model, cdat=timezone.now(), prog="solve2D", status="finished"
        )
        project_file = os.path.join(self.workspace_dir, "workspace.simple")

        def dispatch(args, job_dir, workspace_dir, program, job_id, **options):
            self.assertEqual(JobModel.objects.get(id=job_id).parent, parent.id)
            return True

        with (
            patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
            patch.object(SIMPLEBatch, "start", side_effect=dispatch),
        ):
            for creator, extra_args in self.PARENT_JOB_CREATORS:
                with self.subTest(creator=creator):
                    job = BatchJob()
                    self.assertTrue(getattr(job, creator)(
                        self.project, self.workspace, project_file, *extra_args,
                        parent_job_id=parent.id,
                    ))
                    self.assertEqual(JobModel.objects.get(id=job.id).parent, parent.id)

    def test_invalid_selection_parents_do_not_create_jobs_or_files(self):
        other_workspace = WorkspaceModel.objects.create(proj=self.project, dirc="other")
        other_parent = JobModel.objects.create(dset=other_workspace, cdat=timezone.now())
        invalid_ids = (None, True, -1, other_parent.id, other_parent.id + 1000)
        project_file = os.path.join(self.workspace_dir, "workspace.simple")
        before_files = sorted(os.listdir(self.workspace_dir))
        before_jobs = JobModel.objects.count()

        with patch.object(batchjob_module, "SIMPLEBatch") as launcher:
            for creator, extra_args in self.PARENT_JOB_CREATORS:
                parent_ids = invalid_ids + ((0,) if creator.startswith("create") else ())
                for parent_id in parent_ids:
                    with self.subTest(creator=creator, parent=parent_id):
                        self.assertFalse(getattr(BatchJob(), creator)(
                            self.project, self.workspace, project_file, *extra_args,
                            parent_job_id=parent_id,
                        ))

        launcher.assert_not_called()
        self.assertEqual(JobModel.objects.count(), before_jobs)
        self.assertEqual(sorted(os.listdir(self.workspace_dir)), before_files)
        self.workspace_model.refresh_from_db()
        self.assertEqual(self.workspace_model.jcnt, 0)

    def test_cross_workspace_particle_set_links_remain_roots(self):
        os.mkdir(os.path.join(self.project.dirc, "target"))
        target = WorkspaceModel.objects.create(proj=self.project, dirc="target")
        project_file = os.path.join(self.workspace_dir, "workspace.simple")
        with (
            patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
            patch.object(SIMPLEBatch, "start", return_value=True),
        ):
            for creator, extra_args in self.PARENT_JOB_CREATORS:
                if not creator.startswith("link"):
                    continue
                with self.subTest(creator=creator):
                    job = BatchJob()
                    self.assertTrue(getattr(job, creator)(
                        self.project, Workspace(target.id), project_file, *extra_args,
                        parent_job_id=0,
                    ))
                    child = JobModel.objects.get(id=job.id)
                    self.assertEqual(child.parent, 0)
                    self.assertEqual(child.dset_id, target.id)

    def test_new_persists_batch_identity_and_launches_selected_commander(self):
        launcher = batchjob_module.SIMPLEBatch
        with patch.object(launcher, "loadUIJSON", return_value=True), patch.object(launcher, "start", return_value=True) as start:
            job = BatchJob()
            created = job.new(
                self.workspace,
                "single",
                "pick",
                {"mode": "fast"},
                display_name="Pick Particles",
            )

        self.assertTrue(created)
        jobmodel = JobModel.objects.get(id=job.id)
        self.assertEqual(jobmodel.args, {"mode": "fast"})
        self.assertEqual(jobmodel.name, "Pick Particles")
        self.assertEqual(jobmodel.pckg, "single")
        self.assertEqual(jobmodel.prog, "pick")
        self.assertEqual(jobmodel.status, "queued")
        start.assert_called_once_with(
            {"mode": "fast"},
            os.path.join(self.workspace_dir, "1_pick"),
            self.workspace_dir,
            "pick",
            job.id,
        )
        loaded_job = BatchJob(id=job.id)
        self.assertEqual(loaded_job.prog, "pick")
        self.assertEqual(loaded_job.name, "Pick Particles")

    def test_new_creates_fresh_job_with_rerun_lineage_and_preserved_metadata(self):
        original_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(original_dir)
        sentinel_path = os.path.join(original_dir, "original-result.txt")
        with open(sentinel_path, "w", encoding="utf-8") as sentinel:
            sentinel.write("keep")
        self.workspace_model.jcnt = 1
        self.workspace_model.save(update_fields=("jcnt",))
        original = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            name="Import Movie Data",
            desc="  original description  ",
            dirc="1_import_movies",
            args={"dir_movies": "/data/movies", "nthr": 8},
            status="finished",
            master_status="finished",
            pckg="simple",
            prog="import_movies",
            master_stats={
            },
        )
        source = {"type": "project_file", "filename": "workspace.simple"}
        parent_proj = os.path.join(self.workspace_dir, "workspace.simple")

        launcher = batchjob_module.SIMPLEBatch
        with (
            patch.object(launcher, "loadUIJSON", return_value=True),
            patch.object(launcher, "start", return_value=True) as start,
        ):
            rerun_job = BatchJob()
            created = rerun_job.new(
                self.workspace,
                "simple",
                "import_movies",
                original.args,
                parent_proj=parent_proj,
                source=source,
                display_name=original.name,
                description=original.desc,
                rerun_of=original.id,
            )

        self.assertTrue(created)
        self.assertTrue(os.path.isfile(sentinel_path))
        original.refresh_from_db()
        self.assertEqual(original.status, "finished")

        rerun_model = JobModel.objects.get(id=rerun_job.id)
        self.assertNotEqual(rerun_model.id, original.id)
        self.assertEqual(rerun_model.disp, 2)
        self.assertEqual(rerun_model.dirc, "2_import_movies")
        self.assertEqual(rerun_model.args, original.args)
        self.assertEqual(rerun_model.name, original.name)
        self.assertEqual(rerun_model.desc, original.desc)
        self.assertEqual(rerun_model.master_stats["source"], source)
        self.assertEqual(rerun_model.master_stats["rerun_of"], original.id)
        start.assert_called_once_with(
            original.args,
            os.path.join(self.workspace_dir, "2_import_movies"),
            self.workspace_dir,
            "import_movies",
            rerun_job.id,
            parent_proj=parent_proj,
        )

    def test_batch_detail_resolves_named_new_project_in_job_directory(self):
        job_dir = os.path.join(self.workspace_dir, "1_new_project")
        os.mkdir(job_dir)
        project_path = os.path.join(job_dir, "test.simple")
        with open(project_path, "w", encoding="utf-8"):
            pass
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_new_project",
            args={"projname": "test"},
            status="finished",
            master_stats={},
            pckg="simple",
            prog="new_project",
        )

        job = BatchJob(id=jobmodel.id)

        self.assertEqual(job.get_safe_job_dir(), job_dir)
        self.assertEqual(job.get_result_project_path(), project_path)

    def test_batch_detail_rejects_ambiguous_or_external_result_projects(self):
        job_dir = os.path.join(self.workspace_dir, "1_demo")
        os.mkdir(job_dir)
        for filename in ("first.simple", "second.simple"):
            with open(os.path.join(job_dir, filename), "w", encoding="utf-8"):
                pass
        outside_project = os.path.join(self.root_dir, "outside.simple")
        with open(outside_project, "w", encoding="utf-8"):
            pass
        os.symlink(outside_project, os.path.join(job_dir, "external.simple"))
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_demo",
            status="finished",
            master_stats={},
            pckg="simple",
            prog="demo",
        )
        job = BatchJob(id=jobmodel.id)

        self.assertIsNone(job.get_result_project_path())

        workspace_project = os.path.join(job_dir, "workspace.simple")
        with open(workspace_project, "w", encoding="utf-8"):
            pass
        self.assertEqual(job.get_result_project_path(), workspace_project)

    def test_batch_detail_returns_full_logs_and_artifact_previews(self):
        job_dir = os.path.join(self.workspace_dir, "1_motion_correct")
        os.mkdir(job_dir)
        logtext = "0123456789 αβγ\n" * 80000 + "last line"
        with open(os.path.join(job_dir, "stdout.log"), "w", encoding="utf-8") as stdout_file:
            stdout_file.write(logtext)
        with open(os.path.join(job_dir, "movie_thumb.jpg"), "wb") as image_file:
            image_file.write(b"image")
        with open(os.path.join(job_dir, "movie_intg.mrc"), "wb") as mrc_file:
            mrc_file.write(b"mrc")
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_motion_correct",
            status="running",
            master_stats={},
            pckg="simple",
            prog="motion_correct",
        )

        job = BatchJob(id=jobmodel.id)
        logs = job.get_logs()
        with (
            patch.object(
                BatchJob,
                "_read_raster_dimensions",
                return_value=(320, 160),
            ),
            patch.object(
                BatchJob,
                "_read_mrc_dimensions",
                return_value=(4096, 3072),
            ),
        ):
            artifacts = job.get_artifact_summary()

        self.assertEqual(logs[0]["text"], logtext)
        with open(os.path.join(job_dir, "stdout.log"), "rb") as stdout_file:
            self.assertEqual(stdout_file.read(), logtext.encode("utf-8"))
        self.assertFalse(logs[1]["exists"])
        self.assertEqual(
            {entry["extension"]: entry["count"] for entry in artifacts["counts"]},
            {"JPG": 1, "MRC": 1},
        )
        self.assertEqual(artifacts["images"][0]["name"], "movie_thumb.jpg")
        previews = artifacts["images"][0]["previews"]
        self.assertEqual(
            [(preview["kind"], preview["crop"]) for preview in previews],
            [
                ("power_spectrum", "left"),
                ("micrograph", "right"),
            ],
        )
        self.assertEqual(
            [preview["visibility_group"] for preview in previews],
            ["motion", "motion"],
        )
        self.assertNotIn("hidden_by_default", previews[0])
        self.assertTrue(previews[1]["hidden_by_default"])
        self.assertEqual(
            [(preview["width"], preview["height"]) for preview in previews],
            [(4096, 3072), (4096, 3072)],
        )

    def test_raster_dimensions_are_read_without_loading_pixels(self):
        image_path = os.path.join(self.root_dir, "artifact.png")
        Image.new("L", (13, 7)).save(image_path)

        with patch.object(
            Image.Image,
            "load",
            side_effect=AssertionError("artifact pixels should remain lazy"),
        ):
            dimensions = BatchJob._read_raster_dimensions(image_path)

        self.assertEqual(dimensions, (13, 7))

    def test_solve3d_volumes_come_from_owned_project_output_records(self):
        job_dir = os.path.join(self.workspace_dir, "1_solve3D")
        os.mkdir(job_dir)
        project_path = os.path.join(job_dir, "workspace.simple")
        volume_path = os.path.join(job_dir, "recvol_state01.mrc")
        outside_path = os.path.join(self.root_dir, "outside.mrc")
        for path in (project_path, volume_path, outside_path):
            with open(path, "wb") as output_file:
                output_file.write(b"result")
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_solve3D",
            status="finished",
            pckg="simple",
            prog="solve3D",
            master_stats={
            },
        )
        records = [
            {
                "imgkind": "vol",
                "vol": volume_path,
                "state": 1.0,
                "pop": 5542.0,
            },
            {"imgkind": "vol", "vol": outside_path, "state": 2.0},
            {"imgkind": "fsc", "fsc": "fsc_state01.bin", "state": 1.0},
        ]
        volume_info = SimpleNamespace(
            width=256,
            height=256,
            depth=256,
            voxel_size=(1.3, 1.3, 1.3),
            minimum=-2.0,
            maximum=8.0,
        )

        with (
            patch.object(batchjob_module, "SIMPLEProjectFileReader") as reader,
            patch.object(
                batchjob_module,
                "read_mrc_volume_info",
                return_value=volume_info,
            ) as read_volume_info,
        ):
            reader.return_value.read_records.return_value = records
            outputs = BatchJob(id=jobmodel.id).get_volume_outputs()

        reader.assert_called_once_with(project_path)
        reader.return_value.read_records.assert_called_once_with("out")
        read_volume_info.assert_called_once_with(volume_path)
        source_stat = os.stat(volume_path)
        self.assertEqual(outputs, [{
            "path": volume_path,
            "cache_version": f"{source_stat.st_mtime_ns}-{source_stat.st_size}",
            "name": "recvol_state01.mrc",
            "state": 1,
            "population": 5542,
            "width": 256,
            "height": 256,
            "depth": 256,
            "voxel_size": (1.3, 1.3, 1.3),
            "minimum": -2.0,
            "maximum": 8.0,
        }])

    def test_non_solve3d_jobs_do_not_discover_volume_outputs(self):
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_demo",
            status="finished",
            pckg="simple",
            prog="volops",
            master_stats={
            },
        )

        with patch.object(batchjob_module, "SIMPLEProjectFileReader") as reader:
            outputs = BatchJob(id=jobmodel.id).get_volume_outputs()

        self.assertEqual(outputs, [])
        reader.assert_not_called()

    def test_ctf_artifacts_pair_diagnostics_with_source_motion_thumbnails(self):
        motion_dir = os.path.join(self.workspace_dir, "1_motion_correct")
        os.mkdir(motion_dir)
        motion_thumbnail = os.path.join(motion_dir, "movie_thumb.jpg")
        with open(motion_thumbnail, "wb") as image_file:
            image_file.write(b"motion")
        with open(os.path.join(motion_dir, "movie_intg.mrc"), "wb") as mrc_file:
            mrc_file.write(b"mrc")
        motion_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_motion_correct",
            status="finished",
            pckg="simple",
            prog="motion_correct",
            master_stats={
            },
        )

        ctf_dir = os.path.join(self.workspace_dir, "2_ctf_estimate")
        os.mkdir(ctf_dir)
        diagnostic = os.path.join(ctf_dir, "movie_ctf_estimate_diag.jpg")
        with open(diagnostic, "wb") as image_file:
            image_file.write(b"ctf")
        ctf_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=2,
            dirc="2_ctf_estimate",
            status="finished",
            pckg="simple",
            prog="ctf_estimate",
            master_stats={
                "source": {"type": "batch_job", "batch_job_id": motion_job.id},
            },
        )

        job = BatchJob(id=ctf_job.id)
        with (
            patch.object(
                BatchJob,
                "_read_raster_dimensions",
                side_effect=lambda path: (
                    (800, 600) if path == diagnostic else (320, 160)
                ),
            ),
            patch.object(
                BatchJob,
                "_read_mrc_dimensions",
                return_value=(4096, 3072),
            ),
        ):
            artifacts = job.get_artifact_summary()

        self.assertEqual(artifacts["images"][0]["path"], diagnostic)
        previews = artifacts["images"][0]["previews"]
        self.assertEqual(
            [(preview["kind"], preview["crop"]) for preview in previews],
            [
                ("image", "full"),
                ("micrograph", "right"),
            ],
        )
        self.assertEqual(previews[1]["name"], "movie_thumb.jpg")
        self.assertEqual(previews[1]["path"], motion_thumbnail)
        self.assertTrue(previews[1]["hidden_by_default"])
        self.assertEqual(previews[1]["visibility_group"], "ctf_micrograph")
        self.assertEqual(
            [(preview["width"], preview["height"]) for preview in previews],
            [(800, 600), (4096, 3072)],
        )

    def test_ctf_artifacts_do_not_pair_with_a_non_motion_source(self):
        source_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(source_dir)
        with open(os.path.join(source_dir, "movie_thumb.jpg"), "wb") as image_file:
            image_file.write(b"not motion")
        source_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="finished",
            pckg="simple",
            prog="import_movies",
            master_stats={
            },
        )

        ctf_dir = os.path.join(self.workspace_dir, "2_ctf_estimate")
        os.mkdir(ctf_dir)
        with open(os.path.join(ctf_dir, "movie_ctf_estimate_diag.jpg"), "wb") as image_file:
            image_file.write(b"ctf")
        ctf_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=2,
            dirc="2_ctf_estimate",
            status="finished",
            pckg="simple",
            prog="ctf_estimate",
            master_stats={
                "source": {"type": "batch_job", "batch_job_id": source_job.id},
            },
        )

        artifacts = BatchJob(id=ctf_job.id).get_artifact_summary()

        self.assertEqual(
            [preview["kind"] for preview in artifacts["images"][0]["previews"]],
            ["image"],
        )

    def test_pick_previews_separate_raster_and_coordinate_dimensions(self):
        pick_dir = os.path.join(self.workspace_dir, "3_pick")
        os.mkdir(pick_dir)
        project_path = os.path.join(pick_dir, "workspace.simple")
        with open(project_path, "wb") as project_file:
            project_file.write(b"project")
        pick_thumbnail_path = os.path.join(pick_dir, "movie_intg_den.jpg")
        with open(pick_thumbnail_path, "wb") as thumbnail_file:
            thumbnail_file.write(b"denoised image")
        box_path = os.path.join(pick_dir, "movie_intg.box")
        with open(box_path, "w", encoding="utf-8") as box_file:
            box_file.write("-10 -20 40 60 99.0\ninvalid record\n100 200 20 40\n")
        pick_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=3,
            dirc="3_pick",
            status="finished",
            pckg="simple",
            prog="pick",
            master_stats={
            },
        )

        with (
            patch.object(batchjob_module, "SIMPLEProjectFileReader") as project_reader,
            patch.object(batchjob_module, "read_mrc_stack_info") as read_mrc_info,
            patch.object(
                BatchJob,
                "_read_raster_dimensions",
                return_value=(512, 512),
            ) as read_raster_dimensions,
        ):
            project_reader.return_value.read_records.return_value = [{
                "boxfile": box_path,
                "thumb_den": pick_thumbnail_path,
                "xdim": 4096.0,
                "ydim": 3072.0,
            }]
            previews = BatchJob(id=pick_job.id).get_pick_micrograph_previews()

        project_reader.assert_called_once_with(project_path)
        project_reader.return_value.read_records.assert_called_once_with("mic")
        read_raster_dimensions.assert_called_once_with(pick_thumbnail_path)
        read_mrc_info.assert_not_called()

        self.assertEqual(previews, [{
            "path": pick_thumbnail_path,
            "number": 1,
            "xdim": 4096,
            "ydim": 3072,
            "width": 512,
            "height": 512,
            "boxes": [
                {"x": 10.0, "y": 10.0, "width": 40.0, "height": 60.0},
                {"x": 110.0, "y": 220.0, "width": 20.0, "height": 40.0},
            ],
        }])

    def test_batch_detail_rejects_job_directory_outside_workspace(self):
        outside_dir = os.path.join(self.root_dir, "outside_job")
        os.mkdir(outside_dir)
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="../outside_job",
            status="finished",
            master_stats={},
            pckg="simple",
            prog="demo",
        )
        job = BatchJob(id=jobmodel.id)

        self.assertIsNone(job.get_safe_job_dir())
        self.assertIsNone(job.get_result_project_path())
        self.assertEqual(job.get_logs(), [])
        self.assertEqual(job.get_artifact_summary(), {"counts": [], "images": []})

    def test_new_marks_persisted_job_failed_when_dispatch_fails(self):
        launcher = batchjob_module.SIMPLEBatch
        with patch.object(launcher, "loadUIJSON", return_value=True), patch.object(launcher, "start", return_value=False):
            job = BatchJob()
            created = job.new(self.workspace, "simple", "import_movies", {})

        self.assertFalse(created)
        jobmodel = JobModel.objects.get(id=job.id)
        self.assertEqual(jobmodel.status, "failed")
        self.assertEqual(jobmodel.master_status, "failed")

    def test_stop_terminates_verified_process_group_and_marks_job_stopped(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        with open(os.path.join(job_dir, "nice.pid"), "w", encoding="utf-8") as pid_file:
            pid_file.write("4321\n")
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="running",
            master_status="running",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )
        job = BatchJob(id=jobmodel.id)

        with patch.object(job, "_get_local_process_group", return_value=4321), patch.object(batchjob_module.os, "killpg") as killpg:
            stopped = job.stop()

        self.assertTrue(stopped)
        killpg.assert_called_once_with(4321, signal.SIGTERM)
        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "stopped")
        self.assertEqual(jobmodel.master_status, "stopped")

    def test_stop_rejects_non_running_job_without_signalling(self):
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="finished",
            master_status="finished",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )

        with patch.object(batchjob_module.os, "killpg") as killpg:
            stopped = BatchJob(id=jobmodel.id).stop()

        self.assertFalse(stopped)
        killpg.assert_not_called()

    def test_stop_rejects_pid_from_outside_job_directory(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        with open(os.path.join(job_dir, "nice.pid"), "w", encoding="utf-8") as pid_file:
            pid_file.write("4321\n")
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="running",
            master_status="running",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )

        process = Mock()
        process.is_running.return_value = True
        process.status.return_value = batchjob_module.psutil.STATUS_RUNNING
        process.cwd.return_value = self.workspace_dir
        with patch.object(batchjob_module.psutil, "Process", return_value=process), patch.object(batchjob_module.os, "getpgid", return_value=4321), patch.object(batchjob_module.os, "killpg") as killpg:
            stopped = BatchJob(id=jobmodel.id).stop()

        self.assertFalse(stopped)
        killpg.assert_not_called()

    def test_mark_complete_finishes_queued_and_failed_jobs(self):
        for disp, status in enumerate(("queued", "failed"), start=1):
            with self.subTest(status=status):
                jobmodel = JobModel.objects.create(
                    dset=self.workspace_model,
                    cdat=timezone.now(),
                    disp=disp,
                    dirc=f"{disp}_import_movies",
                    status=status,
                    master_status=status,
                    master_update={"terminate": True},
                    master_stats={},
                    pckg="simple",
                    prog="import_movies",
                )

                marked = BatchJob(id=jobmodel.id).markComplete(None, None)

                self.assertTrue(marked)
                jobmodel.refresh_from_db()
                self.assertEqual(jobmodel.status, "finished")
                self.assertEqual(jobmodel.master_status, "finished")
                self.assertEqual(jobmodel.master_update, {})

    def test_mark_complete_rejects_other_job_statuses(self):
        for disp, status in enumerate(("running", "finished", "stopped"), start=1):
            with self.subTest(status=status):
                jobmodel = JobModel.objects.create(
                    dset=self.workspace_model,
                    cdat=timezone.now(),
                    disp=disp,
                    dirc=f"{disp}_import_movies",
                    status=status,
                    master_status=status,
                    master_stats={},
                    pckg="simple",
                    prog="import_movies",
                )

                marked = BatchJob(id=jobmodel.id).markComplete(None, None)

                self.assertFalse(marked)
                jobmodel.refresh_from_db()
                self.assertEqual(jobmodel.status, status)
                self.assertEqual(jobmodel.master_status, status)

    def _heartbeat_jobmodel(self, status):
        return JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status=status,
            master_status=status,
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )

    def test_late_heartbeat_does_not_resurrect_stopped_job(self):
        jobmodel = self._heartbeat_jobmodel("stopped")

        accepted = BatchJob(id=jobmodel.id).update_stats(_batch_heartbeat(jobmodel.id, "running"))

        self.assertTrue(accepted)
        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "stopped")
        self.assertEqual(jobmodel.master_status, "stopped")
        self.assertGreater(jobmodel.master_heartbeat, 0)

    def test_final_heartbeat_finishes_running_job(self):
        jobmodel = self._heartbeat_jobmodel("running")

        BatchJob(id=jobmodel.id).update_stats(_batch_heartbeat(jobmodel.id, "finished", stoptime=1700000100))

        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "finished")
        self.assertEqual(jobmodel.master_status, "finished")

    def test_reported_failure_fails_running_job(self):
        jobmodel = self._heartbeat_jobmodel("running")

        BatchJob(id=jobmodel.id).update_stats(_batch_heartbeat(jobmodel.id, "failed"))

        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "failed")
        self.assertEqual(jobmodel.master_status, "failed")

    def test_late_heartbeat_does_not_replace_terminal_status(self):
        jobmodel = self._heartbeat_jobmodel("failed")

        accepted = BatchJob(id=jobmodel.id).update_stats(
            _batch_heartbeat(jobmodel.id, "finished", stoptime=1700000100)
        )

        self.assertTrue(accepted)
        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "failed")
        self.assertEqual(jobmodel.master_status, "failed")

    def test_heartbeat_without_status_leaves_running_job_running(self):
        jobmodel = self._heartbeat_jobmodel("running")

        BatchJob(id=jobmodel.id).update_stats(_batch_heartbeat(jobmodel.id, None))

        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "running")
        self.assertEqual(jobmodel.master_status, "running")
        self.assertGreater(jobmodel.master_heartbeat, 0)

    def test_stop_between_load_and_heartbeat_is_kept(self):
        jobmodel = self._heartbeat_jobmodel("running")
        batch_job = BatchJob(id=jobmodel.id)
        # stop() commits after the API loaded the job and before its heartbeat is stored
        JobModel.objects.filter(id=jobmodel.id).update(status="stopped", master_status="stopped")

        batch_job.update_stats(_batch_heartbeat(jobmodel.id, "running"))

        jobmodel.refresh_from_db()
        self.assertEqual(jobmodel.status, "stopped")
        self.assertEqual(jobmodel.master_status, "stopped")
        self.assertEqual(batch_job.get_jobmodel().status, "stopped")

    def test_queued_job_can_delete_after_local_process_exits(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        with open(os.path.join(job_dir, "job.script"), "w", encoding="utf-8") as script_file:
            script_file.write("#!/bin/sh\n# localtemplate\n")
        with open(os.path.join(job_dir, "nice.pid"), "w", encoding="utf-8") as pid_file:
            pid_file.write("4321\n")
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="queued",
            master_status="queued",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )
        job = BatchJob(id=jobmodel.id)

        with patch.object(job, "_local_process_is_running", return_value=False):
            can_delete = job.queued_job_can_delete()

        self.assertTrue(can_delete)

    def test_delete_rejects_active_local_queued_job(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        with open(os.path.join(job_dir, "job.script"), "w", encoding="utf-8") as script_file:
            script_file.write("#!/bin/sh\n# localtemplate\n")
        with open(os.path.join(job_dir, "nice.pid"), "w", encoding="utf-8") as pid_file:
            pid_file.write("4321\n")
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="queued",
            master_status="queued",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )
        job = BatchJob(id=jobmodel.id)

        with patch.object(job, "_local_process_is_running", return_value=True):
            deleted = job.delete(None, self.workspace)

        self.assertFalse(deleted)
        self.assertTrue(os.path.isdir(job_dir))
        self.assertTrue(JobModel.objects.filter(id=jobmodel.id).exists())

    def test_delete_rejects_running_batch_job(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="running",
            master_status="running",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )

        deleted = BatchJob(id=jobmodel.id).delete(None, self.workspace)

        self.assertFalse(deleted)
        self.assertTrue(os.path.isdir(job_dir))
        self.assertTrue(JobModel.objects.filter(id=jobmodel.id).exists())

    def test_delete_permanently_removes_batch_directory_without_trash(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        with open(os.path.join(job_dir, "result.txt"), "w", encoding="utf-8"):
            pass
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="finished",
            master_status="finished",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )
        self.workspace_model.jcnt = 1
        self.workspace_model.save(update_fields=["jcnt"])

        deleted = BatchJob(id=jobmodel.id).delete(None, self.workspace)

        self.assertTrue(deleted)
        self.assertFalse(os.path.exists(job_dir))
        self.assertFalse(os.path.exists(os.path.join(self.workspace_dir, "TRASH")))
        self.assertFalse(JobModel.objects.filter(id=jobmodel.id).exists())
        self.workspace_model.refresh_from_db()
        self.assertEqual(self.workspace_model.jcnt, 0)

    def test_delete_rejects_batch_directory_outside_workspace(self):
        outside_dir = os.path.join(self.root_dir, "outside")
        os.mkdir(outside_dir)
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="../outside",
            status="finished",
            master_status="finished",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )

        deleted = BatchJob(id=jobmodel.id).delete(None, self.workspace)

        self.assertFalse(deleted)
        self.assertTrue(os.path.isdir(outside_dir))
        self.assertTrue(JobModel.objects.filter(id=jobmodel.id).exists())

    def test_new_without_project_does_not_initialize_workspace_project(self):
        os.remove(os.path.join(self.workspace_dir, "workspace.simple"))
        launcher = batchjob_module.SIMPLEBatch

        with patch.object(launcher, "loadUIJSON", return_value=True), patch.object(launcher, "start", return_value=True) as start:
            job = BatchJob()
            created = job.new(self.workspace, "simple", "import_movies", {})

        self.assertTrue(created)
        self.assertFalse(os.path.exists(os.path.join(self.workspace_dir, "workspace.simple")))
        jobmodel = JobModel.objects.get(id=job.id)
        self.assertEqual(jobmodel.master_stats["source"], {"type": "none"})
        start.assert_called_once_with(
            {},
            os.path.join(self.workspace_dir, "1_import_movies"),
            self.workspace_dir,
            "import_movies",
            job.id,
        )

    def test_new_keeps_failed_record_when_job_directory_cannot_be_created(self):
        launcher = batchjob_module.SIMPLEBatch
        with patch.object(batchjob_module, "ensure_directory", return_value=False), patch.object(launcher, "loadUIJSON", return_value=True), patch.object(launcher, "start") as start:
            job = BatchJob()
            created = job.new(self.workspace, "simple", "import_movies", {})

        self.assertFalse(created)
        jobmodel = JobModel.objects.get(id=job.id)
        self.assertEqual(jobmodel.status, "failed")
        self.assertEqual(jobmodel.master_status, "failed")
        self.workspace_model.refresh_from_db()
        self.assertEqual(self.workspace_model.jcnt, 1)
        start.assert_not_called()

    def test_new_launches_from_explicit_stream_snapshot_and_records_source(self):
        stream_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            dirc="1_simple_stream",
            status="running",
            pckg="simple_stream",
            prog="stream",
        )
        self.workspace_model.jcnt = 1
        self.workspace_model.save(update_fields=("jcnt",))
        snapshot_dir = os.path.join(
            self.workspace_dir,
            "1_simple_stream",
            "classification_2D",
            "snapshots",
            "snapshot_1",
        )
        os.makedirs(snapshot_dir)
        snapshot_path = os.path.join(snapshot_dir, "snapshot_1.simple")
        with open(snapshot_path, "w", encoding="utf-8"):
            pass
        source = {
            "type": "stream_snapshot",
            "stream_job_id": stream_job.id,
            "particle_set_id": 1,
            "filename": "snapshot_1.simple",
        }

        launcher = batchjob_module.SIMPLEBatch
        with (
            patch.object(launcher, "loadUIJSON", return_value=True),
            patch.object(launcher, "start", return_value=True) as start,
        ):
            job = BatchJob()
            created = job.new(
                self.workspace,
                "simple",
                "refine2D",
                {"nthr": "8"},
                parent_proj=snapshot_path,
                source=source,
            )

        self.assertTrue(created)
        start.assert_called_once_with(
            {"nthr": "8"},
            os.path.join(self.workspace_dir, "2_refine2D"),
            self.workspace_dir,
            "refine2D",
            job.id,
            parent_proj=snapshot_path,
        )
        jobmodel = JobModel.objects.get(id=job.id)
        self.assertEqual(jobmodel.parent, stream_job.id)
        self.assertEqual(jobmodel.master_stats["source"], source)
        self.assertEqual(BatchJob(id=job.id).source, source)

    def test_batch_project_sources_list_latest_completed_job_first(self):
        expected = []
        for disp, name in ((1, "Import Movie Data"), (2, "Correct Movie Motion")):
            job_dir = os.path.join(self.workspace_dir, f"{disp}_job")
            os.mkdir(job_dir)
            project_path = os.path.join(job_dir, "workspace.simple")
            with open(project_path, "w", encoding="utf-8"):
                pass
            jobmodel = JobModel.objects.create(
                dset=self.workspace_model,
                cdat=timezone.now(),
                disp=disp,
                name=name,
                dirc=f"{disp}_job",
                status="finished",
                master_status="finished",
                master_stats={},
                pckg="simple",
                prog="demo",
            )
            expected.insert(0, {
                "key": f"job:{jobmodel.id}",
                "label": f"job {disp} - {name}",
            })

        failed_dir = os.path.join(self.workspace_dir, "3_failed")
        os.mkdir(failed_dir)
        with open(os.path.join(failed_dir, "workspace.simple"), "w", encoding="utf-8"):
            pass
        JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=3,
            name="Failed Job",
            dirc="3_failed",
            status="failed",
            master_status="failed",
            master_stats={},
            pckg="simple",
            prog="demo",
        )

        sources = job_builder_views._collect_batch_job_sources(self.workspace)

        self.assertEqual(sources, expected)
        self.assertEqual(
            job_builder_views._default_batch_project_file(self.workspace),
            os.path.join(self.workspace_dir, "2_job", "workspace.simple"),
        )

    def test_batch_job_project_source_resolves_owned_completed_project(self):
        job_dir = os.path.join(self.workspace_dir, "1_import_movies")
        os.mkdir(job_dir)
        project_path = os.path.join(job_dir, "workspace.simple")
        with open(project_path, "w", encoding="utf-8"):
            pass
        jobmodel = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=1,
            name="Import Movie Data",
            dirc="1_import_movies",
            status="finished",
            master_status="finished",
            master_stats={},
            pckg="simple",
            prog="import_movies",
        )

        resolved_path, metadata, error = job_builder_views._resolve_batch_project_source(
            self.workspace,
            f"job:{jobmodel.id}",
        )

        self.assertIsNone(error)
        self.assertEqual(resolved_path, project_path)
        self.assertEqual(metadata, {
            "type": "batch_job",
            "batch_job_id": jobmodel.id,
        })

    def test_batch_project_file_resolver_accepts_only_simple_files_in_workspace(self):
        project_path = os.path.join(self.workspace_dir, "selected.simple")
        with open(project_path, "w", encoding="utf-8"):
            pass
        text_path = os.path.join(self.workspace_dir, "selected.txt")
        with open(text_path, "w", encoding="utf-8"):
            pass
        outside_path = os.path.join(self.root_dir, "outside.simple")
        with open(outside_path, "w", encoding="utf-8"):
            pass

        resolved_path, metadata, error = job_builder_views._resolve_batch_project_file(
            self.workspace,
            project_path,
        )

        self.assertIsNone(error)
        self.assertEqual(resolved_path, project_path)
        self.assertEqual(metadata, {
            "type": "project_file",
            "filename": "selected.simple",
        })
        self.assertEqual(
            job_builder_views._resolve_batch_project_file(self.workspace, text_path),
            (None, None, "input project must be a .simple file"),
        )
        self.assertEqual(
            job_builder_views._resolve_batch_project_file(self.workspace, outside_path),
            (None, None, "batch project file is outside the selected workspace"),
        )

    def test_recorded_batch_project_revalidates_project_file_source(self):
        project_path = os.path.join(self.workspace_dir, "selected.simple")
        with open(project_path, "w", encoding="utf-8"):
            pass
        metadata = {
            "source": {
                "type": "project_file",
                "filename": "selected.simple",
            },
        }

        resolved_path, source, error = (
            job_builder_views.resolve_recorded_batch_project(
                self.workspace,
                "refine2D",
                metadata,
            )
        )

        self.assertIsNone(error)
        self.assertEqual(resolved_path, project_path)
        self.assertEqual(source, metadata["source"])
        self.assertEqual(
            job_builder_views.resolve_recorded_batch_project(
                self.workspace,
                "refine2D",
                {**metadata, "source": {"type": "unknown"}},
            ),
            (None, None, "batch project source is invalid"),
        )

        os.unlink(project_path)
        self.assertEqual(
            job_builder_views.resolve_recorded_batch_project(
                self.workspace,
                "refine2D",
                metadata,
            ),
            (None, None, "batch project file is unavailable"),
        )

    def test_recorded_new_project_rerun_does_not_require_input_project(self):
        self.assertEqual(
            job_builder_views.resolve_recorded_batch_project(
                self.workspace,
                "new_project",
                {
                },
            ),
            (None, None, None),
        )

    def test_recorded_projectless_rerun_stays_projectless(self):
        source = {"type": "none"}

        self.assertEqual(
            job_builder_views.resolve_recorded_batch_project(
                self.workspace,
                "scale",
                {"source": source},
            ),
            (None, source, None),
        )

    def test_new_rejects_explicit_project_outside_workspace(self):
        outside_project = os.path.join(self.root_dir, "outside.simple")
        with open(outside_project, "w", encoding="utf-8"):
            pass

        launcher = batchjob_module.SIMPLEBatch
        with patch.object(launcher, "start") as start:
            created = BatchJob().new(
                self.workspace,
                "simple",
                "refine2D",
                {},
                parent_proj=outside_project,
            )

        self.assertFalse(created)
        self.assertEqual(JobModel.objects.count(), 0)
        start.assert_not_called()

    def test_snapshot_sources_are_resolved_from_workspace_metadata(self):
        snapshot_dir = os.path.join(
            self.workspace_dir,
            "2_simple_stream",
            "classification_2D",
            "snapshots",
            "snapshot_3",
        )
        os.makedirs(snapshot_dir)
        snapshot_path = os.path.join(snapshot_dir, "snapshot_3.simple")
        with open(snapshot_path, "w", encoding="utf-8"):
            pass
        stream_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=2,
            dirc="2_simple_stream",
            particle_sets_stats={
                "particle_sets": [{
                    "id": 3,
                    "name": "particle set 3",
                    "type": "snapshot2D",
                    "filename": "snapshot_3.simple",
                    "time": 123,
                }],
            },
        )

        sources = job_builder_views._collect_batch_snapshot_sources(self.workspace)
        project_path, metadata, error = job_builder_views._resolve_batch_project_source(
            self.workspace,
            f"snapshot:{stream_job.id}:3",
        )

        self.assertEqual(sources, [{
            "key": f"snapshot:{stream_job.id}:3",
            "label": "stream 2 - particle set 3",
        }])
        self.assertIsNone(error)
        self.assertEqual(project_path, snapshot_path)
        self.assertEqual(metadata, {
            "type": "stream_snapshot",
            "stream_job_id": stream_job.id,
            "particle_set_id": 3,
            "filename": "snapshot_3.simple",
        })

    def test_3D_snapshot_sources_are_resolved_from_their_stage_folder(self):
        snapshot_dir = os.path.join(
            self.workspace_dir,
            "2_simple_stream",
            "solve3D_multistate",
            "snapshots",
            "snapshot_4",
        )
        os.makedirs(snapshot_dir)
        snapshot_path = os.path.join(snapshot_dir, "snapshot_4.simple")
        with open(snapshot_path, "w", encoding="utf-8"):
            pass
        stream_job = JobModel.objects.create(
            dset=self.workspace_model,
            cdat=timezone.now(),
            disp=2,
            dirc="2_simple_stream",
            particle_sets_stats={
                "particle_sets": [{
                    "id": 4,
                    "name": "particle set 4",
                    "type": "snapshot3D",
                    "filename": "snapshot_4.simple",
                    "states": [1, 3],
                    "time": 123,
                }],
            },
        )

        project_path, metadata, error = job_builder_views._resolve_batch_project_source(
            self.workspace,
            f"snapshot:{stream_job.id}:4",
        )

        self.assertIsNone(error)
        self.assertEqual(project_path, snapshot_path)
        self.assertEqual(metadata["particle_set_id"], 4)


def _dispatch_stub(**overrides):
    """Stand-in for the active DispatchModel row that SIMPLEBatch.dispatch reads.

    dispatch refuses a template without XXXSIMPLEXXX or XXXSIMPLEPATHXXX, so the
    default template carries both; keyword arguments replace any field.
    """
    fields = {
        "tplt": "#!/bin/sh\nexport SIMPLE_PATH=XXXSIMPLEPATHXXX\nXXXSIMPLEXXX",
        "scmd": "sh",
        "simple_path": "/opt/simple",
        "url": "http://localhost:8000",
    }
    fields.update(overrides)
    return SimpleNamespace(**fields)


class SimpleBatchDispatchTests(TestCase):
    def test_lsf_submission_waits_for_scheduler_acceptance(self):
        dispatch = _dispatch_stub(scmd="bsub")

        with tempfile.TemporaryDirectory() as job_dir:
            script_path = os.path.join(job_dir, "job.script")
            with open(script_path, "w", encoding="utf-8"):
                pass
            with patch.object(simple_module.subprocess, "run") as run:
                simple_module._submit(dispatch, script_path, job_dir)

        run.assert_called_once_with(
            ["bsub", "-L", "/bin/sh"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            cwd=job_dir,
            stdin=ANY,
            text=True,
            check=True,
        )
        self.assertTrue(run.call_args.kwargs["stdin"].closed)

    def test_start_fails_when_lsf_rejects_submission(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            parent_proj = os.path.join(parent_dir, "workspace.simple")
            with open(parent_proj, "w", encoding="utf-8"):
                pass
            base_dir = os.path.join(parent_dir, "import_movies")
            os.mkdir(base_dir)
            dispatch = _dispatch_stub(scmd="bsub", url="localhost:8000")

            with (
                patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
                patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter,
                patch.object(simple_module.shutil, "which", return_value="/usr/bin/bsub"),
                patch.object(
                    simple_module.subprocess,
                    "run",
                    side_effect=subprocess.CalledProcessError(1, ["bsub"]),
                ),
            ):
                dispatch_filter.return_value.last.return_value = dispatch
                started = SIMPLEBatch(pckg="simple").start(
                    {},
                    base_dir,
                    parent_dir,
                    "import_movies",
                    9,
                )

        self.assertFalse(started)

    def test_start_rejects_template_without_simple_path_placeholder(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            base_dir = os.path.join(parent_dir, "scale")
            os.mkdir(base_dir)
            dispatch = _dispatch_stub(tplt="#!/bin/sh\nXXXSIMPLEXXX")

            with (
                patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
                patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter,
                patch.object(simple_module.shutil, "which", return_value="/bin/sh"),
                patch.object(simple_module, "_submit") as submit,
            ):
                dispatch_filter.return_value.last.return_value = dispatch
                started = SIMPLEBatch(pckg="simple").start(
                    {"stk": "/data/particles.mrcs"},
                    base_dir,
                    parent_dir,
                    "scale",
                    9,
                )

            self.assertFalse(started)
            self.assertFalse(os.path.exists(os.path.join(base_dir, "job.script")))
            submit.assert_not_called()

    def test_start_dispatches_corresponding_executable_and_quotes_values(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            parent_proj = os.path.join(parent_dir, "parent project.simple")
            with open(parent_proj, "w", encoding="utf-8"):
                pass

            dispatch = _dispatch_stub(
                tplt="#!/bin/sh\n# CPU XXXNCPUXXX\nexport SIMPLE_PATH=XXXSIMPLEPATHXXX\nXXXSIMPLEXXX",
            )

            for package, executable in (("simple", "simple_exec"), ("single", "single_exec")):
                with self.subTest(package=package):
                    base_dir = os.path.join(parent_dir, package)
                    os.mkdir(base_dir)
                    with patch.object(SIMPLEBatch, "loadUIJSON", return_value=True), patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter, patch.object(simple_module.shutil, "which", return_value="/bin/sh"), patch.object(simple_module, "_submit") as submit:
                        dispatch_filter.return_value.last.return_value = dispatch
                        launcher = SIMPLEBatch(pckg=package)
                        started = launcher.start(
                            {"input": "path with spaces", "nthr": "8"},
                            base_dir,
                            parent_dir,
                            "demo_commander",
                            9,
                            parent_proj=parent_proj,
                        )

                    self.assertTrue(started)
                    with open(os.path.join(base_dir, "job.script"), encoding="utf-8") as script:
                        content = script.read()
                    self.assertIn(f"{executable} prg=demo_commander input='path with spaces' nthr=8", content)
                    self.assertIn(f"cp -v '{parent_proj}' workspace.simple", content)
                    self.assertIn("# CPU 8", content)
                    self.assertNotIn("nice_status_callback()", content)
                    submit.assert_called_once()

    def test_dispatch_without_parent_project_omits_project_commands(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            base_dir = os.path.join(parent_dir, "scale")
            os.mkdir(base_dir)
            dispatch = _dispatch_stub()

            with (
                patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
                patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter,
                patch.object(simple_module.shutil, "which", return_value="/bin/sh"),
                patch.object(simple_module, "_submit") as submit,
            ):
                dispatch_filter.return_value.last.return_value = dispatch
                started = SIMPLEBatch(pckg="simple").start(
                    {"stk": "/data/particles.mrcs"},
                    base_dir,
                    parent_dir,
                    "scale",
                    9,
                )

            self.assertTrue(started)
            with open(os.path.join(base_dir, "job.script"), encoding="utf-8") as script:
                content = script.read()
            self.assertIn("simple_exec prg=scale stk=/data/particles.mrcs mkdir=no", content)
            self.assertNotIn("cp -v", content)
            self.assertNotIn("prg=update_project", content)
            self.assertNotIn("projfile=workspace.simple", content)
            submit.assert_called_once()

    def test_dispatch_omits_status_callback_wrapper(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            parent_proj = os.path.join(parent_dir, "workspace.simple")
            with open(parent_proj, "w", encoding="utf-8"):
                pass

            dispatch = _dispatch_stub(
                tplt="#!/bin/sh\nXXXNCPUXXX\nexport SIMPLE_PATH=XXXSIMPLEPATHXXX\nXXXSIMPLEXXX",
            )

            for package, executable in (("simple", "simple_exec"), ("single", "single_exec")):
                with self.subTest(package=package):
                    base_dir = os.path.join(parent_dir, package)
                    os.mkdir(base_dir)
                    with (
                        patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
                        patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter,
                        patch.object(simple_module.shutil, "which", return_value="/bin/sh"),
                        patch.object(simple_module, "_submit") as submit,
                    ):
                        dispatch_filter.return_value.last.return_value = dispatch
                        started = SIMPLEBatch(pckg=package).start(
                            {},
                            base_dir,
                            parent_dir,
                            "demo_commander",
                            9,
                            parent_proj=parent_proj,
                        )

                    self.assertTrue(started)
                    with open(os.path.join(base_dir, "job.script"), encoding="utf-8") as script:
                        content = script.read()

                    self.assertIn(f"{executable} prg=demo_commander", content)
                    # shlex.quote leaves letters, digits and @%+=:,./-_ unquoted
                    self.assertIn("niceprocid=9 niceserver=http://localhost:8000/api", content)
                    self.assertNotIn("nice_status_callback", content)
                    self.assertNotIn("batch_heartbeat", content)
                    self.assertNotIn("nice_status.log", content)
                    submit.assert_called_once()

    def test_new_project_dispatch_creates_project_in_job_directory(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            parent_proj = os.path.join(parent_dir, "workspace.simple")
            with open(parent_proj, "w", encoding="utf-8"):
                pass
            base_dir = os.path.join(parent_dir, "new_project")
            os.mkdir(base_dir)
            dispatch = _dispatch_stub()

            with (
                patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
                patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter,
                patch.object(simple_module.shutil, "which", return_value="/bin/sh"),
                patch.object(simple_module, "_submit") as submit,
            ):
                dispatch_filter.return_value.last.return_value = dispatch
                started = SIMPLEBatch(pckg="simple").start(
                    {"projname": "new"},
                    base_dir,
                    parent_dir,
                    "new_project",
                    3,
                )

            self.assertTrue(started)
            with open(os.path.join(base_dir, "job.script"), encoding="utf-8") as script:
                content = script.read()
            self.assertIn("simple_exec prg=new_project projname=new dir=. mkdir=no", content)
            self.assertNotIn("cp -v", content)
            self.assertNotIn("prg=update_project", content)
            self.assertNotIn("projfile=workspace.simple", content)
            self.assertNotIn("nice_status_callback", content)
            submit.assert_called_once()

    def test_reproject_dispatch_does_not_inherit_project(self):
        with tempfile.TemporaryDirectory() as parent_dir:
            parent_proj = os.path.join(parent_dir, "workspace.simple")
            with open(parent_proj, "w", encoding="utf-8"):
                pass
            base_dir = os.path.join(parent_dir, "reproject")
            os.mkdir(base_dir)
            dispatch = _dispatch_stub()

            with (
                patch.object(SIMPLEBatch, "loadUIJSON", return_value=True),
                patch.object(simple_module.DispatchModel.objects, "filter") as dispatch_filter,
                patch.object(simple_module.shutil, "which", return_value="/bin/sh"),
                patch.object(simple_module, "_submit") as submit,
            ):
                dispatch_filter.return_value.last.return_value = dispatch
                started = SIMPLEBatch(pckg="simple").start(
                    {"vol1": "/data/reference.map", "nspace": "60"},
                    base_dir,
                    parent_dir,
                    "reproject",
                    4,
                )

            self.assertTrue(started)
            with open(os.path.join(base_dir, "job.script"), encoding="utf-8") as script:
                content = script.read()
            self.assertIn(
                "simple_exec prg=reproject vol1=/data/reference.map nspace=60 mkdir=no",
                content,
            )
            self.assertNotIn("cp -v", content)
            self.assertNotIn("prg=update_project", content)
            self.assertNotIn("projfile=workspace.simple", content)
            self.assertIn("export SIMPLE_PATH=/opt/simple", content)
            self.assertIn("http://localhost:8000/api", content)
            submit.assert_called_once()
