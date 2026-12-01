import os
import tempfile
from types import SimpleNamespace
from unittest.mock import Mock
from unittest.mock import patch
from urllib.parse import parse_qs, urlparse

from django.contrib import messages
from django.http import HttpResponse
from django.template.loader import render_to_string
from django.test import RequestFactory
from django.test import SimpleTestCase

from ..views import index_views
from ..views import job_builder_views
from ..views import workspace_views


class _AuthUser:
    is_authenticated = True
    username = "tester"


class _FakeProjectQuery:
    def __init__(self, ids):
        self._ids = ids

    def distinct(self):
        return self

    def values_list(self, *_args, **_kwargs):
        return self._ids

    def filter(self, **kwargs):
        selected_id = kwargs.get("id")
        return _FakeProjectQuery([project_id for project_id in self._ids if project_id == selected_id])

    def first(self):
        if not self._ids:
            return None
        return SimpleNamespace(id=self._ids[0], name=f"project {self._ids[0]}")

    def __len__(self):
        return len(self._ids)


class _FakeWorkspaceQuery(list):
    def __init__(self, values):
        super().__init__(values)
        self.annotations = {}

    def annotate(self, **annotations):
        self.annotations.update(annotations)
        return self


def _render_with_context(_request, _template, context):
    response = HttpResponse("ok")
    response._ctx = context
    return response


def _reverse_with_query(name, *args, **kwargs):
    result = f"rev:{name}"
    query = kwargs.get("query")
    if isinstance(query, dict) and len(query) > 0:
        query_items = [f"{key}={value}" for key, value in query.items()]
        result += "?" + "&".join(query_items)
    return result


class IndexViewBranchTests(SimpleTestCase):
    def setUp(self):
        self.factory = RequestFactory()

    def test_stream_empty_project_selector_keeps_create_new_selectable(self):
        html = render_to_string(
            "index.html",
            {
                "current_project_id": None,
                "current_workspace_id": None,
                "project": None,
                "projects": [],
                "workspaces": [],
                "iframeurl": None,
            },
        )

        select_index = html.index('<option disabled selected value="">select</option>')
        create_index = html.index('<option value="-1">')
        self.assertLess(select_index, create_index)

    def test_project_sentinel_routes_to_new_project(self):
        request = self.factory.get("/")
        request.user = _AuthUser()
        request.COOKIES["selected_project_id"] = "1"
        request.COOKIES["selected_workspace_id"] = "8"

        with patch.object(index_views, "get_project_id", return_value=-1), patch.object(index_views, "get_workspace_id", return_value=None), patch.object(index_views.ProjectModel.objects, "filter", return_value=_FakeProjectQuery([1])), patch.object(index_views.WorkspaceModel.objects, "filter", return_value=[]), patch.object(index_views, "reverse", side_effect=_reverse_with_query), patch.object(index_views, "render", side_effect=_render_with_context), patch.object(index_views, "clear_checksum_cookies"), patch.object(index_views.messages, "add_message"):
            response = index_views.view_index(request)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response._ctx["iframeurl"], "rev:nice_lite:new_project")
        self.assertNotIn("selected_project_id", response.cookies)
        self.assertNotIn("selected_workspace_id", response.cookies)
        self.assertNotIn("mode", response.cookies)

    def test_workspace_get_sentinel_does_not_create_workspace(self):
        request = self.factory.get("/")
        request.user = _AuthUser()

        workspace_query = Mock()
        workspace_query.first.return_value = None
        with patch.object(index_views, "get_project_id", return_value=1), patch.object(index_views, "get_workspace_id", return_value=-1), patch.object(index_views.ProjectModel.objects, "filter", return_value=_FakeProjectQuery([1])), patch.object(index_views.WorkspaceModel.objects, "filter", return_value=workspace_query), patch.object(index_views, "reverse", side_effect=_reverse_with_query), patch.object(index_views, "render", side_effect=_render_with_context), patch.object(index_views, "clear_checksum_cookies"), patch.object(index_views.messages, "add_message"):
            response = index_views.view_index(request)

        self.assertEqual(response.status_code, 200)
        self.assertIsNone(response._ctx["current_workspace_id"])
        self.assertEqual(response._ctx["project"].id, 1)
        self.assertIsNone(response._ctx["iframeurl"])

    def test_selected_project_without_workspace_renders_project_page(self):
        request = self.factory.get("/")
        request.user = _AuthUser()
        workspace_query = _FakeWorkspaceQuery([])

        with patch.object(index_views, "get_project_id", return_value=1), patch.object(index_views, "get_workspace_id", return_value=None), patch.object(index_views.ProjectModel.objects, "filter", return_value=_FakeProjectQuery([1])), patch.object(index_views.WorkspaceModel.objects, "filter", return_value=workspace_query), patch.object(index_views, "reverse", side_effect=_reverse_with_query), patch.object(index_views, "render", side_effect=_render_with_context), patch.object(index_views, "clear_checksum_cookies"), patch.object(index_views.messages, "add_message"):
            response = index_views.view_index(request)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response._ctx["current_project_id"], 1)
        self.assertIsNone(response._ctx["current_workspace_id"])
        self.assertEqual(response._ctx["project"].id, 1)
        self.assertIsNone(response._ctx["iframeurl"])
        self.assertEqual(
            set(response._ctx["workspaces"].annotations),
            {"has_jobs", "has_running_job", "has_non_finished_job"},
        )

    def test_explicit_project_url_ignores_remembered_workspace_cookie(self):
        request = self.factory.get("/", {"selected_project_id": "1"})
        request.user = _AuthUser()
        request.COOKIES["selected_workspace_id"] = "8"
        workspace_id = Mock(return_value=8)
        workspace_query = _FakeWorkspaceQuery([object()])

        with patch.object(index_views, "get_project_id", return_value=1), patch.object(index_views, "get_workspace_id", workspace_id), patch.object(index_views.ProjectModel.objects, "filter", return_value=_FakeProjectQuery([1])), patch.object(index_views.WorkspaceModel.objects, "filter", return_value=workspace_query), patch.object(index_views, "reverse", side_effect=_reverse_with_query), patch.object(index_views, "render", side_effect=_render_with_context), patch.object(index_views, "clear_checksum_cookies"), patch.object(index_views.messages, "add_message"):
            response = index_views.view_index(request)

        workspace_id.assert_not_called()
        self.assertIsNone(response._ctx["current_workspace_id"])
        self.assertEqual(response._ctx["project"].id, 1)
        self.assertIsNone(response._ctx["iframeurl"])

    def test_workspace_create_post_creates_once_and_redirects_to_selection(self):
        request = self.factory.post("/createworkspace", {"selected_project_id": "1"})
        request.user = _AuthUser()
        projectmodel = SimpleNamespace(id=1)
        project_query = Mock()
        project_query.distinct.return_value.first.return_value = projectmodel
        workspace = Mock()
        workspace.new.return_value = True
        workspace.get_id.return_value = 42

        with patch.object(workspace_views.ProjectModel.objects, "filter", return_value=project_query), patch.object(workspace_views, "Project", return_value=object()), patch.object(workspace_views, "Workspace", return_value=workspace), patch.object(workspace_views, "clear_checksum_cookies"), patch.object(workspace_views.messages, "add_message") as add_message:
            response = workspace_views.view_create_workspace(request)

        self.assertEqual(response.status_code, 302)
        self.assertEqual(parse_qs(urlparse(response["Location"]).query), {
            "selected_project_id": ["1"],
            "selected_workspace_id": ["42"],
        })
        workspace.new.assert_called_once()
        add_message.assert_called_once()
        self.assertEqual(add_message.call_args.args[1], messages.INFO)


class JobBuilderBranchTests(SimpleTestCase):
    def setUp(self):
        self.factory = RequestFactory()

    def test_collect_programs_preserves_cross_field_requirements(self):
        requirements = [{
            "label": "Project location",
            "help": "Supply a project name, a project directory, or both.",
            "min_selected": 1,
            "max_selected": 2,
            "keys": ["projname", "dir"],
        }]
        batchui = {
            "new_project": {
                "program": {
                    "executable": "simple_exec",
                    "requirements": requirements,
                },
                "inputs": [{"key": "projname"}, {"key": "dir"}],
            },
        }

        _, program_inputs = job_builder_views._collect_programs(batchui, "simple_exec")

        self.assertEqual(program_inputs[0]["requirements"], requirements)

    def test_class_selection_prefill_resolves_regular_source_files(self):
        temporary_job_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_job_dir.cleanup)
        # get_safe_job_dir returns a resolved path (/var is a symlink on macOS)
        job_dir = os.path.realpath(temporary_job_dir.name)
        project_path = os.path.join(job_dir, "workspace.simple")
        infile_path = os.path.join(job_dir, "class_selection.txt")
        for path in (project_path, infile_path):
            with open(path, "w", encoding="utf-8"):
                pass

        jobmodel = SimpleNamespace(id=88)
        batch_job = Mock()
        batch_job.get_jobmodel.return_value = jobmodel
        batch_job.get_safe_job_dir.return_value = job_dir
        batch_job.get_result_project_path.return_value = project_path

        with patch.object(job_builder_views, "BatchJob", return_value=batch_job):
            result = job_builder_views._resolve_class_selection_prefill(jobmodel)

        self.assertEqual(result, (project_path, infile_path, None))

    def test_class_selection_prefill_rejects_symlinked_infile(self):
        temporary_root = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_root.cleanup)
        job_dir = os.path.join(temporary_root.name, "job")
        os.mkdir(job_dir)
        project_path = os.path.join(job_dir, "workspace.simple")
        outside_path = os.path.join(temporary_root.name, "outside.txt")
        with open(project_path, "w", encoding="utf-8"):
            pass
        with open(outside_path, "w", encoding="utf-8"):
            pass
        os.symlink(outside_path, os.path.join(job_dir, "class_selection.txt"))

        jobmodel = SimpleNamespace(id=88)
        batch_job = Mock()
        batch_job.get_jobmodel.return_value = jobmodel
        batch_job.get_safe_job_dir.return_value = job_dir
        batch_job.get_result_project_path.return_value = project_path

        with patch.object(job_builder_views, "BatchJob", return_value=batch_job):
            result = job_builder_views._resolve_class_selection_prefill(jobmodel)

        self.assertEqual(result, (None, None, "class selection infile is unavailable"))

    def test_collect_programs_prefills_saved_values_and_rerun_lineage(self):
        batchui = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [
                    {"key": "nthr", "keytype": "int"},
                    {"key": "mode", "keytype": "multi", "options": [1, 2]},
                ],
            },
        }

        _, program_inputs = job_builder_views._collect_programs(
            batchui,
            "simple_exec",
            prefill_program="refine2D",
            prefill_args={"nthr": "8", "mode": "2"},
            rerun_of=17,
        )

        self.assertEqual(program_inputs[0]["rerun_of"], 17)
        inputs = program_inputs[0]["sections"][0]["inputs"]
        self.assertEqual(inputs[0]["value"], "8")
        self.assertEqual(inputs[1]["value"], 2)

    def test_inaccessible_selected_job_clears_cookie(self):
        request = self.factory.get("/jobbuilder")
        request.user = _AuthUser()

        stream_job = Mock()
        stream_job.get_jobmodel.return_value = object()

        simple_stream = Mock()
        simple_stream.loadUIJSON.return_value = True
        simple_stream.get_ui.return_value = {"user_inputs": []}

        simple_batch = Mock()
        simple_batch.loadUIJSON.return_value = True
        simple_batch.get_ui.return_value = {}

        with patch.object(job_builder_views, "get_job_id", return_value=77), patch.object(job_builder_views, "StreamJob", return_value=stream_job), patch.object(job_builder_views, "_is_job_accessible", return_value=False), patch.object(job_builder_views, "SIMPLEStream", return_value=simple_stream), patch.object(job_builder_views, "SIMPLEBatch", return_value=simple_batch), patch.object(job_builder_views, "render", return_value=HttpResponse("ok")), patch.object(job_builder_views, "clear_checksum_cookies"), patch.object(job_builder_views.messages, "add_message"):
            response = job_builder_views.view_job_builder(request)

        self.assertEqual(response.status_code, 200)
        self.assertIn("selected_job_id", response.cookies)

    def test_accessible_job_prefills_stream_inputs_from_args(self):
        request = self.factory.get("/jobbuilder")
        request.user = _AuthUser()

        stream_job = Mock()
        stream_job.get_jobmodel.return_value = SimpleNamespace(args={"gain": "2.5"})

        simple_stream = Mock()
        simple_stream.loadUIJSON.return_value = True
        simple_stream.get_ui.return_value = {"user_inputs": [{"key": "gain", "keytype": "float"}]}

        simple_batch = Mock()
        simple_batch.loadUIJSON.return_value = True
        simple_batch.get_ui.return_value = {}

        with patch.object(job_builder_views, "get_job_id", return_value=88), patch.object(job_builder_views, "StreamJob", return_value=stream_job), patch.object(job_builder_views, "_is_job_accessible", return_value=True), patch.object(job_builder_views, "SIMPLEStream", return_value=simple_stream), patch.object(job_builder_views, "SIMPLEBatch", return_value=simple_batch), patch.object(job_builder_views, "clear_checksum_cookies"), patch.object(job_builder_views, "render", side_effect=_render_with_context):
            response = job_builder_views.view_job_builder(request)

        self.assertEqual(response.status_code, 200)
        stream_inputs = response._ctx["stream_user_inputs"]
        self.assertEqual(stream_inputs[0]["value"], "2.5")

    def test_accessible_batch_job_prefills_its_program_args_and_project(self):
        request = self.factory.post("/rerunbatch", {"selected_job_id": "88"})
        request.user = _AuthUser()
        jobmodel = SimpleNamespace(
            id=88,
            dset_id=4,
            dset=SimpleNamespace(user="tester"),
            status="finished",
            args={"nthr": "8", "mode": "fast"},
            pckg="simple",
            prog="refine2D",
            parent=0,
            master_stats={
                "source": {"type": "project_file", "filename": "input.simple"},
            },
        )
        selected_job = Mock()
        selected_job.get_jobmodel.return_value = jobmodel
        simple_stream = Mock()
        simple_stream.loadUIJSON.return_value = True
        simple_stream.get_ui.return_value = {"user_inputs": []}
        simple_batch = Mock()
        simple_batch.loadUIJSON.return_value = True
        simple_batch.get_ui.return_value = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [
                    {"key": "nthr", "keytype": "int"},
                    {"key": "mode", "options": ["fast", "slow"]},
                ],
            },
        }
        workspace = Mock()

        with (
            patch.object(job_builder_views, "get_job_id", return_value=88),
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "StreamJob", return_value=selected_job),
            patch.object(job_builder_views, "SIMPLEStream", return_value=simple_stream),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=simple_batch),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(
                job_builder_views,
                "resolve_recorded_batch_project",
                return_value=("/workspace/input.simple", jobmodel.master_stats["source"], None),
            ) as resolve_project,
            patch.object(job_builder_views, "render", side_effect=_render_with_context),
            patch.object(job_builder_views, "clear_checksum_cookies"),
        ):
            response = job_builder_views.view_job_builder(request)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response._ctx["default_batch_project_file"], "/workspace/input.simple")
        self.assertEqual(response._ctx["batch_prefill"], {
            "job_id": 88,
            "package": "simple",
            "program": "refine2D",
            "args": jobmodel.args,
        })
        program = response._ctx["simple_program_inputs"][0]
        self.assertEqual(program["rerun_of"], 88)
        self.assertEqual(
            [entry["value"] for entry in program["sections"][0]["inputs"]],
            ["8", "fast"],
        )
        resolve_project.assert_called_once_with(workspace, "refine2D", jobmodel.master_stats, 0)

    def test_solve2d_selection_prefills_new_selection_without_rerun_lineage(self):
        request = self.factory.get(
            "/newstream",
            {
                "selected_job_id": "88",
                "class_selection": "1",
                "selected_project_id": "3",
                "selected_workspace_id": "4",
            },
        )
        request.user = _AuthUser()
        jobmodel = SimpleNamespace(
            id=88,
            dset_id=4,
            dset=SimpleNamespace(user="tester"),
            status="finished",
            args={},
            pckg="simple",
            prog="solve2D",
            master_stats={
            },
        )
        selected_job = Mock()
        selected_job.get_jobmodel.return_value = jobmodel
        simple_stream = Mock()
        simple_stream.loadUIJSON.return_value = True
        simple_stream.get_ui.return_value = {"user_inputs": []}
        simple_batch = Mock()
        simple_batch.loadUIJSON.return_value = True
        simple_batch.get_ui.return_value = {
            "selection": {
                "program": {"executable": "simple_exec"},
                "inputs": [
                    {"key": "infile"},
                    {"key": "oritype", "options": ["cls2D", "ptcl2D"]},
                ],
            },
        }
        workspace = Mock()
        project_path = "/workspace/7_solve2D/workspace.simple"
        infile_path = "/workspace/7_solve2D/class_selection.txt"

        with (
            patch.object(job_builder_views, "get_job_id", return_value=88),
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "StreamJob", return_value=selected_job),
            patch.object(job_builder_views, "SIMPLEStream", return_value=simple_stream),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=simple_batch),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(
                job_builder_views,
                "_resolve_class_selection_prefill",
                return_value=(project_path, infile_path, None),
            ) as resolve_selection,
            patch.object(job_builder_views, "render", side_effect=_render_with_context),
            patch.object(job_builder_views, "clear_checksum_cookies"),
        ):
            response = job_builder_views.view_job_builder(request)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response._ctx["default_batch_project_file"], project_path)
        self.assertEqual(response._ctx["batch_prefill"], {
            "class_selection_of": 88,
            "package": "simple",
            "program": "selection",
            "args": {
                "infile": infile_path,
                "oritype": "cls2D",
            },
        })
        program = response._ctx["simple_program_inputs"][0]
        self.assertNotIn("rerun_of", program)
        self.assertEqual(program["class_selection_of"], 88)
        self.assertEqual(
            [entry["value"] for entry in program["sections"][0]["inputs"]],
            [infile_path, "cls2D"],
        )
        resolve_selection.assert_called_once_with(jobmodel)

    def test_job_builder_defaults_project_selector_to_latest_finished_batch(self):
        request = self.factory.get("/jobbuilder")
        request.user = _AuthUser()
        simple_stream = Mock()
        simple_stream.loadUIJSON.return_value = True
        simple_stream.get_ui.return_value = {"user_inputs": []}
        simple_batch = Mock()
        simple_batch.loadUIJSON.return_value = True
        simple_batch.get_ui.return_value = {}
        workspace = Mock()
        project_path = "/workspace/1_import_movies/workspace.simple"

        with (
            patch.object(job_builder_views, "get_job_id", return_value=None),
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "SIMPLEStream", return_value=simple_stream),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=simple_batch),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(
                job_builder_views,
                "_default_batch_project_file",
                return_value=project_path,
            ) as default_project,
            patch.object(job_builder_views, "render", side_effect=_render_with_context),
            patch.object(job_builder_views, "clear_checksum_cookies"),
        ):
            response = job_builder_views.view_job_builder(request)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response._ctx["default_batch_project_file"], project_path)
        default_project.assert_called_once_with(workspace)

    def test_create_batch_allowlists_program_and_arguments_from_ui(self):
        request = self.factory.post("/createbatch", {
            "package": "single",
            "program": "pick",
            "mode": "fast",
            "unknown": "discard-me",
        })
        request.user = _AuthUser()

        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "pick": {
                "program": {
                    "executable": "single_exec",
                    "display_name": "Pick Particles",
                },
                "inputs": [
                    {"key": "mode", "options": ["fast", "slow"]},
                ],
            },
        }
        batchjob = Mock()
        batchjob.new.return_value = True

        with patch.object(job_builder_views, "get_workspace_id", return_value=4), patch.object(job_builder_views, "get_project_id", return_value=3), patch.object(job_builder_views, "Workspace", return_value=workspace), patch.object(job_builder_views, "_is_workspace_accessible", return_value=True), patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher), patch.object(job_builder_views, "BatchJob", return_value=batchjob), patch.object(job_builder_views.messages, "add_message"):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob.new.assert_called_once_with(
            workspace,
            "single",
            "pick",
            {"mode": "fast"},
            display_name="Pick Particles",
        )

    def test_create_batch_revalidates_class_selection_source_and_forces_cls2d(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "selection",
            "batch_project_file": "/workspace/wrong.simple",
            "class_selection_of": "88",
            "infile": "/workspace/wrong.txt",
            "oritype": "ptcl2D",
        })
        request.user = _AuthUser()
        workspace = Mock()
        workspace.get_id.return_value = 4
        launcher = Mock()
        launcher.get_ui.return_value = {
            "selection": {
                "program": {
                    "executable": "simple_exec",
                    "display_name": "Select",
                },
                "inputs": [
                    {"key": "infile", "required": True},
                    {
                        "key": "oritype",
                        "required": True,
                        "options": ["cls2D", "ptcl2D"],
                    },
                ],
            },
        }
        source_job = SimpleNamespace(
            id=88,
            dset=SimpleNamespace(user="tester"),
            status="finished",
            pckg="simple",
            prog="solve2D",
            master_stats={
            },
        )
        queryset = Mock()
        queryset.first.return_value = source_job
        batchjob = Mock()
        batchjob.new.return_value = True
        project_path = "/workspace/7_solve2D/workspace.simple"
        infile_path = "/workspace/7_solve2D/class_selection.txt"
        source = {"type": "batch_job", "batch_job_id": 88}

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(
                job_builder_views.JobModel.objects,
                "filter",
                return_value=queryset,
            ),
            patch.object(
                job_builder_views,
                "_resolve_class_selection_prefill",
                return_value=(project_path, infile_path, None),
            ),
            patch.object(
                job_builder_views,
                "_resolve_batch_project_file",
                return_value=(project_path, source, None),
            ) as resolve_project,
            patch.object(job_builder_views, "BatchJob", return_value=batchjob),
            patch.object(job_builder_views.messages, "add_message"),
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        resolve_project.assert_called_once_with(workspace, project_path)
        batchjob.new.assert_called_once_with(
            workspace,
            "simple",
            "selection",
            {"infile": infile_path, "oritype": "cls2D"},
            display_name="Select",
            parent_proj=project_path,
            source=source,
        )

    def test_create_batch_preserves_rerun_lineage_name_and_description(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "refine2D",
            "batch_project_file": "/workspace/input.simple",
            "rerun_of": "12",
            "nthr": "16",
        })
        request.user = _AuthUser()
        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [{"key": "nthr", "keytype": "int"}],
            },
        }
        source_job = SimpleNamespace(
            id=12,
            dset=SimpleNamespace(user="tester"),
            status="finished",
            name="Create 2D Classes",
            desc="saved description",
            pckg="simple",
            prog="refine2D",
            master_stats={
            },
        )
        queryset = Mock()
        queryset.first.return_value = source_job
        batchjob = Mock()
        batchjob.new.return_value = True
        batchjob_class = Mock(return_value=batchjob)
        batchjob_class.RERUNNABLE_STATUSES = frozenset(("finished", "failed", "stopped"))
        source = {"type": "project_file", "filename": "input.simple"}

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(job_builder_views.JobModel.objects, "filter", return_value=queryset),
            patch.object(
                job_builder_views,
                "_resolve_batch_project_file",
                return_value=("/workspace/input.simple", source, None),
            ),
            patch.object(job_builder_views, "BatchJob", batchjob_class),
            patch.object(job_builder_views.messages, "add_message"),
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob.new.assert_called_once_with(
            workspace,
            "simple",
            "refine2D",
            {"nthr": "16"},
            display_name="Create 2D Classes",
            description="saved description",
            rerun_of=12,
            parent_proj="/workspace/input.simple",
            source=source,
        )

    def test_create_batch_rejects_tampered_rerun_lineage(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "refine2D",
            "rerun_of": "999",
        })
        request.user = _AuthUser()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [],
            },
        }
        missing_job = Mock()
        missing_job.first.return_value = None
        batchjob_class = Mock()
        batchjob_class.RERUNNABLE_STATUSES = frozenset(("finished", "failed", "stopped"))

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace"),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(job_builder_views.JobModel.objects, "filter", return_value=missing_job),
            patch.object(job_builder_views, "BatchJob", batchjob_class),
            patch.object(job_builder_views.messages, "add_message"),
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob_class.assert_not_called()

    def test_collect_batch_args_accepts_free_form_directory_with_empty_options(self):
        program_cfg = {
            "program": {"executable": "simple_exec"},
            "files": [{
                "key": "dir_movies",
                "keytype": "dir",
                "options": [],
            }],
        }

        args, error = job_builder_views._collect_batch_args(
            {"dir_movies": "/data/movies"},
            program_cfg,
        )

        self.assertIsNone(error)
        self.assertEqual(args, {"dir_movies": "/data/movies"})

    def test_collect_batch_args_uses_typed_form_fields_and_preserves_values(self):
        program_cfg = {
            "program": {"executable": "simple_exec"},
            "compute": [
                {"key": "nthr", "keytype": "int", "options": [4, 8]},
                {"key": "scale", "keytype": "float"},
                {"key": "shift", "keytype": "num"},
            ],
        }

        args, error = job_builder_views._collect_batch_args(
            {"nthr": "4.0", "scale": "1.50", "shift": "-2.25"},
            program_cfg,
        )

        self.assertIsNone(error)
        self.assertEqual(args, {"nthr": "4", "scale": "1.50", "shift": "-2.25"})

    def test_collect_batch_args_returns_existing_messages_for_form_errors(self):
        program_cfg = {
            "program": {"executable": "simple_exec"},
            "inputs": [
                {"key": "name", "required": True},
                {"key": "nthr", "keytype": "int"},
                {"key": "scale", "keytype": "float"},
            ],
        }

        self.assertEqual(
            job_builder_views._collect_batch_args(
                {"name": "", "nthr": "4", "scale": "1"},
                program_cfg,
            ),
            (None, "missing required input: name"),
        )
        self.assertEqual(
            job_builder_views._collect_batch_args(
                {"name": "job", "nthr": "-1", "scale": "1"},
                program_cfg,
            ),
            (None, "invalid integer value for input: nthr"),
        )
        self.assertEqual(
            job_builder_views._collect_batch_args(
                {"name": "job", "nthr": "4", "scale": "nan"},
                program_cfg,
            ),
            (None, "invalid numeric value for input: scale"),
        )

    def test_create_batch_rejects_program_for_wrong_executable(self):
        request = self.factory.post("/createbatch", {"package": "single", "program": "pick"})
        request.user = _AuthUser()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "pick": {"program": {"executable": "simple_exec"}},
        }

        with patch.object(job_builder_views, "get_workspace_id", return_value=4), patch.object(job_builder_views, "get_project_id", return_value=3), patch.object(job_builder_views, "Workspace"), patch.object(job_builder_views, "_is_workspace_accessible", return_value=True), patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher), patch.object(job_builder_views, "BatchJob") as batchjob_cls, patch.object(job_builder_views.messages, "add_message"):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob_cls.assert_not_called()

    def test_create_batch_applies_nthr_default_but_omits_other_untouched_defaults(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "refine2D",
        })
        request.user = _AuthUser()

        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [
                    {"key": "nthr", "keytype": "int", "has_default": True, "default": 8.0},
                    {"key": "scale", "keytype": "float", "has_default": True, "default": 1.5},
                ],
            },
        }
        batchjob = Mock()
        batchjob.new.return_value = True

        with patch.object(job_builder_views, "get_workspace_id", return_value=4), patch.object(job_builder_views, "get_project_id", return_value=3), patch.object(job_builder_views, "Workspace", return_value=workspace), patch.object(job_builder_views, "_is_workspace_accessible", return_value=True), patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher), patch.object(job_builder_views, "BatchJob", return_value=batchjob), patch.object(job_builder_views.messages, "add_message"):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob.new.assert_called_once_with(
            workspace,
            "simple",
            "refine2D",
            {"nthr": "8"},
        )

    def test_batch_requirements_reject_missing_and_excess_alternatives(self):
        program_cfg = {
            "program": {
                "requirements": [{
                    "label": "Input data",
                    "help": "Supply either a volume or an image stack.",
                    "min_selected": 1,
                    "max_selected": 1,
                    "keys": ["vol1", "stk"],
                }],
            },
        }

        self.assertEqual(
            job_builder_views._validate_batch_requirements(program_cfg, {}),
            "Supply either a volume or an image stack.",
        )
        self.assertIsNone(job_builder_views._validate_batch_requirements(
            program_cfg,
            {"vol1": "map.mrc"},
        ))
        self.assertEqual(
            job_builder_views._validate_batch_requirements(
                program_cfg,
                {"vol1": "map.mrc", "stk": "particles.mrcs"},
            ),
            "Supply either a volume or an image stack.",
        )

    def test_batch_requirements_include_only_selected_project_file(self):
        program_cfg = {
            "program": {
                "requirements": [{
                    "label": "Input data",
                    "help": "Supply an input source.",
                    "min_selected": 1,
                    "max_selected": 1,
                    "keys": ["vol1", "projfile"],
                }],
            },
        }

        self.assertEqual(
            job_builder_views._validate_batch_requirements(program_cfg, {}),
            "Supply an input source.",
        )
        self.assertIsNone(job_builder_views._validate_batch_requirements(
            program_cfg,
            {},
            project_file="/workspace/input.simple",
        ))
        self.assertEqual(
            job_builder_views._validate_batch_requirements(
                program_cfg,
                {"vol1": "map.mrc"},
                project_file="/workspace/input.simple",
            ),
            "Supply an input source.",
        )

    def test_batch_requirements_reject_missing_required_project_file(self):
        program_cfg = {
            "program": {},
            "inputs": [{"key": "projfile", "required": True}],
        }

        self.assertEqual(
            job_builder_views._validate_batch_requirements(program_cfg, {}),
            "input project is required",
        )
        self.assertIsNone(job_builder_views._validate_batch_requirements(
            program_cfg,
            {},
            project_file="/workspace/input.simple",
        ))

    def test_create_batch_rejects_missing_required_project_before_launch(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "fix_projfile",
        })
        request.user = _AuthUser()
        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "fix_projfile": {
                "program": {"executable": "simple_exec"},
                "inputs": [{"key": "projfile", "required": True}],
            },
        }

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(job_builder_views, "BatchJob") as batchjob_class,
            patch.object(job_builder_views.messages, "add_message") as add_message,
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob_class.assert_not_called()
        add_message.assert_called_once_with(
            request,
            job_builder_views.messages.ERROR,
            "input project is required",
        )

    def test_create_batch_rejects_unsatisfied_ui_requirement_before_launch(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "new_project",
        })
        request.user = _AuthUser()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "new_project": {
                "program": {
                    "executable": "simple_exec",
                    "requirements": [{
                        "label": "Project location",
                        "help": "Supply a project name, a project directory, or both.",
                        "min_selected": 1,
                        "max_selected": 2,
                        "keys": ["projname", "dir"],
                    }],
                },
                "inputs": [
                    {"key": "projname", "keytype": "str"},
                    {"key": "dir", "keytype": "dir"},
                ],
            },
        }

        with patch.object(job_builder_views, "get_workspace_id", return_value=4), patch.object(job_builder_views, "get_project_id", return_value=3), patch.object(job_builder_views, "Workspace"), patch.object(job_builder_views, "_is_workspace_accessible", return_value=True), patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher), patch.object(job_builder_views, "BatchJob") as batchjob_cls, patch.object(job_builder_views.messages, "add_message"):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob_cls.assert_not_called()

    def test_import_movies_does_not_materialize_unselected_directory_default(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "import_movies",
            "filetab": "/data/movies.txt",
        })
        request.user = _AuthUser()
        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "import_movies": {
                "program": {"executable": "simple_exec"},
                "files": [
                    {
                        "key": "filetab",
                        "keytype": "file",
                        "has_default": True,
                        "default": "",
                    },
                    {
                        "key": "dir_movies",
                        "keytype": "dir",
                        "has_default": True,
                        "default": "preprocess/",
                    },
                ],
            },
        }
        batchjob = Mock()
        batchjob.new.return_value = True

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(job_builder_views, "BatchJob", return_value=batchjob),
            patch.object(job_builder_views.messages, "add_message"),
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob.new.assert_called_once_with(
            workspace,
            "simple",
            "import_movies",
            {"filetab": "/data/movies.txt"},
        )

    def test_import_movies_requires_exactly_one_movie_source(self):
        self.assertEqual(
            job_builder_views._validate_batch_program_args("import_movies", {}),
            "choose a movie-file list or an input movies directory",
        )
        self.assertEqual(
            job_builder_views._validate_batch_program_args(
                "import_movies",
                {"filetab": "movies.txt", "dir_movies": "/data/movies"},
            ),
            "choose either a movie-file list or an input movies directory, not both",
        )
        self.assertIsNone(job_builder_views._validate_batch_program_args(
            "import_movies",
            {"dir_movies": "/data/movies"},
        ))

    def test_create_batch_rejects_nonfinite_numeric_input(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "refine2D",
            "nthr": "nan",
        })
        request.user = _AuthUser()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [{"key": "nthr", "keytype": "int", "required": True}],
            },
        }

        with patch.object(job_builder_views, "get_workspace_id", return_value=4), patch.object(job_builder_views, "get_project_id", return_value=3), patch.object(job_builder_views, "Workspace"), patch.object(job_builder_views, "_is_workspace_accessible", return_value=True), patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher), patch.object(job_builder_views, "BatchJob") as batchjob_cls, patch.object(job_builder_views.messages, "add_message"):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob_cls.assert_not_called()

    def test_create_batch_passes_resolved_snapshot_to_batch_job(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "refine2D",
            "batch_project_file": "/workspace/snapshot_3.simple",
        })
        request.user = _AuthUser()
        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "refine2D": {
                "program": {"executable": "simple_exec"},
                "compute": [],
            },
        }
        batchjob = Mock()
        batchjob.new.return_value = True
        source = {
            "type": "stream_snapshot",
            "stream_job_id": 12,
            "particle_set_id": 3,
            "filename": "snapshot_3.simple",
        }

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(
                job_builder_views,
                "_resolve_batch_project_file",
                return_value=("/workspace/snapshot_3.simple", source, None),
            ),
            patch.object(job_builder_views, "BatchJob", return_value=batchjob),
            patch.object(job_builder_views.messages, "add_message"),
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        batchjob.new.assert_called_once_with(
            workspace,
            "simple",
            "refine2D",
            {},
            parent_proj="/workspace/snapshot_3.simple",
            source=source,
        )

    def test_create_batch_does_not_inherit_project_when_source_is_omitted(self):
        request = self.factory.post("/createbatch", {
            "package": "simple",
            "program": "motion_correct",
        })
        request.user = _AuthUser()
        workspace = Mock()
        launcher = Mock()
        launcher.get_ui.return_value = {
            "motion_correct": {
                "program": {"executable": "simple_exec"},
                "compute": [],
            },
        }
        batchjob = Mock()
        batchjob.new.return_value = True

        with (
            patch.object(job_builder_views, "get_workspace_id", return_value=4),
            patch.object(job_builder_views, "get_project_id", return_value=3),
            patch.object(job_builder_views, "Workspace", return_value=workspace),
            patch.object(job_builder_views, "_is_workspace_accessible", return_value=True),
            patch.object(job_builder_views, "SIMPLEBatch", return_value=launcher),
            patch.object(
                job_builder_views,
                "_resolve_batch_project_file",
                return_value=(None, None, None),
            ) as resolve_project,
            patch.object(job_builder_views, "BatchJob", return_value=batchjob),
            patch.object(job_builder_views.messages, "add_message"),
        ):
            response = job_builder_views.view_create_batch(request)

        self.assertEqual(response.status_code, 302)
        resolve_project.assert_called_once_with(workspace, None)
        batchjob.new.assert_called_once_with(
            workspace,
            "simple",
            "motion_correct",
            {},
        )


class WorkspaceAccessBranchTests(SimpleTestCase):
    def setUp(self):
        self.factory = RequestFactory()

    def test_view_workspace_inaccessible_returns_204(self):
        request = self.factory.get("/workspace")
        request.user = _AuthUser()

        with patch.object(workspace_views, "get_workspace_id", return_value=1), patch.object(workspace_views, "get_project_id", return_value=2), patch.object(workspace_views, "Workspace", return_value=SimpleNamespace()), patch.object(workspace_views, "_is_workspace_accessible", return_value=False), patch.object(workspace_views.messages, "add_message"), patch.object(workspace_views, "print_error"):
            response = workspace_views.view_workspace(request)

        self.assertEqual(response.status_code, 204)

    def test_class_selection_builder_url_carries_workspace_context(self):
        request = self.factory.get(
            "/workspace",
            {"selected_job_id": "88", "class_selection": "1"},
        )

        with patch.object(
            workspace_views,
            "reverse",
            side_effect=_reverse_with_query,
        ):
            builder_url = workspace_views._class_selection_job_builder_url(
                request,
                project_id=3,
                workspace_id=4,
            )

        self.assertEqual(
            builder_url,
            "rev:nice_lite:new_stream?selected_job_id=88&class_selection=1&"
            "selected_project_id=3&selected_workspace_id=4",
        )

    def test_workspace_opens_one_time_job_builder_panel(self):
        rendered = render_to_string(
            "workspace.html",
            {
                "current_workspace_id": 4,
                "current_workspace_name": "workspace",
                "jobs": [],
                "job_builder_url": (
                    "/newstream?selected_job_id=88&class_selection=1"
                ),
            },
        )

        self.assertIn(
            'id="job_builder_iframe" name="job_builder_iframe" '
            'src="/newstream?selected_job_id=88&amp;class_selection=1"',
            rendered,
        )
        self.assertIn('class="w-[600px] z-2"', rendered)
        self.assertIn(
            'window.history.replaceState(null, "", "/workspace");',
            rendered,
        )

    def test_workspace_builder_request_bypasses_unchanged_checksum(self):
        request = self.factory.get(
            "/workspace",
            {
                "selected_job_id": "88",
                "class_selection": "1",
                "selected_project_id": "3",
                "selected_workspace_id": "4",
            },
        )
        request.user = _AuthUser()
        request.COOKIES["workspace_checksum"] = "unchanged"

        project = SimpleNamespace(name="project")
        workspacemodel = SimpleNamespace(
            proj=project,
            name="workspace",
            cdat="created",
            mdat="modified",
            user="tester",
            desc="",
        )
        workspace = Mock()
        workspace.id = 4
        workspace.get_id.return_value = 4
        workspace.get_workspacemodel.return_value = workspacemodel
        workspace.get_linkpath.return_value = "/workspace"
        queryset = Mock()
        queryset.order_by.return_value = []
        checksum = Mock()
        checksum.hexdigest.return_value = "unchanged"

        with (
            patch.object(workspace_views, "get_workspace_id", return_value=4),
            patch.object(workspace_views, "get_project_id", return_value=3),
            patch.object(workspace_views, "Workspace", return_value=workspace),
            patch.object(workspace_views, "_is_workspace_accessible", return_value=True),
            patch.object(workspace_views.JobModel.objects, "filter", return_value=queryset),
            patch.object(workspace_views.hashlib, "md5", return_value=checksum),
            patch.object(workspace_views, "render", side_effect=_render_with_context),
        ):
            response = workspace_views.view_workspace(request)

        self.assertEqual(response.status_code, 200)
        self.assertIn("selected_job_id=88", response._ctx["job_builder_url"])
        self.assertIn("class_selection=1", response._ctx["job_builder_url"])
