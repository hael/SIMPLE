import io
import json
import os
import tempfile
import zipfile
from unittest.mock import Mock
from unittest.mock import patch

from django.contrib.auth.models import AnonymousUser
from django.http import HttpResponse
from django.test import RequestFactory
from django.test import SimpleTestCase
from django.test import TestCase
from django.utils import timezone

from .. import api
from ..data_structures.project import Project
from ..models import JobModel, ProjectModel, WorkspaceModel
from ..volume_download import VOLUME_ZIP_MAX_FILES


class _AuthUser:
    is_authenticated = True
    username = "worker"


class ApiHelperTests(SimpleTestCase):
    def test_get_valid_job_id_rejects_bool(self):
        self.assertIsNone(api._get_valid_job_id({"jobid": True}))

    def test_get_valid_job_id_accepts_positive_int(self):
        self.assertEqual(api._get_valid_job_id({"jobid": 5}), 5)

    def test_has_numeric_version_accepts_int_or_float(self):
        self.assertTrue(api._has_numeric_version({"version": 1}))
        self.assertTrue(api._has_numeric_version({"version": 1.5}))

    def test_has_numeric_version_rejects_bool_and_string(self):
        self.assertFalse(api._has_numeric_version({"version": True}))
        self.assertFalse(api._has_numeric_version({"version": "1"}))

    @patch.dict(os.environ, {"NICE_LITE_WORKER_TOKEN": "secret"}, clear=False)
    def test_worker_auth_accepts_header_token(self):
        req = RequestFactory().post("/api", HTTP_X_WORKER_TOKEN="secret")
        self.assertTrue(api._is_worker_authorized(req))

    @patch.dict(os.environ, {"NICE_LITE_WORKER_TOKEN": "secret"}, clear=False)
    def test_worker_auth_accepts_bearer_token(self):
        req = RequestFactory().post("/api", HTTP_AUTHORIZATION="Bearer secret")
        self.assertTrue(api._is_worker_authorized(req))

    @patch.dict(os.environ, {"NICE_LITE_WORKER_TOKEN": "secret"}, clear=False)
    def test_worker_auth_rejects_missing_token(self):
        req = RequestFactory().post("/api")
        self.assertFalse(api._is_worker_authorized(req))

    @patch.dict(os.environ, {}, clear=False)
    def test_worker_auth_is_opt_in_when_env_missing(self):
        original = os.environ.pop("NICE_LITE_WORKER_TOKEN", None)
        try:
            req = RequestFactory().post("/api")
            self.assertTrue(api._is_worker_authorized(req))
        finally:
            if original is not None:
                os.environ["NICE_LITE_WORKER_TOKEN"] = original

    def test_image_content_type_mapping(self):
        self.assertEqual(api._image_content_type_from_path("a.jpg"), "image/jpeg")
        self.assertEqual(api._image_content_type_from_path("a.png"), "image/png")
        self.assertEqual(api._image_content_type_from_path("a.gif"), "image/gif")
        self.assertEqual(api._image_content_type_from_path("a.webp"), "image/webp")


class ApiEndpointTests(SimpleTestCase):
    def setUp(self):
        self.factory = RequestFactory()

    def _post_json(self, path, payload, **headers):
        return self.factory.post(path, data=json.dumps(payload), content_type="application/json", **headers)

    @patch.dict(os.environ, {"NICE_LITE_WORKER_TOKEN": "secret"}, clear=False)
    def test_index_rejects_unauthorized_worker(self):
        response = api.index(self._post_json("/api", {"version": 1, "jobid": 1, "stream_heartbeat": {}}))
        self.assertEqual(response.status_code, 403)

    def test_index_rejects_non_dict_payload(self):
        response = api.index(self._post_json("/api", [1, 2, 3]))
        self.assertEqual(response.status_code, 400)

    def test_index_rejects_bool_jobid(self):
        payload = {"version": 1, "jobid": True, "stream_heartbeat": {}}
        response = api.index(self._post_json("/api", payload))
        self.assertEqual(response.status_code, 400)

    def test_index_returns_404_for_unknown_job(self):
        payload = {"version": 1, "jobid": 77, "stream_heartbeat": {}}
        with patch.object(api, "StreamJob") as mock_stream_job:
            mock_stream_job.return_value.get_jobmodel.return_value = None
            response = api.index(self._post_json("/api", payload))
        self.assertEqual(response.status_code, 404)

    def test_index_returns_master_update_on_valid_stream_heartbeat(self):
        payload = {"version": 1, "jobid": 9, "stream_heartbeat": {"master": {}}}
        stream_job = Mock()
        stream_job.get_jobmodel.return_value = object()
        stream_job.update_stats.return_value = True
        stream_job.get_master_update.return_value = {"ok": True}

        with patch.object(api, "StreamJob", return_value=stream_job):
            response = api.index(self._post_json("/api", payload))

        self.assertEqual(response.status_code, 200)
        self.assertJSONEqual(response.content.decode("utf-8"), {"ok": True})

    def test_index_returns_400_for_unknown_heartbeat_type(self):
        payload = {"version": 1, "jobid": 9}
        stream_job = Mock()
        stream_job.get_jobmodel.return_value = object()
        with patch.object(api, "StreamJob", return_value=stream_job):
            response = api.index(self._post_json("/api", payload))
        self.assertEqual(response.status_code, 400)

    def test_image_returns_404_when_path_invalid(self):
        request = self.factory.get("/image")
        request.user = _AuthUser()
        with patch.object(api, "_resolve_safe_image_path", return_value=None):
            response = api.image(request, "x.jpg")
        self.assertEqual(response.status_code, 404)

    def test_image_uses_extension_content_type(self):
        request = self.factory.get("/image")
        request.user = _AuthUser()

        with tempfile.NamedTemporaryFile(suffix=".png") as image_file:
            image_file.write(b"PNGDATA")
            image_file.flush()

            with patch.object(api, "_resolve_safe_image_path", return_value=image_file.name):
                response = api.image(request, "x.png")

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response["Content-Type"], "image/png")


class BatchHeartbeatEndpointTests(TestCase):
    """The live batch heartbeat path, api.index -> BatchJob.update_stats, on a real row."""

    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tempdir.cleanup)
        project = ProjectModel.objects.create(name="project", dirc=self.tempdir.name, date=timezone.now())
        os.mkdir(os.path.join(self.tempdir.name, ".workspace_1"))
        workspace = WorkspaceModel.objects.create(proj=project, dirc=".workspace_1", user="tester")
        self.jobmodel = JobModel.objects.create(
            dset=workspace,
            cdat=timezone.now(),
            disp=1,
            dirc="1_import_movies",
            status="queued",
            master_status="queued",
            master_stats={},
            master_update={"terminate": True},
            pckg="simple",
            prog="import_movies",
        )

    def test_batch_heartbeat_sets_running_and_returns_master_update(self):
        # the payload of assemble_batch_heartbeat in src/utils/gui/simple_gui_assembler.f90
        payload = {
            "version": 1.0,
            "jobid": self.jobmodel.id,
            "batch_heartbeat": {
                "timestamp": 1700000010,
                "starttime": 1700000000,
                "stoptime": 0,
                "pid": 4242,
                "status": "running",
            },
        }
        request = RequestFactory().post("/api", data=json.dumps(payload), content_type="application/json")

        with patch.dict(os.environ):
            os.environ.pop("NICE_LITE_WORKER_TOKEN", None)
            response = api.index(request)

        self.assertEqual(response.status_code, 200)
        self.assertJSONEqual(response.content.decode("utf-8"), {"terminate": True})
        self.jobmodel.refresh_from_db()
        self.assertEqual(self.jobmodel.status, "running")
        self.assertEqual(self.jobmodel.master_status, "running")
        self.assertGreater(self.jobmodel.master_heartbeat, 0)


class SelectedProjectTests(SimpleTestCase):
    def setUp(self):
        self.request = RequestFactory().get("/volume")
        self.request.user = _AuthUser()

    def _selected(self, project_id, project):
        with patch.object(api, "get_project_id", return_value=project_id), \
                patch.object(api, "Project", return_value=project):
            return api._selected_project(self.request)

    def test_returns_an_accessible_project_with_a_root(self):
        project = Mock(absdir="/workspace")
        project.is_accessible_to.return_value = True
        self.assertIs(self._selected(5, project), project)
        project.is_accessible_to.assert_called_once_with("worker")

    def test_refuses_no_selection_no_root_and_inaccessible_projects(self):
        accessible = Mock(absdir="/workspace")
        accessible.is_accessible_to.return_value = True
        rootless = Mock(absdir=None)
        rootless.is_accessible_to.return_value = True
        inaccessible = Mock(absdir="/workspace")
        inaccessible.is_accessible_to.return_value = False

        self.assertIsNone(self._selected(None, accessible))
        self.assertIsNone(self._selected(5, rootless))
        self.assertIsNone(self._selected(5, inaccessible))


class VolumeDownloadViewTests(SimpleTestCase):
    """The download routes serve original MRC files from inside the selected project only."""

    def setUp(self):
        self.factory = RequestFactory()
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        root = os.path.realpath(os.path.join(self.tmpdir.name, "project"))
        outside = os.path.realpath(os.path.join(self.tmpdir.name, "outside"))
        os.makedirs(os.path.join(root, "job"))
        os.makedirs(outside)
        self.files = {
            "job/vol.mrc": b"original map bytes",
            "job/vol_lp.mrc": b"original lowpass bytes",
            "job/notes.txt": b"not a map",
        }
        for name, content in self.files.items():
            with open(os.path.join(root, name), "wb") as handle:
                handle.write(content)
        self.outside_map = os.path.join(outside, "other.mrc")
        with open(self.outside_map, "wb") as handle:
            handle.write(b"outside")
        os.symlink(self.outside_map, os.path.join(root, "job", "link.mrc"))
        self.project = Project()
        self.project.absdir = root
        patcher = patch.object(api, "_selected_project", return_value=self.project)
        self.selected_project = patcher.start()
        self.addCleanup(patcher.stop)

    def _get(self, user=None):
        request = self.factory.get("/volumedownload")
        request.user = user or _AuthUser()
        return request

    def _post(self, sources, label="", user=None):
        request = self.factory.post("/volumezip", {"src": sources, "label": label})
        request.user = user or _AuthUser()
        return request

    def _refused_sources(self):
        return [
            self.outside_map,
            "../outside/other.mrc",
            "job/link.mrc",
            "job/notes.txt",
            "job/missing.mrc",
        ]

    def test_download_serves_the_original_bytes(self):
        response = api.volume_download(self._get(), "job/vol.mrc")

        self.assertEqual(response.status_code, 200)
        self.assertEqual(b"".join(response.streaming_content), self.files["job/vol.mrc"])
        self.assertIn('filename="vol.mrc"', response["Content-Disposition"])
        self.assertNotIn("Content-Encoding", response)

    def test_download_refuses_paths_the_guard_rejects(self):
        for src in self._refused_sources():
            with self.subTest(src=src):
                self.assertEqual(api.volume_download(self._get(), src).status_code, 404)
        self.selected_project.return_value = None
        self.assertEqual(api.volume_download(self._get(), "job/vol.mrc").status_code, 404)

    def test_zip_serves_the_original_files_once_each(self):
        response = api.volume_zip(self._post(["job/vol.mrc", "job/vol_lp.mrc", "job/vol.mrc"], "stage1"))
        archive = zipfile.ZipFile(io.BytesIO(b"".join(response.streaming_content)))

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response["X-Frame-Options"], "SAMEORIGIN")
        self.assertIn('filename="job_stage1_volumes.zip"', response["Content-Disposition"])
        self.assertEqual(archive.namelist(), ["vol.mrc", "vol_lp.mrc"])
        self.assertEqual(archive.read("vol.mrc"), self.files["job/vol.mrc"])
        self.assertEqual(archive.read("vol_lp.mrc"), self.files["job/vol_lp.mrc"])
        self.selected_project.assert_called_once()

    def test_zip_refuses_a_request_with_one_bad_path(self):
        for src in self._refused_sources():
            with self.subTest(src=src):
                response = api.volume_zip(self._post(["job/vol.mrc", src]))
                self.assertEqual(response.status_code, 404)
        self.selected_project.return_value = None
        self.assertEqual(api.volume_zip(self._post(["job/vol.mrc"])).status_code, 404)

    def test_zip_refuses_no_file_or_too_many_files(self):
        self.assertEqual(api.volume_zip(self._post([])).status_code, 400)
        too_many = ["job/vol.mrc"] * (VOLUME_ZIP_MAX_FILES + 1)
        self.assertEqual(api.volume_zip(self._post(too_many)).status_code, 400)

    def test_routes_refuse_the_wrong_method(self):
        post = self.factory.post("/volumedownload")
        post.user = _AuthUser()
        get = self.factory.get("/volumezip")
        get.user = _AuthUser()
        self.assertEqual(api.volume_download(post, "job/vol.mrc").status_code, 405)
        self.assertEqual(api.volume_zip(get).status_code, 405)

    def test_routes_send_anonymous_users_to_login(self):
        download = api.volume_download(self._get(user=AnonymousUser()), "job/vol.mrc")
        archive = api.volume_zip(self._post(["job/vol.mrc"], user=AnonymousUser()))
        for response in (download, archive):
            self.assertEqual(response.status_code, 302)
            self.assertTrue(response["Location"].startswith("/login"))
