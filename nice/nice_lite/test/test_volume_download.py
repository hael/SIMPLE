import gzip
import io
import os
import shlex
import tempfile
import zipfile
from pathlib import Path
from unittest.mock import patch

import mrcfile
import numpy as np
from django.test import SimpleTestCase

from .. import volume_download
from ..compress_volume import compressed_volume_response
from ..compress_volume import volume_cache_version
from ..volume_download import VolumeChangedError
from ..volume_download import iter_volume_zip
from ..volume_download import volume_download_response
from ..volume_download import volume_zip_response
from ..volume_download import zip_archive_name
from ..volume_download import zip_member_names


_SMALL_CHUNK = 1024


def _write_map(path, offset=0.0):
    """Write a float32 map whose values reach outside the viewer's spherical mask and past its header range."""
    data = (np.linspace(-5.0, 20.0, 16 ** 3, dtype=np.float32) + offset).reshape(16, 16, 16)
    data[0, 0, 0] = 37.5  # a corner voxel: outside the mask, which the viewer copy sets to -128
    with mrcfile.new(path) as mrc:
        mrc.set_data(data)
        mrc.voxel_size = 1.3
        mrc.header.dmin = 0.0  # narrower than the data, as the viewer copy clips to it
        mrc.header.dmax = 1.0
    return data


def _read_bytes(path):
    with open(path, "rb") as source:
        return source.read()


def _changing_version_after(calls_before_change):
    """Return a volume_cache_version stand-in that reports a change after a number of calls."""
    calls = {"n": 0}

    def version(path):
        calls["n"] += 1
        real = volume_cache_version(path)
        return real if calls["n"] <= calls_before_change else f"changed-{real}"

    return version


class VolumeDownloadOriginalFileTests(SimpleTestCase):
    """A download is the file the SIMPLE job wrote, never the viewer's compact copy."""

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.job = os.path.join(self.tmpdir.name, "9_refine3D")
        os.makedirs(self.job)
        self.path = os.path.join(self.job, "recvol_state01.mrc")
        self.data = _write_map(self.path)

    def test_download_is_the_original_file_byte_for_byte(self):
        response = volume_download_response(self.path)
        body = b"".join(response.streaming_content)

        self.assertEqual(body, _read_bytes(self.path))
        self.assertEqual(response["Content-Length"], str(os.path.getsize(self.path)))
        self.assertEqual(response["Content-Type"], "application/octet-stream")
        self.assertNotIn("Content-Encoding", response)
        self.assertFalse(body.startswith(b"\x1f\x8b"))
        self.assertIn('attachment; filename="recvol_state01.mrc"', response["Content-Disposition"])
        self.assertIn("no-store", response["Cache-Control"])
        self.assertEqual(response["X-Content-Type-Options"], "nosniff")

    def test_download_reads_back_as_the_full_precision_map(self):
        body = b"".join(volume_download_response(self.path).streaming_content)
        copy_path = os.path.join(self.tmpdir.name, "downloaded.mrc")
        with open(copy_path, "wb") as copy:
            copy.write(body)

        with mrcfile.open(copy_path) as downloaded:
            self.assertEqual(int(downloaded.header.mode), 2)
            self.assertTrue(np.array_equal(downloaded.data, self.data))
            self.assertEqual(float(downloaded.data[0, 0, 0]), 37.5)

    def test_viewer_copy_differs_from_the_download(self):
        viewer_copy = compressed_volume_response(self.path)
        viewer_bytes = viewer_copy.content
        download = b"".join(volume_download_response(self.path).streaming_content)

        self.assertEqual(viewer_copy["Content-Encoding"], "gzip")
        self.assertTrue(viewer_bytes.startswith(b"\x1f\x8b"))
        self.assertNotEqual(viewer_bytes, download)
        copy_path = os.path.join(self.tmpdir.name, "viewer_copy.mrc")
        with open(copy_path, "wb") as copy:
            copy.write(gzip.decompress(viewer_bytes))
        with mrcfile.open(copy_path) as viewer_map:
            self.assertEqual(int(viewer_map.header.mode), 0)
            self.assertEqual(int(viewer_map.data[0, 0, 0]), -128)

    def test_zip_members_are_the_stored_original_files(self):
        other_stage = os.path.join(self.tmpdir.name, "10_refine3D")
        os.makedirs(other_stage)
        same_name = os.path.join(other_stage, "recvol_state01.mrc")
        lowpass = os.path.join(self.job, "recvol_state01_lp.mrc")
        _write_map(same_name, offset=1.0)
        _write_map(lowpass, offset=2.0)
        paths = [self.path, same_name, lowpass]

        archive = zipfile.ZipFile(io.BytesIO(b"".join(iter_volume_zip(paths))))

        self.assertIsNone(archive.testzip())
        self.assertEqual(
            archive.namelist(),
            ["9_refine3D/recvol_state01.mrc", "10_refine3D/recvol_state01.mrc", "9_refine3D/recvol_state01_lp.mrc"],
        )
        for info, path in zip(archive.infolist(), paths):
            self.assertEqual(info.compress_type, zipfile.ZIP_STORED)
            self.assertEqual(info.file_size, os.path.getsize(path))
            self.assertEqual(archive.read(info), _read_bytes(path))

    def test_zip_response_is_a_named_attachment(self):
        lowpass = os.path.join(self.job, "recvol_state01_lp.mrc")
        _write_map(lowpass, offset=2.0)

        response = volume_zip_response([self.path, lowpass], "stage 1")
        archive = zipfile.ZipFile(io.BytesIO(b"".join(response.streaming_content)))

        self.assertEqual(response["Content-Type"], "application/zip")
        self.assertIn('filename="9_refine3D_stage_1_volumes.zip"', response["Content-Disposition"])
        self.assertNotIn("Content-Encoding", response)
        self.assertEqual(archive.namelist(), ["recvol_state01.mrc", "recvol_state01_lp.mrc"])


class VolumeDownloadChangedFileTests(SimpleTestCase):
    """A file that changes while it is read is never delivered as complete."""

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.path = os.path.join(self.tmpdir.name, "recvol_state01.mrc")
        _write_map(self.path)
        patcher = patch.object(volume_download, "VOLUME_DOWNLOAD_CHUNK_BYTES", _SMALL_CHUNK)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_download_stops_before_its_last_chunk(self):
        response = volume_download_response(self.path)
        received = b""
        with patch.object(volume_download, "volume_cache_version", lambda path: "changed"):
            with self.assertRaises(VolumeChangedError):
                for chunk in response.streaming_content:
                    received += chunk

        self.assertLess(len(received), int(response["Content-Length"]))
        self.assertEqual(received, _read_bytes(self.path)[:len(received)])

    def test_zip_stops_before_its_central_directory(self):
        received = b""
        # two calls take the snapshot; the end-of-file check then sees a change
        with patch.object(volume_download, "volume_cache_version", _changing_version_after(2)):
            with self.assertRaises(VolumeChangedError):
                for chunk in iter_volume_zip([self.path]):
                    received += chunk

        # the archive ends without its central directory, so nothing can open it
        with self.assertRaises(zipfile.BadZipFile):
            zipfile.ZipFile(io.BytesIO(received))
        self.assertTrue(received)


class VolumeDownloadLifecycleTests(SimpleTestCase):
    """Every file is closed when a download ends early."""

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.path = os.path.join(self.tmpdir.name, "recvol_state01.mrc")
        _write_map(self.path)
        self.opened = []
        patchers = (
            patch.object(volume_download, "VOLUME_DOWNLOAD_CHUNK_BYTES", _SMALL_CHUNK),
            patch.object(volume_download, "open", self._tracking_open, create=True),
        )
        for patcher in patchers:
            patcher.start()
            self.addCleanup(patcher.stop)

    def _tracking_open(self, *args, **kwargs):
        handle = open(*args, **kwargs)
        self.opened.append(handle)
        return handle

    def test_closing_a_download_early_closes_its_file(self):
        response = volume_download_response(self.path)
        next(iter(response.streaming_content))
        response.close()

        self.assertTrue(self.opened)
        self.assertTrue(all(handle.closed for handle in self.opened))

    def test_closing_a_zip_early_closes_its_files(self):
        chunks = iter_volume_zip([self.path])
        next(chunks)
        chunks.close()

        self.assertTrue(self.opened)
        self.assertTrue(all(handle.closed for handle in self.opened))


class VolumeDownloadNameTests(SimpleTestCase):
    def test_member_names_keep_original_names_relative_to_the_shared_folder(self):
        self.assertEqual(
            zip_member_names(["/p/9_job/a.mrc", "/p/9_job/b_lp.mrc"]),
            ["a.mrc", "b_lp.mrc"],
        )
        self.assertEqual(
            zip_member_names(["/p/stream/s1/vol.mrc", "/p/stream/s2/vol.mrc"]),
            ["s1/vol.mrc", "s2/vol.mrc"],
        )
        self.assertEqual(zip_member_names([]), [])

    def test_archive_name_uses_folder_and_label(self):
        self.assertEqual(zip_archive_name(["/p/9_solve3D/a.mrc"], "stage1"), "9_solve3D_stage1_volumes.zip")
        self.assertEqual(zip_archive_name(["/p/9_solve3D/a.mrc"], ""), "9_solve3D_volumes.zip")
        self.assertEqual(zip_archive_name(["/p/9 solve3D/a.mrc"], "../x y"), "9_solve3D_x_y_volumes.zip")
        self.assertEqual(zip_archive_name(["/a.mrc"], ""), "volumes.zip")
        self.assertEqual(zip_archive_name([], ""), "volumes.zip")


class VolumeDownloadWorkerTests(SimpleTestCase):
    """The example gunicorn unit must not let the worker timeout cut a slow download."""

    def _exec_start_options(self):
        """Return the example unit's ExecStart options as {flag: value}."""
        folder = Path(__file__).resolve().parents[2] / "example_systemd"
        # The source tree holds the template; a build tree only the configured unit.
        for unit in (folder / "simple_nice.service.in", folder / "simple_nice.service"):
            if not unit.is_file():
                continue
            lines = [line for line in unit.read_text().splitlines() if line.startswith("ExecStart=")]
            self.assertEqual(len(lines), 1, f"{unit} needs one single-line ExecStart")
            argv = shlex.split(lines[0][len("ExecStart="):])
            options = {}
            for index, arg in enumerate(argv):
                if arg.startswith("--") and "=" in arg:
                    flag, value = arg.split("=", 1)
                    options[flag] = value
                elif arg.startswith("-") and index + 1 < len(argv):
                    options[arg] = argv[index + 1]
            return options
        self.skipTest(f"no example gunicorn unit in {folder}")

    def test_example_unit_runs_threaded_workers(self):
        # A sync worker reports to the gunicorn master only between requests, so a
        # download still running after --timeout (30 s) gets the worker killed and
        # the transfer cut; a gthread worker reports every second from its main thread.
        options = self._exec_start_options()
        self.assertEqual(options.get("--worker-class", options.get("-k", "sync")), "gthread")
        self.assertGreater(int(options.get("--threads", "1")), 1)
