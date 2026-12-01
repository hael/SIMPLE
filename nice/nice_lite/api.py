"""JSON and media API endpoints for NICE Lite.

This module serves:
- worker heartbeat ingestion endpoints for Stream and Batch jobs
- authenticated project-scoped image reads for UI payloads
- authenticated project-scoped volume reads: the compact Mol* copy, and the
  original MRC files as single downloads or one ZIP

Heartbeat endpoints are intentionally CSRF-exempt because they are called by
non-browser worker processes.
"""

# global imports
import hmac
import json
import os

# django imports
from django.http                    import HttpResponse
from django.http                    import JsonResponse
from django.views.decorators.http   import require_GET
from django.views.decorators.http   import require_POST
from django.views.decorators.cache  import cache_control
from django.views.decorators.csrf   import csrf_exempt
from django.views.decorators.clickjacking import xframe_options_sameorigin
from django.contrib.auth.decorators import login_required

# local imports
from .helpers                       import dict_present
from .helpers                       import get_project_id
from .helpers                       import print_error
from .data_structures.batchjob      import BatchJob
from .data_structures.project       import Project
from .data_structures.streamjob     import StreamJob
from .compress_volume               import compressed_volume_response
from .volume_download               import VOLUME_ZIP_MAX_FILES
from .volume_download               import volume_download_response
from .volume_download               import volume_zip_response


# ------------------------------------------------------------------
# Internal Helpers
# ------------------------------------------------------------------

def _parse_request_json(request):
    """Return decoded JSON object from request body, or ``None`` on failure."""
    try:
        return json.loads(request.body.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError):
        return None


def _is_known_job(jobmodel):
    """Return True when the resolved job model exists in the database."""
    return jobmodel is not None


def _get_valid_job_id(payload):
    """Return strictly valid job id integer from payload, otherwise ``None``."""
    if "jobid" not in payload:
        return None

    jobid = payload["jobid"]
    # Reject booleans explicitly since bool is a subclass of int in Python.
    if isinstance(jobid, bool) or not isinstance(jobid, int):
        return None
    if jobid <= 0:
        return None
    return jobid


def _has_numeric_version(payload):
    """Return True when payload has numeric version (int/float, not bool)."""
    if "version" not in payload:
        return False
    version = payload["version"]
    if isinstance(version, bool):
        return False
    return isinstance(version, (int, float))


def _is_worker_authorized(request):
    """Return True when worker request provides a valid shared secret.

    Auth is opt-in: when ``NICE_LITE_WORKER_TOKEN`` is unset, checks are bypassed.
    Supported sources:
    - ``X-Worker-Token`` header
    - ``Authorization: Bearer <token>`` header
    """
    expected_token = (os.environ.get("NICE_LITE_WORKER_TOKEN") or "").strip()
    if expected_token == "":
        return True

    provided_token = (request.headers.get("X-Worker-Token") or "").strip()
    if provided_token == "":
        authorization = (request.headers.get("Authorization") or "").strip()
        if authorization.lower().startswith("bearer "):
            provided_token = authorization[7:].strip()

    if provided_token == "":
        return False
    return hmac.compare_digest(provided_token, expected_token)


def _selected_project(request):
    """Return the selected project when it has a root and the user may open it, else ``None``."""
    selected_project_id = get_project_id(request)
    if selected_project_id is None:
        return None

    project = Project(id=selected_project_id)
    if not project.absdir or not project.is_accessible_to(request.user.username):
        return None
    return project


def _resolve_safe_image_path(request, src):
    """Return project-scoped absolute file path, or ``None`` when invalid."""
    project = _selected_project(request)
    # Keep file access constrained to the selected project root.
    return project.contained_path(src) if project is not None else None


def _is_allowed_image_path(path):
    """Return True when path suffix is one of supported image extensions."""
    allowed_extensions = {".jpg", ".jpeg", ".png", ".gif", ".webp"}
    extension = os.path.splitext(path)[1].lower()
    return extension in allowed_extensions


def _image_content_type_from_path(path):
    """Return image MIME type inferred from filename extension."""
    extension = os.path.splitext(path)[1].lower()
    extension_to_content_type = {
        ".jpg": "image/jpeg",
        ".jpeg": "image/jpeg",
        ".png": "image/png",
        ".gif": "image/gif",
        ".webp": "image/webp",
    }
    return extension_to_content_type.get(extension, "application/octet-stream")


def _is_allowed_volume_path(path):
    """Return True when path suffix is the supported MRC volume extension."""
    return os.path.splitext(path)[1].lower() == ".mrc"


def _is_downloadable_volume(path):
    """Return True when a guarded path names an existing MRC file."""
    return path is not None and _is_allowed_volume_path(path) and os.path.isfile(path)


# ------------------------------------------------------------------
# API Endpoints
# ------------------------------------------------------------------

@csrf_exempt
@require_POST
def index(request):
    """Handle stream heartbeat updates from worker clients.

    Expected payload keys include:
    - ``version`` (number)
    - ``jobid`` (positive integer)
    - ``stream_heartbeat`` (dict)
    - ``batch_heartbeat`` (dict)
    """
    response = {}
    if not _is_worker_authorized(request):
        print_error("unauthorized worker request")
        return JsonResponse(response, status=403)

    request_json = _parse_request_json(request)
    if request_json is None:
        print_error("failed to load json from request")
        return JsonResponse(response, status=400)

    if not isinstance(request_json, dict):
        print_error("request payload is not a JSON object")
        return JsonResponse(response, status=400)

    if not _has_numeric_version(request_json):
        print_error("version missing from request")
        return JsonResponse(response, status=400)
    
    jobid = _get_valid_job_id(request_json)
    if jobid is None:
        print_error("jobid missing from request")
        return JsonResponse(response, status=400)

    if dict_present(request_json, "stream_heartbeat", silent=True):
        streamjob = StreamJob(id=jobid)
        jobmodel = streamjob.get_jobmodel()
        if not _is_known_job(jobmodel):
            print_error(f"unknown stream job {jobid}")
            return JsonResponse(response, status=404)

        if streamjob.update_stats(request_json):
            response = streamjob.get_master_update()
            return JsonResponse(response)
        
        return JsonResponse(response, status=400)
    
    elif dict_present(request_json, "batch_heartbeat", silent=True):
        batchjob = BatchJob(id=jobid)
        jobmodel = batchjob.get_jobmodel()
        if not _is_known_job(jobmodel):
            print_error(f"unknown batch job {jobid}")
            return JsonResponse(response, status=404)

        if batchjob.update_stats(request_json):
            response = batchjob.get_master_update()
            return JsonResponse(response)
        
        return JsonResponse(response, status=400)

    else:
        print_error("unknown job heartbeat type")
        return JsonResponse(response, status=400)


@login_required(login_url="/login")
@require_GET
@cache_control(max_age=300, must_revalidate=True, no_transform=True)
def image(request, src):
    """Serve supported image content constrained to the selected project root."""
    safe_path = _resolve_safe_image_path(request, src)
    if safe_path is None:
        print_error("invalid image path request")
        return HttpResponse(status=404)
    if not _is_allowed_image_path(safe_path):
        print_error("unsupported image extension")
        return HttpResponse(status=404)

    try:
        content_type = _image_content_type_from_path(safe_path)
        with open(safe_path, "rb") as image_file:
            return HttpResponse(image_file.read(), content_type=content_type)
    except OSError:
        print_error("image IO error")
        return HttpResponse(status=404)


@login_required(login_url="/login")
@require_GET
def volume(request, src):
    """Serve a compact MRC density map constrained to the selected project root."""
    safe_path = _resolve_safe_image_path(request, src)
    if safe_path is None:
        print_error("invalid volume path request")
        return HttpResponse(status=404)
    if not _is_allowed_volume_path(safe_path):
        print_error("unsupported volume extension")
        return HttpResponse(status=404)

    try:
        return compressed_volume_response(safe_path, request.GET.get('v'))
    except (OSError, ValueError):
        print_error("volume IO error")
        return HttpResponse(status=404)


@login_required(login_url="/login")
@require_GET
def volume_download(request, src):
    """Serve the SIMPLE job's original MRC file, unchanged, as an attachment.

    Reads: the selected project's MRC file at ``src``. Writes: nothing.
    """
    safe_path = _resolve_safe_image_path(request, src)
    if not _is_downloadable_volume(safe_path):
        print_error("invalid volume download request")
        return HttpResponse(status=404)

    try:
        return volume_download_response(safe_path)
    except OSError:
        print_error("volume download IO error")
        return HttpResponse(status=404)


@xframe_options_sameorigin
@login_required(login_url="/login")
@require_POST
def volume_zip(request):
    """Serve the SIMPLE job's original MRC files named by ``src`` as one stored ZIP.

    Reads: the selected project's MRC files named by ``src``. Writes: nothing.
    Same-origin framing lets the viewer submit into a hidden frame.
    """
    sources = request.POST.getlist("src")
    if not sources or len(sources) > VOLUME_ZIP_MAX_FILES:
        print_error("volume zip request names no file or too many files")
        return HttpResponse(status=400)

    project = _selected_project(request)
    paths = [project.contained_path(src) if project is not None else None for src in sources]
    if not all(_is_downloadable_volume(path) for path in paths):
        print_error("invalid volume zip request")
        return HttpResponse(status=404)

    try:
        return volume_zip_response(list(dict.fromkeys(paths)), request.POST.get("label", ""))
    except OSError:
        print_error("volume zip IO error")
        return HttpResponse(status=404)
