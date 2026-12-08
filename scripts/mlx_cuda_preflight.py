#!/usr/bin/env python3
"""Check the GPU libraries available for building SIMPLE with MLX."""

import argparse
import ctypes
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys


# The toolkits accepted by the bundled MLX build recipe and their nvcc host GCC limits.
TOOLKITS = {"12.8": 14, "12.9": 14, "13.0": 15}
# The variables that name a toolkit, the first one set winning.
TOOLKIT_VARIABLES = ("CUDA_HOME", "CUDA_PATH", "CUDAToolkit_ROOT")
NVCC_RELEASE = re.compile(r"release (\d+\.\d+)")


def run(args, env=None):
    try:
        return subprocess.check_output(args, env=env, stderr=subprocess.DEVNULL,
                                       text=True, timeout=10).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def directories(value):
    """Use only search paths the current user can traverse."""
    return [Path(entry) for entry in value.split(os.pathsep) if entry and os.access(entry, os.X_OK)]


def module_names(group):
    return sorted({entry.stem if entry.suffix == ".lua" else entry.name
                   for root in directories(os.environ.get("MODULEPATH", ""))
                   for entry in (root / group).glob("[0-9]*") if entry.is_file()})


def module_paths(name):
    """Read paths from a site module in a subprocess, isolating the caller's environment."""
    command = r'''
        if ! type module >/dev/null 2>&1; then
            module() {
                local modulecmd=${LMOD_CMD:-${MODULES_CMD:-modulecmd}}
                local changes
                changes=$("$modulecmd" bash "$@") || return
                eval "$changes"
            }
        fi
        module unload "${1%%/*}" >/dev/null 2>&1 || true
        module load "$1" >/dev/null 2>&1 || exit 1
        printf '%s\n' "$PATH" "${LD_LIBRARY_PATH:-}"
    '''
    output = run(["bash", "-c", command, "bash", name])
    return directories(os.pathsep.join(output.splitlines()))


def driver_with_devices():
    try:
        driver = ctypes.CDLL("libcuda.so.1")
    except OSError:
        return None
    count = ctypes.c_int()
    if driver.cuInit(0) or driver.cuDeviceGetCount(ctypes.byref(count)) or count.value <= 0:
        return None
    return driver


def gpu():
    """Read the first CUDA-visible target, which is the target MLX builds for by default."""
    driver = driver_with_devices()
    if driver is None:
        return None
    device, major, minor, version = (ctypes.c_int() for _ in range(4))
    if driver.cuDeviceGet(ctypes.byref(device), 0):
        raise ValueError("cannot open the first visible CUDA GPU")
    # CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR and _MINOR.
    if (driver.cuDeviceGetAttribute(ctypes.byref(major), 75, device)
            or driver.cuDeviceGetAttribute(ctypes.byref(minor), 76, device)):
        raise ValueError("cannot read the CUDA GPU's compute capability")
    driver.cuDriverGetVersion(ctypes.byref(version))
    driver_release = run(["nvidia-smi", "--query-gpu=driver_version", "--format=csv,noheader"])
    api_version = "CUDA API {}.{}".format(version.value // 1000, version.value % 1000 // 10)
    return (major.value, minor.value), (driver_release.splitlines() or [api_version])[0], version.value // 1000


def cuda_search():
    """The places searched when no toolkit is named, each with the toolkit roots found there."""
    path_nvcc = shutil.which("nvcc")
    module_dirs = dict.fromkeys(str(path) for path in directories(os.environ.get("MODULEPATH", "")))
    modules = "modules {} on MODULEPATH {}".format(", ".join("cuda/" + version for version in TOOLKITS),
                                                   os.pathsep.join(module_dirs) or "(no readable directory)")
    return {
        "/usr/local/cuda*": list(Path("/usr/local").glob("cuda*")),
        "nvcc on PATH": [Path(path_nvcc).resolve().parent.parent] if path_nvcc else [],
        modules: [path.parent for version in module_names("cuda") if version in TOOLKITS
                  for path in module_paths("cuda/" + version) if (path / "nvcc").is_file()],
        # Some sites keep packages next to a tool already loaded from <root>/<package>/<version>/bin.
        "<root>/cuda/* beside a <root>/<package>/<version>/bin on PATH": [
            root for path in directories(os.environ.get("PATH", ""))
            for root in path.resolve().joinpath("../../..", "cuda").resolve().glob("*")],
    }


def cuda_candidates(explicit):
    if explicit:
        return [Path(explicit).resolve()]
    return dict.fromkeys(root.resolve() for roots in cuda_search().values() for root in roots)


def search_report():
    """Say where a toolkit was looked for and what each place held."""
    lines = ["No supported nvcc found (CUDA {}). Looked at:".format(", ".join(TOOLKITS)),
             "{}: not set".format(", ".join(TOOLKIT_VARIABLES))]
    for place, roots in cuda_search().items():
        held = []
        for root in dict.fromkeys(path.resolve() for path in roots if path.is_dir()):
            release = NVCC_RELEASE.search(run([str(root / "bin/nvcc"), "--version"]))
            held.append("{} ({})".format(root, "CUDA " + release[1] if release else "no working nvcc"))
        lines.append("{}: {}".format(place, ", ".join(held) or "none"))
    return "\n    ".join(lines)


def runtime(cuda):
    for path in (cuda / "lib64", cuda / "lib", *cuda.glob("targets/*/lib")):
        for library in [path / "libcudart.so", *sorted(path.glob("libcudart.so.*"))]:
            if library.is_file():
                return library
    raise ValueError("libcudart.so is missing")


def check_runtime(cuda):
    library = ctypes.CDLL(str(runtime(cuda)))
    library.cudaGetErrorString.restype = ctypes.c_char_p
    count = ctypes.c_int()
    status = library.cudaGetDeviceCount(ctypes.byref(count))
    if status:
        raise ValueError(library.cudaGetErrorString(status).decode())
    if not count.value:
        raise ValueError("the CUDA runtime sees no device")


def configured_cudnn_paths():
    paths = directories(os.environ.get("LD_LIBRARY_PATH", ""))
    for var in ("CUDNN_ROOT", "CUDNN_ROOT_DIR"):
        if os.environ.get(var):
            root = Path(os.environ[var])
            paths.extend([root / "lib", root / "lib64"])
    return paths


def cudnn_paths(cuda):
    paths = configured_cudnn_paths()
    paths.extend([cuda / "lib64", cuda / "lib", Path("/usr/local/lib64"), Path("/usr/local/lib"),
                  Path("/usr/lib64"), Path("/usr/lib")])
    paths.extend(Path("/usr/lib").glob("*-linux-gnu"))
    yield from dict.fromkeys(path.resolve() for path in paths)
    for version in sorted(module_names("cudnn"), key=version_key, reverse=True):
        yield from module_paths("cudnn/" + version)


def version_key(text):
    return tuple(int(number) for number in re.findall(r"\d+", text))


def cudnn_release(value):
    encoded = int(value)
    major, rest = divmod(encoded, 10000 if encoded >= 90000 else 1000)
    return "{}.{}.{}".format(major, rest // 100, rest % 100)


def matching_cudnn(cuda, version):
    env = dict(os.environ)
    runtime_dir = runtime(cuda).parent
    cuda_major = int(version.split(".")[0])
    probe = '''
import ctypes, sys
lib = ctypes.CDLL(sys.argv[1])
lib.cudnnGetVersion.restype = ctypes.c_size_t
lib.cudnnGetCudartVersion.restype = ctypes.c_size_t
print(lib.cudnnGetVersion(), lib.cudnnGetCudartVersion())
'''
    seen = set()
    configured = {path.resolve() for path in configured_cudnn_paths()}
    mismatch = ""
    for path in cudnn_paths(cuda):
        path = path.resolve()
        if path in seen:
            continue
        seen.add(path)
        library = path / "libcudnn.so.9"
        if not library.is_file() and path in configured:
            library = path / "libcudnn.so"
        if not library.is_file():
            continue
        env["LD_LIBRARY_PATH"] = os.pathsep.join(
            [str(path), str(runtime_dir), os.environ.get("LD_LIBRARY_PATH", "")]).rstrip(os.pathsep)
        found = run([sys.executable, "-I", "-c", probe, str(library)], env=env).split()
        if len(found) != 2 or not all(value.isdigit() for value in found):
            continue
        library_cuda = int(found[1]) // 1000
        headers = [path.parent / "include", cuda / "include", Path("/usr/include"),
                   Path("/usr/include") / path.name]
        if int(found[0]) // 10000 == 9 and library_cuda == cuda_major:
            if any((d / "cudnn_version.h").exists() for d in headers):
                return str(path), found[0], mismatch
        elif path in configured and not mismatch:
            mismatch = "Configured cuDNN {} at {} was built for CUDA {}. ".format(
                cudnn_release(found[0]), path, library_cuda)
    raise ValueError("{}A cuDNN 9 development installation for CUDA {} is required.".format(mismatch, cuda_major))


def host_gcc(limit):
    def compilers(paths):
        for path in dict.fromkeys(paths):
            for cxx in [path / "g++", *path.glob("g++-[0-9]*")]:
                cc = cxx.with_name(cxx.name.replace("g++", "gcc", 1))
                if not (cxx.is_file() and cc.is_file()):
                    continue
                version = run([str(cxx), "-dumpfullversion"])
                if re.fullmatch(r"\d+(\.\d+)+", version) and int(version.split(".")[0]) <= limit:
                    yield (version_key(version), str(cxx), str(cc), version)

    best = max(compilers(directories(os.environ.get("PATH", ""))), default=None)
    if not best or best[0][0] < limit:
        for version in sorted(module_names("gcc"), key=version_key, reverse=True):
            if version_key(version)[0] <= limit:
                candidate = max(compilers(module_paths("gcc/" + version)), default=None)
                if candidate and (not best or candidate[0] > best[0]):
                    best = candidate
                if best and best[0][0] == limit:
                    break
    if best:
        return best[1:]
    raise ValueError("nvcc needs GCC {} or older; load a compatible GCC module".format(limit))


def find_cuda(roots, architecture, driver, problems, explicit=False):
    candidates = []
    for cuda in roots:
        release = run([str(cuda / "bin/nvcc"), "--version"])
        match = NVCC_RELEASE.search(release)
        if match and match[1] in TOOLKITS:
            candidates.append((version_key(match[1]), cuda, match[1], release.splitlines()[-1]))
        elif explicit and match:
            problems.append("CUDA {} at {} is outside the supported releases ({})"
                            .format(match[1], cuda, ", ".join(TOOLKITS)))
        elif explicit and (cuda / "bin/nvcc").exists():
            problems.append("Could not read the CUDA release at {}".format(cuda))

    for _, cuda, version, release in sorted(candidates, reverse=True):
        try:
            # Isolate libcuda initialization for each candidate's libcudart.
            probe = subprocess.run([sys.executable, "-I", __file__, "--runtime", str(cuda)],
                                   capture_output=True, text=True, timeout=15)
            if probe.returncode:
                raise ValueError(probe.stderr.strip() or "CUDA runtime probe exited with {}".format(probe.returncode))
            cudnn_dir, cudnn_version, cudnn_mismatch = matching_cudnn(cuda, version)
            cxx, cc, gcc_version = host_gcc(TOOLKITS[version])
            # --list-gpu-code omits architecture-specific targets such as sm_90a and sm_120a.
            target = subprocess.run([str(cuda / "bin/nvcc"), "--dryrun", "-arch=" + architecture,
                                     "-ccbin", cxx, "-x", "cu", "-c", os.devnull, "-o", os.devnull],
                                    capture_output=True, text=True, timeout=15)
            if target.returncode:
                raise ValueError("nvcc cannot target {} ({})".format(
                    architecture, (target.stderr.strip().splitlines() or [str(target.returncode)])[-1]))
            selection = dict(cuda=str(cuda), cuda_version=version, nvcc=release, arch=architecture,
                             driver=driver, cudnn_dir=cudnn_dir, cudnn_version=cudnn_version,
                             cxx=cxx, cc=cc, gcc_version=gcc_version)
            return selection, cudnn_mismatch
        except (OSError, ValueError, subprocess.TimeoutExpired) as error:
            problems.append("CUDA {} at {}: {}".format(version, cuda, error))
    return None, ""


def cuda_advice(selection):
    version = selection["cuda_version"]
    cuda_major = version.split(".")[0]
    cudnn_version = cudnn_release(selection["cudnn_version"])
    advice = "Works here with CUDA {}, cuDNN {} and host GCC {}.".format(
        version, cudnn_version, selection["gcc_version"])
    cuda_module = "cuda/" + version
    cudnn_module = "cudnn/{}-cuda{}".format(cudnn_version, cuda_major)
    cuda_bin = Path(selection["cuda"]) / "bin"
    cudnn_dir = Path(selection["cudnn_dir"])
    if (cuda_bin in {path.resolve() for path in module_paths(cuda_module)}
            and cudnn_dir in {path.resolve() for path in module_paths(cudnn_module)}):
        return advice + "\n  module unload cuda cudnn\n  module load {} {}".format(cuda_module, cudnn_module)
    return advice + "\n  Set CUDA_HOME to {} and add {} to LD_LIBRARY_PATH.".format(selection["cuda"], cudnn_dir)


def report_mismatch(selection, cudnn_mismatch):
    cuda_version = selection["cuda_version"]
    cuda_major = cuda_version.split(".")[0]
    mismatches = []
    for module in os.environ.get("LOADEDMODULES", "").split(os.pathsep):
        cuda = re.fullmatch(r"cuda/(\d+\.\d+)(?:\.\d+)?", module)
        cudnn = re.fullmatch(r"cudnn/(\d+)(?:\.\d+)*(?:-cuda(\d+)(?:\.\d+)*)?", module)
        if cuda and cuda[1] != cuda_version:
            mismatches.append(module)
        if cudnn and (cudnn[1] != "9" or (cudnn[2] and cudnn[2] != cuda_major)):
            mismatches.append(module)
    if mismatches:
        print("MLX CUDA setup is using a compatible alternative to loaded {}.\n{}".format(
            ", ".join(mismatches), cuda_advice(selection)), file=sys.stderr)
    elif cudnn_mismatch:
        print(cudnn_mismatch.rstrip() + "\n" + cuda_advice(selection), file=sys.stderr)


def choose_cuda(gpu_info, check_active_toolkit=False):
    (major, minor), driver, _ = gpu_info
    architecture = "sm_{}{}{}".format(major, minor, "a" if major >= 9 else "")
    if (major, minor) < (7, 5):
        raise ValueError("{} is below MLX's minimum NVIDIA architecture sm_75".format(architecture))
    explicit = next((os.environ[name] for name in TOOLKIT_VARIABLES if os.environ.get(name)), "")
    if check_active_toolkit and not explicit:
        nvcc = shutil.which("nvcc")
        if nvcc:
            explicit = str(Path(nvcc).resolve().parent.parent)
    problems = []
    selection, cudnn_mismatch = find_cuda(cuda_candidates(explicit), architecture, driver, problems,
                                          explicit=bool(explicit))
    if selection:
        report_mismatch(selection, cudnn_mismatch)
        return selection

    advice = "Load a compatible CUDA, cuDNN, and GCC module or set CUDA_HOME."
    if explicit:
        requested = Path(explicit).resolve()
        alternatives = (root for root in cuda_candidates("") if root != requested)
        fallback, _ = find_cuda(alternatives, architecture, driver, [])
        if fallback:
            advice = cuda_advice(fallback)
        if not problems:
            problems.append("nvcc is missing at {}".format(requested / "bin/nvcc"))
    summary = "Requested CUDA setup failed" if explicit else "No compatible CUDA setup found"
    raise ValueError("{} on NVIDIA driver {}, GPU {}.\n  {}\n{}"
                     .format(summary, driver, architecture, "\n  ".join(problems) or search_report(), advice))


def check_package(prefix, expected_toolkit, expected_version, device):
    _, driver, driver_cuda = device
    record = prefix / "mlxf_deps.txt"
    if record.is_file():
        cuda = re.search(r"^CUDA\s+(\S+) \(.*; (.+)\)$", record.read_text(), re.MULTILINE)
        if cuda:
            cuda_root = Path(cuda[2]).resolve()
            if expected_toolkit and cuda_root != expected_toolkit.resolve():
                raise ValueError("{} uses CUDA {} at {}; selected toolkit is {}. "
                                 "Set MLXC_ROOT to a compatible prefix."
                                 .format(prefix, cuda[1], cuda_root, expected_toolkit))
            try:
                check_runtime(cuda_root)
            except (OSError, ValueError) as error:
                raise ValueError("{} uses CUDA {} at {}: {}. Select a compatible MLXC_ROOT."
                                 .format(prefix, cuda[1], cuda[2], error)) from error
            return
    # A system package may lack the bundle's record. Its NVRTC soname still identifies the CUDA major.
    for library in (prefix / "lib/libmlx.so", prefix / "lib64/libmlx.so", *prefix.glob("lib/*/libmlx.so")):
        if library.is_file():
            nvrtc = re.search(r"\[libnvrtc\.so\.(\d+)\]", run(["readelf", "-d", str(library)]))
            if nvrtc and ((driver_cuda and int(nvrtc[1]) > driver_cuda)
                          or (expected_version and nvrtc[1] != expected_version.split(".")[0])):
                raise ValueError("{} links CUDA {} on NVIDIA driver {}. Select a compatible MLXC_ROOT."
                                 .format(prefix, nvrtc[1], driver))
            break


def print_summary(selection):
    if selection:
        print("CUDA {} and cuDNN {} are compatible with NVIDIA driver {} on {}.".format(
            selection["cuda_version"], cudnn_release(selection["cudnn_version"]),
            selection["driver"], selection["arch"]))
        print("CUDA toolkit at {}".format(selection["cuda"]))
        print("cuDNN libraries at {}".format(selection["cudnn_dir"]))
        print("GCC {} for nvcc".format(selection["gcc_version"]))
    elif sys.platform == "darwin":
        if platform.machine() != "arm64":
            print("SIMPLE's Metal backend requires an Apple silicon build.")
            return
        print("Apple silicon detected. SIMPLE uses Metal for GPU support.")
        brew = shutil.which("brew") or "/opt/homebrew/bin/brew"
        packages = [run([brew, "list", "--versions", name]) for name in ("mlx", "mlx-c")]
        if all(packages):
            print("Installed Homebrew packages: " + ", ".join(packages))
        else:
            print("Install the Metal dependencies with: brew install mlx mlx-c")
    else:
        print("No NVIDIA CUDA device is visible. SIMPLE defaults to a CPU build here.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="output the build selection as JSON")
    parser.add_argument("--has-device", action="store_true", help="exit successfully if a CUDA GPU is visible")
    parser.add_argument("--runtime", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--package", type=Path, help="check an existing mlx-c prefix")
    parser.add_argument("--expected-toolkit", type=Path, help="toolkit selected for this build")
    parser.add_argument("--expected-version", help="CUDA release selected for this build")
    args = parser.parse_args()
    try:
        if args.has_device:
            return 0 if driver_with_devices() is not None else 1
        if args.runtime:
            check_runtime(args.runtime)
        else:
            device = gpu()
            result = {}
            if device:
                if args.package:
                    check_package(args.package, args.expected_toolkit, args.expected_version, device)
                else:
                    result = choose_cuda(device, check_active_toolkit=not args.json)
            if args.json or args.package:
                print(json.dumps(result, sort_keys=True))
            else:
                print_summary(result)
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
