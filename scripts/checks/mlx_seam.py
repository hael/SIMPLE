#!/usr/bin/env python3
"""mlx_seam -- the seam between SIMPLE's host code and its MLX code.

The files (AI_notes/notes/planned/mlx_backend_polar_matching.md, section 2a):
  device   src/main/<class>/mlx/*           a class's code on the GPU, compiled only with USE_MLX=ON
  port     src/main/<class>/simple_<x>_device.f90, beside a device folder: the abstract types the class holds
  factory  src/main/<class>/simple_<x>_device_factory.f90: makes the device behind the port
  look     src/main/mlx/simple_gpu_device.f90: the look at the node's GPU, which happens before any device
           exists; the one general GPU class that speaks to mlx-fortran (the others compute and record)
  host     every other Fortran source under src/ and production/

The rules:
  1  USE_MLX is tested only in factories and in the look; each such file has both branches (#ifdef and #else)
  2  `use mlxf` appears only in device folders and in the look
  3  a module of a device folder is imported only inside that folder and by its class's factory. The one
     exception: the array holder's device folder (src/main/mlx/mlx/), which any class's device file may import
     (an array one device leaves on the GPU for another); a host file, a port or a factory still may not
  4  a device file imports only intrinsic modules, mlxf, its class's port, the general GPU classes
     (src/main/mlx), the modules of its own folder, the kinds and the error routine (simple_defs, simple_error)
     and its class's constants (simple_defs_<class>, never another class's); it is a submodule only of a module
     of its own folder
  5  a port imports intrinsic modules, or uses an only-list from simple_defs, its class's constants (simple_defs_<class>,
     never another class's) or another checked port
  6  no name in a host file, a port or the look ends in _mlx, and none of them is named *_mlx.f90
  7  a device file imports mlxf with an only-list that names none of the library's procedures built on MLX's
     matrix product (MATRIX_PRODUCTS): on a GPU with matrix units those are not full float32 unless the
     environment says so, and SIMPLE sets no variable. The look may: it describes whether they are

The check's own plants (a small tree that holds, then one violation a plant) are checked on every run.
usage: scripts/simple_check.py mlx_seam
exit status: 0 the seam holds, 1 a violation (or the check misses one of its plants)
"""

import os
import re
import tempfile

NAME = "mlx_seam"
SUMMARY = "host code names no MLX, device code no host class (the MLX seam)"

SRC_DIRS = ("src", "production")
INTRINSIC = {"iso_fortran_env", "iso_c_binding", "ieee_arithmetic", "ieee_exceptions", "ieee_features", "omp_lib"}
DEVICE_MAY_USE = {"mlxf", "simple_defs", "simple_error"}
USE_RE = re.compile(r"^\s*use(?:\s*,\s*(?:non_)?intrinsic\s*(?:::)?\s*|\s*::\s*|\s+)(\w+)\s*(,\s*only\s*:)?", re.I)
MODULE_RE = re.compile(r"^\s*module\s+(?!procedure\b|subroutine\b|function\b|pure\b|elemental\b|recursive\b)(\w+)\s*$", re.I)
SUBMODULE_RE = re.compile(r"^\s*submodule\s*\(\s*([\w:]+)\s*\)\s*(\w+)", re.I)
LOOK = "src/main/mlx/simple_gpu_device.f90"
HOLDER_CLASS = "mlx"
NAME_MLX_RE = re.compile(r"\b(\w+_mlx)\b", re.I)
# mlx-fortran's procedures that run on MLX's matrix product (its linalg and conv modules, and attention)
MATRIX_PRODUCTS = {"matmul", "mlx_gather_mm", "mlx_block_masked_mm", "mlx_segmented_mm", "mlx_addmm", "mlx_inner",
                   "mlx_tensordot", "mlx_einsum", "mlx_vecdot", "mlx_scaled_dot_product_attention", "mlx_conv1d",
                   "mlx_conv2d", "mlx_conv3d", "mlx_conv_general", "mlx_conv_transpose1d", "mlx_conv_transpose2d",
                   "mlx_conv_transpose3d"}


def fortran_files(root):
    for top in SRC_DIRS:
        for d, _, names in os.walk(os.path.join(root, top)):
            for n in sorted(names):
                if re.search(r"\.[fF](90|08)$", n):
                    yield os.path.relpath(os.path.join(d, n), root).replace(os.sep, "/")


def kind_of(rel):
    """device, port, factory, look or host; with the class folder for the first three"""
    m = re.match(r"src/main/(\w+)/mlx/", rel)
    if m:
        return "device", m.group(1)
    if rel == LOOK:
        return "look", "mlx"
    m = re.match(r"src/main/(\w+)/simple_\w+_device_factory\.[fF]90$", rel)
    if m:
        return "factory", m.group(1)
    return "host", None


def read(root, rel):
    """the raw lines, and the lines without comments and strings"""
    with open(os.path.join(root, rel), errors="replace") as fh:
        raw = fh.read().split("\n")
    code = []
    for line in raw:
        if line.lstrip().startswith("#"):
            code.append("")
            continue
        line = re.sub(r"'[^']*'|\"[^\"]*\"", "''", line)
        code.append(re.sub(r"!.*", "", line))
    return raw, code


def check(root):
    """the violations found in the tree under root, as (rule, file, line number, text)"""
    files = list(fortran_files(root))
    kinds = {f: kind_of(f) for f in files}
    workspace = "src/main/opt/simple_pcg_workspace.f90"
    if workspace in kinds:
        kinds[workspace] = ("port", "opt")
    device_classes = {c for k, c in kinds.values() if k == "device"}
    # a port is the class's simple_<x>_device.f90 beside a device folder
    for f in files:
        m = re.match(r"src/main/(\w+)/simple_\w+_device\.[fF]90$", f)
        if m and m.group(1) in device_classes and kinds[f][0] == "host":
            kinds[f] = ("port", m.group(1))
    defines, uses, raws = {}, {}, {}
    for f in files:
        raw, code = read(root, f)
        raws[f] = raw
        uses[f] = []
        for i, line in enumerate(code):
            m = MODULE_RE.match(line)
            if m:
                defines[m.group(1).lower()] = f
            m = SUBMODULE_RE.match(line)
            if m:
                defines[m.group(2).lower()] = f
                # a submodule sees all of its parent: the parent counts as imported whole
                uses[f].append((i + 1, m.group(1).split(":")[0].lower(), False, line.strip()))
            m = USE_RE.match(line)
            if m:
                uses[f].append((i + 1, m.group(1).lower(), bool(m.group(2)), line.strip()))
        # the names for rule 6, where the file is host code
        uses[f].append(None)
        uses[f].append(code)
    bad = []
    general = {m for m, f in defines.items() if f.startswith("src/main/mlx/")}
    for f in files:
        kind, cls = kinds[f]
        raw = raws[f]
        code = uses[f][-1]
        file_uses = uses[f][:-2]
        tests = [i + 1 for i, l in enumerate(raw) if re.match(r"\s*#\s*if.*\bUSE_MLX\b", l)]
        if tests:
            if kind not in ("factory", "look"):
                bad.append((1, f, tests[0], "USE_MLX tested outside a factory and the look at the node"))
            elif not any(re.match(r"\s*#\s*else\b", l) for l in raw):
                bad.append((1, f, tests[0], "USE_MLX tested without an #else branch"))
        for n, mod, only, text in file_uses:
            if mod == "mlxf" and kind not in ("device", "look"):
                bad.append((2, f, n, "mlxf imported outside a device folder and the look at the node: " + text))
            owner = defines.get(mod)
            if owner is not None and kinds[owner][0] == "device" and owner != f:
                ocls = kinds[owner][1]
                holder = kind == "device" and ocls == HOLDER_CLASS
                if not ((kind == "device" and cls == ocls) or (kind == "factory" and cls == ocls) or holder):
                    bad.append((3, f, n, "a device module of %s imported outside its folder and factory: %s" % (ocls, text)))
            if kind == "device":
                ok = mod in INTRINSIC or mod in DEVICE_MAY_USE or mod in general or mod == "simple_defs_" + cls
                if owner is not None and kinds[owner] in (("device", cls), ("port", cls)):
                    ok = True
                if not ok:
                    bad.append((4, f, n, "a device file imports a host module: " + text))
            if kind == "port":
                port_import = owner is not None and kinds[owner][0] == "port"
                if not (mod in INTRINSIC or (only and (mod in ("simple_defs", "simple_defs_" + cls) or port_import))):
                    bad.append((5, f, n, "import outside the port interface: " + text))
        if kind == "device":
            for n, names, text in mlxf_imports(code):
                if names is None:
                    bad.append((7, f, n, "a device file imports mlxf without an only-list: " + text))
                else:
                    hit = sorted(set(names) & MATRIX_PRODUCTS)
                    if hit:
                        bad.append((7, f, n, "a device file imports the library's matrix product: " + ", ".join(hit)))
        if kind in ("host", "port", "look"):
            if re.search(r"_mlx\.[fF](90|08)$", f):
                bad.append((6, f, 1, "a host file named *_mlx"))
            for i, line in enumerate(code):
                m = NAME_MLX_RE.search(line)
                if m:
                    bad.append((6, f, i + 1, "a name ending in _mlx in a host file: " + m.group(1)))
                    break
    return bad


def mlxf_imports(code):
    """each `use mlxf` statement of the comment-free lines, continuations joined: (line, the only-list's names as
    mlxf exports them (the right of a rename) in lower case or None without one, the statement)"""
    out, i = [], 0
    while i < len(code):
        m = re.match(r"^\s*use(?:\s*,\s*(?:non_)?intrinsic\s*(?:::)?\s*|\s*::\s*|\s+)mlxf\b(.*)$", code[i], re.I)
        if not m:
            i += 1
            continue
        start, stmt = i, code[i].strip()
        while stmt.endswith("&") and i + 1 < len(code):
            i += 1
            stmt = stmt[:-1].rstrip() + " " + code[i].strip().lstrip("&").strip()
        o = re.search(r",\s*only\s*:(.*)$", stmt, re.I)
        names = None
        if o:
            names = [x.split("=>")[-1].strip().lower() for x in o.group(1).split(",") if x.strip()]
        out.append((start + 1, names, stmt))
        i += 1
    return out


def report(bad):
    for rule, f, n, text in sorted(bad):
        print("mlx_seam: rule %d: %s:%d: %s" % (rule, f, n, text))


def selftest():
    """a small tree that holds, then one plant a rule; every plant must be reported under its rule"""
    base = {
        "src/main/pftc/simple_pftc_device.f90":
            "module simple_pftc_device\nuse, intrinsic :: iso_fortran_env, only: int64\n"
            "use simple_defs_pftc, only: PFTC_MATCH_TILE\nend module simple_pftc_device\n",
        "src/main/pftc/simple_pftc_device_factory.f90":
            "module simple_pftc_device_factory\nuse simple_pftc_device, only: pftc_match_device\n#ifdef USE_MLX\n"
            "use simple_pftc_match_device_mlx, only: pftc_match_device_mlx\n#else\n#endif\nend module simple_pftc_device_factory\n",
        "src/main/pftc/mlx/simple_pftc_match_device_mlx.f90":
            "module simple_pftc_match_device_mlx\nuse mlxf, only: mlx_array\nuse simple_pftc_device, only: pftc_match_device\n"
            "use simple_gpu_budget, only: gpu_budget\nuse simple_pftc_view_device_mlx, only: pftc_view_device_mlx\n"
            "end module simple_pftc_match_device_mlx\n",
        "src/main/pftc/mlx/simple_pftc_view_device_mlx.f90":
            "module simple_pftc_view_device_mlx\nuse mlxf, only: mlx_array\nuse simple_defs_pftc, only: N_REF_PARITIES\n"
            "end module simple_pftc_view_device_mlx\n",
        "src/defs/simple_defs_pftc.f90": "module simple_defs_pftc\nend module simple_defs_pftc\n",
        "src/defs/simple_defs_stream.f90": "module simple_defs_stream\nend module simple_defs_stream\n",
        "src/main/mlx/simple_gpu_budget.f90": "module simple_gpu_budget\nend module simple_gpu_budget\n",
        "src/main/mlx/simple_gpu_device.f90":
            "module simple_gpu_device\n#ifdef USE_MLX\nuse mlxf, only: mlx_device_count, matmul\n#else\n#endif\n"
            "end module simple_gpu_device\n",
        "src/main/pftc/simple_polarft_calc.f90":
            "module simple_polarft_calc\nuse simple_pftc_device, only: pftc_match_device\n"
            "! a comment may say simple_pftc_match_device_mlx\nend module simple_polarft_calc\n",
        "src/main/opt/simple_pcg_workspace.f90": "module simple_pcg_workspace\nend module simple_pcg_workspace\n",
        "src/main/volume/simple_rec_device.f90":
            "module simple_rec_device\nuse simple_pcg_workspace, only: pcg_workspace\nend module simple_rec_device\n",
        "src/main/volume/mlx/simple_rec_device_mlx.f90":
            "module simple_rec_device_mlx\nuse simple_rec_device, only: rec_device\nend module simple_rec_device_mlx\n",
        "production/simple_exec.f90": "program simple_exec\nend program simple_exec\n",
        "src/main/mlx/simple_gpu_array_device.f90": "module simple_gpu_array_device\nend module simple_gpu_array_device\n",
        "src/main/mlx/mlx/simple_gpu_array_mlx.f90":
            "module simple_gpu_array_mlx\nuse mlxf, only: mlx_array\nuse simple_gpu_array_device, only: gpu_array\n"
            "end module simple_gpu_array_mlx\n",
        "src/main/volume/mlx/simple_rec_insert_device_mlx.f90":
            "module simple_rec_insert_device_mlx\nuse mlxf, only: mlx_array\nuse simple_gpu_array_mlx, only: held_array\n"
            "end module simple_rec_insert_device_mlx\n",
    }
    host = "src/main/pftc/simple_polarft_calc.f90"
    plants = [
        (1, "USE_MLX in a host file", {host: base[host].replace("end module", "#ifdef USE_MLX\n#endif\nend module")}),
        (1, "a factory without #else", {"src/main/pftc/simple_pftc_device_factory.f90":
                                        base["src/main/pftc/simple_pftc_device_factory.f90"].replace("#else\n", "")}),
        (2, "mlxf in a host file", {host: base[host].replace("use simple_pftc_device,", "use mlxf, only: mlx_array\nuse simple_pftc_device,")}),
        (3, "a device module imported by a host file",
         {host: base[host].replace("use simple_pftc_device,", "use simple_pftc_view_device_mlx, only: pftc_view_device_mlx\nuse simple_pftc_device,")}),
        (3, "the array holder's device module imported by a host file",
         {host: base[host].replace("use simple_pftc_device,", "use simple_gpu_array_mlx, only: held_array\nuse simple_pftc_device,")}),
        (3, "the array holder's device module imported by another class's factory",
         {"src/main/volume/simple_rec_device_factory.f90":
          "module simple_rec_device_factory\n#ifdef USE_MLX\nuse simple_gpu_array_mlx, only: held_array\n#else\n#endif\n"
          "end module simple_rec_device_factory\n"}),
        (3, "a device module imported by another class's factory",
         {"src/main/volume/simple_rec_device_factory.f90":
          "module simple_rec_device_factory\n#ifdef USE_MLX\nuse simple_pftc_view_device_mlx, only: pftc_view_device_mlx\n#else\n#endif\n"
          "end module simple_rec_device_factory\n"}),
        (1, "the look without #else", {"src/main/mlx/simple_gpu_device.f90":
                                       base["src/main/mlx/simple_gpu_device.f90"].replace("#else\n", "")}),
        (1, "USE_MLX in another general GPU class",
         {"src/main/mlx/simple_gpu_budget.f90": "module simple_gpu_budget\n#ifdef USE_MLX\n#else\n#endif\nend module simple_gpu_budget\n"}),
        (2, "mlxf in another general GPU class",
         {"src/main/mlx/simple_gpu_budget.f90": "module simple_gpu_budget\nuse mlxf, only: mlx_set_cache_limit\nend module simple_gpu_budget\n"}),
        (6, "a general GPU class's file named *_mlx",
         {"src/main/mlx/simple_gpu_budget_mlx.f90": "submodule (simple_gpu_budget) simple_gpu_budget_glue\nend submodule\n"}),
        (2, "mlxf in a factory", {"src/main/pftc/simple_pftc_device_factory.f90":
                                  base["src/main/pftc/simple_pftc_device_factory.f90"].replace(
                                      "#ifdef USE_MLX\n", "#ifdef USE_MLX\nuse mlxf, only: mlx_array\n")}),
        (4, "a device file that is a submodule of a host class",
         {"src/main/pftc/mlx/simple_polarft_match_dev.f90":
          "submodule (simple_polarft_calc) simple_polarft_match_dev\nuse mlxf, only: mlx_array\n"
          "end submodule simple_polarft_match_dev\n"}),
        (6, "a name ending in _mlx in a port",
         {"src/main/pftc/simple_pftc_device.f90":
          base["src/main/pftc/simple_pftc_device.f90"].replace("end module", "integer :: rows_mlx\nend module")}),
        (4, "a device module importing a host class",
         {"src/main/pftc/mlx/simple_pftc_view_device_mlx.f90":
          "module simple_pftc_view_device_mlx\nuse mlxf, only: mlx_array\nuse simple_polarft_calc, only: polarft_calc\n"
          "end module simple_pftc_view_device_mlx\n"}),
        (4, "a device module importing another class's constants",
         {"src/main/pftc/mlx/simple_pftc_view_device_mlx.f90":
          "module simple_pftc_view_device_mlx\nuse mlxf, only: mlx_array\nuse simple_defs_stream, only: STREAM_NTHR\n"
          "end module simple_pftc_view_device_mlx\n"}),
        (5, "the shared PCG workspace importing a host module",
         {"src/main/opt/simple_pcg_workspace.f90":
          "module simple_pcg_workspace\nuse simple_image, only: image\nend module simple_pcg_workspace\n"}),
        (5, "a port importing a host module",
         {"src/main/pftc/simple_pftc_device.f90":
          "module simple_pftc_device\nuse simple_parameters, only: parameters\nend module simple_pftc_device\n"}),
        (5, "a port importing another port without an only-list",
         {"src/main/volume/simple_rec_device.f90": "module simple_rec_device\nuse simple_pcg_workspace\nend module simple_rec_device\n"}),
        (5, "a port importing another class's constants",
         {"src/main/pftc/simple_pftc_device.f90":
          "module simple_pftc_device\nuse simple_defs_stream, only: STREAM_NTHR\nend module simple_pftc_device\n"}),
        (5, "a port importing all of its class's constants",
         {"src/main/pftc/simple_pftc_device.f90": "module simple_pftc_device\nuse simple_defs_pftc\nend module simple_pftc_device\n"}),
        (5, "a port importing all of simple_defs",
         {"src/main/pftc/simple_pftc_device.f90": "module simple_pftc_device\nuse simple_defs\nend module simple_pftc_device\n"}),
        (6, "a name ending in _mlx in a host file", {host: base[host].replace("end module", "logical :: route_mlx\nend module")}),
        (7, "the library's matrix product in a device file",
         {"src/main/pftc/mlx/simple_pftc_view_device_mlx.f90":
          "module simple_pftc_view_device_mlx\nuse mlxf, only: mlx_array, &\n    &matmul\nend module simple_pftc_view_device_mlx\n"}),
        (7, "the library's matrix product under another name in a device file",
         {"src/main/pftc/mlx/simple_pftc_view_device_mlx.f90":
          "module simple_pftc_view_device_mlx\nuse mlxf, only: mlx_array, mm => matmul\nend module simple_pftc_view_device_mlx\n"}),
        (7, "mlxf without an only-list in a device file",
         {"src/main/pftc/mlx/simple_pftc_view_device_mlx.f90": "module simple_pftc_view_device_mlx\nuse mlxf\nend module simple_pftc_view_device_mlx\n"}),
        (6, "a host file named *_mlx", {"src/main/pftc/simple_polarft_block_mlx.f90":
                                        "submodule (simple_polarft_calc) simple_polarft_block2\nend submodule\n"}),
    ]

    def write(tree, root):
        for rel, text in tree.items():
            path = os.path.join(root, rel)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w") as fh:
                fh.write(text)

    failed = 0
    with tempfile.TemporaryDirectory() as root:
        write(base, root)
        bad = check(root)
        if bad:
            print("mlx_seam: its plants' clean tree is reported:")
            report(bad)
            failed += 1
    for rule, what, change in plants:
        with tempfile.TemporaryDirectory() as root:
            tree = dict(base)
            tree.update(change)
            write(tree, root)
            bad = check(root)
            if not any(b[0] == rule for b in bad):
                print("mlx_seam: its plant is not caught under rule %d: %s" % (rule, what))
                failed += 1
    return 1 if failed else 0


def run(ctx):
    if selftest():
        return 1
    bad = check(ctx.root)
    if bad:
        report(bad)
        print("mlx_seam: %d violation(s) of the MLX seam" % len(bad))
        return 1
    return 0
