#!/usr/bin/env python3
"""Capture p07 worker inputs before reuse, then preserve logs and results."""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


def copy_files(files, root, dest):
    for path in files:
        if not path.is_file():
            continue
        target = dest / path.relative_to(root)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)


def project_inputs(project, fixture):
    pattern = rb"(?:^|[ =\x00])([A-Za-z0-9_./-]+\.(?:mrcs?|bin|txt|star|simple))(?=\s|\x00|$)"
    inputs = set()
    for match in re.finditer(pattern, project.read_bytes()):
        path = (project.parent / os.fsdecode(match[1])).resolve()
        if fixture in path.parents and path.is_file():
            inputs.add(path)
            if path.suffix in {".mrc", ".mrcs"}:
                for half in ("even", "odd"):
                    sibling = path.with_name(f"{path.stem}_{half}{path.suffix}")
                    if sibling.is_file():
                        inputs.add(sibling)
    return inputs


def output_files(workdir):
    for path in workdir.rglob("*"):
        if path.suffix in {".simple", ".star", ".txt", ".log", ".job", ".csv"}:
            yield path
        elif path.name.startswith(("simple_log", "distr_", "EXIT_CODE", "JOB_FINISHED")):
            yield path
        elif path.suffix in {".mrc", ".mrcs", ".bin"}:
            if "quality_selection" in path.parts or path.name.startswith(
                ("vol_state", "rec_final", "cls_expansion_cavgs", "frcs")
            ):
                yield path


def main():
    command = [os.environ["SIEVE_REAL_SIMPLE_EXEC"], *sys.argv[1:]]
    workdir = Path.cwd()
    params = dict(arg.split("=", 1) for arg in sys.argv[1:] if "=" in arg)
    program = params.get("prg")
    if (program not in {"solve2D", "cls_expansion", "solve3D_cavgs"} or
            workdir.parent.name != "solve3D_multistate" or workdir.name != program):
        os.execv(command[0], command)

    capture = Path(os.environ["SIEVE_CAPTURE"])
    fixture = workdir.parent.parent
    attempt_file = capture / "current-attempt"
    attempt = int(attempt_file.read_text()) if attempt_file.exists() else 0
    if program == "solve2D":
        attempt += 1
        attempt_file.write_text(f"{attempt}\n")
    dest = capture / f"attempt-{attempt:02d}" / program
    if dest.exists():
        dest = dest.with_name(program + "-fallback")
    dest.mkdir(parents=True)
    errors = dest / "capture-error.txt"
    try:
        project = (workdir / params["projfile"]).resolve()
        (dest / "command.json").write_text(json.dumps(
            {"cwd": str(workdir), "argv": sys.argv[1:],
             "seed": os.environ.get("SIMPLE_SEED"), "project": str(project)},
            indent=2) + "\n")
        (dest / "directory-before.txt").write_text(
            "\n".join(sorted(str(path.relative_to(workdir)) for path in workdir.iterdir())) + "\n")
        common = capture / "fixture"
        if not common.exists():
            paths = [*fixture.glob("truth_state*.mrc"),
                     *fixture.glob("simulated_particle*.txt"),
                     *(fixture / "reference_based_picking").rglob("*")]
            copy_files(paths, fixture, common)
        inputs = project_inputs(project, fixture) | {project, workdir / "frcs.bin"}
        if program == "cls_expansion":
            inputs.update((workdir.parent / "solve2D" / "quality_selection").rglob("*"))
        copy_files((p for p in sorted(inputs) if not (common / p.relative_to(fixture)).is_file()),
                   fixture, dest / "inputs")
    except (OSError, KeyError, ValueError) as error:
        errors.write_text(f"Before execution: {error}\n")

    code = subprocess.call(command)
    (dest / "exit-status").write_text(f"{code}\n")
    try:
        copy_files(output_files(workdir), workdir, dest / "outputs")
    except OSError as error:
        with errors.open("a") as handle:
            print(f"After execution: {error}", file=handle)
    return code if code >= 0 else 128 - code


if __name__ == "__main__":
    raise SystemExit(main())
