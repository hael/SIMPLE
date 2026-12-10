#!/usr/bin/env python3
"""Replay the two saved solve3D_cavgs calls with their original inputs and seed."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor


def project_rows(exe, env, project, field):
    result = subprocess.run(
        [exe, "prg=print_project_field", "projfile=" + project.name, "oritype=" + field],
        cwd=project.parent, env=env, capture_output=True, text=True, check=True)
    return [dict(re.findall(r"(\w+)=([^\s]+)", line)) for line in result.stdout.splitlines()]


def planted_assignments(exe, env, project):
    stacks = [int(match[1]) for row in project_rows(exe, env, project, "stk")
              if (match := re.search(r"/mic_(\d+)\.mrcs$", row.get("stk", "")))]
    counts = Counter()
    for row in project_rows(exe, env, project, "ptcl3D"):
        if "stkind" not in row:
            continue
        mic = stacks[int(float(row["stkind"])) - 1]
        # The sieve fixture interleaves the two states and reverses each group of 12 pairs.
        index = (mic - 1) * 30 + int(float(row["indstk"])) - 1
        truth = 1 + ((index % 2) ^ ((index // 24) % 2))
        counts[truth, int(float(row["state"]))] += 1
    return counts


def replay(attempt, trial, output, install, overrides, seed_offset=0, verify=False):
    capture = trial / attempt / "solve3D_cavgs"
    command = json.loads((capture / "command.json").read_text())
    old_worker = Path(command["cwd"])
    target = output / attempt
    shutil.copytree(trial / "fixture", target)
    for path in (capture / "inputs").rglob("*"):
        if path.is_file():
            copy = target / path.relative_to(capture / "inputs")
            copy.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, copy)
    worker = target / old_worker.relative_to(old_worker.parents[1])
    project = worker / Path(command["project"]).name
    project.rename(project.with_name("captured.simple"))
    env = dict(os.environ, SIMPLE_PATH=str(install), SIMPLE_QSYS="local",
               SIMPLE_EMAIL="test@localhost", OMP_NUM_THREADS="1",
               GFORTRAN_UNBUFFERED_ALL="y", SIMPLE_SEED=str(int(command["seed"]) + seed_offset),
               PATH=os.pathsep.join((str(install / "scripts"), str(install / "bin"),
                                     os.environ["PATH"])))
    exe = str(install / "bin/simple_exec")
    with (worker / "relocate.log").open("w") as log:
        subprocess.run(
            [exe, "prg=update_project", "mkdir=no", "projfile=captured.simple",
             "projfile_out=" + project.name,
             "cavg_old_root=" + str(old_worker.parents[1]),
             "cavg_new_root=" + str(target)],
            cwd=worker, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    argv = {arg.split("=", 1)[0]: arg for arg in command["argv"]}
    argv.update((arg.split("=", 1)[0], arg) for arg in overrides)
    with (worker / "launcher.log").open("w") as log:
        completed = subprocess.run([exe, *argv.values()], cwd=worker, env=env,
                                   stdout=log, stderr=subprocess.STDOUT)
    log_path = worker / "launcher.log"
    report = []
    stage = iteration = 0
    if log_path.is_file():
        for line in log_path.read_text().splitlines():
            if match := re.match(r">>> STAGE\s+(\d+) WITH LP", line):
                stage = int(match[1])
            if match := re.match(r">>> ITERATION\s+(\d+)", line):
                iteration = int(match[1])
            if match := re.match(r">>> STATE\s+(\d+) JOINT DISTRIBUTION OVERLAP\s+\S+ POPULATION\s+(\d+)", line):
                report.append(f"{stage}\t{iteration}\t{match[1]}\t{match[2]}\n")
    (target / "state-populations.tsv").write_text("stage\titeration\tstate\tpopulation\n" + "".join(report))
    (target / "exit-status").write_text(f"{completed.returncode}\n")
    maps = sorted(p.name for p in worker.glob("rec_final_state[0-9][0-9].mrc"))
    (target / "final-maps.txt").write_text("".join(f"{name}\n" for name in maps))
    print(f"{attempt}: exit {completed.returncode}, final maps {maps}", flush=True)
    if completed.returncode or not report:
        return 2
    counts = planted_assignments(exe, env, project)
    (target / "planted-assignments.tsv").write_text(
        "planted_state\tassigned_state\tparticles\n" +
        "".join(f"{truth}\t{state}\t{n}\n" for (truth, state), n in sorted(counts.items())))
    if verify:
        totals = [sum(counts[truth, s] for s in (1, 2)) for truth in (1, 2)]
        matched = any(
            all(2 * counts[truth, state] > total
                for truth, state, total in zip((1, 2), mapping, totals))
            for mapping in ((1, 2), (2, 1)))
        if len(maps) != 2 or totals != [600, 550] or not matched:
            print(f"{attempt}: expected two maps and distinct majority labels for 600/550 particles; "
                  f"got {sorted(counts.items())}", flush=True)
            return 2
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=lambda value: Path(value).resolve())
    parser.add_argument("output", type=lambda value: Path(value).resolve())
    parser.add_argument("install", type=lambda value: Path(value).resolve())
    parser.add_argument("override", nargs="*", help="optional controlled key=value overrides")
    parser.add_argument("--jobs", type=int, choices=(1, 2), default=1)
    parser.add_argument("--seed-offset", type=int, default=0)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        runs = [pool.submit(replay, attempt, args.trial, args.output, args.install, args.override, args.seed_offset, args.verify)
                for attempt in ("attempt-01", "attempt-02")]
        return max(run.result() for run in runs)


if __name__ == "__main__":
    raise SystemExit(main())
