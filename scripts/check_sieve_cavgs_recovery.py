#!/usr/bin/env python3
"""Exercise stage 1 recovery on the saved failing fixture."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

from replay_sieve_cavgs import replay


def main():
    trial, output, install = (Path(value).resolve() for value in sys.argv[1:])
    # Repeat the captured seed with a two-thread team, then diversify the seed.
    seed_offsets = (0, 0, 5, 0, 5, 4, 6, 7, 8, 1, 2, 3)
    overrides = ["reseed_states=yes", "nstages=1", "nthr=2"]
    for start in range(0, len(seed_offsets), 2):
        with ThreadPoolExecutor(2) as pool:
            runs = []
            for index in range(start, start + 2):
                root = output / f"case-{index + 1:02}"
                offset = seed_offsets[index]
                result = pool.submit(replay, "attempt-01", trial, root, install, overrides, offset)
                runs.append((root, offset, result))
        recovered = False
        for root, offset, result in runs:
            case = root / "attempt-01"
            status = result.result()
            worker = case / "solve3D_multistate" / "solve3D_cavgs"
            worker_log = worker / "launcher.log"
            if status:
                print(f"{root.name}: worker failed ({status})", flush=True)
                continue
            log = worker_log.read_text()
            rows = (case / "state-populations.tsv").read_text().splitlines()[1:]
            populations = [int(row.split("\t")[-1]) for row in rows[-2:]]
            maps = sorted(worker.glob("recvol_state[0-9][0-9]_stage01_lp.mrc"))
            lost = next((line for line in log.splitlines() if "STATE COLLAPSE AT ITERATION" in line), "")
            resumed = "RESUMING CLASS-AVERAGE REFINEMENT IN STAGE 1" in log
            print(f"{root.name}, seed offset {offset}: {lost or 'no collapse'}; "
                  f"last populations {populations}; stage maps {[p.name for p in maps]}", flush=True)
            if lost and resumed and len(populations) == 2 and min(populations) > 0 and len(maps) == 2:
                (output / "successful-recovery.txt").write_text(root.name + "\n")
                recovered = True
        if recovered:
            return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
