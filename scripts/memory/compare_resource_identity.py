#!/usr/bin/env python3
"""Compare the seed-matched resources controls and candidate for one dataset."""
import argparse
import hashlib
import struct
import sys
from pathlib import Path


def digest(stream, length, prefix=b""):
    result = hashlib.sha256(prefix)
    while length:
        block = stream.read(min(length, 1024 * 1024))
        if not block:
            raise ValueError("short read in " + str(stream.name))
        result.update(block)
        length -= len(block)
    return result.hexdigest()


def products(project):
    # binoris stores twenty five-int64 segment descriptors. ptcl3D is segment six.
    header = struct.Struct("=5q")
    file_size = project.stat().st_size
    with project.open("rb") as stream:
        stream.seek(5 * header.size)
        first, last, width, rows, offset = header.unpack(stream.read(header.size))
        length = width * rows
        if (first < 1 or rows <= 0 or last - first + 1 != rows or width <= 0
                or offset <= 20 * header.size or offset - 1 + length > file_size):
            raise ValueError("invalid or empty ptcl3D segment in " + str(project))
        stream.seek(offset - 1)
        # The row range and record boundaries define the table. Its position in the project can change.
        shape = struct.pack("<4q", first, last, width, rows)
        hashes = {"ptcl3D": digest(stream, length, shape)}
    for half in ("even", "odd"):
        path = project.parent / ("rec_final_state01_" + half + ".mrc")
        size = path.stat().st_size
        if size <= 1024:
            raise ValueError("empty half-map in " + str(path))
        with path.open("rb") as stream:
            hashes[path.name] = digest(stream, size)
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control1", type=Path)
    parser.add_argument("control2", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    paths = [args.control1, args.control2, args.candidate]
    if len({p.resolve().parent for p in paths}) != 3:
        parser.error("supply the result projects of three separate runs")
    first, second, candidate = map(products, paths)
    stable = 0
    passed = True
    print("product\tcontrol1_sha256\tcontrol2_sha256\tcandidate_sha256\tresult")
    for name, reference in first.items():
        if second[name] != reference:
            verdict = "excluded (control differs)"
        else:
            stable += 1
            verdict = "identical" if candidate[name] == reference else "CHANGED"
            passed = passed and verdict == "identical"
        print(name, reference, second[name], candidate[name], verdict, sep="\t")
    if not stable:
        print("No control product repeated. Identity is unverified.", file=sys.stderr)
    return 0 if stable and passed else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, struct.error) as error:
        sys.exit("Identity unverified: " + str(error))
