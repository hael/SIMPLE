"""descr -- every .f90 file under src, production and scripts opens with one `!@descr:` line and holds at most one module unit.

The tag is a one-liner for the code map (like the subject line of a commit message); further
description goes in plain `!` comments below it. A file with two module or submodule units is
refused (one unit per source). src/extlibs is not checked.
"""
import os

from fsrc import fortran_files, source_units

NAME = "descr"
SUMMARY = "every source opens with one !@descr: line and holds at most one module unit"
TARGET_DIRS = ["src", "production", "scripts"]


def file_has_descr_header(filepath):
    """
    Returns True if the first non-empty line of the file
    starts with '!@descr:' followed by a description, otherwise False
    (an empty tag names nothing in the code map).
    """
    try:
        with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
            for line in f:
                stripped = line.strip()
                if stripped == "":
                    continue
                return stripped.startswith("!@descr:") and stripped[len("!@descr:"):].strip() != ""
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
        return False

    return False


def file_has_multiline_descr(filepath):
    """
    Returns True if the file carries more than one '!@descr:' line.
    The tag is a one-liner for the code map (like the subject line of a
    commit message); further description goes in plain '!' comments below it.
    """
    try:
        with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
            return sum(1 for line in f if line.strip().startswith("!@descr:")) > 1
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
        return False


def file_module_unit_count(filepath):
    """Count top-level module/submodule units without counting module procedures."""
    try:
        with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
            return len(source_units(f.read().split("\n")))
    except Exception as e:
        print(f"Error reading {filepath}: {e}")
        return 0


def find_missing_descr(base_dir):
    missing = []
    multiline = []
    multi_unit = []
    for rel in fortran_files(base_dir, TARGET_DIRS):
        full_path = os.path.join(base_dir, rel)
        if not file_has_descr_header(full_path):
            missing.append(full_path)
        elif file_has_multiline_descr(full_path):
            multiline.append(full_path)
        if file_module_unit_count(full_path) > 1:
            multi_unit.append(full_path)
    return missing, multiline, multi_unit


def run(ctx):
    results, multiline, multi_unit = find_missing_descr(ctx.root)
    if results:
        print("Files missing a '!@descr:' header (or with an empty one):\n")
        for path in results:
            print(path)
    if multiline:
        print("Files with more than one '!@descr:' line (the tag is a one-liner;"
              " continue in plain '!' comments):\n")
        for path in multiline:
            print(path)
    if multi_unit:
        print("Files with more than one module or submodule unit:\n")
        for path in multi_unit:
            print(path)
    if results or multiline or multi_unit:
        return 1
    print("All checked .f90 files have one leading '!@descr:' and at most one module/submodule.")
    return 0
