#!/usr/bin/env python3
"""guide_imports -- every @import of a CLAUDE.md under src/ and production/ names a file.

A folder's CLAUDE.md imports its guide (.github/skills/<name>/SKILL.md) so that Claude Code
loads it when a file in the folder is read. An import whose target is missing is dropped
silently, so a renamed or moved skill would stop its guide from loading without notice.
Exit status: 0 every import resolves, 1 an import is missing.
"""

import os
import re
import sys

NAME = "guide_imports"
SUMMARY = "every @import of a CLAUDE.md under src/ and production/ names a file"
TARGET_DIRS = ["src", "production"]
IMPORT_RE = re.compile(r"^@(\S+)\s*$")


def run(ctx):
    root = ctx.root
    missing = []
    for target in TARGET_DIRS:
        for dirpath, dirnames, filenames in os.walk(os.path.join(root, target)):
            if "CLAUDE.md" not in filenames:
                continue
            path = os.path.join(dirpath, "CLAUDE.md")
            with open(path, "r", encoding="utf-8") as f:
                for lineno, line in enumerate(f, 1):
                    m = IMPORT_RE.match(line.strip())
                    if m and not os.path.isfile(os.path.join(dirpath, m.group(1))):
                        missing.append("{}:{}: {}".format(os.path.relpath(path, root), lineno, m.group(1)))
    for entry in missing:
        print("guide_imports: missing import target " + entry, file=sys.stderr)
    return 1 if missing else 0

