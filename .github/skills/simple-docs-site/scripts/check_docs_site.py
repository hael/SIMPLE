#!/usr/bin/env python3
"""Checks of the docs/ site that `mkdocs build --strict` does not make.

Run from the repository root (or pass --root):

    python3 .github/skills/simple-docs-site/scripts/check_docs_site.py

Reports, and exits 1 on any of:
  - a GitHub URL into this repository (blob/tree on master) whose target is not
    in the working tree, on a page or in README.md; mkdocs never checks absolute
    URLs, so a renamed source file or policy leaves a dead link on the published
    site;
  - a page with an odd number of `$$` fence lines (an unclosed display equation);
  - an agent file (CLAUDE.md, AGENTS.md, SKILL.md) under docs/, which mkdocs
    would publish as a page; docs/CLAUDE.md is allowed when mkdocs.yml's
    exclude_docs names it;
  - a docs/media/ folder that exclude_docs does not name (its .md files would be
    published);
  - when mkdocs.yml has a nav:, a page under docs/ that it does not list (MkDocs
    builds it but no menu leads to it) or a page it lists that docs/ lacks;
  - a line of README.md that carries a label of the profile's HUMAN_LABELS
    (scripts/house_profile.py), the labels human_docs reports on the pages.
The folders of docs/ and AI_notes/, the record's labels on a page and relative
links are the static gate's (scripts/house/: doc_layout, human_docs).

Standard library only, Python 3.7 or newer.
"""
import argparse
import importlib.util
import os
import re
import sys

URL = re.compile(r"https://github\.com/hael/SIMPLE-Cryo/(?:blob|tree)/master/([^)\s>\"'#`]+)")
AGENT_FILES = {"CLAUDE.md", "AGENTS.md", "SKILL.md"}
# what exclude_docs of mkdocs.yml must name: (its line, the docs/ entry it keeps off the site)
EXCLUDED = (("CLAUDE.md", "CLAUDE.md"), ("media/", "media"))
PROFILE = os.path.join("scripts", "house_profile.py")
README = "README.md"


def mkdocs_text(root):
    with open(os.path.join(root, "mkdocs.yml"), encoding="utf-8") as handle:
        return handle.read()


def excluded(root):
    """the lines of the exclude_docs block of mkdocs.yml"""
    block = re.search(r"^exclude_docs:\s*\|\s*\n((?:[ \t]+\S.*\n?)*)", mkdocs_text(root), re.M)
    return {line.strip() for line in block.group(1).splitlines()} if block else set()


def nav_pages(root):
    """the pages the nav: of mkdocs.yml names, relative to docs/; None without a nav: (the menus are the folders)"""
    block = re.search(r"^nav:[ \t]*\n((?:(?:[ \t]+.*|[ \t]*)(?:\n|$))*)", mkdocs_text(root), re.M)
    if not block:
        return None
    return {page for page in re.findall(r"(?<![\w./:-])([\w./-]+\.md)\b", block.group(1)) if "://" not in page}


def profile_labels(root):
    """the profile's HUMAN_LABELS as (name, compiled expression); none without a profile"""
    path = os.path.join(root, PROFILE)
    if not os.path.isfile(path):
        return []
    spec = importlib.util.spec_from_file_location("house_profile", path)
    profile = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(profile)
    return [(name, re.compile(pattern)) for name, pattern in getattr(profile, "HUMAN_LABELS", ())]


def markdown_files(top):
    for dirpath, _, names in os.walk(top):
        for name in sorted(names):
            if name.endswith(".md"):
                yield os.path.join(dirpath, name)


def link_targets(root, rel, lines, problems):
    """the GitHub links into this repository whose target the working tree lacks"""
    for number, line in enumerate(lines, 1):
        for target in URL.findall(line):
            target = target.rstrip(".,;:")
            if not os.path.exists(os.path.join(root, target)):
                problems.append("{}:{}: GitHub link target missing: {}".format(rel, number, target))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", default=".", help="repository root (default: .)")
    root = os.path.abspath(parser.parse_args().root)
    docs = os.path.join(root, "docs")
    if not os.path.isfile(os.path.join(root, "mkdocs.yml")) or not os.path.isdir(docs):
        sys.exit("error: {} has no mkdocs.yml and docs/; pass --root".format(root))

    problems = []
    skipped = excluded(root)
    for line, entry in EXCLUDED:
        if os.path.exists(os.path.join(docs, entry)) and line not in skipped:
            problems.append("mkdocs.yml: exclude_docs does not name {} (docs/{} would be published)".format(line, entry))
    pages = set()
    for path in markdown_files(docs):
        rel = os.path.relpath(path, root)
        if rel.startswith(os.path.join("docs", "media") + os.sep):
            continue
        if os.path.basename(path) in AGENT_FILES and not (rel == os.path.join("docs", "CLAUDE.md") and "CLAUDE.md" in skipped):
            problems.append("{}: agent file inside docs/ would be published".format(rel))
        if rel != os.path.join("docs", "CLAUDE.md"):
            pages.add(os.path.relpath(path, docs).replace(os.sep, "/"))
        with open(path, encoding="utf-8") as handle:
            lines = handle.read().splitlines()
        link_targets(root, rel, lines, problems)
        fences = sum(1 for line in lines if line.strip() == "$$")
        if fences % 2:
            problems.append("{}: odd number of $$ fence lines ({})".format(rel, fences))

    listed = nav_pages(root)
    if listed is not None:
        for page in sorted(pages - listed):
            problems.append("docs/{}: not in the nav: of mkdocs.yml (no menu leads to it)".format(page))
        for page in sorted(listed - pages):
            problems.append("mkdocs.yml: the nav: names {}, which docs/ does not hold".format(page))

    readme = os.path.join(root, README)
    if os.path.isfile(readme):
        with open(readme, encoding="utf-8") as handle:
            lines = handle.read().splitlines()
        link_targets(root, README, lines, problems)
        labels = profile_labels(root)
        for number, line in enumerate(lines, 1):
            for name, pattern in labels:
                if pattern.search(line):
                    problems.append("{}:{}: {}: {}".format(README, number, name, line.strip()[:100]))

    for problem in problems:
        print(problem)
    print("check_docs_site: {} problem(s)".format(len(problems)))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
