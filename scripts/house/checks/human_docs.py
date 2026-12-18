"""human_docs -- the pages under docs/ are written for people: none of the record's labels, every link resolves.

docs/ holds what a user, a reviewer or a contributor reads; AI_notes/ holds the record the agents keep. The record's
habits - section signs, paths into the record, dates, run banners - make a page for people unreadable, and each batch
an agent writes adds more (XEMA, 2026-11-10). Reported, on a page under docs/ (its CLAUDE.md and media/ aside):
  section   a section sign
  record    a path into AI_notes/ or doc/, or a folder name of the record (notes/planned, implementation_notes, ...)
  date      a date (YYYY-MM-DD or YYYY-MM), except in the folders of DATED (release notes)
  numbered  a phase, decision, ruling or question of a plan, or a roadmap rank
  banner    a verification banner (agent-run, owner-run, CI-run, verification pending)
  todo      TODO, FIXME, XXX
  note      the name of a note of the record (its file name without .md and _report), where the profile sets
            HUMAN_NOTE_NAMES (the notes of mlx-fortran are named mlxf_*; SIMPLE's share names with its programs)
  ...       a label of the profile's HUMAN_LABELS, (name, regular expression)
  link      a relative link to a file (its target has a . or a /) that does not resolve
Lines in fenced code are read for labels but not for links. Whether a page explains before it details is for the
documentation policy to teach (scripts/house/documentation_policy.md). The check's own plants run every time.
"""
import os
import re

NAME = 'human_docs'
SUMMARY = 'the pages for people (docs/) carry none of the record\'s labels, and their links resolve'
HUMAN = 'docs'
NOTES = 'AI_notes/notes/'
SKIP = ('media/',)
DATED = ('release_notes/',)
LABELS = [
    ('section', re.compile(r'\u00a7')),
    ('record', re.compile(r'(?<![\w./-])(?:\.\./)*(?:AI_notes|doc)/\w|github\.com/[^\s)]*?/(?:blob|tree)/[^/\s]+/(?:AI_notes|doc)/'
                          r'|\b(?:implementation_notes|refactoring_notes|design_notes|code_overview|how2s'
                          r'|notes/(?:planned|completed|rejected))\b')),
    ('date', re.compile(r'\b20\d\d-[01]\d(?:-[0-3]\d)?\b')),
    ('numbered', re.compile(r'\b[Pp]hase \d|\b[Dd]ecision \d|\b[Rr]uling|\b[Qq]uestion \d|\broadmap rank\b', re.I)),
    ('banner', re.compile(r'\b(?:agent-run|owner-run|CI-run)\b|owner verification|verification pending', re.I)),
    ('todo', re.compile(r'\b(?:TODO|FIXME|XXX)\b')),
]
LINK = re.compile(r'\]\(([^)\s]+)(?:\s+"[^"]*")?\)')


def line_labels(line, dated=False, extra=()):
    return [name for name, pat in list(LABELS) + list(extra) if pat.search(line) and not (dated and name == 'date')]


def note_names(files):
    """the names of the notes of the record, a pattern that finds one on a line (None without notes)"""
    names = set()
    for rel in files:
        if rel.startswith(NOTES) and rel.endswith('.md') and os.path.basename(rel) != 'README.md':
            names.add(re.sub(r'_report$', '', os.path.basename(rel)[:-3]))
    return re.compile(r'\b(%s)\b' % '|'.join(sorted(map(re.escape, names)))) if names else None


PLANTS = [
    ('see \u00a7 4 of the policy', 'section'),
    ('the design is in `AI_notes/notes/completed/x.md`', 'record'),
    ('the design is in doc/policies/x.md', 'record'),
    ('see [the plan](../../AI_notes/notes/planned/x.md)', 'record'),
    ('[the policy](https://github.com/o/r/blob/master/AI_notes/policies/x.md)', 'record'),
    ('see implementation_notes for the measurements', 'record'),
    ('measured on 2026-10-22 on the Dell', 'date'),
    ('the entry of 2026-11 in the history', 'date'),
    ('as phase 3 of the plan measured', 'numbered'),
    ('the owner\'s ruling on the band', 'numbered'),
    ('(2026-09-20; agent-run, 22/22)', 'banner'),
    ('TODO: explain the limits', 'todo'),
]
CLEAN = [
    'The maintainers\' record is in the `AI_notes` folder at the top of the repository.',
    'Open [the guide](guides/index.md) and the docs/ folder of the checkout.',
    'A resolution of 3.5 A at a box of 256 pixels; version 4.0-1.',
    'From 2015-2017 the method ran in phases; a decision tree, the question of scale.',
    'See [Pearson](https://docs.scipy.org/doc/scipy/reference/x.html) and [the source](https://github.com/o/r/tree/master/src).',
]


def selftest():
    failed = 0
    for line, want in PLANTS:
        if want not in line_labels(line):
            print('human_docs: the plant "%s" is not reported as %s' % (line, want))
            failed += 1
    for line in CLEAN:
        if line_labels(line):
            print('human_docs: the clean line "%s" is reported' % line)
            failed += 1
    if line_labels('Released 2026-12-03.', dated=True):
        print('human_docs: a date in the release notes is reported')
        failed += 1
    names = note_names(['AI_notes/notes/completed/mlxf_toy_fill_report.md', 'AI_notes/notes/README.md'])
    if not names or not names.search('as mlxf_toy_fill found') or names.search('the toy fill and README'):
        print('human_docs: the name of a note is judged wrongly')
        failed += 1
    if line_labels('ruling K5 of the plan', extra=[('code', re.compile(r'\bK\d+\b'))]) != ['numbered', 'code']:
        print('human_docs: a label of the profile is not reported')
        failed += 1
    return failed


def run(ctx):
    if selftest():
        return 1
    problems, n = [], 0
    extra = [(name, re.compile(pat)) for name, pat in getattr(ctx.profile, 'HUMAN_LABELS', ())]
    names = note_names(ctx.files()) if getattr(ctx.profile, 'HUMAN_NOTE_NAMES', False) else None
    for rel in ctx.files():
        if not rel.startswith(HUMAN + '/') or not rel.endswith('.md') or os.path.basename(rel) == 'CLAUDE.md':
            continue
        inner = rel[len(HUMAN) + 1:]
        if inner.startswith(SKIP):
            continue
        n += 1
        dated = inner.startswith(DATED)
        fence = False
        for k, line in enumerate(ctx.read(rel).split('\n'), 1):
            if line.lstrip().startswith(('```', '~~~')):
                fence = not fence
            labels = line_labels(line, dated, extra)
            if names and not fence and names.search(line):
                labels.append('note')
            for name in labels:
                problems.append('%s:%d: %s: %s' % (rel, k, name, line.strip()[:100]))
            if fence:
                continue
            for target in LINK.findall(line):
                if re.match(r'[a-zA-Z][\w+.-]*:', target) or target.startswith(('#', '/')) or not re.search(r'[./]', target):
                    continue
                local = target.split('#', 1)[0]
                if local and not os.path.exists(os.path.normpath(os.path.join(ctx.root, os.path.dirname(rel), local))):
                    problems.append('%s:%d: link: %s does not resolve' % (rel, k, target))
    for p in problems:
        print('human_docs: ' + p)
    if problems:
        print('human_docs: %d problem(s) in %d page(s) for people; scripts/house/documentation_policy.md says how they '
              'are written' % (len(problems), n))
    elif ctx.verbose:
        print('human_docs: %d page(s) for people, no labels of the record, every link resolves' % n)
    return 1 if problems else 0
