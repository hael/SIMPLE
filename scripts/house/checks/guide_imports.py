"""guide_imports -- the agent guides exist where the instructions say they do.

  - every @import line of a CLAUDE.md names a file (Claude Code drops a missing import without a word);
  - every .github/skills/<name>/SKILL.md opens with front matter whose `name:` is <name> and whose
    `description:` is not empty (a skill is chosen by its description);
  - every `<prefix>-<name>` in backticks in the routing documents (ROUTING of the profile: files, or folders whose
    .md files are read) is a skill, or one of NOT_SKILLS.
"""
import os
import re

NAME = 'guide_imports'
SUMMARY = 'every @import of a CLAUDE.md names a file, every skill is well formed, the routing names only skills'
IMPORT = re.compile(r'^@(\S+)\s*$')
SKILLS = '.github/skills'


def front_matter_problems(name, text):
    head = text.split('\n---', 1)[0]
    found = re.search(r'^name:\s*(\S+)\s*$', head, re.M)
    out = []
    if not head.startswith('---') or not found or found.group(1) != name:
        out.append('its front matter does not name it %s' % name)
    if not re.search(r'^description:\s*\S', head, re.M):
        out.append('no description')
    return out


def named_skills(text, prefix):
    """(line, name) of the skill names written in backticks"""
    for n, line in enumerate(text.split('\n'), 1):
        for name in re.findall(r'`(%s-[a-z0-9-]*[a-z0-9])`' % re.escape(prefix), line, re.I):
            yield n, name


def selftest():
    failed = 0
    if front_matter_problems('a-b', '---\nname: a-b\ndescription: x\n---\ntext') or \
            len(front_matter_problems('a-b', '---\nname: a-c\ndescription:\n---\n')) != 2:
        print('guide_imports: a front-matter case is judged wrongly')
        failed += 1
    if list(named_skills('see `a-b` and a-c\n`a-x.py` `xa-b`', 'a')) != [(1, 'a-b')]:
        print('guide_imports: a skill name in backticks is read wrongly')
        failed += 1
    return failed


def run(ctx):
    if selftest():
        return 1
    problems, nimports = [], 0
    docs = [rel for rel in ctx.files() if rel.endswith('.md')]
    for rel in docs:
        if os.path.basename(rel) != 'CLAUDE.md':
            continue
        for n, line in enumerate(ctx.read(rel).split('\n'), 1):
            m = IMPORT.match(line.strip())
            if m:
                nimports += 1
                if not os.path.isfile(os.path.join(ctx.root, os.path.dirname(rel), m.group(1))):
                    problems.append('%s:%d: the import %s names no file' % (rel, n, m.group(1)))
    folder = os.path.join(ctx.root, SKILLS)
    skills = sorted(d for d in os.listdir(folder) if os.path.isdir(os.path.join(folder, d))) if os.path.isdir(folder) else []
    for name in skills:
        rel = '%s/%s/SKILL.md' % (SKILLS, name)
        if not os.path.isfile(os.path.join(ctx.root, rel)):
            problems.append('%s: missing' % rel)
            continue
        problems += ['%s: %s' % (rel, p) for p in front_matter_problems(name, ctx.read(rel))]
    known = set(skills) | set(getattr(ctx.profile, 'NOT_SKILLS', ()))
    for rel in docs:
        if any(rel == r or rel.startswith(r + '/') for r in ctx.profile.ROUTING):
            problems += ['%s:%d: `%s` is no skill' % (rel, n, name)
                         for n, name in named_skills(ctx.read(rel), ctx.profile.PREFIX) if name not in known]
    for p in problems:
        print('guide_imports: ' + p)
    if ctx.verbose and not problems:
        print('guide_imports: %d imports resolve, %d skills are well formed' % (nimports, len(skills)))
    return 1 if problems else 0
