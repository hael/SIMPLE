"""instructions -- the instructions and policies have the layout and the shared texts of the three repositories.

  - AGENTS.md has the headings of HEADINGS, all of them, in that order and no other at that level; it holds the
    shared passages of scripts/house/agents_blocks.md word for word, each under its heading; it names the register
    and the policies folder (AI_notes/, scripts/house/documentation_policy.md); and it stays under LIMIT bytes, what Codex reads by default;
  - CLAUDE.md, .github/copilot-instructions.md and the files of MIRRORED are the shared files;
  - the register has the sections of REGISTER_TOPICS in that order, others beside them;
  - the policies folder has COMMON_POLICIES, and a README.md that names every policy (a README.md or index.md of a
    subfolder may name that folder's);
  - <prefix>-modern-fortran names the shared Fortran policy and uses its headings in its order, and src/CLAUDE.md
    imports both.

scripts/house/check.py instructions --write puts the shared texts in place.
"""
import os
import re

from house.checks.doc_layout import POLICIES, REGISTER

NAME = 'instructions'
SUMMARY = 'AGENTS.md, the register and the policies have the shared layout, and the shared texts are word for word'
TEXTS = 'scripts/house/agents_blocks.md'
POLICY = 'scripts/house/fortran_policy.md'
AGENTS = 'AGENTS.md'
LIMIT = 32768
HEADINGS = ['Where the decisions are', 'Before editing', 'Use the repo skills', 'Structure', 'Working rules',
            'Rules of this repository', 'Fortran conventions', 'Building and testing', 'Version control',
            'Maintaining these instructions']
REGISTER_TOPICS = ['Modules, types and lifecycle', 'Errors', 'Building', 'Tests', 'The static gate',
                   'Documentation and records', 'Agent workflow']
COMMON_POLICIES = ['compile_time_policy.md', 'test_environment_policy.md']
MIRRORED = {'.github/workflows/static_gate.yml': 'scripts/house/static_gate.yml'}
MARK = re.compile(r'^<!-- house:(block|file) (.+?) -->\n(.*?)^<!-- house:end -->$', re.M | re.S)


def shared_texts(text):
    """({heading: passage}, {path: whole file}) of agents_blocks.md"""
    kinds = {'block': {}, 'file': {}}
    for kind, name, body in MARK.findall(text):
        kinds[kind][name] = body
    return kinds['block'], kinds['file']


def headings(text, level=2):
    """[(line, title)] of a level, code fences left out, a leading `3. ` dropped"""
    out, fenced = [], False
    for n, line in enumerate(text.split('\n'), 1):
        if line.lstrip().startswith('```'):
            fenced = not fenced
        elif not fenced and line.startswith('#' * level + ' '):
            out.append((n, re.sub(r'^\d+\.\s+', '', line[level + 1:].strip())))
    return out


def section(text, title):
    """the lines from a heading of the second level to the next"""
    m = re.search(r'^## %s$(.*?)(?=^## |\Z)' % re.escape(title), text, re.M | re.S)
    return m.group(1) if m else ''


def agents_problems(text, blocks):
    out = []
    titles = [t for _, t in headings(text)]
    if titles != HEADINGS:
        missing = [t for t in HEADINGS if t not in titles]
        extra = [t for t in titles if t not in HEADINGS]
        out.append('its headings are not the shared ones in their order%s%s'
                   % ('; missing: ' + ', '.join(missing) if missing else '',
                      '; not shared: ' + ', '.join(extra) if extra else ''))
    for title in HEADINGS:
        if title not in blocks:
            continue
        held = {name: body for kind, name, body in MARK.findall(section(text, title)) if kind == 'block'}
        if title not in held:
            out.append('the shared passage "%s" is not under its heading' % title)
        elif held[title] != blocks[title]:
            out.append('the shared passage "%s" differs from %s' % (title, TEXTS))
    size = len(text.encode('utf-8'))
    if size > LIMIT:
        out.append('%d bytes; an agent may read only the first %d: move detail into a policy' % (size, LIMIT))
    return out


def order_problems(titles, wanted, complete):
    """the wanted titles among titles come in the wanted order, and all of them do when complete"""
    missing = [t for t in wanted if t not in titles]
    if complete and missing:
        return ['no section on: ' + ', '.join(missing)]
    held = [t for t in titles if t in wanted]
    return [] if held == [t for t in wanted if t in held] else ['its sections are not in the shared order']


def unnamed_policies(files, folder, read):
    """the policies that no README.md or index.md from their folder up to the policies folder names"""
    out = []
    for rel in files:
        if not rel.startswith(folder + '/') or not rel.endswith('.md') or os.path.basename(rel) in ('README.md', 'index.md'):
            continue
        at, named = os.path.dirname(rel), False
        while not named and (at == folder or at.startswith(folder + '/')):
            named = any(at + '/' + n in files and os.path.basename(rel) in read(at + '/' + n)
                        for n in ('README.md', 'index.md'))
            at = os.path.dirname(at)
        if not named:
            out.append(rel)
    return out


def write(ctx, blocks, files):
    """the shared texts into place; a passage whose marks AGENTS.md lacks is named"""
    text, status = ctx.read(AGENTS), 0
    for title, body in blocks.items():
        pattern = re.compile(r'^(<!-- house:block %s -->\n).*?^(<!-- house:end -->)$' % re.escape(title), re.M | re.S)
        if not pattern.search(text):
            print('%s: no marks for the passage "%s"' % (AGENTS, title))
            status = 1
        text = pattern.sub(lambda m, b=body: m.group(1) + b + m.group(2), text, count=1)
    out = dict(files)
    out[AGENTS] = text
    out.update({rel: ctx.read(source) for rel, source in MIRRORED.items()})
    for rel, body in out.items():
        path = os.path.join(ctx.root, rel)
        if not os.path.isdir(os.path.dirname(path)):
            os.makedirs(os.path.dirname(path))
        with open(path, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(body)
    return status


def selftest():
    """planted cases: each must be found, and the clean ones must pass"""
    blocks = {'Structure': 'a\nb\n'}
    marked = '<!-- house:block Structure -->\na\nb\n<!-- house:end -->\n'
    good = '# T\n\n' + ''.join('## %s\n\n%s\n' % (h, marked if h == 'Structure' else 'own') for h in HEADINGS)
    files = ['p/README.md', 'p/a.md', 'p/s/index.md', 'p/s/b.md', 'p/s/c.md']
    texts = {'p/README.md': 'a.md s/', 'p/s/index.md': 'b.md'}
    cases = [
        ('clean', agents_problems(good, blocks), 0),
        ('a word changed', agents_problems(good.replace('a\nb', 'a\nc'), blocks), 1),
        ('marks removed', agents_problems(good.replace(marked, 'a\nb\n'), blocks), 1),
        ('under another heading', agents_problems(good.replace(marked, 'own').replace('## Working rules\n\n', '## Working rules\n\n' + marked), blocks), 1),
        ('heading missing', agents_problems(good.replace('## Version control\n', ''), blocks), 1),
        ('heading added', agents_problems(good + '## More\n', blocks), 1),
        ('heading in a fence', agents_problems(good + '```\n## More\n```\n', blocks), 0),
        ('too long', agents_problems(good + 'x' * LIMIT, blocks), 1),
        ('order kept', order_problems(['x', 'a', 'y', 'b'], ['a', 'b'], True), 0),
        ('order broken', order_problems(['b', 'a'], ['a', 'b'], True), 1),
        ('topic missing', order_problems(['a'], ['a', 'b'], True), 1),
        ('numbered', order_problems([t for _, t in headings('## 1. a\n## 2. b')], ['a', 'b'], True), 0),
        ('policy unnamed', unnamed_policies(files, 'p', lambda rel: texts[rel]), 1),
    ]
    bad = [name for name, found, wanted in cases if len(found) != wanted]
    for name in bad:
        print('instructions: the planted case "%s" is judged wrongly' % name)
    return len(bad)


def run(ctx):
    if selftest():
        return 1
    here = set(ctx.files())
    blocks, files = shared_texts(ctx.read(TEXTS))
    if ctx.args == ['--write']:
        return write(ctx, blocks, files)
    register, folder = REGISTER, POLICIES
    skill = '.github/skills/%s-modern-fortran/SKILL.md' % ctx.profile.PREFIX
    wanted = [AGENTS, register, folder + '/README.md', skill, 'src/CLAUDE.md'] + sorted(files) + sorted(MIRRORED)
    wanted += [folder + '/' + name for name in COMMON_POLICIES]
    absent = [rel for rel in wanted if rel not in here]
    problems = ['%s: missing' % rel for rel in absent]
    if AGENTS not in absent:
        problems += ['%s: %s' % (AGENTS, p) for p in agents_problems(ctx.read(AGENTS), blocks)]
        problems += ['%s: does not name %s' % (AGENTS, p) for p in (register, folder + '/') if p not in ctx.read(AGENTS)]
    shared = dict(files)
    shared.update({rel: ctx.read(source) for rel, source in MIRRORED.items()})
    problems += ['%s: differs from the shared text' % rel for rel in sorted(shared)
                 if rel not in absent and ctx.read(rel) != shared[rel]]
    if register not in absent:
        titles = [t for _, t in headings(ctx.read(register))]
        problems += ['%s: %s' % (register, p) for p in order_problems(titles, REGISTER_TOPICS, True)]
    if folder + '/README.md' not in absent:
        problems += ['%s: not named in %s/README.md' % (rel, folder) for rel in unnamed_policies(sorted(here), folder, ctx.read)]
    if skill not in absent:
        topics = [t for _, t in headings(ctx.read(POLICY))]
        problems += ['%s: %s' % (skill, p) for p in order_problems([t for _, t in headings(ctx.read(skill))], topics, False)]
        if POLICY not in ctx.read(skill):
            problems.append('%s: does not name %s' % (skill, POLICY))
    if 'src/CLAUDE.md' not in absent:
        problems += ['src/CLAUDE.md: does not import %s' % p for p in (POLICY, skill) if '\n@../%s\n' % p not in ctx.read('src/CLAUDE.md')]
    for p in problems:
        print('instructions: ' + p)
    if any('shared' in p for p in problems):
        print('instructions: scripts/house/check.py instructions --write puts the shared texts in place')
    if ctx.verbose and not problems:
        print('instructions: %d shared passages and %d shared files in place' % (len(blocks), len(shared)))
    return 1 if problems else 0
