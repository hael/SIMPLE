"""comment_refs -- no comment of the Fortran sources refers to another document.

A comment says what the reader of the code needs and cites nothing (skill simple-modern-fortran,
Comments). Reported, as file:line: text, is every comment of a tracked .f90 file outside
src/extlibs that names
  path      a doc/ or docs/ path, or a how2 note
  md        a *.md name
  decision  a numbered decision ("decision 7", "decisions 3 and 4", "decision D9")
  ruling    a ruling
  section   a numbered section or paragraph ("section 4.2", "par.7.2")
  phase     a numbered phase ("Phase 2"); a workflow's own phases are written "phase-1 stage"
  plan      a plan ("the plan's bound", "section 7 of the plan", "(follow-up plan, ...)")
  policy    a named policy ("(compile-time policy)", "policy section 5", a *_policy name the code does not hold)
  note      a note ("the note's contract", "steps 3 to 6 of the note")
  review    a review ("the review's M3", "review R4", "the utils review")
  skill     a skill

Comments only: strings and code are not read, and `!$` lines, `!@descr:` lines and preprocessor
lines are not comments here. What is not reported, each with a clean plant below: a variable or
an FFTW plan named plan, the section of a volume, a file or a project, a phase shift or the phase
of a wave (the value follows: "phase 0.37"), policy as a word for what code does ("sampling
policy", "(runtime policy)"), a *_policy name of the code (a type, a module, a key), a note that
is taken ("notes the choice"), a heading of the file's own ("SECTION 2: ..."), a section of a
numbered literature reference ("section 5.1 of [1]") and a URL.

The check's own plants (a hit a class, and the clean cases) are checked on every run.
usage: scripts/simple_check.py comment_refs [path prefix ...]
exit status: 0 no comment refers to a document, 1 one does (or the check misses one of its plants)
"""
import os
import re

from fsrc import comment_start, tracked_fortran_files

NAME = 'comment_refs'
SUMMARY = 'no comment refers to another document (doc path, .md name, decision, ruling, section, phase, plan, policy)'

# policy as a word for what code does, in the parenthesis a citation would use
ORDINARY_POLICY = 'runtime'
RULES = [(name, re.compile(pattern, re.I)) for name, pattern in (
    ('path', r'(?<![\w/.])docs?/\w|\bhow2\w'),
    ('md', r'\w\.md\b'),
    ('decision', r'\bdecisions?\s+[a-z]?\d'),
    ('ruling', r'\brulings?\b'),
    ('section', r'\bsections?\s+\d|§|\bpar\.\s*\d'),
    ('phase', r'\bphases?\s+\d+\b(?!\.\d)'),
    ('plan', r"\bplan's(?!\s+wisdom)"
             r"|(?<!\brest\s)\b(?:of|in)\s+the\s+plan\b"
             r"|\(plan\b"
             r"|\bplan\s*,?\s+(?:sections?|decisions?|phase|progress|par\.)"
             r"|\b(?:follow-up|fix|truth|test-suite|refactoring|implementation|pose_cont|flex[-_]on[-_]simple)\s+plan\b"),
    ('policy', r"\bpolicy\s*[,:]?\s+sections?\b"
               r"|\((?:the\s+)?(?:(?!" + ORDINARY_POLICY + r"\b)[\w-]+\s+)?policy(?:'s)?(?![\w-])"),
    ('note', r"\bnote's"
             r"|\bof\s+the\s+(?:[\w-]+\s+)?note\b"
             r"|\(the\s+note\b"
             r"|\bnote\s*,?\s+sections?\b"
             r"|\b(?:implementation|refactoring|policy|design|planned)\s+notes?\b"),
    ('review', r"\breview's|\breview\s+[a-z]?\d|\bthe\s+\w+\s+review\b"),
    ('skill', r"\bskills?\b"),
)]
# a heading of the file's own, and a section of a numbered literature reference
HEADING_RE = re.compile(r'^!+[<>!]?\s*[-=*]*\s*SECTION\s+\w+\s*:')
LITERATURE_RE = re.compile(r'\[\d+\]')
# a *_policy name is a document's unless the code holds it
POLICY_NAME_RE = re.compile(r'\b\w+_policy\b', re.I)


def split_source(text):
    """([(line number, comment)], the *_policy names of the code in lower case) of a source text; a `!` in a
    string, continued or not, starts no comment"""
    found, names, quote = [], set(), None
    for n, line in enumerate(text.split('\n'), 1):
        if quote is None and line.lstrip().startswith('#'):
            continue
        bang, still_open = comment_start(line, quote)
        quote = still_open if line[:bang].rstrip().endswith('&') else None
        comment = line[bang:]
        if 'policy' in line[:bang].lower():
            names.update(m.lower() for m in POLICY_NAME_RE.findall(line[:bang]))
        if comment and not comment.startswith('!$') and not comment.startswith('!@descr:'):
            found.append((n, comment))
    return found, names


def classes_of(comment, code_names):
    """the classes of document reference a comment holds"""
    found = [name for name, rule in RULES if rule.search(comment)]
    if 'section' in found and (HEADING_RE.match(comment) or LITERATURE_RE.search(comment)):
        found.remove('section')
    if 'policy' not in found and any(m.lower() not in code_names for m in POLICY_NAME_RE.findall(comment)):
        found.append('policy')
    return found


def hits_in(comments, code_names):
    """[(line number, classes, comment)] of the comments that refer to a document"""
    out = []
    for n, comment in comments:
        found = classes_of(comment, code_names)
        if found:
            out.append((n, found, comment.strip()))
    return out


PLANTS = [
    ('path', '! the contract: doc/policies/layering_and_project_ownership_policy.txt'),
    ('path', 'x = 1 ! see docs/guides/streaming'),
    ('path', '! as how2write_agent_plans says'),
    ('md', '!! the readout (pose_student.md)'),
    ('md', '!< the bound of CLAUDE.md'),
    ('decision', '! the sampled stacks are the update set (decision 5)'),
    ('decision', '!> One display recipe for a final (decisions 17 and 18)'),
    ('decision', '! the native box (box decision D9)'),
    ('ruling', '! reported, not floored (ruling of the maintainer)'),
    ('ruling', '!! in the order of rulings 6 and 7'),
    ('section', '! floors (section 10.1), declared before the first run'),
    ('section', '! the families of Sections 4 and 5'),
    ('section', '!> the paired worker (plan par.7.2)'),
    ('section', '! as section 5.3 says'),
    ('phase', '! the bounds of the Phase 0 baseline'),
    ('phase', '! met in phase 1, not derived'),
    ('plan', "! to 1e-3 (the plan's bound)"),
    ('plan', '! case 12 of the plan: 264 atoms'),
    ('plan', '! once more micrographs are in (follow-up plan)'),
    ('plan', '! derived once (plan, Numerical contract)'),
    ('policy', '! allocatable (compile-time policy), released in kill'),
    ('policy', '! rebuilt on restart (ptcl_sieve_policy)'),
    ('policy', '!! the gridding density (policy section 5)'),
    ('policy', "! reported to metrics.tsv (the test policy's rule)"),
    ('note', "!> resampled under the note's contract"),
    ('note', '!> steps 3 to 6 of the note, in order'),
    ('note', '! as the implementation note says'),
    ('review', "!> The review's M3: a disk wide against a short ring"),
    ('review', '! one convention for the increments (review R1)'),
    ('review', '! moved here by the utils review'),
    ('skill', '! taken into a local pointer first (simple-modern-fortran skill)'),
]
CLEAN = [
    "msg = 'see doc/policies/x.md, section 3' ! the message of the stop",
    "call warn('the plan''s decision 7 ! and ruling 2 of the policy')",
    "write(funit,'(A)') 'decision 4 &\n    &! of section 2 (the plan''s)'",
    '!$omp parallel do default(shared) private(i) ! section 3',
    '!@descr: the stage plan of refine3D (section 2 of nothing)',
    '# include "doc/section 3.md"',
    'type(c_ptr) :: plan ! the FFTW plan of the batch',
    "! through the forward plan; the plan's wisdom serves every later plan",
    '! the rest of the plan is skipped when a cycle selects nothing',
    '! a fixed plan of two cycles; the stage plan caps the LP-set stages',
    '! the central section of the volume; sections cut since new',
    '! the midplane, section nat/2+1, from the exit',
    '!  SECTION 2: write_optics_table',
    '! occurring in section 5.1 of [1], as well as the matrix',
    '! the phase a potential of one volt imparts; phase 0.37 and the phases 0.3 and 0.7',
    '! a phase-1 stage ends at fixed iterations; the phase shift of the CTF',
    '! the sampling policy of the main run; the retired stack policy (2)',
    '!< fit phase shift during CTF estimation (runtime policy)',
    '! Stage transition policy',
    '! the particle notes the choice; a later set takes the note back',
    '! Note the sum of the square error of the logs',
    '! merge alignment docs; the orientation document of the simulator',
    '! Spider: http://www.wadsworth.org/spider_doc/spider/docs/image_doc.html',
    '! From Wheeler, D, 1925, Physical Review. 25 (6): 753',
    '! the convergence decision of the iteration; maxits reached without a decision',
    '! Review the validation report; its reviewed reference',
    "type(refine3D_states_policy) :: policy ! the run's refine3D_states_policy",
    "! translates pose_policy first (set_register_policy)\ncall set_register_policy(cline, 'pose_policy')",
]


def selftest():
    """every plant reported under its class, no clean case reported"""
    failed = 0
    for name, text in PLANTS:
        if not any(name in found for _, found, _ in hits_in(*split_source(text))):
            print('comment_refs: its plant is not caught as %s: %s' % (name, text))
            failed += 1
    for text in CLEAN:
        for _, found, comment in hits_in(*split_source(text)):
            print('comment_refs: its clean case is reported as %s: %s' % ('/'.join(found), comment))
            failed += 1
    return 1 if failed else 0


def run(ctx):
    if selftest():
        return 1
    prefixes = tuple(a.rstrip('/') for a in ctx.args)
    sources, code_names, bad, per_class = [], set(), 0, {}
    for rel in tracked_fortran_files(ctx.root):
        with open(os.path.join(ctx.root, rel), encoding='utf-8', errors='replace') as fh:
            comments, names = split_source(fh.read())
        code_names.update(names)
        if not prefixes or any(rel == p or rel.startswith(p + '/') for p in prefixes):
            sources.append((rel, comments))
    for rel, comments in sources:
        for n, found, comment in hits_in(comments, code_names):
            print('%s:%d: %s' % (rel, n, comment))
            bad += 1
            for name in found:
                per_class[name] = per_class.get(name, 0) + 1
    if bad:
        counts = ', '.join('%s %d' % (name, per_class[name]) for name, _ in RULES if name in per_class)
        print('comment_refs: %d comment line(s) refer to another document (%s); say what the reader needs in the '
              'comment and cite nothing' % (bad, counts))
        return 1
    if ctx.verbose:
        print('comment_refs: no comment of %d sources refers to another document' % len(sources))
    return 0
