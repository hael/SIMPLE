#!/usr/bin/env python3
"""Format Fortran declarations and imports in source order, the layout of declaration_layout.md.

Neighboring declarations with the same layout share columns for the type,
attributes, intent and ::. Components of a derived type share one :: column.
Single-entity initializers align within the run; one alone between declarations of
several entities takes the column their first = share. Components align their type,
attributes and ::, also across a group comment. Trailing comments of neighbouring
declarations share a column when their code lengths lie within COMMENT_SPREAD;
any other inline comment follows its code after one space. A continued
declaration shares its neighbours' columns up to ::. An OpenMP-guarded import
joins the imports.

Usage: align_fortran_decls.py [--indent] [--check] [--quiet] [file ...]
  no file: every source the shared checks read (FORTRAN_DIRS of scripts/house_profile.py)
  --check: change nothing, list the files that differ, exit 1 if any
Rewrites preserve tokens, literals and comments on each physical line.
"""
from itertools import groupby
import argparse
import os
import re
import subprocess
import sys

# started as a script, it finds the package `house` beside the repository's own scripts
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from house.fsrc import blank_strings, comment_start, depth0, repo_root, split_comment, split_depth0, statement_ranges

TYPE_START = re.compile(r'^(integer|real|logical|complex|character|double\s+precision|type\s*\(|class\s*\()')
PROC_START = re.compile(r'(?:^|\s)(?:subroutine|function)\s+\w+\s*(?:\(|$|result|bind)')
PROC_END = re.compile(r'^end\s*(?:subroutine|function|program|procedure)\b')
_FIRST_WORD = re.compile(r'\s*([A-Za-z_]+)')
_END_SCOPE = re.compile(r'\s*end\s*(?:interface|type|subroutine|function|program|procedure|(?:sub)?module)\b', re.I)
# the first words of a statement that declares, opens or closes a scope; any other statement only ends a section
SCOPE_WORDS = frozenset(['abstract', 'interface', 'type', 'contains', 'program', 'module', 'subroutine', 'function',
                         'pure', 'elemental', 'recursive', 'impure', 'non_recursive', 'integer', 'real', 'logical',
                         'complex', 'character', 'double', 'class', 'procedure', 'endinterface', 'endtype',
                         'endsubroutine', 'endfunction', 'endprogram', 'endprocedure', 'submodule', 'endmodule',
                         'endsubmodule'])
NOT_PROC = ('end', 'call', 'use', 'procedure', 'generic', 'final', 'private', 'public')
# Compare changed lines with strings (including doubled quotes) and comments intact.
TOKENS = re.compile(r"""'(?:''|[^'])*(?:'|$)|"(?:""|[^"])*(?:"|$)|!.*|\w+|::|=>|//|\*\*|/=|==|<=|>=|\S""")
USE_ONLY = re.compile(r'^( *)((?:!\$ *)?use\b(?:\s*,\s*(?:non_intrinsic|intrinsic)\s*::|\s*::)?\s*\w+\s*,)\s*(only)\s*:(.*)$', re.I)
UNIT_START = re.compile(r'^(?:module\s+\w+\s*(?:!.*)?$|submodule\s*\(|program\s+\w+)', re.I)
UNIT_END = re.compile(r'^end\s*(?:(?:sub)?module|program)\b', re.I)
TYPE_DEF = re.compile(r'^type\b(?:\s*[:,]|\s+(?!is\b)\w+)', re.I)
CONTAINS = re.compile(r'^contains\b', re.I)
FINDENT_FLAGS = ['-ifree', '-i4', '-m4', '-s8', '-c4', '-C4', '-k4', '-K',
                 '--align_paren=0', '--openmp=0', '-l0', '-M0']


def tokens(line):
    """a line's tokens; an OpenMP-guarded import is read as the statement behind its sentinel"""
    guarded = re.match(r'^\s*!\$\s*(use\b.*)$', line, re.I)
    return ['!$'] + TOKENS.findall(guarded.group(1)) if guarded else TOKENS.findall(line)


def preprocessor_lines(lines):
    """Physical lines belonging to a CPP directive, including its continuations."""
    protected = set()
    continued = False
    for i, line in enumerate(lines):
        if continued or line.lstrip().startswith('#'):
            protected.add(i)
            continued = line.rstrip().endswith('\\')
    return protected


def indent_source(text):
    """Use findent's block depths, retaining the original physical lines and their contents."""
    lines = text.split('\n')
    # findent treats column-one comments as fixed. Let it position comments inside
    # procedures; keep the file header and preprocessor definitions verbatim.
    query = '\n'.join(' ' + line if line.startswith('!') else line for line in lines)
    env = os.environ.copy()
    env.pop('FINDENT_FLAGS', None)
    run = subprocess.run(['findent'] + FINDENT_FLAGS, input=query.encode('utf-8', 'surrogateescape'),
                         stdout=subprocess.PIPE, check=True, env=env)
    depths = run.stdout.decode('utf-8', 'surrogateescape').splitlines()
    if len(depths) != len(text.splitlines()):
        raise ValueError('findent changed the physical line count')
    result = list(lines)
    in_header, in_spec, in_type = True, False, False
    protected = preprocessor_lines(lines)
    for i, formatted in enumerate(depths):
        line = lines[i]
        body = line.lstrip(' \t')
        if not body.strip() or i in protected:
            continue
        if in_header and body.startswith('!'):
            continue
        in_header = False
        margin = len(formatted) - len(formatted.lstrip(' '))
        if UNIT_END.match(body):
            in_spec, margin = False, 0
        elif margin == 0 and UNIT_START.match(body):
            in_spec = True
        if TYPE_DEF.match(body):
            in_type = True
        elif re.match(r'^end\s*type\b', body, re.I):
            in_type = False
        # Module and program specifications are flush left. Their contained
        # procedures use findent's ordinary four-space nesting.
        if in_spec:
            if margin == 0 and CONTAINS.match(body):
                in_spec = False
                margin = 0
            else:
                margin = max(0, margin - 4)
        if in_type and CONTAINS.match(body):
            margin += 2
        result[i] = ' ' * margin + body

    for first, last in statement_ranges(lines):
        if first == last or first in protected:
            continue
        head = lines[first].lstrip()
        fixed = re.match(r'use\b', head, re.I) or PROC_START.search(head.lower())
        old_margin = len(lines[first]) - len(head)
        new_margin = len(result[first]) - len(result[first].lstrip())
        _, quote = comment_start(lines[first])
        for i in range(first + 1, last + 1):
            body = lines[i].lstrip(' \t')
            literal = quote is not None
            if body.strip() and not body.startswith('!') and i not in protected:
                _, quote = comment_start(body, quote)
            if literal:
                # CPP can fold a multiline macro argument onto one line, making
                # even the spaces before the leading & part of its string value.
                result[i] = lines[i]
                continue
            if not body.strip() or i in protected:
                continue
            # Keep intentional hanging alignment in expressions and array literals.
            relative = len(lines[i]) - len(body) - old_margin
            offset = 4 if fixed else max(4, relative)
            result[i] = ' ' * (new_margin + offset) + body
    return '\n'.join(result)


class Decl(object):
    def __init__(self, first, last, indent, typ, alist, entity, comment, component):
        self.first, self.last, self.indent = first, last, indent
        self.entity, self.comment = entity, comment
        self.before = None
        intent = [k for k, a in enumerate(alist) if a.lower().startswith('intent(')]
        if component:
            self.kind = 'component'
            if alist:
                self.cell1, self.cell2 = typ + ',', ', '.join(alist)
            else:
                self.cell1, self.cell2 = typ, None
        elif intent:
            self.kind = 'D'
            k = intent[0]
            # the attributes before intent take a column of their own in format_table
            self.cell1 = typ + ','
            self.before = ', '.join(alist[:k]) + ',' if k else None
            self.cell2 = ', '.join(alist[k:])
        elif not alist and typ.lower().startswith('procedure'):
            self.kind = 'D'
            self.cell1, self.cell2 = typ, None
        elif alist:
            self.kind = 'A'
            self.cell1, self.cell2 = typ + ',', ', '.join(alist)
        else:
            self.kind = 'P'
            self.cell1, self.cell2 = typ, None


def parse_decl(lines, first, last, component):
    code, comment = split_comment(lines[first].rstrip('\r'))
    probe = blank_strings(code).strip().lower()
    cont = last > first
    if not (TYPE_START.match(probe) or re.match(r'^procedure\s*\(', probe)):
        return None
    pos = depth0(code, '::')
    if pos < 0:
        return None
    spec = split_depth0(code[:pos], ',')
    typ = spec[0].strip()
    alist = [s.strip() for s in spec[1:]]
    entity = code[pos + 2:].strip()
    if cont and comment:
        return None
    indent = code[:len(code) - len(code.lstrip())]
    if '\t' in indent or ';' in blank_strings(code):
        return None
    return Decl(first, last, indent, typ, alist, entity, comment, component)


def split_init(entity):
    """(name, op, value) of a single-entity initializer, else None."""
    if depth0(entity, ',') >= 0:
        return None
    pos = depth0(entity, '=')
    if pos < 0:
        return None
    op = '=>' if entity.startswith('=>', pos) else '='
    name, value = entity[:pos].strip(), entity[pos + len(op):].strip()
    if not name or not value:
        return None
    return name, op, value


def first_init_width(entity):
    """the width a declaration of several entities gives its first name before = or =>, as typed; 0 without one."""
    comma = depth0(entity, ',')
    if comma < 0:
        return 0
    pos = depth0(entity[:comma], '=')
    if pos <= 0:
        return 0
    return pos - 1 if entity[pos - 1] == ' ' else pos


def format_table(table):
    """new text of the first physical line of each declaration of one table."""
    # dummies: the types of the rows with attributes before intent share a column, then those attributes
    before = [d for d in table if d.before]
    bw = max([len(d.cell1) for d in before] or [0])
    cell1 = [d.cell1.ljust(bw) + ' ' + d.before if d.before else d.cell1 for d in table]
    with2 = [c for d, c in zip(table, cell1) if d.cell2 is not None]
    tw = max([len(c) for c in with2] or [0])
    aw = max([len(d.cell2) for d in table if d.cell2 is not None] or [0])
    col = max([tw + 1 + aw if with2 else 0] + [len(c) for d, c in zip(table, cell1) if d.cell2 is None])
    single = [d.first == d.last for d in table]
    inits = [split_init(d.entity) if one else None for d, one in zip(table, single)]
    several = [first_init_width(d.entity) if one else 0 for d, one in zip(table, single)]
    widths = init_widths(inits, several)
    code = []
    for d, c1, ini, nw in zip(table, cell1, inits, widths):
        if d.cell2 is not None:
            lead = c1.ljust(tw) + ' ' + d.cell2.ljust(col - tw - 1)
        else:
            lead = c1.ljust(col)
        body = ini[0].ljust(nw) + ' ' + ini[1] + ' ' + ini[2] if ini else d.entity
        code.append(d.indent + lead + ' :: ' + body)
    return code


def init_widths(inits, several):
    """the width each row's name is padded to before its = or =>: adjacent single-entity initializers share one;
    a declaration of several entities keeps its text and ends the group. A single-entity initializer alone
    between two declarations of several entities takes the column their first = share (several: the width each
    row gives its first name, as typed) when its name fits there."""
    out = [0] * len(inits)
    k = 0
    while k < len(inits):
        j = k
        while j < len(inits) and inits[j]:
            j += 1
        nw = max([len(x[0]) for x in inits[k:j]] or [0])
        if j - k == 1 and 0 < k < len(inits) - 1 and several[k - 1] == several[k + 1]:
            nw = max(nw, several[k - 1])
        out[k:j] = [nw] * (j - k)
        k = j + 1
    return out


NEVER = 10 ** 9
COMMENT_BREAK = 96
COMMENT_ALONE = 48
COMMENT_SPREAD = 12


def comment_columns(rows):
    """the column each row's code is padded to before its trailing comment. The commented rows of a run split
    into groups of neighbours that share a column; a row more than COMMENT_SPREAD longer than its group's column
    may keep its own. Of all such layouts the cheapest is taken: a space of padding costs 1, a row that keeps
    its own column COMMENT_ALONE, a group COMMENT_BREAK. Equal costs take the longer last group and the nearer
    column."""
    out = [n for n, _ in rows]
    idx = [k for k, (_, commented) in enumerate(rows) if commented]
    w = [rows[k][0] for k in idx]
    n = len(w)
    best = [0] + [None] * n
    choice = [None] * (n + 1)
    for i in range(n):
        cols = sorted(set(w[i:]))
        cost = [0] * len(cols)
        base = best[i] + COMMENT_BREAK
        for j in range(i, n):
            wj = w[j]
            cost = [x + (c - wj if c >= wj else COMMENT_ALONE if wj - c > COMMENT_SPREAD else NEVER)
                    for x, c in zip(cost, cols)]
            low = min(cost)
            if best[j + 1] is None or base + low < best[j + 1]:
                best[j + 1] = base + low
                choice[j + 1] = (i, cols[cost.index(low)])
    j = n
    while j > 0:
        i, col = choice[j]
        for t in range(i, j):
            if w[t] <= col:
                out[idx[t]] = col
        j = i
    return out


def align_imports(lines, statements, protected):
    """Align only: across adjacent imports at the same indentation."""
    def import_row(first):
        match = USE_ONLY.match(lines[first]) if first not in protected else None
        return match.groups() if match else None

    rows = ((first, import_row(first)) for first, _ in statements)
    for indent, group in groupby(rows, key=lambda row: row[1][0] if row[1] else None):
        if indent is None:
            continue
        imports = list(group)
        width = max(len(row[1]) for _, row in imports)
        for first, (_, module, only, names) in imports:
            lines[first] = indent + module.ljust(width) + ' ' + only + ':' + names


def space_trailing_comments(lines, protected):
    """Separate an inline Fortran comment from the code, tracking continued character literals."""
    quote = None
    for i, line in enumerate(lines):
        body = line.lstrip(' \t')
        if i in protected or not body.strip() or body.startswith('!'):
            continue
        if quote is None and '!' not in line and '&' not in line:
            continue
        pos, quote = comment_start(line, quote)
        code = line[:pos].rstrip(' \t')
        if pos < len(line):
            lines[i] = code + ' ' + line[pos:]
        if not code.rstrip().endswith('&'):
            quote = None


def single_blank_lines(lines):
    """the lines with each run of blank lines before a line of text cut to one."""
    out, pending = [], []
    for line in lines:
        if not line.strip():
            pending.append(line)
            continue
        out.extend(pending[:1])
        del pending[:]
        out.append(line)
    return out + pending


def shift_hanging_lines(lines, d, delta):
    """Move the continuation lines of declaration d that hang under its entities by delta columns, the distance
    its :: moved. A line at the plain continuation indent stays, and so does one inside a character literal."""
    if not delta:
        return
    plain = len(d.indent) + 4
    _, quote = comment_start(lines[d.first])
    for i in range(d.first + 1, d.last + 1):
        line = lines[i]
        body = line.lstrip(' ')
        literal = quote is not None
        if body.strip() and not body.startswith('!') and not body.startswith('#'):
            _, quote = comment_start(body, quote)
        margin = len(line) - len(body)
        if literal or not body.strip() or body.startswith('#') or margin <= plain:
            continue
        lines[i] = ' ' * max(plain, margin + delta) + body


def reformat(text):
    lines = single_blank_lines(text.split('\n'))
    protected = preprocessor_lines(lines)
    space_trailing_comments(lines, protected)
    stmts = statement_ranges(lines)
    align_imports(lines, stmts, protected)
    stack, cur, skipped = [], [], set()

    def close():
        for _, group in groupby(cur, key=lambda d: d.kind):
            table = list(group)
            code = format_table(table)
            pad = comment_columns([(len(c), bool(d.comment) and d.first == d.last) for d, c in zip(table, code)])
            for d, line, col in zip(table, code, pad):
                old = lines[d.first]
                if d.last > d.first:
                    shift_hanging_lines(lines, d, line.index(' :: ') - depth0(split_comment(old)[0], '::') + 1)
                if d.comment:
                    line = line.ljust(col) + ' ' + d.comment
                lines[d.first] = line + ('\r' if old.endswith('\r') else '')
        cur.clear()

    for first, last in stmts:
        raw = lines[first]
        code, _ = split_comment(raw)
        word = _FIRST_WORD.match(code)
        word = word.group(1).lower() if word else ''
        if first in protected or (word not in SCOPE_WORDS and not (word == 'end' and _END_SCOPE.match(code))):
            if stack and stack[-1] in ('type', 'module') and raw.lstrip().startswith('!') and first not in protected:
                skipped.add(first)
                continue
            close()
            continue
        probe = ' '.join(blank_strings(lines[k]).split('!')[0].strip().rstrip('&').strip()
                         for k in range(first, last + 1)).lower() if code.strip() else ''
        if not probe or code.lstrip().startswith('#'):
            close()
            continue
        top = stack[-1] if stack else None
        d = None
        if top in ('proc', 'type', 'module'):
            d = parse_decl(lines, first, last, component=(top == 'type'))
        if d is not None:
            prev = cur[-1].last + 1 if cur else first
            while prev in skipped:
                prev += 1
            if cur and (prev != first or cur[-1].indent != d.indent):
                close()
            cur.append(d)
            continue
        close()
        if UNIT_END.match(probe) and top == 'module':
            stack.pop()
        elif UNIT_START.match(probe) and not probe.startswith('program'):
            stack.append('module')
        elif re.match(r'^(abstract\s+)?interface\b', probe):
            stack.append('iface')
        elif re.match(r'^end\s*interface\b', probe):
            if top == 'iface':
                stack.pop()
        elif top not in ('type', 'typeb') and TYPE_DEF.match(probe):
            stack.append('type')
        elif re.match(r'^end\s*type\b', probe):
            if top in ('type', 'typeb'):
                stack.pop()
        elif top in ('type', 'typeb'):
            if top == 'type' and re.match(r'^contains\b', probe):
                stack[-1] = 'typeb'
        elif PROC_END.match(probe):
            if top == 'proc':
                stack.pop()
        elif re.match(r'^program\s+\w+', probe):
            stack.append('proc')
        elif top != 'iface' and re.match(r'^module\s+procedure\s+\w+\s*$', probe):
            stack.append('proc')
        elif '::' not in probe and not probe.startswith(NOT_PROC) and PROC_START.search(probe):
            stack.append('proc')
    close()
    return '\n'.join(lines)


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='report differences without writing')
    parser.add_argument('--quiet', action='store_true', help='omit individual file names')
    parser.add_argument('--indent', action='store_true', help='also apply structural indentation using findent')
    parser.add_argument('files', nargs='*')
    options = parser.parse_args(argv)
    files = options.files
    if not files:
        from house.check import Context
        files = [os.path.join(repo_root(), f) for f in Context(repo_root()).sources()]
    changed = 0
    for f in files:
        with open(f, encoding='utf-8', errors='surrogateescape', newline='') as fh:
            old = fh.read()
        try:
            new = reformat(indent_source(old) if options.indent else old)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            sys.stderr.write('%s: %s\n' % (f, error))
            return 2
        if new == old:
            continue
        old_lines, new_lines = single_blank_lines(old.split('\n')), new.split('\n')
        # In a continued literal, spaces after the leading & are significant.
        # Compare those lines verbatim after allowing the verified comment gap.
        space_trailing_comments(old_lines, preprocessor_lines(old_lines))
        if len(new_lines) != len(old_lines) or any(
                (a.lstrip().startswith('&') and a.lstrip() != b.lstrip()) or tokens(a) != tokens(b)
                for a, b in zip(old_lines, new_lines) if a != b):
            sys.stderr.write('refused (source tokens, comments or declaration order changed): %s\n' % f)
            return 2
        changed += 1
        if not options.quiet:
            print(f)
        if not options.check:
            with open(f, 'w', encoding='utf-8', errors='surrogateescape', newline='') as fh:
                fh.write(new)
    if options.check and changed:
        sys.stderr.write('%d file(s) need `scripts/house/align_fortran_decls.py`\n' % changed)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
