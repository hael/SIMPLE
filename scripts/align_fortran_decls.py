#!/usr/bin/env python3
"""Align the declaration blocks of Fortran procedures: the SIMPLE style rule.

Rule (skill simple-fortran-style). In a procedure, program or interface body a
section is a run of adjacent declaration lines at one indent (a blank line, a
comment, a preprocessor line or any other statement ends it). A section is
ordered dummies, then locals with attributes, then plain locals, each kept in
its original order, and every group is a table:
  dummies           type[, other attributes], | intent(...) | ::   (a procedure
                    dummy sits in the table with no intent cell)
  attributed locals type, | attributes | ::
  plain locals      type | ::
Columns are padded to their widest cell. After `::`, single-entity initializers
align their `=`/`=>` within the table and trailing comments align one space
after the widest code line that has one. A continued declaration (`&`) moves
and aligns by its first line and keeps its continuation lines. A section is left
in its order when a reordering would put a name before the declaration it uses.
Derived-type components (before `contains`) are one table per run of adjacent
lines, as `type[, attributes] | ::`, never reordered. Module variables and
type-bound bindings are not touched.

Usage: align_fortran_decls.py [--check] [--quiet] [file ...]
  no file: every tracked .f90 outside src/extlibs
  --check: change nothing, list the files that differ, exit 1 if any
Only whitespace and the order of declaration lines change; a rewrite that changes
anything else is refused. Standard library only (Python >= 3.7).
"""
import re
import sys

from fsrc import (blank_strings, depth0, repo_root, split_comment, split_depth0, statement_ranges,
                  tracked_fortran_files)

TYPE_START = re.compile(r'^(integer|real|logical|complex|character|double\s+precision|type\s*\(|class\s*\()')
PROC_START = re.compile(r'(?:^|\s)(?:subroutine|function)\s+\w+\s*(?:\(|$|result|bind)')
PROC_END = re.compile(r'^end\s*(?:subroutine|function|program|procedure)\b')
_FIRST_WORD = re.compile(r'\s*([A-Za-z_]+)')
_END_SCOPE = re.compile(r'\s*end\s*(?:interface|type|subroutine|function|program|procedure)\b', re.I)
# the first words of a statement that declares, opens or closes a scope; any other statement only ends a section
SCOPE_WORDS = frozenset(['abstract', 'interface', 'type', 'contains', 'program', 'module', 'subroutine', 'function',
                         'pure', 'elemental', 'recursive', 'impure', 'non_recursive', 'integer', 'real', 'logical',
                         'complex', 'character', 'double', 'class', 'procedure', 'endinterface', 'endtype',
                         'endsubroutine', 'endfunction', 'endprogram', 'endprocedure'])
NOT_PROC = ('end', 'call', 'use', 'procedure', 'generic', 'final', 'private', 'public')


class Decl(object):
    def __init__(self, first, last, indent, typ, alist, entity, comment, cont):
        self.first, self.last, self.indent = first, last, indent
        self.typ, self.alist, self.entity, self.comment, self.cont = typ, alist, entity, comment, cont
        intent = [k for k, a in enumerate(alist) if a.lower().startswith('intent(')]
        if intent:
            self.kind = 'D'
            k = intent[0]
            self.cell1 = ', '.join([typ] + alist[:k]) + ','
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
        self.names, self.words = set(), set()
        self.scope = 'proc'


KIND_ORDER = {'D': 0, 'A': 1, 'P': 2}


def parse_decl(lines, first, last):
    code, comment = split_comment(lines[first])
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
    d = Decl(first, last, indent, typ, alist, entity, comment, cont)
    text = ' '.join(split_comment(lines[k])[0].strip().strip('&').strip() for k in range(first, last + 1))
    text = blank_strings(text)
    d.words = set(w.lower() for w in re.findall(r'[A-Za-z_]\w*', text))
    tail = text[depth0(text, '::') + 2:]
    for piece in split_depth0(tail, ','):
        m = re.match(r'\s*([A-Za-z_]\w*)', piece)
        if m:
            d.names.add(m.group(1).lower())
    return d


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


def format_table(table):
    """new text of the first physical line of each declaration of one table."""
    with2 = [d for d in table if d.cell2 is not None]
    tw = max([len(d.cell1) for d in with2] or [0])
    aw = max([len(d.cell2) for d in with2] or [0])
    col = max([tw + 1 + aw if with2 else 0] + [len(d.cell1) for d in table if d.cell2 is None])
    inits = [split_init(d.entity) if not d.cont else None for d in table]
    nw = max([len(x[0]) for x in inits if x] or [0])
    code = []
    for d, ini in zip(table, inits):
        if d.cell2 is not None:
            lead = d.cell1.ljust(tw) + ' ' + d.cell2.ljust(col - tw - 1)
        else:
            lead = d.cell1.ljust(col)
        body = ini[0].ljust(nw) + ' ' + ini[1] + ' ' + ini[2] if ini else d.entity
        code.append(d.indent + lead + ' :: ' + body)
    ccol = max([len(c) for c, d in zip(code, table) if d.comment and not d.cont] or [0]) + 1
    return [c.ljust(ccol) + d.comment if d.comment else c for c, d in zip(code, table)]


def reorder(section):
    """the section with dummies, attributed locals, plain locals; unchanged if a name would precede its declaration."""
    new = sorted(section, key=lambda d: KIND_ORDER[d.kind])
    if new == section:
        return section
    pos = {id(d): k for k, d in enumerate(new)}
    for i, d in enumerate(section):
        for e in section[:i]:
            if (d.words & e.names) and pos[id(e)] > pos[id(d)]:
                return section
    return new


def reformat(text):
    lines = text.split('\n')
    stmts = statement_ranges(lines)
    stack, sections, cur = [], [], []

    def close():
        if cur:
            sections.append(list(cur))
            del cur[:]

    for first, last in stmts:
        raw = lines[first]
        code, _ = split_comment(raw)
        word = _FIRST_WORD.match(code)
        word = word.group(1).lower() if word else ''
        if code.lstrip().startswith('#') or (word not in SCOPE_WORDS and not (word == 'end' and _END_SCOPE.match(code))):
            close()
            continue
        probe = ' '.join(blank_strings(lines[k]).split('!')[0].strip().rstrip('&').strip()
                         for k in range(first, last + 1)).lower() if code.strip() else ''
        if not probe or code.lstrip().startswith('#'):
            close()
            continue
        top = stack[-1] if stack else None
        d = None
        if top in ('proc', 'type'):
            d = parse_decl(lines, first, last)
        if d is not None:
            if cur and (cur[-1].last + 1 != first or cur[-1].indent != d.indent or cur[-1].scope != top):
                close()
            d.scope = top
            cur.append(d)
            continue
        close()
        if re.match(r'^(abstract\s+)?interface\b', probe):
            stack.append('iface')
        elif re.match(r'^end\s*interface\b', probe):
            if top == 'iface':
                stack.pop()
        elif top not in ('type', 'typeb') and re.match(r'^type\b', probe) and not re.match(r'^type\s*\(', probe) \
                and not re.match(r'^type\s+is\b', probe):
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
    for section in sections:
        if section[0].scope == 'type':
            for d in section:
                d.kind, d.cell1, d.cell2 = 'P', ', '.join([d.typ] + d.alist), None
            ordered = section
        else:
            ordered = reorder(section)
        tables, prev = [], None
        for d in ordered:
            if prev is None or d.kind != prev:
                tables.append([])
            tables[-1].append(d)
            prev = d.kind
        blocks = []
        for table in tables:
            for d, new in zip(table, format_table(table)):
                blocks.append([new] + lines[d.first + 1:d.last + 1])
        start = section[0].first
        lines[start:section[-1].last + 1] = [ln for b in blocks for ln in b]
    return '\n'.join(lines)


def main(argv):
    check = '--check' in argv
    quiet = '--quiet' in argv
    files = [a for a in argv if not a.startswith('--')] or tracked_fortran_files(repo_root())
    changed = 0
    for f in files:
        with open(f, encoding='utf-8', errors='surrogateescape', newline='') as fh:
            old = fh.read()
        new = reformat(old)
        if new == old:
            continue
        if sorted(re.sub(r'\s+', '', x) for x in new.split('\n')) != sorted(re.sub(r'\s+', '', x) for x in old.split('\n')):
            sys.stderr.write('refused (more than whitespace and declaration order changed): %s\n' % f)
            return 2
        changed += 1
        if not quiet:
            print(f)
        if not check:
            with open(f, 'w', encoding='utf-8', errors='surrogateescape', newline='') as fh:
                fh.write(new)
    if check and changed:
        sys.stderr.write('%d file(s) need `scripts/align_fortran_decls.py`\n' % changed)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
