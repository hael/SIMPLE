#!/usr/bin/env python3
"""Align the declaration blocks of Fortran procedures: the SIMPLE style rule.

Rule (skill simple-fortran-style): in a procedure, program or interface body, each
run of adjacent declaration lines at one indent is a table. A run whose lines all
carry attributes is  type, | attributes | ::  with each column padded to its widest
cell; a run of lines without attributes is  type | ::  padded to the widest type.
A line of the other kind starts a new run, so do a blank line, a comment, a
preprocessor line or any statement. After `::`, single-entity initializers align
their `=`/`=>` within the run and trailing comments align one space after the
widest code line that has one. Continued declarations keep their continuation
lines. Derived-type components, module variables, type-bound bindings and
procedure-pointer declarations are not touched.

Usage: align_fortran_decls.py [--check] [--quiet] [file ...]
  no file: every tracked .f90 outside src/extlibs
  --check: change nothing, list the files that differ, exit 1 if any
Only whitespace is ever changed; a rewrite that changes anything else is refused.
Standard library only (Python >= 3.7).
"""
import re
import subprocess
import sys

TYPE_START = re.compile(r'^(integer|real|logical|complex|character|double\s+precision|type\s*\(|class\s*\()')
PROC_START = re.compile(r'(?:^|\s)(?:subroutine|function)\s+\w+\s*(?:\(|$|result|bind)')
PROC_END = re.compile(r'^end\s*(?:subroutine|function|program|procedure)\b')
NOT_PROC = ('end', 'call', 'use', 'procedure', 'generic', 'final', 'private', 'public')


def split_comment(line):
    """(code, comment) of one physical line; comment starts at the first `!` outside a string."""
    quote = None
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = None
        elif ch in '\'"':
            quote = ch
        elif ch == '!':
            return line[:i], line[i:]
    return line, ''


def blank_strings(code):
    """code with the interior of string literals blanked, for pattern tests."""
    out, quote = [], None
    for ch in code:
        if quote:
            out.append(' ' if ch != quote else ch)
            if ch == quote:
                quote = None
        else:
            out.append(ch)
            if ch in '\'"':
                quote = ch
    return ''.join(out)


def depth0(text, sep):
    """index of the first `sep` at bracket depth 0 outside strings, or -1."""
    depth, quote, i = 0, None, 0
    while i < len(text):
        ch = text[i]
        if quote:
            if ch == quote:
                quote = None
        elif ch in '\'"':
            quote = ch
        elif ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif depth == 0 and text.startswith(sep, i):
            return i
        i += 1
    return -1


def split_depth0(text, sep):
    parts, depth, quote, cur = [], 0, None, []
    for ch in text:
        if quote:
            cur.append(ch)
            if ch == quote:
                quote = None
        elif ch in '\'"':
            quote = ch
            cur.append(ch)
        elif ch in '([':
            depth += 1
            cur.append(ch)
        elif ch in ')]':
            depth -= 1
            cur.append(ch)
        elif ch == sep and depth == 0:
            parts.append(''.join(cur))
            cur = []
        else:
            cur.append(ch)
    parts.append(''.join(cur))
    return parts


def statements(lines):
    """[(first, last)] of the logical statements; a line outside a statement is its own."""
    out, i, n = [], 0, len(lines)
    while i < n:
        j = i
        text = lines[i].strip()
        if text and not text.startswith('!') and not text.startswith('#'):
            while split_comment(lines[j])[0].rstrip().endswith('&') and j + 1 < n:
                j += 1
        out.append((i, j))
        i = j + 1
    return out


class Decl(object):
    def __init__(self, first, last, indent, typ, attrs, entity, comment, cont):
        self.first, self.last, self.indent = first, last, indent
        self.typ, self.attrs, self.entity, self.comment, self.cont = typ, attrs, entity, comment, cont


def parse_decl(lines, first, last):
    code, comment = split_comment(lines[first])
    probe = blank_strings(code).strip().lower()
    cont = last > first
    if not TYPE_START.match(probe):
        return None
    pos = depth0(code, '::')
    if pos < 0:
        return None
    spec = split_depth0(code[:pos], ',')
    typ = spec[0].strip()
    attrs = ', '.join(s.strip() for s in spec[1:])
    entity = code[pos + 2:].strip()
    if re.match(r'^(procedure)\b', probe):
        return None
    if cont and comment:
        return None
    indent = code[:len(code) - len(code.lstrip())]
    if '\t' in indent or ';' in blank_strings(code):
        return None
    return Decl(first, last, indent, typ, attrs, entity, comment, cont)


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


def format_run(run):
    """new text of the first physical line of each declaration of a run."""
    attributed = bool(run[0].attrs)
    tw = max(len(d.typ) + (1 if attributed else 0) for d in run)
    aw = max(len(d.attrs) for d in run)
    inits = [split_init(d.entity) if not d.cont else None for d in run]
    nw = max([len(x[0]) for x in inits if x] or [0])
    lead = []
    for d in run:
        if attributed:
            text = (d.typ + ',').ljust(tw) + ' ' + d.attrs.ljust(aw) + ' :: '
        else:
            text = d.typ.ljust(tw) + ' :: '
        lead.append(d.indent + text)
    body = []
    for d, ini in zip(run, inits):
        body.append(ini[0].ljust(nw) + ' ' + ini[1] + ' ' + ini[2] if ini else d.entity)
    code = [a + b for a, b in zip(lead, body)]
    ccol = max([len(c) for c, d in zip(code, run) if d.comment and not d.cont] or [0]) + 1
    out = []
    for c, d in zip(code, run):
        if d.comment:
            out.append(c.ljust(ccol) + d.comment)
        else:
            out.append(c)
    return out


def reformat(text):
    lines = text.split('\n')
    stmts = statements(lines)
    stack, runs, cur = [], [], []

    def close():
        if cur:
            runs.append(list(cur))
            del cur[:]

    for first, last in stmts:
        raw = lines[first]
        code, _ = split_comment(raw)
        probe = ' '.join(blank_strings(lines[k]).split('!')[0].strip().rstrip('&').strip()
                         for k in range(first, last + 1)).lower() if code.strip() else ''
        if not probe or code.lstrip().startswith('#'):
            close()
            continue
        top = stack[-1] if stack else None
        d = None
        if top == 'proc':
            d = parse_decl(lines, first, last)
        if d is not None:
            kind = bool(d.attrs)
            if cur and (cur[-1].last + 1 != first or cur[-1].indent != d.indent or bool(cur[-1].attrs) != kind):
                close()
            cur.append(d)
            continue
        close()
        if re.match(r'^(abstract\s+)?interface\b', probe):
            stack.append('iface')
        elif re.match(r'^end\s*interface\b', probe):
            if top == 'iface':
                stack.pop()
        elif top != 'type' and re.match(r'^type\b', probe) and not re.match(r'^type\s*\(', probe) \
                and not re.match(r'^type\s+is\b', probe):
            stack.append('type')
        elif re.match(r'^end\s*type\b', probe):
            if top == 'type':
                stack.pop()
        elif top == 'type':
            pass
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
    for run in runs:
        for d, new in zip(run, format_run(run)):
            lines[d.first] = new
    return '\n'.join(lines)


def tracked_files():
    names = subprocess.check_output(['git', 'ls-files', '*.f90']).decode().split('\n')
    return [f for f in names if f and not f.startswith('src/extlibs/')]


def main(argv):
    check = '--check' in argv
    quiet = '--quiet' in argv
    files = [a for a in argv if not a.startswith('--')] or tracked_files()
    changed = 0
    for f in files:
        with open(f, encoding='utf-8', errors='surrogateescape', newline='') as fh:
            old = fh.read()
        new = reformat(old)
        if new == old:
            continue
        if re.sub(r'\s+', '', new) != re.sub(r'\s+', '', old):
            sys.stderr.write('refused (non-whitespace change): %s\n' % f)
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
