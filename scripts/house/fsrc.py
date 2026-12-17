"""fsrc.py -- the Fortran-source helpers the shared checks and the source tools of scripts/ use.

One place for what each script used to carry its own copy of: listing the sources, cutting
a comment off a line without being fooled by a `!` in a string, blanking strings for pattern
tests, scanning at bracket depth 0, joining continuation lines into statements, and finding
the module or submodule units of a file. Python 3.7, standard library only.
"""
import os
import re
import subprocess

EXTLIBS = os.path.join('src', 'extlibs')


def repo_root():
    return os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))


def read_text(path):
    with open(path, encoding='utf-8', errors='replace') as handle:
        return handle.read()


def fortran_files(root, dirs, skip_extlibs=True):
    """Sorted paths, relative to root, of the .f90 files under each of dirs."""
    found = []
    for rel_dir in dirs:
        for dirpath, dirnames, names in os.walk(os.path.join(root, rel_dir)):
            rel = os.path.relpath(dirpath, root)
            if skip_extlibs and (rel == EXTLIBS or rel.startswith(EXTLIBS + os.sep)):
                dirnames[:] = []
                continue
            found.extend(os.path.relpath(os.path.join(dirpath, n), root)
                         for n in names if n.lower().endswith('.f90'))
    return sorted(found)


def git_output(root, *args):
    """what git prints for the arguments in root, or None when it fails"""
    try:
        return subprocess.check_output(['git', '-C', root, '--no-optional-locks'] + list(args),
                                       stderr=subprocess.DEVNULL).decode('utf-8', 'replace')
    except (OSError, subprocess.CalledProcessError):
        return None


def tracked_fortran_files(root):
    """The .f90 files git tracks outside src/extlibs that are in the working tree (a file deleted there and not
    yet staged is still tracked); every .f90 under the source dirs outside git."""
    out = git_output(root, 'ls-files', '*.f90')
    if out is None:
        return fortran_files(root, ['src', 'production', 'scripts'])
    return [f for f in out.split('\n') if f and not f.startswith(EXTLIBS + os.sep) and os.path.isfile(os.path.join(root, f))]


def working_files(root):
    """The files of root that git tracks or would track. Where root is no checkout of its own (an exported archive,
    perhaps inside another repository, whose git would answer for itself) every file outside hidden folders and the build folders at its top."""
    top = git_output(root, 'rev-parse', '--show-toplevel')
    if top and os.path.samefile(top.strip(), root):
        out = git_output(root, 'ls-files', '--cached', '--others', '--exclude-standard') or ''
        return sorted({f for f in out.split('\n') if f and os.path.isfile(os.path.join(root, f))})
    found = []
    for d, dirs, names in os.walk(root):
        dirs[:] = [x for x in dirs if x == '.github' or not x.startswith('.') and x != '__pycache__'
                   and not (d == root and x.startswith('build'))]
        found += [os.path.relpath(os.path.join(d, n), root).replace(os.sep, '/') for n in names]
    return sorted(found)


def comment_start(line, quote=None):
    """End of code and open quote, including a character literal continued from the previous line."""
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = None
        elif ch in '\'"':
            quote = ch
        elif ch == '!':
            return i, None
    return len(line), quote


def split_comment(line):
    """(code, comment) of one physical line; the comment starts at the first `!` outside a string."""
    bang = line.find('!')
    if bang < 0:
        return line, ''
    if "'" in line or '"' in line:
        bang, _ = comment_start(line)
    return line[:bang], line[bang:]


def strip_comment(line):
    return split_comment(line)[0]


def strip_comments(text):
    """Source text without comments."""
    return '\n'.join(strip_comment(line) for line in text.split('\n'))


def blank_strings(code):
    """code with the interior of its string literals blanked, for pattern tests."""
    if "'" not in code and '"' not in code:
        return code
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
    """Index of the first `sep` at bracket depth 0 outside strings, or -1."""
    if sep not in text:
        return -1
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
    """text split at each single-character `sep` at bracket depth 0 outside strings."""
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


def statement_ranges(lines):
    """[(first, last)] physical line indices of the logical statements; any other line is its own."""
    out, i, n = [], 0, len(lines)
    while i < n:
        j = i
        text = lines[i].strip()
        if text and not text.startswith('!') and not text.startswith('#'):
            quote = None
            while '&' in lines[j] and j + 1 < n:
                end, quote = comment_start(lines[j], quote)
                if not lines[j][:end].rstrip().endswith('&'):
                    break
                j += 1
                # Blank and comment lines may intervene in a continued statement.
                while j + 1 < n and (not lines[j].strip() or lines[j].lstrip().startswith('!')):
                    j += 1
        out.append((i, j))
        i = j + 1
    return out


def fortran_statements(lines):
    """Comment-free logical statements, free-form continuations joined."""
    pending = ''
    for line in lines:
        code = strip_comment(line).strip()
        if not code:
            continue
        if pending and code.startswith('&'):
            code = code[1:].lstrip()
        pending = '{} {}'.format(pending, code).strip()
        if pending.endswith('&'):
            pending = pending[:-1].rstrip()
            continue
        yield pending
        pending = ''
    if pending:
        yield pending


_MODULE = re.compile(r'^\s*module\s+(?!procedure\b|subroutine\b|function\b)(\w+)', re.I)
_SUBMODULE = re.compile(r'^\s*submodule\s*\(\s*(\w*)[^)]*\)?\s*(\w*)', re.I)
_END_MODULE = re.compile(r'^\s*end\s+(?:sub)?module\b', re.I)


def source_units(lines):
    """[(name, parent, body_lines)] of the module and submodule units of a file (parent is None for a module)."""
    units, owner, body = [], None, []
    for line in lines:
        code = strip_comment(line)
        if owner is None:
            match = _SUBMODULE.match(code)
            if match:
                owner = (match.group(2).lower(), match.group(1).lower())
            else:
                match = _MODULE.match(code)
                if not match:
                    continue
                owner = (match.group(1).lower(), None)
            body = [line]
        else:
            body.append(line)
        if owner is not None and _END_MODULE.match(code):
            units.append((owner[0], owner[1], body))
            owner, body = None, []
    if owner is not None:
        units.append((owner[0], owner[1], body))
    return units
