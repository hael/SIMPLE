#!/usr/bin/env python3
"""omp_allocatable -- no local type(T), allocatable scalar is named in an OpenMP parallel or task construct.

gfortran (14.4, 15.3 and 16.2 checked, 2026-12-08) gives every thread of the construct a copy of such a
variable, as if it were firstprivate: what the construct writes to it or to its components is lost after
it, with no message, and a variable that is only read is still copied whole. The same variable declared
class(T), allocatable is shared, as are an allocatable array, a local with target or save, a pointer, a
dummy argument, a module variable, a component reached through another variable, and a local that a
contained procedure names. simd alone copies nothing.

A site is a procedure body (without its contained procedures) that declares a type(T), allocatable scalar
with no target, save, pointer, dimension or intent, names it inside a parallel or task construct, and has
no contained procedure naming it. The fix is class(T), allocatable.

The detector's own plants (one affected procedure, the safe forms beside it) are checked on every run.
usage: scripts/simple_check.py omp_allocatable
exit status: 0 none found, 1 a site (or the detector misses its plants)
"""

import os
import re
import tempfile

NAME = "omp_allocatable"
SUMMARY = "no local type(T), allocatable scalar is named in an OpenMP parallel or task construct"

PROC_START = re.compile(r"^(?:(?:recursive|pure|elemental|impure|module|non_recursive)\s+)*"
                        r"(?:(?:integer|real|logical|complex|character|double\s+precision|type|class)\s*(?:\([^)]*\))?\s+)?"
                        r"(?:(?:recursive|pure|elemental|impure)\s+)*(subroutine|function)\s+(\w+)")
MODPROC = re.compile(r"^module\s+procedure\s+(\w+)\s*$")
PROGRAM = re.compile(r"^program\s+(\w+)")
PROC_END = re.compile(r"^end\s*(subroutine|function|procedure|program)\b")
DECL = re.compile(r"^(type|class)\s*\(\s*([\w%]+)\s*\)\s*((?:,[^:]*)?)::\s*(.*)$")
ANY_DECL = re.compile(r"^[^!]*::\s*(.*)$")
DO_START = re.compile(r"^(?:\w+\s*:\s*)?do\b")
DO_END = re.compile(r"^end\s*do\b")
REGION = re.compile(r"^(parallel|task\b|taskloop)")
LOOP_REGION = re.compile(r"^(parallel\s+do|taskloop)")
SHARED_ATTRS = ("dimension", "pointer", "intent", "target", "save", "codimension")


def statements(path):
    """(first line, lower-case statement, is an OpenMP directive), continuations joined, comments dropped"""
    out = []
    buf, start, omp = "", 0, False
    with open(path, errors="replace") as fh:
        for n, raw in enumerate(fh, 1):
            s = raw.strip()
            if s.startswith("#"):
                continue
            low = s.lower()
            is_omp = low.startswith("!$omp")
            if low.startswith("!") and not is_omp:
                continue
            if is_omp:
                body = s[5:].strip()
                if buf and omp:
                    buf += " " + body.lstrip("&").strip()
                else:
                    if buf:
                        out.append((start, buf.lower(), omp))
                    buf, start, omp = body, n, True
            else:
                code, quote = "", None
                for ch in raw.rstrip("\n"):
                    if quote:
                        code += ch
                        if ch == quote:
                            quote = None
                    elif ch in "\"'":
                        quote = ch
                        code += ch
                    elif ch == "!":
                        break
                    else:
                        code += ch
                s = code.strip()
                if not s:
                    continue
                if buf and not omp:
                    buf += " " + s.lstrip("&").strip()
                else:
                    if buf:
                        out.append((start, buf.lower(), omp))
                    buf, start, omp = s, n, False
            if buf.endswith("&"):
                buf = buf[:-1].rstrip()
                continue
            out.append((start, buf.lower(), omp))
            buf = ""
    if buf:
        out.append((start, buf.lower(), omp))
    return out


class Proc:
    def __init__(self, name, line, header, parent):
        self.name, self.line, self.header, self.parent = name, line, header, parent
        self.own = []        # the body's statements, without the contained procedures'
        self.children = []


def procedures(path):
    """every procedure of the file with its own statements and its contained procedures"""
    root = Proc("<file>", 0, "", None)
    cur, procs, iface = root, [], 0
    for n, t, omp in statements(path):
        if not omp:
            if re.match(r"^(abstract\s+)?interface\b", t):
                iface += 1
                continue
            if re.match(r"^end\s*interface\b", t):
                iface -= 1
                continue
            if iface > 0:
                continue
            m = None if t.startswith("end") else (PROC_START.match(t) or PROGRAM.match(t) or MODPROC.match(t))
            if m:
                p = Proc(m.group(m.lastindex), n, t, cur)
                cur.children.append(p)
                procs.append(p)
                cur = p
                continue
            if PROC_END.match(t) and cur.parent is not None:
                cur = cur.parent
                continue
        cur.own.append((n, t, omp))
    return procs


def split_entities(text):
    out, depth, cur = [], 0, ""
    for ch in text:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    return out


def in_constructs(own):
    """the indices of the statements inside a parallel or task construct"""
    inside, n = set(), len(own)
    for i in range(n):
        t, omp = own[i][1], own[i][2]
        if not omp or not REGION.match(t):
            continue
        j = i + 1
        if LOOP_REGION.match(t):
            # the loop that follows, or up to an explicit end directive
            depth, started = 0, False
            while j < n:
                tj, oj = own[j][1], own[j][2]
                if oj and re.match(r"^end\s+(parallel|taskloop)", tj):
                    break
                if not oj:
                    if DO_START.match(tj):
                        depth += 1
                        started = True
                    elif DO_END.match(tj):
                        depth -= 1
                    inside.add(j)
                    if started and depth == 0:
                        break
                j += 1
        else:
            word, depth = t.split()[0], 1
            while j < n:
                tj, oj = own[j][1], own[j][2]
                if oj and re.match(r"^end\s+" + word + r"\b", tj):
                    depth -= 1
                    if depth == 0:
                        break
                elif oj and re.match(r"^" + word + r"\b", tj) and not LOOP_REGION.match(tj):
                    depth += 1
                if not oj:
                    inside.add(j)
                j += 1
    return inside


def names_host_variable(child, pattern, name):
    """whether a contained procedure names the host's variable (not a dummy or a local of its own)"""
    args = re.search(r"\(([^)]*)\)", child.header)
    if args and name in [a.strip() for a in args.group(1).split(",")]:
        return False
    named = False
    for _, t, omp in child.own:
        if not pattern.search(t):
            continue
        d = None if omp else ANY_DECL.match(t)
        if d and name in [e.split("=")[0].split("(")[0].strip() for e in split_entities(d.group(1))]:
            return False
        named = True
    return named


def sites(path):
    found = []
    for p in procedures(path):
        decls = {}
        for n, t, omp in p.own:
            m = None if omp else DECL.match(t)
            if not m or m.group(1) != "type":
                continue
            attrs = m.group(3).replace(" ", "")
            if "allocatable" not in attrs or any(a in attrs for a in SHARED_ATTRS):
                continue
            for e in split_entities(m.group(4)):
                e = e.split("=")[0].strip()
                if "(" not in e and "[" not in e:
                    decls[e] = (m.group(2), n)
        if not decls:
            continue
        inside = in_constructs(p.own)
        for name, (tname, dline) in decls.items():
            pattern = re.compile(r"(?<![\w%])" + re.escape(name) + r"\b")
            uses = [p.own[i][0] for i in sorted(inside) if pattern.search(p.own[i][1])]
            if uses and not any(names_host_variable(c, pattern, name) for c in p.children):
                found.append((dline, p.name, tname, name, uses[0]))
    return found


def scan(root):
    found = []
    for sub in ("src", "production"):
        for dirpath, _, files in os.walk(os.path.join(root, sub)):
            for f in sorted(files):
                if f.lower().endswith(".f90"):
                    full = os.path.join(dirpath, f)
                    for dline, proc, tname, name, use in sites(full):
                        found.append((os.path.relpath(full, root), dline, proc, tname, name, use))
    return sorted(found)


PLANT = """module plant
type :: t
    integer :: a(8) = 0
end type t
contains
subroutine affected( n )
    integer, intent(in) :: n
    type(t), allocatable :: lost, &
        &task_lost, read_only
    integer :: i, s
    allocate(lost, task_lost, read_only)
    s = 0
    !$omp parallel do default(shared) private(i) &
    !$omp& reduction(+:s)
    do i = 1,n
        lost%a(i) = i
        s = s + read_only%a(1)
    end do
    !$omp end parallel do
    !$omp parallel
    !$omp single
    !$omp task
    task_lost%a(1) = 1
    !$omp end task
    !$omp end single
    !$omp end parallel
end subroutine affected
subroutine safe( n, dummy )
    integer, intent(in) :: n
    type(t), allocatable, intent(inout) :: dummy
    class(t), allocatable         :: poly
    type(t),  allocatable, target :: aimed
    type(t),  allocatable, save   :: kept
    type(t),  allocatable         :: many(:), hosted, outside, shadowed
    type(t)                       :: plain
    integer :: i
    allocate(poly, aimed, many(1), hosted, outside, shadowed)
    outside%a(1) = 1
    !$omp parallel do default(shared) private(i)
    do i = 1,n
        poly%a(i)    = i
        aimed%a(i)   = i
        kept%a(i)    = i
        many(1)%a(i) = i
        hosted%a(i)  = i
        plain%a(i)   = i
        dummy%a(i)   = i
    end do
    !$omp end parallel do
    !$omp simd
    do i = 1,n
        outside%a(i) = i
    end do
    call inner(n)
contains
    subroutine inner( m )
        integer, intent(in) :: m
        type(t) :: shadowed
        hosted%a(1)   = m
        shadowed%a(1) = m
    end subroutine inner
end subroutine safe
subroutine shadow( n )
    integer, intent(in) :: n
    type(t), allocatable :: shadowed
    integer :: i
    allocate(shadowed)
    !$omp parallel do private(i)
    do i = 1,n
        shadowed%a(i) = i
    end do
    !$omp end parallel do
contains
    subroutine inner( shadowed )
        integer, intent(inout) :: shadowed
        shadowed = shadowed + 1
    end subroutine inner
end subroutine shadow
end module plant
"""
PLANTED = [("affected", "lost"), ("affected", "read_only"), ("affected", "task_lost"), ("shadow", "shadowed")]


def detector_finds_its_plants():
    with tempfile.TemporaryDirectory(prefix="omp_allocatable_") as tmp:
        os.makedirs(os.path.join(tmp, "src"))
        with open(os.path.join(tmp, "src", "plant.f90"), "w") as fh:
            fh.write(PLANT)
        got = sorted((proc, name) for _, _, proc, _, name, _ in scan(tmp))
    if got != PLANTED:
        print("omp_allocatable: the detector finds %s in its plants, not %s" % (got, PLANTED))
        return False
    return True


def run(ctx):
    root = ctx.root
    if not detector_finds_its_plants():
        return 1
    found = scan(root)
    for rel, dline, proc, tname, name, use in found:
        print("omp_allocatable: %s:%d: %s: type(%s), allocatable :: %s is named in an OpenMP construct (line %d)"
              % (rel, dline, proc, tname, name, use))
    if found:
        print("omp_allocatable: gfortran gives each thread a copy of such a variable and loses what the "
              "construct writes to it; declare it class(T), allocatable")
        return 1
    return 0
