"""submodule_linkage -- a submodule calls no private procedure whose body is in its module.

gfortran before 16 gives a private module procedure internal linkage, so a submodule (another object
file), production code or tester, that calls one by name compiles and then fails to link: on the Linux
builds, not on a macOS build with gfortran 16. That holds for a plain procedure and, with gfortran 15 on
Linux, for a separate module procedure whose body is in the module too. Private type-bound procedures
(also called by name: they are bound), private constants and variables, and separate module procedures
whose bodies are in a submodule link. A procedure a submodule calls is its own, public, bound to a type,
or a separate module procedure with its body in a submodule.
"""

import re

from house.fsrc import strip_comment

NAME = "submodule_linkage"
SUMMARY = "a submodule calls no private procedure whose body is in its module"
KEYWORDS = {"write", "read", "open", "close", "print", "inquire", "flush", "rewind", "backspace", "format"}
# prefixes in any order: pure, elemental, recursive, impure, a type (real(dp), type(x)), module
PROC_RE = re.compile(r"\s*(?:(?:pure|elemental|recursive|impure|non_recursive|integer|real|logical|complex|character"
                     r"|double\s+precision|type\s*\(\w+\)|class\s*\(\w+\))(?:\s*\([^)]*\))?\s+)*"
                     r"(module\s+)?(?:(?:pure|elemental|recursive|impure)\s+)*(subroutine|function)\s+(\w+)")


def code_lines(text):
    """lower-case source lines without strings and comments"""
    return [strip_comment(re.sub(r"'[^']*'|\"[^\"]*\"", "''", line)).rstrip().lower() for line in text.split('\n')]


def module_contains(lines):
    """index of the module-level contains (not a type's), or None"""
    depth = 0
    for i, l in enumerate(lines):
        if re.match(r"\s*type\s*(,[^:]*)?::|\s*type\s+\w+\s*$", l):
            depth += 1
        elif re.match(r"\s*end\s*type\b", l):
            depth -= 1
        elif depth == 0 and re.match(r"\s*contains\s*$", l):
            return i
    return None


def private_procedures(lines):
    """the private procedures whose bodies are in the module: plain ones and separate module procedures"""
    ic = module_contains(lines)
    if ic is None:
        return set()
    spec = lines[:ic]
    if not any(l.strip() == "private" for l in spec):
        return set()
    public, bound = set(), set()
    i = 0
    while i < ic:
        l = spec[i]
        m = re.match(r"\s*public\s*::(.*)", l)
        if m:
            text = m.group(1)
            while text.rstrip().endswith("&") and i + 1 < ic:
                i += 1
                text = text.rstrip()[:-1] + " " + spec[i]
            public |= {x.strip().strip("&").strip() for x in text.split(",") if x.strip().strip("&").strip()}
        m = re.match(r"\s*procedure\b[^:]*::(.*)", l)
        if m:
            bound |= {p.split("=>")[-1].strip() for p in m.group(1).split(",")}
        i += 1
    plain, depth = set(), 0
    for l in lines[ic + 1:]:
        if re.match(r"\s*end\s+(subroutine|function)\b", l):
            depth -= 1
            continue
        m = PROC_RE.match(l)
        if m and not re.match(r"\s*module\s+procedure\b", l):
            if depth == 0:
                plain.add(m.group(3))
            depth += 1
    return {n for n in plain if n not in public and n not in bound and n not in KEYWORDS}


def findings(sources):
    """['path:line calls name, ...'] over {path: text}"""
    lines = {rel: code_lines(sources[rel]) for rel in sources}
    modfile = {}
    for rel in lines:
        for l in lines[rel]:
            m = re.match(r"\s*module\s+(\w+)\s*$", l)
            if m and m.group(1) not in ("procedure", "subroutine", "function"):
                modfile[m.group(1)] = rel
    bad, private = [], {}
    for rel in sorted(lines):
        head = next((l for l in lines[rel] if re.match(r"\s*submodule\s*\(", l)), None)
        if head is None:
            continue
        host = re.match(r"\s*submodule\s*\(\s*(\w+)", head).group(1)
        if host not in modfile:
            continue
        if host not in private:
            private[host] = sorted(private_procedures(lines[modfile[host]]))
        for name in private[host]:
            call = re.compile(r"(?<![%\w])" + re.escape(name) + r"\s*\(|\bcall\s+" + re.escape(name) + r"\b")
            for n, l in enumerate(lines[rel], 1):
                if call.search(l) and not re.search(r"\b(subroutine|function)\s+" + re.escape(name) + r"\b", l):
                    bad.append("%s:%d calls %s, a private procedure with its body in %s" % (rel, n, name, host))
                    break
    return bad


HOST = """module host
private
public :: open_one, t
type :: t
contains
    procedure, private :: bound_one
end type t
interface
    module subroutine elsewhere()
    end subroutine elsewhere
end interface
contains
subroutine open_one()
end subroutine open_one
subroutine bound_one( self )
end subroutine bound_one
subroutine plain_one()
end subroutine plain_one
module subroutine separate_one()
end subroutine separate_one
end module host"""


def selftest():
    failed = 0
    for name, caught in (('plain_one', True), ('separate_one', True), ('open_one', False), ('bound_one', False),
                         ('elsewhere', False)):
        part = 'submodule (host) part\ncontains\nsubroutine s()\n    call %s()\nend subroutine s\nend submodule part' % name
        if bool(findings({'src/host.f90': HOST, 'src/part.f90': part})) != caught:
            print('submodule_linkage: its %s case is judged wrongly: %s' % ('planted' if caught else 'clean', name))
            failed += 1
    return failed


def run(ctx):
    if selftest():
        return 1
    bad = findings({rel: ctx.read(rel) for rel in ctx.sources()})
    for b in bad:
        print("submodule_linkage:", b)
    if bad:
        print("submodule_linkage: move each into the submodule that calls it, make it public, bind it to a type, or "
              "make it a separate module procedure with its body in a submodule (gfortran before 16 does not link it)")
        return 1
    return 0
