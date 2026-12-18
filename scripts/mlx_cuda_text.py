#!/usr/bin/env python3
"""The CUDA texts of SIMPLE's custom kernels, checked on a machine without a CUDA toolkit.

  mlx_cuda_text.py list                 every kernel found in the device sources, with its buffers
  mlx_cuda_text.py emit DIR             each kernel's CUDA text wrapped as MLX wraps it, DIR/<kernel>.cu
  mlx_cuda_text.py check [--plant]      clang's CUDA front end on every wrapped text
  mlx_cuda_text.py run [--plant]        the unit cases on the host: the CUDA text against the Metal text
  options: --root REPO  --clang PATH  --cxx PATH  --keep DIR

The texts are read from the Fortran sources of the device folders (src/main/*/mlx, and the node's look): the
character constants are evaluated, with the functions that join them. A kernel's inputs are float32 unless
INPUT_DTYPES says otherwise; its outputs are as its spec gives them.

check compiles nothing for a device: it parses and type-checks each text as CUDA C++ against the declarations of
mlx_cuda_shim.cpp. run compiles the same text as C++ against the shim's host form and runs it one thread at a time
over whole blocks, every buffer index checked, then runs the kernel's Metal text the same way on the same inputs
and compares the outputs. With --plant each adds a kernel with an error (an undeclared name; a missing guard of
the index) and passes only if that kernel fails.

Python 3.7, standard library only.
"""
import math
import os
import re
import struct
import subprocess
import sys
import tempfile

DEVICE_GLOBS = ('src/main/mlx', 'src/main/pftc/mlx', 'src/main/image/mlx', 'src/main/volume/mlx')
SHARED_DIR = 'src/main/mlx/mlx'
CUDA_TYPES = {'float32': 'float', 'int32': 'int32_t', 'uint32': 'uint32_t', 'complex64': 'complex64_t',
              'int64': 'int64_t', 'bool': 'bool'}
STRUCT_CODES = {'float32': 'f', 'int32': 'i', 'uint32': 'I'}
SPEC_FIELDS = ('name', 'source', 'cuda_source', 'header', 'input_names', 'output_names', 'output_dtypes',
               'template_int_names')
# the inputs that are not float32, by kernel
INPUT_DTYPES = {
    'simple_view_solve': {'idx': 'int32'},
}
# and by name in the kernels of a family
FAMILY_INT_INPUTS = {'simple_match_': ('dims', 'kmin', 'koff', 'map', 'ord', 'part', 'blk', 'gs', 'lst', 'sel'),
                     'simple_prep_': ('dims',), 'simple_rec_': ('dims', 'bl', 'look', 'lat')}


def input_dtype(kernel, name):
    for prefix, names in FAMILY_INT_INPUTS.items():
        if kernel.startswith(prefix) and name in names:
            return 'int32'
    return INPUT_DTYPES.get(kernel, {}).get(name, 'float32')


def fail(msg):
    sys.stderr.write('mlx_cuda_text: %s\n' % msg)
    sys.exit(2)


# ----- the Fortran side: statements, constants, functions, kernel specs

def statements(text):
    """Fortran statements with continuations joined and comments dropped; strings are kept whole."""
    out, cur = [], ''
    for raw in text.splitlines():
        line, i, quote = '', 0, None
        while i < len(raw):
            ch = raw[i]
            if quote:
                line += ch
                if ch == quote:
                    if i + 1 < len(raw) and raw[i + 1] == quote:
                        line += raw[i + 1]
                        i += 1
                    else:
                        quote = None
            elif ch in '\'"':
                quote = ch
                line += ch
            elif ch == '!':
                break
            else:
                line += ch
            i += 1
        line = line.strip()
        if not line:
            continue
        if cur and line.startswith('&'):
            line = line[1:].lstrip()
        if line.endswith('&'):
            cur += line[:-1].rstrip() + ' '
            continue
        out.append(cur + line)
        cur = ''
    return out


class Expr:
    """A character expression: literals, names, //, new_line and achar, trim, calls of the file's functions."""

    def __init__(self, src, consts, funcs, local=None):
        self.s, self.i, self.consts, self.funcs, self.local = src, 0, consts, funcs, local or {}

    def ws(self):
        while self.i < len(self.s) and self.s[self.i].isspace():
            self.i += 1

    def value(self):
        v = self.term()
        self.ws()
        while self.s.startswith('//', self.i):
            self.i += 2
            v += self.term()
            self.ws()
        return v

    def term(self):
        self.ws()
        if self.i >= len(self.s):
            raise ValueError('an operand is missing in: ' + self.s)
        ch = self.s[self.i]
        if ch in '\'"':
            j, lit = self.i + 1, ''
            while True:
                if j >= len(self.s):
                    raise ValueError('an open string in: ' + self.s)
                if self.s[j] == ch:
                    if j + 1 < len(self.s) and self.s[j + 1] == ch:
                        lit += ch
                        j += 2
                        continue
                    break
                lit += self.s[j]
                j += 1
            self.i = j + 1
            return lit
        m = re.match(r'[A-Za-z_]\w*', self.s[self.i:])
        if not m:
            raise ValueError('cannot read: ' + self.s[self.i:self.i + 40])
        name = m.group(0)
        self.i += len(name)
        self.ws()
        low = name.lower()
        if self.i < len(self.s) and self.s[self.i] == '(':
            args = self.arguments()
            if low == 'new_line':
                return '\n'
            if low == 'achar':
                return chr(int(args[0]))
            if low == 'trim':
                return Expr(args[0], self.consts, self.funcs, self.local).value().rstrip()
            if low not in self.funcs:
                raise ValueError('unknown function ' + name)
            dummies, body = self.funcs[low]
            if len(dummies) != len(args):
                raise ValueError('wrong argument count for ' + name)
            env = {d: Expr(a, self.consts, self.funcs, self.local).value() for d, a in zip(dummies, args)}
            return run_function(body, env, self.consts, self.funcs)
        if low in self.local:
            return self.local[low]
        if low in self.consts:
            return self.consts[low]
        raise ValueError('unknown name ' + name)

    def arguments(self):
        """The raw texts of a call's arguments; the cursor ends after the closing parenthesis."""
        depth, j, quote, args, cur = 0, self.i, None, [], ''
        while j < len(self.s):
            ch = self.s[j]
            if quote:
                cur += ch
                if ch == quote:
                    quote = None
            elif ch in '\'"':
                quote = ch
                cur += ch
            elif ch == '(':
                depth += 1
                if depth > 1:
                    cur += ch
            elif ch == ')':
                depth -= 1
                if depth == 0:
                    args.append(cur.strip())
                    self.i = j + 1
                    return args
                cur += ch
            elif ch == ',' and depth == 1:
                args.append(cur.strip())
                cur = ''
            else:
                cur += ch
            j += 1
        raise ValueError('an open parenthesis in: ' + self.s)


def run_function(body, env, consts, funcs):
    """A function's body: writes of an integer constant into a local, then the assignment of its result."""
    local = dict(env)
    result = None
    for st in body:
        m = re.match(r"write\s*\(\s*(\w+)\s*,\s*'\(I0\)'\s*\)\s*(\w+)$", st, re.I)
        if m:
            local[m.group(1).lower()] = str(int(consts[m.group(2).lower()]))
            continue
        m = re.match(r'(\w+)\s*=\s*(.+)$', st)
        if m and not re.match(r'(character|integer|real|logical|type|class)\b', st, re.I):
            result = Expr(m.group(2), consts, funcs, local).value()
            local[m.group(1).lower()] = result
    if result is None:
        raise ValueError('a function without a result')
    return result


def list_items(src):
    """The items of an array constructor [type-spec :: a, b] or [a, b]."""
    m = re.match(r'\[\s*(?:[^\]]*?::)?(.*)\]\s*$', src.strip(), re.S)
    if not m:
        raise ValueError('not an array constructor: ' + src)
    return [x.strip() for x in re.findall(r"'(?:[^']|'')*'|[^,]+", m.group(1)) if x.strip()]


def read_kernels(root):
    """Every kernel spec of the device sources: name, texts, buffers."""
    files = []
    for g in DEVICE_GLOBS:
        d = os.path.join(root, g)
        if os.path.isdir(d):
            files += [os.path.join(d, f) for f in sorted(os.listdir(d)) if f.endswith('.f90')]
    kernels = []
    # the texts every device may put before its kernels: the character constants of the array holder's device folder
    shared = {'nl': '\n'}
    d = os.path.join(root, SHARED_DIR)
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            if not f.endswith('.f90'):
                continue
            for st in statements(open(os.path.join(d, f), encoding='utf-8').read()):
                m = re.match(r'character\s*\([^)]*\)\s*,\s*parameter\s*::\s*(\w+)\s*=\s*(.+)$', st, re.I)
                if m:
                    try:
                        shared[m.group(1).lower()] = Expr(m.group(2), shared, {}).value()
                    except ValueError:
                        pass
    for path in files:
        sts = statements(open(path, encoding='utf-8').read())
        consts, funcs = dict(shared), {}
        i = 0
        while i < len(sts):
            st = sts[i]
            m = re.match(r'character\s*\([^)]*\)\s*,\s*parameter\s*::\s*(\w+)\s*=\s*(.+)$', st, re.I)
            if m:
                try:
                    consts[m.group(1).lower()] = Expr(m.group(2), consts, funcs).value()
                except ValueError:
                    pass
            m = re.match(r'integer(?:\s*\([^)]*\))?\s*,\s*parameter\s*::\s*(.+)$', st, re.I)
            if m:
                for item in re.split(r',(?![^()]*\))', m.group(1)):
                    mm = re.match(r'\s*(\w+)\s*=\s*(-?\d+)\s*$', item)
                    if mm:
                        consts[mm.group(1).lower()] = int(mm.group(2))
            m = re.match(r'(?:pure\s+|elemental\s+)*function\s+(\w+)\s*\(([^)]*)\)', st, re.I)
            if m:
                body, i = [], i + 1
                while i < len(sts) and not re.match(r'end\s+function', sts[i], re.I):
                    body.append(sts[i])
                    i += 1
                funcs[m.group(1).lower()] = ([a.strip().lower() for a in m.group(2).split(',') if a.strip()], body)
            i += 1
        # a kernel is what its spec holds where it is constructed
        specs = {}
        for st in sts:
            m = re.match(r'(\w+)\s*=\s*mlx_custom_kernel_spec\s*\(\s*\)$', st)
            if m:
                specs[m.group(1)] = {}
                continue
            m = re.match(r'(\w+)%(\w+)\s*=\s*(.+)$', st)
            if m and m.group(2).lower() in SPEC_FIELDS:
                specs.setdefault(m.group(1), {})[m.group(2).lower()] = m.group(3)
                continue
            m = re.search(r'%new\s*\(\s*(\w+)\s*[,)]', st) or re.search(r'=\s*mlx_custom_kernel\s*\(\s*(\w+)\s*\)', st)
            if not m or 'name' not in specs.get(m.group(1), {}) or 'cuda_source' not in specs[m.group(1)]:
                continue
            raw = specs[m.group(1)]
            try:
                name = Expr(raw['name'], consts, funcs).value()
            except ValueError:
                continue
            k = {'name': name, 'file': os.path.relpath(path, root), 'inputs': [], 'outputs': [], 'dtypes': None,
                 'cuda': None, 'metal': None, 'header': '', 'tints': []}
            try:
                k['cuda'] = Expr(raw['cuda_source'], consts, funcs).value()
                if 'source' in raw:
                    k['metal'] = Expr(raw['source'], consts, funcs).value()
                if 'header' in raw:
                    k['header'] = Expr(raw['header'], consts, funcs).value()
                for field, key in (('input_names', 'inputs'), ('output_names', 'outputs'), ('template_int_names', 'tints')):
                    if field in raw:
                        k[key] = [Expr(x, consts, funcs).value().strip() for x in list_items(raw[field])]
                if 'output_dtypes' in raw:
                    k['dtypes'] = [x.split('%')[-1].lower() for x in list_items(raw['output_dtypes'])]
            except ValueError as e:
                fail('%s, kernel %s: %s' % (k['file'], name, e))
            if not any(o['name'] == name and o['cuda'] == k['cuda'] and o['metal'] == k['metal'] for o in kernels):
                kernels.append(k)
    for k in kernels:
        if not k['outputs']:
            fail('%s: kernel %s has no output names' % (k['file'], k['name']))
        if k['dtypes'] is None:
            k['dtypes'] = ['float32'] * len(k['outputs'])
        k['in_dtypes'] = [input_dtype(k['name'], n) for n in k['inputs']]
    return kernels


# ----- the wrapping: the function MLX 0.32.4 builds around a CUDA source

def wrap(k, source, buffers=False, ints=None):
    """The kernel's function around a text: its template integers are constants of the function, as MLX's CUDA
    wrapper makes them. With buffers the pointers are the shim's checked views."""
    src = k['header'] + 'namespace mlx::core::cu {\n\nnamespace cg = cooperative_groups;\n\n'
    src += '__global__ void custom_kernel_%s(\n' % k['name']
    for name, dtype in zip(k['inputs'], k['in_dtypes']):
        if buffers:
            src += '    In<%s> %s,\n' % (CUDA_TYPES[dtype], name)
        else:
            src += '    const %s* %s,\n' % (CUDA_TYPES[dtype], name)
        if buffers or name + '_shape' in source:
            src += '    const __grid_constant__ Shape %s_shape,\n' % name
    outs = []
    for name, dtype in zip(k['outputs'], k['dtypes']):
        outs.append(('    Out<%s> %s' if buffers else '    %s* %s') % (CUDA_TYPES[dtype], name))
    src += ',\n'.join(outs) + ') {\n'
    for name in k['tints']:
        if ints is None or name not in ints:
            fail('no value for the template integer %s of %s' % (name, k['name']))
        src += 'constexpr int %s = %d;\n' % (name, ints[name])
    return src + source + '\n}\n\n} // namespace mlx::core::cu\n'


def shim_path():
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mlx_cuda_shim.cpp')


def front_end(k, source, clang, work, ints=None):
    """clang's CUDA front end on one wrapped text: (passed, its messages). The header's plain functions are
    device code, as NVRTC takes them."""
    path = os.path.join(work, k['name'] + '.cu')
    body = wrap(dict(k, header=''), source, ints=ints)
    with open(path, 'w') as f:
        f.write('#include "%s"\n#pragma clang force_cuda_host_device begin\n%s\n#pragma clang force_cuda_host_device end\n%s'
                % (shim_path(), k['header'], body))
    r = subprocess.run([clang, '-x', 'cuda', '--cuda-device-only', '-nocudainc', '-nocudalib', '-std=c++17',
                        '-fsyntax-only', '-Wno-unknown-cuda-version', path], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    return r.returncode == 0, r.stdout


# ----- the unit cases: a kernel's buffers with their shapes in MLX's order, its grid and its threadgroup

def lcg(seed):
    state = [seed & 0x7fffffff]

    def nxt():
        state[0] = (1103515245 * state[0] + 12345) & 0x7fffffff
        return state[0] / float(0x7fffffff)
    return nxt


def uniform(shape, lo, hi, seed):
    n, rnd = 1, lcg(seed)
    for d in shape:
        n *= d
    return [lo + (hi - lo) * rnd() for _ in range(n)]


def case_probe():
    return {'inputs': {'inp': ([2, 2], uniform([2, 2], -1., 1., 1))}, 'outputs': {'out': [2, 2]}, 'grid': 4, 'group': 4}


# ----- the matching device's kernels: small launches with the buffers' structure of a pass, random values

NQ, NPB = 16, 9


def prod(shape):
    n = 1
    for d in shape:
        n *= d
    return n


def rnd(shape, lo, hi, seed):
    return (list(shape), uniform(shape, lo, hi, seed))


def ints(values):
    return ([len(values)], [int(v) for v in values])


def band(nb, nk, step):
    """A band's bins: each bin's first shell, rising, and the offsets of the bins' entries."""
    kmin = [min(nk - 1, b // step) for b in range(nb)]
    koff = [0]
    for b in range(nb):
        koff.append(koff[-1] + nk - kmin[b])
    return kmin, koff


def map_dims(S=0, PF=0, NK=0, NKB=0, NB=0, NM=0, EH=0, E1=0, R=0, NBLK=0, T=0, NKH=0, NJ=0, NMS=0, NROT=0, IQ=0,
             NPAIR=0, NPER=0, NST=0):
    return ints([S, PF, NK, NKB, NB, NM, EH, E1, R, NBLK, T, NKH, NJ, NMS, NROT, IQ, NPAIR, NPER, NST, 0])


def rows_dims(T=0, R=0, NK=0, NPT=0, NJ=0, NM=0, NROT=0, R0=0, MINP=0, NSP=0, NST=0):
    return ints([T, R, NK, NPT, NJ, NM, NROT, R0, MINP, NSP, NST, 0])


def case_spec(NC, NH):
    PF, NK, N, NM, NB = 24, 5, 32, 16, 20
    NJP = 16 * NH * NH
    kmin, koff = band(NB, NK, 6)
    return {'inputs': {'x': rnd([N, NK, PF, 2], -1., 1., 11), 'tab': rnd([4, NJP, NM], -1., 1., 12), 'kmin': ints(kmin),
                       'koff': ints(koff), 'par': ([8], [-1., 0., 0., 0., 0., 0., 0., 0.]),
                       'dims': ints([N, PF, NK, NB, NM, 0, 0, 0])},
            'outputs': {'out': [koff[-1], N, 2]}, 'grid': (N // NC) * NK * 32, 'group': 32,
            'ints': {'NJP': NJP, 'NJO': max(NJP, NM), 'NC': NC, 'NH': NH}}


def case_pow(cplx):
    N, PF, NK = 6, 24, 5
    return {'inputs': {'x': rnd([N, NK, PF] + ([2] if cplx else []), -1., 1., 13), 'cs': rnd([NPB, PF, 2], -1., 1., 14),
                       'par': ([8], [1., 0., 0., 0., 0., 0., 0., 0.]), 'dims': ints([N, PF, NK, 0, 0, 0, 0, 0])},
            'outputs': {'out': [NPB * NK, N, 2]}, 'grid': N * NK * NPB, 'group': 64, 'ints': {'NPB': NPB}}


def case_half():
    E, R = 7, 10
    return {'inputs': {'gc': rnd([5, R, 2], -1., 1., 15), 'gp': rnd([3, R, 2], -1., 1., 16),
                       'map': ints([0, 2, 4, -1, -3, 1, -2]), 'dims': ints([E, R, 0, 0, 0, 0, 0, 0])},
            'outputs': {'out': [R, E, 2]}, 'grid': E * R, 'group': 64, 'ints': {}}


def case_sums():
    T, R, NK, NM, TM, RN = 32, 32, 5, 4, 32, 32
    koff = [0, 5, 10, 14, 18, 21, 23, 23, 23]
    return {'inputs': {'pc': rnd([koff[-1], T, 2], -1., 1., 17), 'pp': rnd([NPB * NK, T, 2], -1., 1., 18),
                       'gc': rnd([koff[-1], R, 2], -1., 1., 19), 'gp': rnd([NPB * NK, R, 2], -1., 1., 20),
                       'koff': ints(koff), 'dims': rows_dims(T=T, R=R, NK=NK, NPT=20, NM=NM)},
            'outputs': {'spec': [2 * NM, T, 2 * R]}, 'grid': (R // RN) * (T // TM) * 2 * NM * 256, 'group': 256,
            'ints': {'TM': TM, 'RN': RN, 'NPB': NPB}}


def case_rows(NC, wide):
    # the wide form draws a pair a group of 32: its block holds at least NC of them
    T, R, NM = 2, 32, 8
    NROT, NJP = (600, 256) if wide else (48, 16)
    nth = NJP if wide else 32
    pq = [0.] * (T * NQ)
    for t in range(T):
        pq[t * NQ], pq[t * NQ + 1] = 0.05 + 0.01 * t, 6. + t
    # every fifth pair gets no row: its variate is negative
    u = uniform([T, R], 0.02, 0.98, 23)
    for i in range(0, T * R, 5):
        u[i] = -1.
    return {'inputs': {'spec': rnd([2 * NM, T, 2 * R], -1., 1., 21), 'tab': rnd([4, NJP, NM], -1., 1., 22),
                       'pq': ([T, NQ], pq), 'u': ([T, R], u),
                       'dims': rows_dims(T=T, R=R, NK=5, NPT=T, NJ=NROT // 4 + 1, NM=NM, NROT=NROT, R0=R)},
            'outputs': {'dist': [T, R], 'irot': [T, R], 'low': [T, R]},
            'grid': (R // NC) * T * nth, 'group': nth,
            'ints': {'NC': NC, 'NJP': NJP, 'NV': (NROT + 31) // 32, 'NQ': NQ}}


def pool_rows(NSP=20, R=64, NS=64):
    """Two particles' drawn losses of two states by NSP directions, and what the sort makes of them in chunks of NS."""
    T, NST, NCH = 2, 2, (NSP + NS - 1) // NS
    dist = uniform([T, R], 1., 3., 24)
    # the second particle's directions 3, 8 and 13 have no row in either state
    for st in range(NST):
        for d in (3, 8, 13):
            dist[R + st * NSP + d] = float('inf')
    pq = [0.] * (T * NQ)
    order, stat = [0] * (T * R), []
    for t in range(T):
        pq[t * NQ + 1] = 5. + t
        for st in range(NST):
            for c in range(NCH):
                at, n = t * R + st * NSP + c * NS, min(NS, NSP - c * NS)
                row = dist[at:at + n]
                by = sorted(range(n), key=lambda i: (struct.unpack('f', struct.pack('f', row[i]))[0], i))
                order[at:at + n] = [c * NS + i for i in by]
                v0 = min(row)
                stat += [v0, sum(pow(2.718281828459045, -(v - v0) * pq[t * NQ + 1]) for v in row if v < float('inf'))]
    return T, R, NSP, NST, NCH, dist, pq, order, stat


def case_pool_sort(NSP=20, R=64, NS=64):
    T, R, NSP, NST, NCH, dist, pq, _, _ = pool_rows(NSP, R, NS)
    return {'inputs': {'dist': ([T, R], dist), 'pq': ([T, NQ], pq), 'dims': rows_dims(T=T, R=R, NPT=T, NSP=NSP, NST=NST)},
            'outputs': {'ord': [T, R], 'stat': [T * NST * NCH, 2]}, 'grid': T * NST * NCH * 64, 'group': 64,
            'ints': {'NS': NS, 'NQ': NQ, 'NCH': NCH}}


def case_pool_count(NSP=20, R=64, NS=64):
    T, R, NSP, NST, NCH, dist, pq, order, stat = pool_rows(NSP, R, NS)
    return {'inputs': {'dist': ([T, R], dist), 'ord': ([T, R], order), 'stat': ([T * NST * NCH, 2], stat), 'pq': ([T, NQ], pq),
                       'dims': rows_dims(T=T, R=R, NPT=T, R0=NSP * NST, MINP=6, NSP=NSP, NST=NST)},
            'outputs': {'pool': [T, R], 'npool': [T, NST]}, 'grid': T, 'group': T,
            'ints': {'NQ': NQ, 'NSTMAX': NST, 'NS': NS, 'NCH': NCH}}


def case_best():
    RN, NST, NPER, QCAP = 4, 2, 3, 3
    res = uniform([24, 8], 0.5, 2., 25)
    return {'inputs': {'res': ([24, 8], res), 'part': ([QCAP, 4], [0, 0, 0, 5, 1, 3, 0, 5, -1, 0, 0, 0]),
                       'dims': map_dims(NPER=NPER, NST=NST)},
            'outputs': {'lst': [QCAP, NST * NPER]}, 'grid': QCAP * NST * 64, 'group': 64, 'ints': {'NS': 64, 'RN': RN}}


def case_copies(NC, NH):
    S, PF, NK, NKB, NB, NM, QCAP, T = 16, 24, 5, 3, 12, 16, 2, 3
    NJP = 16 * NH * NH
    kmin, koff = band(NB, NKB, 5)
    return {'inputs': {'x': rnd([T, NK, PF, 2], -1., 1., 26), 'ang': rnd([NK, PF, 2], -0.3, 0.3, 27),
                       'shm': rnd([S, 4], -2., 2., 28), 'cen': rnd([QCAP, 2], -1., 1., 29),
                       'tab': rnd([4, NJP, NM], -1., 1., 30), 'kmin': ints(kmin), 'koff': ints(koff),
                       'part': ([QCAP, 4], [2, 0, 0, 0, -1, 0, 0, 0]),
                       'dims': map_dims(S=S, PF=PF, NK=NK, NKB=NKB, NB=NB, NM=NM)},
            'outputs': {'out': [koff[-1], QCAP, S, 2]}, 'grid': (S // NC) * NKB * QCAP * 32, 'group': 32,
            'ints': {'NC': NC, 'NJP': NJP, 'NJO': max(NJP, NM), 'QCAP': QCAP, 'NH': NH}}


def case_psum():
    NK, NKB, NKH, E1, R, T, NBLK, RN = 5, 3, 3, 7, 6, 4, 2, 4
    EH = E1 + NPB * NKH
    return {'inputs': {'gh': rnd([R, EH, 2], -1., 1., 31), 'pp': rnd([NPB * NK, T, 2], -1., 1., 32),
                       'ord': ([T, R], [(5 * i + 2) % R for i in range(T * R)]),
                       'blk': ([NBLK, 4], [0, 1, 0, 3, 1, 2, 1, 4]),
                       'dims': map_dims(NK=NK, NKB=NKB, EH=EH, E1=E1, R=R, NBLK=NBLK, T=T, NKH=NKH)},
            'outputs': {'pw': [NBLK * RN, NPB, 2]}, 'grid': NBLK * RN * NPB, 'group': NPB * 7,
            'ints': {'NPB': NPB, 'RN': RN}}


def case_ssums():
    S, CB, RN, QCAP, NBLK, NMS, R, T, EH = 16, 16, 32, 2, 2, 2, 6, 4, 34
    koff, gs = [0, 3, 6, 8, 9], [0, 3, 6, 8]
    return {'inputs': {'pc': rnd([koff[-1], QCAP, S, 2], -1., 1., 33), 'gh': rnd([R, EH, 2], -1., 1., 34),
                       'ord': ([T, R], [(5 * i + 2) % R for i in range(T * R)]),
                       'blk': ([NBLK, 4], [0, 1, 0, 5, 1, 2, 1, 4]), 'koff': ints(koff), 'gs': ints(gs),
                       'dims': map_dims(S=S, EH=EH, R=R, NBLK=NBLK)},
            'outputs': {'spec': [2 * NMS, NBLK * RN, 2 * S]}, 'grid': NBLK * 2 * NMS * 128, 'group': 128,
            'ints': {'RN': RN, 'CB': CB, 'QCAP': QCAP}}


def case_screen(NC, JH):
    S, NBLK, RN, NM, T, QCAP, IQ, JS = 16, 2, 4, 8, 4, 2, 4, 2
    nrots, NJP = (400, 64) if JH == 2 else (96, 16)
    pq = [0.] * (T * NQ)
    for t in range(T):
        pq[t * NQ + IQ:t * NQ + IQ + 4] = [0.05 + 0.01 * t, 4. + t, 3. + 0.5 * t, 0.05]
    shm = uniform([S, 4], -2., 2., 35)
    for i in range(S):
        shm[4 * i + 2] = -0.1 * (i % 5)
        shm[4 * i + 3] = 0.05 * (i % 3)
    nth = (NJP // (16 * JH)) * 32
    return {'inputs': {'spec': rnd([2 * NM, NBLK * RN, 2 * S], -1., 1., 36), 'pw': rnd([NBLK * RN, NPB, 2], -1., 1., 37),
                       'tab': rnd([4, NJP, NM], -1., 1., 38), 'blk': ([NBLK, 4], [0, 1, 0, 4, 1, 2, 1, 3]),
                       'pq': ([T, NQ], pq), 'shm': ([S, 4], shm), 'cen': rnd([QCAP, 2], -1., 1., 39),
                       'dims': map_dims(S=S, NBLK=NBLK, NJ=nrots // (4 * JS) + 1, NMS=NM, NROT=nrots // JS, IQ=IQ)},
            'outputs': {'res': [NBLK * RN, 8]}, 'grid': NBLK * RN * nth, 'group': nth,
            'ints': {'NC': NC, 'NJP': NJP, 'NPB': NPB, 'RN': RN, 'NQ': NQ, 'JSTEP': JS, 'JH': JH}}


def screened(npairs, S, nrots, seed):
    """Screened pairs as the screen leaves them: loss, copy, rotation, width, and four more numbers."""
    res = uniform([npairs, 8], 0.5, 2., seed)
    for i in range(npairs):
        res[8 * i + 1] = float((7 * i + 3) % S)
        res[8 * i + 2] = float(2 * ((5 * i + 1) % (nrots // 2)))
    return res


def case_centre():
    RN, QCAP, S = 4, 2, 16
    return {'inputs': {'res': ([8, 8], screened(8, S, 48, 40)), 'part': ([QCAP, 4], [1, 0, 3, 0, 0, 1, 4, 0]),
                       'shm': rnd([S, 4], -2., 2., 41), 'par': ([8], [1.5, 0., 0., 0., 0., 0., 0., 0.])},
            'outputs': {'cen': [QCAP, 2]}, 'grid': QCAP, 'group': QCAP, 'ints': {'RN': RN}}


def case_fit(NG):
    PF, NK, T, R, RN, QCAP, PN, S = 24, 5, 3, 6, 4, 2, 2, 16
    return {'inputs': {'x': rnd([T, NK, PF, 2], -1., 1., 42), 'wc': rnd([T, NK, PF], 0.5, 1.5, 43),
                       'ang': rnd([NK, PF, 2], -0.15, 0.15, 44), 'ref': rnd([R, NK, PF, 2], -1., 1., 45),
                       'res': ([8, 8], screened(8, S, 2 * PF, 46)), 'lst': ints([1, 3, 6, -1]),
                       'ord': ([T, R], [(5 * i + 2) % R for i in range(T * R)]),
                       'part': ([QCAP, 4], [2, 0, 4, 2, 0, 1, 4, 2]), 'shm': rnd([S, 4], -2., 2., 47),
                       'cen': rnd([QCAP, 2], -0.5, 0.5, 48), 'pq': rnd([T, NQ], 0.02, 0.08, 49),
                       'par': ([8], [0.4, 3., 0.75, 0.5, 0., 0., 0., 0.]),
                       'dims': map_dims(PF=PF, NK=NK, R=R, NPAIR=PN)},
            'outputs': {'fit': [QCAP, PN, 8]}, 'grid': QCAP * PN * 64, 'group': 64,
            'ints': {'RN': RN, 'NQ': NQ, 'NPASS': 2, 'NG': NG, 'NODEBASE': 4096}}


def case_terms():
    PF, NK, NKH, T, NH = 6, 3, 4, 4, 5
    return {'inputs': {'pft': rnd([NH, NKH, PF, 2], -1., 1., 75), 'ctf': rnd([NH, NKH, PF], 0., 1., 76),
                       'sel': ([T], [3, 0, -1, 4]), 'w': rnd([8], 0.1, 2., 77), 'dims': ints([PF, NK, NKH, T, 0, 0, 0, 0])},
            'outputs': {'x': [T, NK, PF, 2], 'wc': [T, NK, PF]}, 'grid': 128, 'group': 64}


def case_resid():
    PF, NK, NKH, T, R, NE = 6, 3, 4, 3, 4, 5
    pz = []
    for e in range(NE):
        pz += [float(e % T), float((3 * e) % R), float((5 * e) % (2 * PF)), 0.3 * e - 0.5, 0.2 - 0.1 * e, 0., 0., 0.]
    return {'inputs': {'x': rnd([T, NKH, PF, 2], -1., 1., 71), 'c': rnd([T, NKH, PF], 0., 1., 72), 'ref': rnd([R, NK, PF, 2], -1., 1., 73),
                       'ang': rnd([NK, PF, 2], -0.5, 0.5, 74), 'pz': ([NE, 8], pz), 'dims': ints([PF, NK, NKH, NE, 0, 0, 0, 0])},
            'outputs': {'res': [NE, NK]}, 'grid': 64, 'group': 64}


# ----- the preparation's and the insertion's kernels. A transform a kernel reads through a cast to floats is given
# as floats, its last index the real and the imaginary part

NQP = 12


def prep_numbers(B, n):
    """B particles' numbers: a shift's phases, a transfer function in the image, the mask's radius, the noise region."""
    ps = []
    for b in range(B):
        ps += [0.11 * (b + 1), -0.07 * (b + 1), 0.02, 0.9, 3.0e4 + 500. * b, 400., 0.6, 0., 0.1, 1., 0.3 * n, float(b % 2)]
    return ([B, NQP], ps)


def case_prep_norm():
    B, N = 3, 8
    noise = [1. if (i % N in (0, N - 1) or i // N in (0, N - 1)) else 0. for i in range(N * N)]
    return {'inputs': {'y': rnd([B, N, N], -1., 3., 51), 'o': ([2, N * N], noise + [1.] * (N * N)), 'ps': prep_numbers(B, N),
                       'dims': ints([N * N, 0, 0, 0, 0, 0, 0, 0])},
            'outputs': {'out': [B, N, N]}, 'grid': 64 * B, 'group': 64, 'ints': {'NQ': NQP}}


def case_prep_clip():
    B, N, n = 2, 12, 8
    return {'inputs': {'f': rnd([B, N, N // 2 + 1, 2], -1., 1., 52), 'ps': prep_numbers(B, n), 'dims': ints([N, n, B, 0, 0, 0, 0, 0])},
            'outputs': {'out': [2 * B, n, n // 2 + 1]}, 'grid': 64 * (((n // 2 + 1) * n * B + 63) // 64), 'group': 64,
            'ints': {'NQ': NQP}}


def case_prep_mask():
    B, n, M = 2, 8, 16
    return {'inputs': {'im': rnd([2 * B, n, n], -1., 1., 53), 'ps': prep_numbers(B, n), 'dims': ints([n, M, 2, 0, 0, 0, 0, 0])},
            'outputs': {'out': [B, M, M]}, 'grid': 64 * B, 'group': 64, 'ints': {'NQ': NQP}}


def case_prep_polar():
    B, M, PF, NK = 2, 16, 6, 3
    tab, ctab = [], []
    for k in range(NK):
        for p in range(PF):
            # the last shell's windows pass the lattice's edge
            tab += [float((p * 3 + k * 5) % (M // 2) - 2 + (M // 2 - 3 if k == NK - 1 else 0)), float(((p * 5 + k) % M) - M // 2),
                    0.25, 0.5, 0.25, 0.2, 0.5, 0.3]
            ctab += [0.01 * (k + 1), 0.5 * p]
    return {'inputs': {'f': rnd([B, M, M // 2 + 1, 2], -1., 1., 54), 'tab': ([NK, PF, 8], tab), 'ctab': ([NK, PF, 2], ctab),
                       'ps': prep_numbers(B, M // 2), 'dims': ints([PF, NK, M, B, 0, 0, 0, 0])},
            'outputs': {'pft': [B, NK, PF, 2], 'ctf': [B, NK, PF]}, 'grid': 64 * ((PF * NK * B + 63) // 64), 'group': 64,
            'ints': {'NQ': NQP}}


def case_prep_power():
    B, PF, NK = 2, 6, 3
    return {'inputs': {'pft': rnd([B, NK, PF, 2], -1., 1., 55), 'dims': ints([PF, NK, 0, B, 0, 0, 0, 0])},
            'outputs': {'pw': [B, NK]}, 'grid': NK * B + 2, 'group': 1}


def case_prep_taper():
    B, n = 2, 8
    return {'inputs': {'im': rnd([2 * B, n, n], -1., 1., 56), 'dims': ints([n, 2, B, B, 0, 0, 0, 0])},
            'outputs': {'out': [B, n, n]}, 'grid': 64 * ((n * n * B + 63) // 64), 'group': 64, 'ints': {'NQ': NQP}}


REC_R = 3


def rec_poses(n):
    """n poses' numbers: shift phases, a transfer function, a weight, the plane."""
    ps = []
    for i in range(n):
        ps += [0.2 * (i + 1), -0.15, 0.02, 0.9, 3.0e4, 400., 0.6, 0., 0.1, 1. + (i % 2), 0.5 + 0.25 * i, float(i % 2)]
    return ([n, 12], ps)


def case_rec_planes():
    R, n, P = REC_R, 3, 2
    return {'inputs': {'y': rnd([P, 2 * R + 1, R + 1, 2], -1., 1., 61), 'lut': rnd([R + 1, 2 * R + 1, 4], 0.01, 1., 62),
                       'ps': rec_poses(n), 'dims': ints([R, R * R, 0, n - 1, n, 0, 0, 0])},
            'outputs': {'out': [n, R + 1, 2 * R + 1, 3]}, 'grid': 64 * ((n * (2 * R + 1) * (R + 1) + 63) // 64), 'group': 64,
            'ints': {'NPS': 12}}


def rec_window():
    """The window's fit as the device hands it: six numbers of the even part, six of the odd from the ninth place."""
    return ([16], [0.27, -0.9, 1.1, -0.6, 0.2, -0.03, 0., 0., 0.43, -0.2, 0.05, -0.01, 0.002, -0.0003, 0., 0.])


def case_rec_insert():
    R, n = REC_R, 2
    # two blocks of 8 by 8 by 4 voxels about the origin; a plane across the axes and a tilted one
    rows = [((1., 0., 0.), (0., 1., 0.)), ((0.6, 0., 0.8), (0., 1., 0.))]
    r1, r2, rn, i2 = [], [], [], []
    for a, b in rows:
        nrm = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
        r1 += list(a) + [0.751 * sum(abs(x) for x in a)]
        r2 += list(b) + [0.]
        rn += list(nrm) + [1.501 * sum(abs(x) for x in nrm)]
        i2 += [0.5 / (x if abs(x) > 1e-7 else 1e-7) for x in b] + [0.]
    return {'inputs': {'acc': rnd([2, 256, 3], -0.1, 0.1, 63), 'bl': ([2, 4], [0, -8, -4, 0, 0, 0, 0, 0]),
                       'r1': ([n, 4], r1), 'r2': ([n, 4], r2), 'rn': ([n, 4], rn), 'i2': ([n, 4], i2),
                       'pv': rnd([n, R + 1, 2 * R + 1, 3], -1., 1., 64), 'w3': rec_window(),
                       'dims': ints([n, R, 1, R * R, 0, 0, 0, 0])},
            'outputs': {'out': [2, 256, 3]}, 'grid': 2 * 256, 'group': 256}


def case_rec_fold():
    # a period box of 8 with two blocks of the grid, under the identity and the half turn about the last axis
    N, H, X = 8, 4, 9
    BX, BY, BZ, OY, OZ = 2, 4, 6, 16, 12
    look = [-1] * (BX * BY * BZ)
    look[0 + BX * (2 + BY * 3)] = 0
    look[0 + BX * (1 + BY * 2)] = 1
    lat = [1, 0, 0, 0, 1, 0, 0, 0, 1, -1, 0, 0, 0, -1, 0, 0, 0, 1]
    return {'inputs': {'acc': rnd([2, 256, 3], -1., 1., 65), 'look': ([BZ, BY, BX], look), 'lat': ([2, 9], lat),
                       'dims': ints([H, N, X, 2, BX, BY, BZ, OY, OZ, 90])},
            'outputs': {'out': [N, N, H + 1, 3]}, 'grid': 64 * (((H + 1) * N * N + 63) // 64), 'group': 64}


# ----- the view solves: two solves from their starts (one under a shift prior, of the other half), one that ended
# before the call and an entry beyond the call's count; every solve runs to its end inside the launch

def case_view_solve():
    T, NK, PF, LW, NREF, NP, NSTATE, NLANE, TG = 4, 3, 8, 6, 2, 2, 44, 31, 64
    n1, n2 = LW + 1, 2 * LW + 1
    cube = rnd([NREF, n2, n2, n1, 2], -1., 1., 91)
    ptcl = rnd([NP, NK, PF, 2], -1., 1., 92)
    ctf = rnd([NP, NK, PF], 0.2, 1., 93)
    ring = []
    for q in range(PF):
        t = math.pi * q / PF
        ring += [math.sin(t), -math.cos(t)]
    c, sn, dang = 0.8, 0.6, 0.07
    rot = [[c, -sn, 0.], [sn, c, 0.], [0., 0., 1.]]
    state, lane, idx, geom = [], [], [], []
    for e in range(T):
        x = [0.3 * e - 0.4, 0.2, 2.2 + e, 0., 0.]
        st = [0.] * NSTATE
        st[0:5] = x
        st[5:10] = x
        st[37] = [2., 2., 0., 2.][e]
        state += st
        # the rotation by columns, the start, the box, the prior's weight, one over the self-term, the half, the stops
        lane += [rot[i][j] for j in range(3) for i in range(3)] + x + [v - 1. for v in x] + [v + 1. for v in x]
        lane += [0.01 if e % 2 else 0., 0.25, 1. + e % 2, 12., 2.2e-9, 2.2e-9, 1.e-5]
        ang = (x[2] - 1.) * dang
        geom += [rot[i][j] for i in range(3) for j in range(3)] + [1., 0., 0., 0., 1., 0.] + [math.cos(ang), math.sin(ang)] + x[0:2]
        idx += [e % NP, e % NREF]
    wk = [0.5, 1., 1.5, 0.7, 0.9, 1.1]
    return {'inputs': {'cube': cube, 'ptcl': ptcl, 'ctf': ctf, 'ring': ([PF, 2], ring), 'geom': ([T, 19], geom),
                       'idx': ([T, 2], idx), 'par': ([7], [1., 1., float(LW), 0.1, 0.1, dang, 3.]),
                       'state': ([T, NSTATE], state), 'lane': ([T, NLANE], lane), 'wk': ([2, NK], wk)},
            'outputs': {'so': [T, NSTATE]}, 'ints': {'TG': TG}, 'grid': TG * T, 'group': TG}


# a kernel's cases: the launches its template integers take, the larger rings' among them
CASES = {
    'simple_gpu_usable_probe': [case_probe],
    'simple_match_spec': [lambda: case_spec(16, 1), lambda: case_spec(8, 1), lambda: case_spec(8, 2)],
    'simple_match_pow_real': [lambda: case_pow(False)],
    'simple_match_pow_cplx': [lambda: case_pow(True)],
    'simple_match_half': [case_half],
    'simple_match_sums': [case_sums],
    'simple_match_rows': [lambda: case_rows(16, False), lambda: case_rows(8, False)],
    'simple_match_rows_wide': [lambda: case_rows(8, True)],
    'simple_match_pool_sort': [case_pool_sort, lambda: case_pool_sort(44, 96, 32)],
    'simple_match_pool_count': [case_pool_count, lambda: case_pool_count(44, 96, 32)],
    'simple_match_best': [case_best],
    'simple_match_copies': [lambda: case_copies(16, 1), lambda: case_copies(8, 2)],
    'simple_match_psum': [case_psum],
    'simple_match_ssums': [case_ssums],
    'simple_match_screen': [lambda: case_screen(16, 1), lambda: case_screen(8, 1), lambda: case_screen(8, 2)],
    'simple_match_centre': [case_centre],
    'simple_match_fit': [lambda: case_fit(1), lambda: case_fit(3)],
    'simple_match_resid': [case_resid],
    'simple_match_terms': [case_terms],
    'simple_prep_norm': [case_prep_norm],
    'simple_prep_clip': [case_prep_clip],
    'simple_prep_mask': [case_prep_mask],
    'simple_prep_polar': [case_prep_polar],
    'simple_prep_power': [case_prep_power],
    'simple_prep_taper': [case_prep_taper],
    'simple_rec_planes': [case_rec_planes],
    'simple_rec_insert': [case_rec_insert],
    'simple_rec_fold': [case_rec_fold],
    'simple_view_solve': [case_view_solve],
}


def run_text(k, source, case, cxx, work, tag, metal):
    """One text on the host over the case's buffers: (status, the outputs by name, messages)."""
    d = os.path.join(work, k['name'] + '_' + tag)
    os.makedirs(d, exist_ok=True)
    lines = ['#define SIMPLE_KERNEL_ON_CPU']
    if metal:
        lines.append('#define SIMPLE_KERNEL_METAL')
    lines += ['#include "%s"' % shim_path(), wrap(k, source, buffers=True, ints=case.get('ints')),
              'using namespace mlx::core::cu;', 'int main() {']
    open(os.path.join(d, 'metal_simdgroup_matrix'), 'w').close()
    call = []
    for name, dtype in zip(k['inputs'], k['in_dtypes']):
        shape, values = case['inputs'][name]
        if dtype not in STRUCT_CODES:
            fail('a unit case cannot hold %s buffers yet (%s of %s)' % (dtype, name, k['name']))
        with open(os.path.join(d, name + '.bin'), 'wb') as f:
            f.write(struct.pack('<%d%s' % (len(values), STRUCT_CODES[dtype]), *values))
        lines.append('  Buffer<%s> b_%s("%s", "%s", %d, {%s}, true);' % (
            CUDA_TYPES[dtype], name, name, os.path.join(d, name + '.bin'), len(values), ', '.join(map(str, shape))))
        call += ['b_%s.in()' % name, 'b_%s.shape' % name]
    for name, dtype in zip(k['outputs'], k['dtypes']):
        shape = case['outputs'][name]
        n = 1
        for s in shape:
            n *= s
        lines.append('  Buffer<%s> b_%s("%s", "", %d, {%s}, false);' % (
            CUDA_TYPES[dtype], name, name, n, ', '.join(map(str, shape))))
        call.append('b_%s.out()' % name)
    lines.append('  simple_launch(%d, %d, [&]() { custom_kernel_%s(%s); });' % (
        case['grid'], case['group'], k['name'], ', '.join(call)))
    for name in k['outputs']:
        lines.append('  b_%s.write("%s");' % (name, os.path.join(d, name + '.out')))
    lines += ['  return 0;', '}']
    cpp, exe = os.path.join(d, 'case.cpp'), os.path.join(d, 'case')
    with open(cpp, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    r = subprocess.run([cxx, '-std=c++17', '-O1', '-ffp-contract=off', '-pthread', '-fsanitize=address', '-I', d, '-o', exe,
                        cpp], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        return 'does not compile', {}, r.stdout
    r = subprocess.run([exe], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        return 'stops', {}, r.stdout
    outs = {}
    for name, dtype in zip(k['outputs'], k['dtypes']):
        data = open(os.path.join(d, name + '.out'), 'rb').read()
        # a complex output is read as its floats
        outs[name] = struct.unpack('<%d%s' % (len(data) // 4, STRUCT_CODES.get(dtype, 'f')), data)
    return 'ran', outs, ''


def compare(a, b):
    """The largest difference of two outputs, relative to the larger magnitude where it exceeds one."""
    worst = 0.
    for x, y in zip(a, b):
        if x != y:
            d = abs(x - y) / max(1., abs(x), abs(y))
            worst = max(worst, d) if d == d and x == x and y == y else float('inf')
    return worst


RUN_TOL = 1.e-5
# the kernels whose guard the run's plant removes: their cases' grids are no multiples of their threadgroups
GUARD_PLANTS = ('simple_match_half', 'simple_match_psum')
# the kernel whose CUDA reading the run's plants change
READING_PLANT = 'simple_match_spec'


def main(argv):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    clang, cxx, keep, plant, args = '/usr/bin/clang', '/usr/bin/clang++', None, False, []
    it = iter(argv)
    for a in it:
        if a == '--plant':
            plant = True
        elif a == '--root':
            root = next(it)
        elif a == '--clang':
            clang = next(it)
        elif a == '--cxx':
            cxx = next(it)
        elif a == '--keep':
            keep = next(it)
        elif a in ('-h', '--help'):
            print(__doc__)
            return 0
        else:
            args.append(a)
    if not args or args[0] not in ('list', 'emit', 'check', 'run'):
        print(__doc__)
        return 2
    kernels = read_kernels(root)
    if not kernels:
        fail('no kernel with a CUDA source under ' + root)
    if args[0] == 'list':
        for k in kernels:
            print('%-40s %s\n    in  %s\n    out %s' % (k['name'], k['file'], ', '.join(
                '%s %s' % (t, n) for n, t in zip(k['inputs'], k['in_dtypes'])), ', '.join(
                    '%s %s' % (t, n) for n, t in zip(k['outputs'], k['dtypes']))))
        return 0
    if args[0] == 'emit':
        if len(args) < 2:
            fail('emit needs a directory')
        os.makedirs(args[1], exist_ok=True)
        for k in kernels:
            with open(os.path.join(args[1], k['name'] + '.cu'), 'w') as f:
                f.write(wrap(k, k['cuda']))
        print('mlx_cuda_text: %d texts in %s' % (len(kernels), args[1]))
        return 0
    work = keep or tempfile.mkdtemp(prefix='mlx_cuda_text.')
    os.makedirs(work, exist_ok=True)
    bad = 0
    if args[0] == 'check':
        for k in kernels:
            if k['tints'] and k['name'] not in CASES:
                fail('kernel %s has template integers and no unit case to take their values from' % k['name'])
            ok, log = front_end(k, k['cuda'], clang, work, CASES[k['name']][0]().get('ints') if k['tints'] else None)
            print('%-40s %s' % (k['name'], 'passes the CUDA front end' if ok else 'FAILS the CUDA front end'))
            if not ok:
                bad += 1
                print('\n'.join('    | ' + l for l in log.strip().splitlines()[:12]))
        if plant:
            k = dict(kernels[0], name=kernels[0]['name'] + '_plant')
            ok, log = front_end(k, kernels[0]['cuda'] + '\nno_such_function(no_such_buffer);', clang, work,
                                CASES[kernels[0]['name']][0]().get('ints') if kernels[0]['tints'] else None)
            named = [l for l in log.splitlines() if 'error' in l and 'no_such' in l]
            seen = not ok and bool(named) and log.count('error:') == len(named)
            print('%-40s %s' % (k['name'], 'fails on the planted names alone: ' + named[0].strip() if seen
                                else 'THE PLANT IS NOT WHAT FAILS'))
            bad += not seen
        print('mlx_cuda_text check: %d kernels, %s' % (len(kernels), 'all as expected' if not bad else '%d NOT as expected' % bad))
        return 1 if bad else 0
    ncases = 0
    for k in kernels:
        if k['name'] not in CASES:
            print('%-40s no unit case' % k['name'])
            continue
        for iv, make in enumerate(CASES[k['name']]):
            ncases += 1
            case = make()
            label = k['name'] + (' (%s)' % ', '.join('%s %d' % (n, case['ints'][n]) for n in k['tints']) if k['tints'] else '')
            st_c, out_c, log_c = run_text(k, k['cuda'], case, cxx, work, 'cuda%d' % iv, False)
            st_m, out_m, log_m = run_text(k, k['metal'], case, cxx, work, 'metal%d' % iv, True)
            if st_c != 'ran' or st_m != 'ran':
                bad += 1
                print('%-40s FAILS: the CUDA reading %s, the Metal reading %s' % (label, st_c, st_m))
                print('\n'.join('    | ' + l for l in (log_c + log_m).strip().splitlines()[:12]))
                continue
            worst = max(compare(out_c[n], out_m[n]) for n in k['outputs'])
            live = any(any(v != 0 for v in out_m[n]) for n in k['outputs'])
            ok = worst <= RUN_TOL and live
            bad += not ok
            print('%-40s %s (largest difference %.2e)' % (label, 'the CUDA reading gives the Metal reading\'s outputs' if ok
                                                             else 'FAILS: the readings differ' if live else 'FAILS: nothing was written', worst))
    if plant:
        # a case's CUDA text without the guard of its index: its last block runs past the grid
        for name in GUARD_PLANTS:
            k = next(k for k in kernels if k['name'] == name)
            text = re.sub(r'if \((e(lem)?|r|bl) >= [^\n]*\) return;\n', '', k['cuda'], count=1)
            st, _, log = run_text(dict(k, name=name + '_plant'), text, CASES[name][0](), cxx, work, 'cuda', False)
            print('%-40s %s' % (name + '_plant', 'THE PLANT RUNS' if text == k['cuda'] or st == 'ran'
                                else 'stops, as planted: ' + log.strip()[:100]))
            bad += text == k['cuda'] or st == 'ran'
        # the CUDA reading with an error of its own: a matrix read as stored where the text asks for its transpose,
        # and a barrier left out
        k = next(k for k in kernels if k['name'] == READING_PLANT)
        case = CASES[READING_PLANT][0]()
        _, out_m, _ = run_text(k, k['metal'], case, cxx, work, 'metal0', True)
        for what, kp in (('a transposed matrix read as stored', dict(k, header=k['header'].replace('t ? p[j * s + i] : p[i * s + j]', 'p[i * s + j]'))),
                         ('a barrier left out', dict(k, cuda=k['cuda'].replace('threadgroup_barrier(mem_flags::mem_threadgroup);', '', 1)))):
            changed = kp['header'] != k['header'] or kp['cuda'] != k['cuda']
            st, out_c, log = run_text(dict(kp, name=k['name'] + '_plant'), kp['cuda'], case, cxx, work, 'cuda', False)
            seen = changed and (st != 'ran' or max(compare(out_c[n], out_m[n]) for n in k['outputs']) > RUN_TOL)
            print('%-40s %s: %s' % (k['name'] + '_plant', what, 'the readings differ, as planted' if seen else 'THE PLANT IS NOT SEEN'))
            bad += not seen
    print('mlx_cuda_text run: %d unit cases, %s' % (ncases, 'all as expected' if not bad else '%d NOT as expected' % bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
