"""Exact small-scale model of CSP-based ideal membership.

A CSP instance over a finite domain has a finite solution set S.
A polynomial belongs to the vanishing ideal I(S) iff it evaluates to
zero on every point of S.  Restricting to degree <= d turns the
question into exact linear algebra: the evaluation matrix of all
monomials of degree <= d on S, its rank (the Hilbert function H(d))
and its nullspace (the bounded-degree identities).

Everything here is exact: integer matrices go through fraction-free
Bareiss elimination, small systems through Fraction RREF.  Standard
library only.
"""

from fractions import Fraction
from itertools import product
from math import prod


# ---------------------------------------------------------------- monomials

def monomials(n, d, multilinear=False):
    """Exponent tuples in n variables of total degree <= d, sorted."""
    out = []

    def rec(i, rem, cur):
        if i == n:
            out.append(tuple(cur))
            return
        hi = min(rem, 1) if multilinear else rem
        for e in range(hi + 1):
            cur.append(e)
            rec(i + 1, rem - e, cur)
            cur.pop()

    rec(0, d, [])
    return sorted(out, key=lambda m: (sum(m), m))


def eval_monomial(mon, point):
    return prod(p ** e for p, e in zip(point, mon))


def evaluation_matrix(points, n, d, multilinear=False):
    mons = monomials(n, d, multilinear)
    return [[eval_monomial(mon, p) for mon in mons] for p in points]


# ---------------------------------------------------------------- exact linalg

def rank_int(mat):
    """Rank of an integer matrix by fraction-free Bareiss elimination."""
    m = [row[:] for row in mat if any(row)]
    if not m:
        return 0
    rows, cols = len(m), len(m[0])
    r = 0
    prev = 1
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        for i in range(r + 1, rows):
            if m[i][c] != 0:
                for j in range(c + 1, cols):
                    m[i][j] = (m[i][j] * m[r][c] - m[i][c] * m[r][j]) // prev
            else:
                for j in range(c + 1, cols):
                    m[i][j] = (m[i][j] * m[r][c]) // prev
            m[i][c] = 0
        prev = m[r][c]
        r += 1
        if r == rows:
            break
    return r


def consistent_int(mat, rhs):
    """True iff mat @ x = rhs has a rational solution (integer input).
    One Bareiss pass on the augmented matrix, pivoting only in mat
    columns; inconsistent iff a row ends zero in mat but nonzero rhs."""
    if not mat:
        return all(b == 0 for b in rhs)
    m = [row[:] + [b] for row, b in zip(mat, rhs)]
    rows, cols = len(m), len(mat[0])
    r = 0
    prev = 1
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        for i in range(r + 1, rows):
            if m[i][c] != 0:
                for j in range(c + 1, cols + 1):
                    m[i][j] = (m[i][j] * m[r][c] - m[i][c] * m[r][j]) // prev
            else:
                for j in range(c + 1, cols + 1):
                    m[i][j] = (m[i][j] * m[r][c]) // prev
            m[i][c] = 0
        prev = m[r][c]
        r += 1
        if r == rows:
            break
    return all(m[i][cols] == 0 for i in range(r, rows))


def rref(mat):
    """Reduced row echelon form over Fraction; returns (rows, pivot_cols)."""
    m = [[Fraction(x) for x in row] for row in mat]
    if not m:
        return [], []
    rows, cols = len(m), len(m[0])
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        m[r] = [x / pv for x in m[r]]
        for i in range(rows):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return m[:r], pivots


def nullspace(mat):
    """Basis (list of Fraction vectors) of {x : mat @ x = 0}."""
    if not mat:
        return []
    cols = len(mat[0])
    rows, pivots = rref(mat)
    free = [c for c in range(cols) if c not in pivots]
    basis = []
    for f in free:
        vec = [Fraction(0)] * cols
        vec[f] = Fraction(1)
        for row, pc in zip(rows, pivots):
            vec[pc] = -row[f]
        basis.append(vec)
    return basis


# ---------------------------------------------------------------- Hilbert / identities

def hilbert(points, n, d, multilinear=False):
    """H(d) = rank of monomials of degree <= d evaluated on points."""
    if not points:
        return 0
    return rank_int(evaluation_matrix(points, n, d, multilinear))


def identity_dim(points, n, d, multilinear=False):
    """Dimension of {f : deg f <= d, f vanishes on points}."""
    return len(monomials(n, d, multilinear)) - hilbert(points, n, d, multilinear)


def min_identity_degree(points, n, dmax=12):
    """Smallest d with a nonzero polynomial of degree <= d vanishing
    on points; None if none up to dmax.  Empty point set: 0 (the
    constant 1).  A single point always has degree 1 (x_i - a_i)
    unless n == 0."""
    for d in range(dmax + 1):
        if identity_dim(points, n, d) > 0:
            return d
    return None


def identity_basis(points, n, d):
    """Basis of bounded-degree identities as dicts monomial -> Fraction."""
    mons = monomials(n, d)
    mat = evaluation_matrix(points, n, d)
    return [{mons[i]: v for i, v in enumerate(vec) if v}
            for vec in nullspace(mat)]


# ---------------------------------------------------------------- relations / Schaefer

def relation_from_mask(mask, arity):
    tuples = list(product([0, 1], repeat=arity))
    return frozenset(t for i, t in enumerate(tuples) if mask >> i & 1)


def _closed(rel, k, op):
    if not rel:
        return True
    return all(op(*ts) in rel for ts in product(sorted(rel), repeat=k))


def schaefer_classes(rel):
    """Which of Schaefer's four tractable classes contain the Boolean
    relation: Horn (closed under AND), dual Horn (OR), bijunctive
    (majority), affine (x xor y xor z).  Empty relation: all four
    vacuously (a CSP using it is trivially unsatisfiable)."""
    ops = {
        "horn": (2, lambda a, b: tuple(min(x, y) for x, y in zip(a, b))),
        "dual": (2, lambda a, b: tuple(max(x, y) for x, y in zip(a, b))),
        "bij": (3, lambda a, b, c: tuple(sorted((x, y, z))[1]
                                         for x, y, z in zip(a, b, c))),
        "aff": (3, lambda a, b, c: tuple(x ^ y ^ z
                                         for x, y, z in zip(a, b, c))),
    }
    return frozenset(name for name, (k, op) in ops.items()
                     if _closed(rel, k, op))


def polymorphism_count(rel, k):
    """Number of k-ary Boolean operations preserving rel.
    k=2: 16 candidate operations; k=3: 256."""
    inputs = list(product([0, 1], repeat=k))
    count = 0
    for mask in range(1 << (2 ** k)):
        table = {inp: (mask >> i) & 1 for i, inp in enumerate(inputs)}
        ok = True
        for ts in product(sorted(rel), repeat=k):
            out = tuple(table[tuple(t[j] for t in ts)]
                        for j in range(len(ts[0])))
            if out not in rel:
                ok = False
                break
        if ok:
            count += 1
    return count


# ---------------------------------------------------------------- CSP instances

EQ = frozenset({(0, 0), (1, 1)})
XOR = frozenset({(0, 1), (1, 0)})
OR = frozenset({(0, 1), (1, 0), (1, 1)})
NAND = frozenset({(0, 0), (0, 1), (1, 0)})
IMP = frozenset({(0, 0), (0, 1), (1, 1)})


def solutions(n, constraints, domain=(0, 1)):
    """constraints: list of (vars tuple, relation frozenset)."""
    out = []
    for p in product(domain, repeat=n):
        if all(tuple(p[v] for v in vs) in rel for vs, rel in constraints):
            out.append(p)
    return out


def graph_edges(kind, n):
    if kind == "path":
        return [(i, i + 1) for i in range(n - 1)]
    if kind == "cycle":
        return [(i, (i + 1) % n) for i in range(n)]
    if kind == "star":
        return [(0, i) for i in range(1, n)]
    if kind == "complete":
        return [(i, j) for i in range(n) for j in range(i + 1, n)]
    raise ValueError(kind)


def graph_solutions(kind, n, rel):
    return solutions(n, [(e, rel) for e in graph_edges(kind, n)])


# ---------------------------------------------------------------- polynomials

def pconst(n, c):
    return {(0,) * n: Fraction(c)} if c else {}


def pvar(n, i):
    e = [0] * n
    e[i] = 1
    return {tuple(e): Fraction(1)}


def padd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, Fraction(0)) + v
    return {k: v for k, v in r.items() if v}


def psub(a, b):
    return padd(a, {k: -v for k, v in b.items()})


def pmul(a, b):
    r = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            r[k] = r.get(k, Fraction(0)) + va * vb
    return {k: v for k, v in r.items() if v}


def pdeg(p):
    return max((sum(k) for k in p), default=-1)


def peval(p, point):
    return sum(v * eval_monomial(k, point) for k, v in p.items())


def vanishes_on(p, points):
    return all(peval(p, pt) == 0 for pt in points)


def forbidden_generator(n, vars_, rel):
    """Sum of indicators of forbidden tuples: vanishes exactly on the
    assignments satisfying rel on vars_ (Boolean domain).  Degree =
    arity when any tuple is forbidden."""
    total = {}
    for t in product([0, 1], repeat=len(vars_)):
        if t in rel:
            continue
        term = pconst(n, 1)
        for v, a in zip(vars_, t):
            lit = pvar(n, v) if a == 1 else psub(pconst(n, 1), pvar(n, v))
            term = pmul(term, lit)
        total = padd(total, term)
    return total


def domain_generator(n, i):
    x = pvar(n, i)
    return psub(pmul(x, x), x)


def reduce_multilinear(p):
    """Reduce modulo the Boolean domain ideal (x_i^2 - x_i): every
    exponent >= 1 becomes 1.  Two polynomials have the same reduction
    iff they agree on {0,1}^n."""
    r = {}
    for k, v in p.items():
        nk = tuple(1 if e else 0 for e in k)
        r[nk] = r.get(nk, Fraction(0)) + v
    return {k: v for k, v in r.items() if v}


def certificate_degree(n, gens, f, dmax=10):
    """Smallest D such that f = sum_j h_j g_j modulo the Boolean
    domain ideal, with deg(h_j) + deg(g_j) <= D for all j, h_j
    multilinear (exact rational linear system in the quotient ring,
    whose monomials are the 2^n multilinear ones).  None up to dmax.

    Reducing h_j modulo x_i^2 - x_i never raises its degree, so this
    equals the truncated-membership degree with the domain generators
    included among the g_j.  f may vanish on the solution set (so lie
    in the ideal) yet need large D for the chosen generators."""
    fr = reduce_multilinear(f)
    for D in range(dmax + 1):
        cols = []
        for g in gens:
            gd = pdeg(g)
            if gd < 0 or gd > D:
                continue
            for mon in monomials(n, D - gd, multilinear=True):
                cols.append(reduce_multilinear(pmul({mon: Fraction(1)}, g)))
        mons = sorted(set(fr).union(*[set(c) for c in cols]) if cols
                      else set(fr))
        if not mons:
            return D
        mat = [[int(c.get(m, 0)) for c in cols] for m in mons]
        rhs = [int(fr.get(m, 0)) for m in mons]
        if cols and consistent_int(mat, rhs):
            return D
        if not cols and all(b == 0 for b in rhs):
            return D
    return None


# ---------------------------------------------------------------- threshold families

def le_points(m):
    """{(a, b) in {0..m}^2 : a <= b}; all-zero satisfies a <= b."""
    return [(a, b) for a in range(m + 1) for b in range(m + 1) if a <= b]


def le_identity(m):
    """prod_{j=0}^m (x - y + j): degree m+1, vanishes on le_points(m)
    because x - y takes only the values 0, -1, ..., -m there."""
    x, y = pvar(2, 0), pvar(2, 1)
    out = pconst(2, 1)
    for j in range(m + 1):
        out = pmul(out, padd(psub(x, y), pconst(2, j)))
    return out


def unary_points(m):
    """Domain {0..m} as a unary relation (single variable)."""
    return [(a,) for a in range(m + 1)]
