"""Shared helpers: perfect forms over Q, minimal vectors, rays, Voronoi-cone membership by LP."""
import sys, itertools, math
from fractions import Fraction
import numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from engine.pari import pari, matrix as pmatrix   # never pari.matrix (see CLAUDE.md)
from scipy.optimize import linprog

def gp(M):
    """integer numpy/list matrix -> PARI matrix (via engine.pari.matrix)."""
    M = [[int(x) for x in row] for row in M]
    n = len(M); m = len(M[0])
    return pmatrix(n, m, [x for row in M for x in row])

def idx(n):
    return [(i, j) for i in range(n) for j in range(i, n)]

def ray(v):
    """v v^T in coordinates q_ij, i<=j (Lebesgue coordinates of the task)."""
    n = len(v)
    return [v[i] * v[j] for (i, j) in idx(n)]

def minvecs(A):
    """A integer Gram matrix: (min, list of minimal vectors up to sign) via PARI qfminim."""
    n = len(A)
    G = gp(A)
    res = pari.qfminim(G, None, None, 0)  # exact integral Fincke-Pohst
    mn = int(res[1])
    V = res[2]
    vecs = []
    for k in range(int(pari.matsize(V)[1])):
        vecs.append(tuple(int(V[i, k]) for i in range(n)))
    return mn, vecs

def is_perfect(A):
    mn, vecs = minvecs(A)
    R = np.array([ray(v) for v in vecs], dtype=float)
    return np.linalg.matrix_rank(R) == len(idx(len(A))), mn, vecs

def aut_order(A):
    return int(pari.qfauto(gp(A))[0])

def isom(A, B):
    r = pari.qfisom(gp(A), gp(B))
    return r != 0 and str(r) != '0'

def primitive_integer(P):
    """rational matrix (Fractions) -> primitive integer matrix proportional to it."""
    n = len(P)
    den = 1
    for row in P:
        for x in row:
            den = den * x.denominator // math.gcd(den, x.denominator)
    M = [[int(x * den) for x in row] for row in P]
    g = 0
    for row in M:
        for x in row:
            g = math.gcd(g, x)
    return [[x // g for x in row] for row in M]

def solve_exact(rows, rhs):
    """exact solution of square nonsingular rational system (Gaussian elimination)."""
    N = len(rows)
    M = [[Fraction(x) for x in r] + [Fraction(b)] for r, b in zip(rows, rhs)]
    for c in range(N):
        p = next(r for r in range(c, N) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        for r in range(N):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [M[i][N] / M[i][i] for i in range(N)]

def ryshkov_vertex(G, S0=None, maxit=50):
    """Exact perfect form P (min 1) minimising tr(G P) over the Ryshkov polyhedron
    {P : P[v] >= 1 for all v in Z^n \\ 0}; G integer positive definite.  So G lies in the
    Voronoi cone C_P = cone{v v^T : v in Min P}.  Returns (P as Fractions, minimal vectors)."""
    n = len(G)
    I = idx(n)
    N = len(I)
    if S0 is None:
        S0 = [v for v in itertools.product((-1, 0, 1), repeat=n) if any(v) and next(x for x in v if x) > 0]
    S = list(S0)
    c = np.array([G[i][j] * (1 if i == j else 2) for (i, j) in I], dtype=float)
    c = c / np.abs(c).max()
    two_added = False
    for it in range(maxit):
        A = -np.array([[v[i] * v[j] * (1 if i == j else 2) for (i, j) in I] for v in S], dtype=float)
        res = linprog(c, A_ub=A, b_ub=-np.ones(len(S)), bounds=[(None, None)] * N, method='highs')
        if res.status == 3:
            # unbounded: add vectors with entries up to 2
            two_added = True
            S += [v for v in itertools.product(range(-2, 3), repeat=n) if any(v) and max(map(abs, v)) == 2 and next(x for x in v if x) > 0]
            continue
        if res.x is None:
            for meth in ('highs-ds', 'highs-ipm'):
                res = linprog(c, A_ub=A, b_ub=-np.ones(len(S)), bounds=[(None, None)] * N, method=meth)
                if res.x is not None:
                    break
            else:
                raise RuntimeError('LP failed: status %s' % res.status)
        x = res.x
        slack = -A @ x - 1
        act = [k for k in np.argsort(slack) if slack[k] < 1e-6]
        # exact solve on a basis of the active constraints
        rows = []
        for k in act:
            r = [S[k][i] * S[k][j] * (1 if i == j else 2) for (i, j) in I]
            if np.linalg.matrix_rank(np.array(rows + [r], dtype=float)) > len(rows):
                rows.append(r)
            if len(rows) == N:
                break
        if len(rows) < N:
            raise RuntimeError('degenerate LP vertex')
        sol = solve_exact(rows, [1] * N)
        P = [[None] * n for _ in range(n)]
        for (i, j), s in zip(I, sol):
            P[i][j] = P[j][i] = s
        Pi = primitive_integer(P)
        scale = Fraction(Pi[0][0]) / P[0][0] if P[0][0] != 0 else None
        if scale is None:
            k = next(k for k, (i, j) in enumerate(I) if sol[k] != 0); i, j = I[k]
            scale = Fraction(Pi[i][j]) / P[i][j]
        # check positive definiteness and minimum
        w, U = np.linalg.eigh(np.array(Pi, dtype=float))
        pd = all(int(pari.matdet(gp([r[:k] for r in Pi[:k]]))) > 0 for k in range(1, n + 1))
        if not pd:
            if w[0] > 0:
                w = np.array([-1.0]); U = np.linalg.eigh(np.array(Pi, dtype=float))[1]
            # the truncated polyhedron has a vertex outside the positive cone: add vectors
            u = U[:, 0] / np.abs(U[:, 0]).max()
            new = set()
            for t in range(1, 8):
                v = tuple(int(round(t * x)) for x in u)
                if any(v):
                    if next(x for x in v if x) < 0: v = tuple(-x for x in v)
                    new.add(v)
            if not two_added:
                new |= {v for v in itertools.product(range(-2, 3), repeat=n) if any(v) and max(map(abs, v)) == 2 and next(x for x in v if x) > 0}
                two_added = True
            S += [v for v in new if v not in S]
            continue
        mn, vecs = minvecs(Pi)
        if Fraction(mn) < scale:      # some vector violates P[v] >= 1
            S += [v for v in vecs if v not in S and tuple(-x for x in v) not in S]
            continue
        assert Fraction(mn) == scale
        return P, Pi, vecs
    raise RuntimeError('no convergence')

def in_cone(G, vecs):
    """float check G in cone{v v^T}: nonnegative least squares residual."""
    from scipy.optimize import nnls
    n = len(G)
    R = np.array([ray(v) for v in vecs], dtype=float).T
    g = np.array([G[i][j] for (i, j) in idx(n)], dtype=float)
    x, r = nnls(R, g)
    return r / np.linalg.norm(g)

def hecke_gram(n, p, rng):
    """LLL-reduced integer Gram matrix of the random index-p sublattice
    {x in Z^n : x_1 + a_2 x_2 + ... + a_n x_n = 0 mod p}, a uniform (Hecke points:
    equidistributed for the Haar measure as p -> infinity)."""
    a = [int(t) for t in rng.integers(0, p, n - 1)]
    B = [[0] * n for _ in range(n)]
    B[0][0] = p
    for k in range(1, n):
        B[k][0] = -a[k - 1]; B[k][k] = 1
    Bt = np.array(B, dtype=object)
    G = (Bt.dot(Bt.T)).tolist()
    Gp = gp(G)
    U = pari.qflllgram(Gp)
    Gr = pari.mattranspose(U) * Gp * U
    return [[int(Gr[i, j]) for j in range(n)] for i in range(n)]
