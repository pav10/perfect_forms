"""The limit object of FINDINGS section 10: perfect forms of a random lattice of R^4 relative to
the splitting R^4 = R^2 + R^2.

For a lattice L in R^4 let T be the 6-dimensional space of block forms P = P_1 + P_2 (P_i a
binary form on the i-th R^2) and R(L) = {P in T : P[x] >= 1 for all x in L \\ 0}.  For
L = g O_K^2 (K real quadratic, R^4 = K (x) R^2) the vertices of R(L) are the perfect binary
forms over O_K, transported by g, and their cones are the Koecher cones.  For a general L the
same definitions make sense; this script samples L (approximately) from the invariant
probability measure on the space of lattices and computes

    P(L)  = the vertex of R(L) minimising tr P   (its cone contains the identity form),
    W(L)  = the volume of the cone of P(L), in the measure of analysis/cone_volume.py.

If the lattices of the binary forms over O_K equidistribute as D_K -> infinity (FINDINGS
section 10) then  n_2(K) / (8 pi^2 zeta_K(-1) Reg_K)  ->  E[1/W(L)].

Random lattices: L = {x in Z^4 : a.x = 0 mod p}, a random, p a large prime, rotated by a
Haar random orthogonal matrix and rescaled to covolume 1 (Hecke points: equidistributed as
p -> infinity).  Floating point throughout: a NUMERICAL experiment, not a certificate.
Needs scipy (linear programming).

usage: python analysis/haar_cones.py OUT.jsonl N [--p P] [--samples S] [--seed SEED] [--jobs J]
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from engine import pari as ep                     # noqa: E402
from engine.pari import pari                      # noqa: E402
from cone_volume import cone_volume               # noqa: E402

EPS = 1e-6      # above the feasibility tolerance of the LP solver


def random_lattice(rng, p):
    """Rows of the result: a basis of a random lattice of covolume 1."""
    B = np.eye(4)
    B[0, 0] = p
    B[1:, 0] = -rng.integers(0, p, 3)
    q, r = np.linalg.qr(rng.normal(size=(4, 4)))
    q = q * np.sign(np.diag(r))                   # Haar measure on O(4)
    return (B @ q) / p ** 0.25


def _reduce(B):
    G = B @ B.T
    U = pari.qflllgram(ep.matrix(4, 4, [float(t) for t in ((G + G.T) / 2).flatten()]))
    U = np.array([[int(U[i, j]) for j in range(4)] for i in range(4)])
    return U.T @ B


def _short(B, P, bound):
    """Lattice vectors x (rows, one of each pair +-x) with P[x] <= bound."""
    G = B @ P @ B.T
    r = pari.qfminim(ep.matrix(4, 4, [float(t) for t in ((G + G.T) / 2).flatten()]), bound, None, 2)
    M = r[2]
    n = len(M)
    if n == 0:
        return np.zeros((0, 4))
    C = np.array([[int(M[j][i]) for i in range(4)] for j in range(n)])
    return C @ B


def _rows(X):
    """The linear forms P -> P[x] on T, coordinates (P_1: a, b, c; P_2: a, b, c) with
    P_i = [[a, b], [b, c]]."""
    return np.stack([X[:, 0] ** 2, 2 * X[:, 0] * X[:, 1], X[:, 1] ** 2,
                     X[:, 2] ** 2, 2 * X[:, 2] * X[:, 3], X[:, 3] ** 2], axis=1)


def _form(p):
    P = np.zeros((4, 4))
    P[0, 0], P[0, 1], P[1, 0], P[1, 1] = p[0], p[1], p[1], p[2]
    P[2, 2], P[2, 3], P[3, 2], P[3, 3] = p[3], p[4], p[4], p[5]
    return P


def vertex(B):
    """The vertex of R(L) minimising the trace: (P as 6 coordinates, minimal vectors)."""
    from scipy.optimize import linprog
    B = _reduce(B)
    m = float(pari.qfminim(ep.matrix(4, 4, [float(t) for t in (B @ B.T).flatten()]), None, 1, 2)[1])
    R = 8 * m
    X = _short(B, np.eye(4), R)
    cost = np.array([1.0, 0, 1, 1, 0, 1])
    for _ in range(60):
        res = linprog(cost, A_ub=-_rows(X), b_ub=-np.ones(len(X)), bounds=[(None, None)] * 6,
                      method='highs')
        ok = res.status == 0
        if ok:
            P = _form(res.x)
            ok = np.linalg.eigvalsh(P).min() > 1e-12
        if not ok:
            R *= 2
            X = _short(B, np.eye(4), R)
            continue
        Y = _short(B, P, 1 - EPS)
        if len(Y) == 0:
            S = _short(B, P, 1 + EPS)
            return res.x, S
        X = np.concatenate([X, Y])
    raise ArithmeticError('no vertex found')


def cone_weight(S, rng, samples):
    """Volume of the cone of the block rank one forms of the 6 minimal vectors S."""
    R = np.stack([S[:, 0] ** 2, S[:, 0] * S[:, 1], S[:, 1] ** 2,
                  S[:, 2] ** 2, S[:, 2] * S[:, 3], S[:, 3] ** 2], axis=0)     # columns = rays
    Rinv = np.linalg.inv(R)
    W = []
    for i in range(2):
        w = S[:, 2 * i:2 * i + 2]
        W.append(w[np.argsort(np.mod(np.arctan2(w[:, 1], w[:, 0]), math.pi))])
    # coordinates (Q11, Q12, Q22) of a point of the cone: lambda = Rinv q
    return cone_volume(W, [Rinv[:, :3], Rinv[:, 3:]], rng, samples)


def one(args):
    seed, n, p, samples = args
    rng = np.random.default_rng(seed)
    pari.setrand(1)
    out = []
    for _ in range(n):
        B = random_lattice(rng, p)
        x, S = vertex(B)
        rec = {'n_minvecs': len(S), 'trace': float(x[0] + x[2] + x[3] + x[5])}
        if len(S) == 6:
            lam = np.linalg.solve(_rows(S).T, np.array([1.0, 0, 1, 1, 0, 1]))
            rec['identity_in_cone'] = bool(lam.min() > -1e-7)
            v, se, mx, frac = cone_weight(S, rng, samples)
            rec.update(vol=v, se=se, max_fibre=mx)
        out.append(rec)
    return out


def main():
    import argparse
    import multiprocessing as mp
    a = argparse.ArgumentParser()
    a.add_argument('out')
    a.add_argument('n', type=int)
    a.add_argument('--p', type=int, default=1000003)
    a.add_argument('--samples', type=int, default=20000)
    a.add_argument('--seed', type=int, default=1)
    a.add_argument('--jobs', type=int, default=1)
    a = a.parse_args()
    chunk = 250
    tasks = [(a.seed * 100000 + i, chunk, a.p, a.samples) for i in range((a.n + chunk - 1) // chunk)]
    recs = []
    with open(a.out, 'w') as f, mp.Pool(a.jobs) as pool:
        for out in pool.imap(one, tasks):
            for r in out:
                f.write(json.dumps(r) + '\n')
            recs += out
    summary(recs)


def summary(recs):
    good = [r for r in recs if r['n_minvecs'] == 6]
    w = np.array([r['vol'] for r in good])
    inv = 1 / w
    print('lattices %d, with exactly 6 pairs of minimal vectors %d, identity in cone %d' % (
        len(recs), len(good), sum(r['identity_in_cone'] for r in good)))
    print('E[1/W] = %.4f +- %.4f   8 pi^2 E[1/W] = %.2f +- %.2f' % (
        inv.mean(), inv.std() / math.sqrt(len(w)), 8 * math.pi ** 2 * inv.mean(),
        8 * math.pi ** 2 * inv.std() / math.sqrt(len(w))))
    print('W: mean %.3f, quantiles 10/50/90/99%%: %s, max %.2f, min %.4f, max fibre %.2f' % (
        w.mean(), np.round(np.quantile(w, [0.1, 0.5, 0.9, 0.99]), 3), w.max(), w.min(),
        max(r['max_fibre'] for r in good)))


if __name__ == '__main__':
    main()
