"""Volumes of the Koecher cones of perfect binary forms over real quadratic fields, and the
volume identity (FINDINGS section 10)

    sum over classes [P] of vol(C_P) / |Aut(P)/{+-1}|  =  8 pi^2 zeta_K(-1) Reg_K.

C_P = cone{v v^T : v minimal vector of P} lives in Sym_2(K (x) R) = Sym_2(R)^2; modulo
homothety the positive cone is H x H x R with coordinates (z_1, z_2, t),
t = (1/2) log(det Q_1 / det Q_2), and the volume is taken for the product of the two
hyperbolic area forms (curvature -1) with dt.

Method (floating point Monte Carlo: a NUMERICAL check, not a certificate).  For fixed
(z_1, z_2) the fibre of C_P is an interval in t (C_P is convex) of length l(z_1, z_2), read
off the exact facet normals beta_j of the cone: (rho Q(z_1), Q(z_2)) lies in C_P iff
rho p_j + q_j >= 0 for all j, with p_j = tr(sigma_1(beta_j) Q(z_1)),
q_j = tr(sigma_2(beta_j) Q(z_2)); t = log rho.  The projection of C_P to the i-th factor
lies in the ideal polygon spanned by the cusps sigma_i(x : y) of the minimal vectors
(x, y); the polygon is cut into ideal triangles (area pi), in which points are sampled
exactly uniformly for the hyperbolic area.  Hence
vol(C_P) = (k - 2)^2 pi^2 E[l], k = number of cusps.  Minimal vectors and facets are
recomputed exactly from the census form A; only the integration is numerical.  The seed is
fixed, so the output is reproducible.

usage: python analysis/cone_volume.py CENSUS.jsonl.xz OUT.jsonl [--d D1,D2,...] [--dmax N]
                                      [--samples N] [--jobs J]
"""
import json
import lzma
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from engine import linalg, polyface, qfmin          # noqa: E402
from engine.binary import BinaryForms, _normalize    # noqa: E402
from engine.field import Order                       # noqa: E402
from engine.pari import pari                         # noqa: E402
from engine.record import provenance                 # noqa: E402


def zeta_minus_one(D):
    """zeta_K(-1) for the real quadratic field of discriminant D (Siegel's formula)."""
    s = 0
    b = D % 2
    while b * b < D:
        n = (D - b * b) // 4
        sig = sum(k for k in range(1, n + 1) if n % k == 0)
        s += sig if b == 0 else 2 * sig
        b += 2
    return Fraction(s, 60)


def fibre_bound(D):
    """L_K = 2 log((1 - p)/p), where [p, 1 - p] is the range of sigma_1(pi) over the totally
    positive pi in K (x) R with Tr(pi) = 1 and Tr(pi lam^2) >= 1 for all lam in O_K \\ 0
    (the edge of the unary Ryshkov polygon with minimal vector 1).  Every fibre of every
    perfect cone has length <= L_K <= min(4 Reg_K, 2 log(4D/3)) (FINDINGS section 10).
    p = max over lam with |lam'| < 1 < |lam| of (1 - lam'^2)/(lam^2 - lam'^2) (float)."""
    s = math.sqrt(D)
    best = 0.0
    b = 1
    while b == 1 or 1.0 / ((b * s - 1) ** 2 - 1) >= best:
        for a in range(math.floor(b * s - 2), math.ceil(b * s + 2) + 1):
            if (a - b * D) % 2:
                continue
            l1, l2 = (a + b * s) / 2, (a - b * s) / 2
            if abs(l2) < 1 < abs(l1):
                best = max(best, (1 - l2 * l2) / (l1 * l1 - l2 * l2))
        b += 1
    return 2 * math.log((1 - best) / best)


def cone_data(B, A):
    """Exact data of the cone of the perfect form A, embedded: (W, betas, n_minvecs).
    W[i] = array (k, 2) of the distinct cusps at place i, as vectors sigma_i(x, y), in
    cyclic order; betas[i] = array (F, 3) of sigma_i(a, 2b, c) for the facet normals."""
    O = B.O
    mn, S = qfmin.minimum(B.gram(A))
    if mn != 1:
        raise ArithmeticError('minimum %s != 1' % mn)
    S = [_normalize(v) for v in S]
    rows = [B.row(v) for v in S]
    if linalg.rank(rows) != B.N:
        raise ArithmeticError('form is not perfect')
    fac = polyface.facets(rows)
    # distinct cusps: v ~ v' iff x y' = x' y in K
    cusps = []
    for v in S:
        x, y = B.vec(v)
        for (x2, y2) in cusps:
            if not any(s - t for s, t in zip(O.mul(x, y2), O.mul(x2, y))):
                break
        else:
            cusps.append((x, y))
    emb = [(O.embed(x), O.embed(y)) for x, y in cusps]
    W = []
    for i in range(2):
        w = np.array([[ex[i], ey[i]] for ex, ey in emb])
        ang = np.mod(np.arctan2(w[:, 1], w[:, 0]), math.pi)
        W.append(w[np.argsort(ang)])
    betas = [[], []]
    for beta, _ in fac:
        a, b, c = B.split(beta)
        ea, eb, ec = O.embed(a), O.embed(b), O.embed(c)
        for i in range(2):
            betas[i].append((ea[i], 2 * eb[i], ec[i]))
    return W, [np.array(b) for b in betas], len(S), len(fac)


def _triangle_tables(w, beta):
    """For the fan triangulation of the ideal polygon with vertices w (k, 2): the array
    T[tri, corner, facet] = beta_facet[u_corner], u the corners rescaled so that
    u_0 + u_1 = u_2 (then the triangle is g(standard triangle), g = (u_0 | u_1))."""
    k = len(w)
    T = np.empty((k - 2, 3, len(beta)))
    for t in range(k - 2):
        w0, w1, w2 = w[0], w[t + 1], w[t + 2]
        ab = np.linalg.solve(np.array([w0, w1]).T, w2)
        for c, u in enumerate((ab[0] * w0, ab[1] * w1, w2)):
            T[t, c] = beta @ np.array([u[0] * u[0], u[0] * u[1], u[1] * u[1]])
    return T


def _sample_values(T, rng, n):
    """n uniform points of the ideal polygon; returns the values beta_j(Q) (n, F)."""
    tri = rng.integers(0, T.shape[0], n)
    x = np.clip(np.sin(rng.uniform(0.0, math.pi / 2, n)) ** 2, 1e-300, 1 - 1e-16)
    y = np.sqrt(x * (1 - x)) / (1.0 - rng.uniform(0.0, 1.0, n))      # dy / y^2 above the arc
    # Q0 = (1/y) [[x^2 + y^2, x], [x, 1]] = l0 e1 e1^T + l1 e2 e2^T + l2 (e1 + e2)(e1 + e2)^T
    lam = np.stack([(x * x + y * y - x) / y, (1 - x) / y, x / y], axis=1)
    return np.einsum('nc,ncf->nf', lam, T[tri])


def cone_volume(W, betas, rng, n):
    """Monte Carlo estimate of vol(C_P): (volume, standard error, max fibre length,
    fraction of sample points with non-empty fibre)."""
    k = len(W[0])
    p = _sample_values(_triangle_tables(W[0], betas[0]), rng, n)
    q = _sample_values(_triangle_tables(W[1], betas[1]), rng, n)
    with np.errstate(divide='ignore', invalid='ignore'):
        r = -q / p
        lo = np.where(p > 0, r, 0.0).max(axis=1)
        hi = np.where(p < 0, r, np.inf).min(axis=1)
        ell = np.where((hi > lo) & (lo > 0) & np.isfinite(hi), np.log(hi) - np.log(lo), 0.0)
    ell = np.nan_to_num(ell, nan=0.0)
    area = ((k - 2) * math.pi) ** 2
    return (area * ell.mean(), area * ell.std() / math.sqrt(n), float(ell.max()),
            float((ell > 0).mean()))


def one(args):
    rec, samples = args
    t0 = time.time()
    d = rec['d']
    pol = 'x^2-x-%d' % ((d - 1) // 4) if d % 4 == 1 else 'x^2-%d' % d
    O = Order(pol)
    B = BinaryForms(O)
    rng = np.random.default_rng(1000 + d)
    reg = O.regulator()
    zeta = zeta_minus_one(O.disc)
    classes = []
    mass = var = 0.0
    for c in rec['classes']:
        A = tuple(Fraction(t) for t in c['A'])
        W, betas, nmin, nfac = cone_data(B, A)
        assert nmin == c['n_minvecs'] and nfac == c['n_facets']
        vol, se, lmax, frac = cone_volume(W, betas, rng, samples)
        w = c['aut_order'] // 2
        mass += vol / w
        var += (se / w) ** 2
        classes.append({'index': c['index'], 'vol': round(vol, 4), 'se': round(se, 4),
                        'cusps': len(W[0]), 'n_minvecs': nmin, 'aut_order': c['aut_order'],
                        'max_fibre': round(lmax, 4), 'support': round(frac, 4)})
    target = 8 * math.pi ** 2 * float(zeta) * reg
    vols = np.array([c['vol'] for c in classes])
    lk = fibre_bound(O.disc)
    max_fibre = max(c['max_fibre'] for c in classes)
    return {'d': d, 'D': O.disc, 'n_perfect': len(classes), 'zeta_minus_one': str(zeta),
            'regulator': reg, 'target': target, 'mass': mass, 'mass_se': math.sqrt(var),
            'ratio': mass / target, 'z': (mass - target) / math.sqrt(var),
            'vol_min': float(vols.min()), 'vol_median': float(np.median(vols)),
            'vol_mean': float(vols.mean()), 'vol_max': float(vols.max()),
            'max_fibre': max_fibre, 'fibre_bound': lk,
            'fibre_ok': max_fibre <= lk + 1e-3 and lk <= min(4 * reg, 2 * math.log(4 * O.disc / 3)) + 1e-9,
            'samples': samples,
            'census_status': rec['status'], 'classes': classes,
            'provenance': provenance(time.time() - t0)}


def main():
    import argparse
    import multiprocessing as mp
    p = argparse.ArgumentParser()
    p.add_argument('census')
    p.add_argument('out')
    p.add_argument('--d', default='')
    p.add_argument('--dmax', type=int, default=0)
    p.add_argument('--samples', type=int, default=200000)
    p.add_argument('--jobs', type=int, default=1)
    a = p.parse_args()
    want = {int(t) for t in a.d.split(',') if t}
    recs = []
    for line in lzma.open(a.census, 'rt'):
        r = json.loads(line)
        if r['status'] != 'CERTIFIED':
            continue
        if (want and r['d'] not in want) or (a.dmax and r['d'] > a.dmax):
            continue
        recs.append((r, a.samples))
    recs.sort(key=lambda t: t[0]['n_perfect'])
    with open(a.out, 'w') as f, mp.Pool(a.jobs) as pool:
        for r in pool.imap_unordered(one, recs):
            f.write(json.dumps(r) + '\n')
            f.flush()
            print('d=%d D=%d n=%d mass=%.5f +- %.5f target=%.5f ratio=%.5f z=%+.2f vol[min,med,max]=%.3f %.3f %.3f '
                  'max_fibre=%.2f L_K=%.2f (4 Reg=%.2f) %s %.0fs' % (
                      r['d'], r['D'], r['n_perfect'], r['mass'], r['mass_se'], r['target'], r['ratio'], r['z'],
                      r['vol_min'], r['vol_median'], r['vol_max'], r['max_fibre'], r['fibre_bound'],
                      4 * r['regulator'], 'ok' if r['fibre_ok'] else 'FIBRE BOUND VIOLATED',
                      r['provenance']['seconds']), flush=True)


if __name__ == '__main__':
    main()
