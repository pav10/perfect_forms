"""Numerical check of the proof that n_2(K) >= c zeta_K(-1) Reg_K (FINDINGS section 10,
"positive proportion of balanced points").

For a point Q = (Q_1, Q_2) of the cone C_P of a perfect binary form P (minimum 1) put
A = tr(P_1 Q_1), B = tr(P_2 Q_2), S = Q^{-1} and gamma(S) = m(S)/N(det S)^(1/4), m(S) the
minimum of Tr S[v] on O_K^2 \\ 0.  The proof uses

  (1)  A + B <= 4/m(S)                      (S/m(S) has minimum 1, <S, Q> = 4),
  (2)  A B >= (2/D) N(det Q)^(1/2)          (AM-GM and Hermite: N(det P) >= 1/(4 D^2)),
  (3)  hence sqrt(A/B) + sqrt(B/A) <= 2 sqrt(2) sqrt(D)/gamma(S),
  (4)  Siegel's mean value theorem: the mean number of v != 0 with
       Tr S[v] <= theta sqrt(D) N(det S)^(1/4) is (pi^2/2) theta^2.

This script samples points of the quotient GL_2(O_K) \\ H x H x R uniformly for vol (classes
with weight vol(C_P)/|Aut(P)/+-1|, as in cone_volume.py, a uniform point of each fibre) and
checks (1)-(3) at every point and (4) on average; it also reports the proportion of points
with gamma(S) >= theta sqrt(D), which the proof bounds below by 1 - (pi^2/4) theta^2.
Floating point Monte Carlo with a fixed seed: a numerical check, not a certificate.

usage: python analysis/fibre_average.py CENSUS.jsonl.xz OUT.jsonl SAMPLES d [d ...] [--jobs J]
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
sys.path.insert(0, HERE)

import cone_volume as cv                             # noqa: E402
from engine.binary import BinaryForms                # noqa: E402
from engine.field import Order                       # noqa: E402
from engine.pari import pari                         # noqa: E402
from engine.record import provenance                 # noqa: E402

THETAS = (0.27, 0.5, 0.7)


def constant(theta, rays=15):
    """c(theta) with n_2(K) >= c zeta_K(-1) Reg_K: (1 - pi^2 theta^2/4) 8 / (4 (rays-2)^2 log kappa),
    kappa + 1/kappa = 2 sqrt(2)/theta."""
    s = 2 * math.sqrt(2) / theta
    kappa = (s + math.sqrt(s * s - 4)) / 2
    return (1 - math.pi ** 2 * theta ** 2 / 4) * 8 / (4 * (rays - 2) ** 2 * math.log(kappa))


def rational_check(n=3, points=2000, seed=1):
    """Steps (1)-(3) of the rank-n argument for K = Q and the perfect form A_n (minimum 1):
    for random Q in its cone, tr(P Q) <= n/m(S) and
    (arithmetic mean)/(geometric mean) of the eigenvalues of P Q <= gamma_n/gamma(S), S = Q^{-1}.
    Returns the largest ratio of the two sides of the last inequality (must be <= 1)."""
    hermite = {2: (4 / 3) ** 0.5, 3: 2 ** (1 / 3), 4: 2 ** 0.5}[n]
    P = (np.eye(n) * 2 - np.eye(n, k=1) - np.eye(n, k=-1)) / 2
    vecs = [np.array([1.0 if i <= k <= j else 0.0 for k in range(n)]) for i in range(n) for j in range(i, n)]
    assert all(abs(v @ P @ v - 1) < 1e-12 for v in vecs)
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(points):
        lam = rng.exponential(size=len(vecs)) ** rng.integers(1, 6)
        Q = sum(l * np.outer(v, v) for l, v in zip(lam, vecs))
        S = np.linalg.inv(Q)
        G = pari.matrix(n, n, [float(t) for t in ((S + S.T) / 2).flatten()])
        m = float(pari.qfminim(G, None, 1, 2)[1])
        ev = np.linalg.eigvals(P @ Q).real
        if not ev.sum() <= n / m * (1 + 1e-6):
            raise ArithmeticError('step (1) fails')
        gamma = m / np.linalg.det(S) ** (1 / n)
        worst = max(worst, ev.mean() / np.exp(np.log(ev).mean()) * gamma / hermite)
    return worst


def _corners(w):
    out = []
    for t in range(len(w) - 2):
        w0, w1, w2 = w[0], w[t + 1], w[t + 2]
        ab = np.linalg.solve(np.array([w0, w1]).T, w2)
        out.append(np.array([ab[0] * w0, ab[1] * w1, w2]))
    return np.array(out)


def _sample(corn, rng, n):
    """n uniform points of the ideal polygon, as positive definite matrices (n, 2, 2)."""
    tri = rng.integers(0, corn.shape[0], n)
    x = np.clip(np.sin(rng.uniform(0.0, math.pi / 2, n)) ** 2, 1e-300, 1 - 1e-16)
    y = np.sqrt(x * (1 - x)) / (1.0 - rng.uniform(0.0, 1.0, n))
    lam = np.stack([(x * x + y * y - x) / y, (1 - x) / y, x / y], axis=1)
    u = corn[tri]
    return np.einsum('nc,nci,ncj->nij', lam, u, u)


def _values(Q, beta):
    return Q[:, 0, 0][:, None] * beta[:, 0] + Q[:, 0, 1][:, None] * beta[:, 1] + Q[:, 1, 1][:, None] * beta[:, 2]


def one(args):
    rec, samples = args
    t0 = time.time()
    d = rec['d']
    O = Order('x^2-x-%d' % ((d - 1) // 4) if d % 4 == 1 else 'x^2-%d' % d)
    B = BinaryForms(O)
    D = O.disc
    rng = np.random.default_rng(2000 + d)
    E = np.array(O.E)
    M = np.zeros((4, 4))                 # O^2 -> R^4, coordinates (sigma_1 x, sigma_1 y, sigma_2 x, sigma_2 y)
    M[0, :2] = M[1, 2:] = E[0]
    M[2, :2] = M[3, 2:] = E[1]
    tmax = max(THETAS)
    total = 0.0
    good = {t: 0.0 for t in THETAS}
    count = {t: 0.0 for t in THETAS}
    worst = 0.0
    points = failed = 0
    for c in rec['classes']:
        A = tuple(Fraction(t) for t in c['A'])
        W, betas, _, _ = cv.cone_data(B, A)
        a, b, cc = (O.embed(t) for t in B.split(A))
        P = [np.array([[a[i], b[i]], [b[i], cc[i]]]) for i in range(2)]
        area = ((len(W[0]) - 2) * math.pi) ** 2
        w = c['aut_order'] // 2
        Q1, Q2 = _sample(_corners(W[0]), rng, samples), _sample(_corners(W[1]), rng, samples)
        p, q = _values(Q1, betas[0]), _values(Q2, betas[1])
        with np.errstate(all='ignore'):
            r = -q / p
            lo = np.where(p > 0, r, 0.0).max(axis=1)
            hi = np.where(p < 0, r, np.inf).min(axis=1)
        for i in np.nonzero((hi > lo) & (lo > 0) & np.isfinite(hi))[0]:
            wt = area * math.log(hi[i] / lo[i]) / (samples * w)
            Qa, Qb = lo[i] * (hi[i] / lo[i]) ** rng.uniform() * Q1[i], Q2[i]
            ndq = np.linalg.det(Qa) * np.linalg.det(Qb)
            S = np.zeros((4, 4))
            S[:2, :2], S[2:, 2:] = np.linalg.inv(Qa), np.linalg.inv(Qb)
            S *= ndq ** 0.25                                   # N(det S) = 1
            G = M.T @ S @ M
            G = pari.matrix(4, 4, [float(t) for t in ((G + G.T) / 2).flatten()])
            try:
                gamma = float(pari.qfminim(G, None, 1, 2)[1])
                short = {t: int(pari.qfminim(G, t * math.sqrt(D), 0, 2)[0]) for t in THETAS}
            except Exception:
                failed += 1                                    # ill-conditioned point near a cusp
                continue
            Aa, Bb = float(np.trace(P[0] @ Qa)), float(np.trace(P[1] @ Qb))
            if not (Aa + Bb <= 4 / (gamma * ndq ** -0.25) * (1 + 1e-6)):
                raise ArithmeticError('inequality (1) fails: d=%d class %d' % (d, c['index']))
            if not (Aa * Bb >= (2 / D) * math.sqrt(ndq) * (1 - 1e-6)):
                raise ArithmeticError('inequality (2) fails: d=%d class %d' % (d, c['index']))
            u = math.sqrt(Aa / Bb)
            worst = max(worst, (u + 1 / u) * gamma / (2 * math.sqrt(2 * D)))
            points += 1
            total += wt
            for t in THETAS:
                good[t] += wt * (gamma >= t * math.sqrt(D))
                count[t] += wt * short[t]
    return {'d': d, 'D': D, 'n_perfect': len(rec['classes']), 'samples': samples, 'points': points,
            'failed_points': failed, 'worst_ratio_3': worst,
            'good_fraction': {str(t): good[t] / total for t in THETAS},
            'good_bound': {str(t): 1 - math.pi ** 2 * t * t / 4 for t in THETAS},
            'mean_short_vectors': {str(t): count[t] / total for t in THETAS},
            'siegel': {str(t): math.pi ** 2 * t * t / 2 for t in THETAS},
            'provenance': provenance(time.time() - t0)}


def main():
    import argparse
    import multiprocessing as mp
    p = argparse.ArgumentParser()
    p.add_argument('census')
    p.add_argument('out')
    p.add_argument('samples', type=int)
    p.add_argument('d', type=int, nargs='+')
    p.add_argument('--jobs', type=int, default=1)
    a = p.parse_args()
    recs = [(r, a.samples) for r in map(json.loads, lzma.open(a.census, 'rt'))
            if r['d'] in a.d and r['status'] == 'CERTIFIED']
    print('constants: c(0.27) = %.5f (15 rays), %.5f (12 rays)' % (constant(0.27), constant(0.27, 12)))
    with open(a.out, 'a') as f, mp.Pool(a.jobs) as pool:
        for r in pool.imap_unordered(one, recs):
            f.write(json.dumps(r) + '\n')
            f.flush()
            print('d=%d D=%d points=%d failed=%d worst(3)=%.3f | theta: good >= bound | short vectors ~ Siegel' % (
                r['d'], r['D'], r['points'], r['failed_points'], r['worst_ratio_3']))
            for t in map(str, THETAS):
                print('   %s: %.3f >= %.3f | %.3f ~ %.3f' % (t, r['good_fraction'][t], r['good_bound'][t],
                                                             r['mean_short_vectors'][t], r['siegel'][t]), flush=True)


if __name__ == '__main__':
    main()
