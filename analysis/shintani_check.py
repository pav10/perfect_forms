"""Arithmetic check of the unary Voronoi fan: partial zeta coefficients (FINDINGS section 10).

The Voronoi cones C_alpha = cone{x^2 : x minimal vector of alpha} of the perfect unary
forms tile the totally positive orthant of K (x) R, and the classes modulo E^2
(E = O_K^x) are a fundamental domain for the squares of units.  Hence every totally
positive beta in O_K lies, modulo E^2, in exactly one half-open cone C*_alpha of the class
representatives, and (Shintani's method)

    a(n) := sum over classes of #{beta in O_K, beta in C*_alpha, N(beta) = n}
          = [E_+ : E^2] #{integral ideals of norm n in the trivial narrow class}.

Half-open cones (Colmez's trick): beta is in C* iff beta + eps e_0 is in the interior of C for
all small eps > 0, e_0 the first coordinate vector of R^m.  E^2 acts by positive diagonal
matrices, which preserve the direction e_0, and no wall contains e_0 (a wall is spanned by
elements of K), so the C* over all cones partition the orthant, equivariantly.

Left side: direct enumeration of the lattice points of each cone of norm <= NMAX; membership
is exact (integer facet inequalities, exact signs, exact norms); floating point only bounds
the search box, with a safety margin.  Right side: PARI's bnfisintnorm and the signs of the
units; when the narrow class number is 1 it is also compared with the Dirichlet coefficients
of zeta_K (dirzetak), which do not use the unit group.  A missing, duplicated or wrong cone
changes a(n).  The status is CERTIFIED only relative to PARI's bnfinit (rule 1: this is a
check of the fan, not one of the record certificates).

Fields with a cone too thin for the box search are reported as SKIPPED, not as passed.

usage: python analysis/shintani_check.py NMAX POL [POL ...]
"""
import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from engine import linalg                 # noqa: E402
from engine.field import Order            # noqa: E402
from engine.pari import pari              # noqa: E402
from engine.unary import Voronoi          # noqa: E402


BOX_LIMIT = 2e7          # the search box of a thin cone can be huge: such fields are skipped


class BoxTooLarge(Exception):
    pass


def lattice_points(O, P, nmax):
    """Exact list of beta in O with beta in C*_P and N(beta) <= nmax, as (norm, coords)."""
    m = O.m
    R = np.array([O.embed(O.sq(x)) for x in P.minvecs])               # rays (k, m), positive
    # x_i / x_k <= rho_ik on the cone, hence x_i^m <= N(x) prod_k rho_ik
    rho = (R[:, :, None] / R[:, None, :]).max(axis=0)
    bound = (nmax * rho.prod(axis=1)) ** (1.0 / m) * (1 + 1e-9) + 1e-9
    Einv = np.abs(np.linalg.inv(O.E))
    cmax = np.floor(Einv @ bound + 1e-9).astype(int)
    if float(np.prod(2.0 * cmax + 1)) > BOX_LIMIT:
        raise BoxTooLarge
    grids = np.meshgrid(*[np.arange(-c, c + 1) for c in cmax], indexing='ij')
    C = np.stack([g.ravel() for g in grids], axis=1)
    S = C @ O.E.T
    ok = np.all(S > 0, axis=1) & np.all(S <= bound, axis=1) & (S.prod(axis=1) <= nmax + 0.5)
    signs = [O.sign_at(b, 0) for b, _ in P.facets]                     # sigma_0 of the facet normals
    assert all(signs)
    out = []
    for c in C[ok]:
        beta = tuple(int(t) for t in c)
        n = O.norm(beta)
        if n > nmax or n <= 0 or not O.totally_positive(beta):
            continue
        row = tuple(sum(beta[p] * O.T[l][p] for p in range(m)) for l in range(m))
        vals = [linalg.dot(row, b) for b, _ in P.facets]
        if all(v > 0 or (v == 0 and s > 0) for v, s in zip(vals, signs)):
            out.append((int(n), beta))
    return out


def expected(O, nmax):
    """[E_+ : E^2] and the list a(n), n = 0..nmax, from bnfisintnorm and unit signs."""
    fu = O.fundamental_units()
    minus = tuple(-t for t in O.one)
    reps = []
    for bits in itertools.product((0, 1), repeat=len(fu) + 1):
        u = O.one
        for b, g in zip(bits, [minus] + list(fu)):
            if b:
                u = O.mul(u, g)
        reps.append(u)
    index = sum(O.totally_positive(u) for u in reps)
    a = [0] * (nmax + 1)
    for n in range(1, nmax + 1):
        for z in pari.bnfisintnorm(O.bnf, n):
            b = O.from_alg(pari.Mod(z, O.pol))
            a[n] += sum(O.totally_positive(O.mul(u, b)) for u in reps)
    return index, a


def check(pol, nmax):
    O = Order(pol)
    V = Voronoi(O).run()
    a = [0] * (nmax + 1)
    for P in V.classes:
        for n, _ in lattice_points(O, P, nmax):
            a[n] += 1
    index, e = expected(O, nmax)
    ok = a == e
    h, hplus = O.class_number(), int(pari.bnfnarrow(O.bnf)[0])
    assert hplus == h * index
    dz = None
    if hplus == 1:
        dz = [0] + [int(t) for t in pari.dirzetak(pari.nfinit(O.pol), nmax)]
        ok = ok and a == dz
    return {'pol': pol, 'D': O.disc, 'n_classes': len(V.classes), 'h': h, 'h_narrow': hplus,
            'index_Eplus_E2': index, 'nmax': nmax, 'points': sum(a), 'a': a,
            'dirzetak_compared': dz is not None, 'ok': ok}


def main():
    nmax = int(sys.argv[1])
    bad = 0
    for pol in sys.argv[2:]:
        try:
            r = check(pol, nmax)
        except BoxTooLarge:
            print('%s SKIPPED (search box too large)' % pol, flush=True)
            continue
        bad += not r['ok']
        nz = ' '.join('%d:%d' % (n, c) for n, c in enumerate(r['a']) if c)
        print('%s D=%d classes=%d h=%d h+=%d [E+:E^2]=%d points=%d dirzetak=%s %s\n   a(n): %s' % (
            r['pol'], r['D'], r['n_classes'], r['h'], r['h_narrow'], r['index_Eplus_E2'], r['points'],
            r['dirzetak_compared'], 'OK' if r['ok'] else 'MISMATCH', nz), flush=True)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
