"""Voronoi's algorithm (exact): enumerate perfect forms of dimension n up to GL_n(Z) from A_n,
facets by Normaliz, facet orbits under Aut(P) (qfauto generators), neighbours by exact flips,
classification by qfisom.  usage: python voronoi.py n out.json [time_limit_s]"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfcore import *


def canon_vec(v):
    for x in v:
        if x:
            return tuple(v) if x > 0 else tuple(-y for y in v)
    return tuple(v)


def aut_gens(Pi):
    r = pari.qfauto(gp(Pi))
    n = len(Pi)
    gens = []
    for g in r[1]:
        gens.append([[int(g[i, j]) for j in range(n)] for i in range(n)])
    return int(r[0]), gens


def facet_orbits(vecs, facets, gens, n):
    vi = {canon_vec(v): k for k, v in enumerate(vecs)}
    perms = []
    for g in gens:
        perms.append([vi[canon_vec([sum(g[i][j] * v[j] for j in range(n)) for i in range(n)])] for v in vecs])
    inc = []
    for a in facets:
        inc.append(frozenset(k for k, v in enumerate(vecs) if sum(p * q for p, q in zip(a, ray(v))) == 0))
    fi = {f: k for k, f in enumerate(inc)}
    seen = [False] * len(facets)
    reps = []
    for k in range(len(facets)):
        if seen[k]:
            continue
        reps.append((k, 0))
        stack = [k]; seen[k] = True; size = 0
        while stack:
            x = stack.pop(); size += 1
            for p in perms:
                y = fi[frozenset(p[i] for i in inc[x])]
                if not seen[y]:
                    seen[y] = True; stack.append(y)
        reps[-1] = (k, size)
    return reps, inc


def A_n(n):
    return [[2 if i == j else (-1 if abs(i - j) == 1 else 0) for j in range(n)] for i in range(n)]


FACET_TIMEOUT = 1800


def enumerate_forms(n, time_limit=1200, log=print):
    t0 = time.time()
    forms = []   # dict gram, m, s, det, aut
    todo = []

    def find(Pi, m, vecs):
        key = (len(vecs), int(pari.matdet(gp(Pi))) // 1, )
        # compare h exactly: det/m^n is the invariant
        d = int(pari.matdet(gp(Pi)))
        inv = (len(vecs), Fraction(d, m ** n))
        for k, f in enumerate(forms):
            if f['inv'] == inv and isom(f['gram'], Pi):
                return k
        return None

    P0 = A_n(n)
    m0, v0 = minvecs(P0)
    forms.append(dict(gram=P0, m=m0, s=len(v0), inv=(len(v0), Fraction(int(pari.matdet(gp(P0))), m0 ** n)), vecs=v0))
    todo.append(0)
    while todo:
        if time.time() - t0 > time_limit:
            log('time limit'); break
        k = todo.pop(0)
        f = forms[k]
        Pi, m, vecs = f['gram'], f['m'], f['vecs']
        ao, gens = aut_gens(Pi)
        f['aut'] = ao
        fac = facets_normaliz(vecs, n, timeout=FACET_TIMEOUT)
        if fac is None:
            f['skipped'] = True
            log('form %d: s=%d facets timed out, skipped' % (k, f['s']))
            continue
        reps, inc = facet_orbits(vecs, fac, gens, n)
        f['nfacets'] = len(fac); f['nfacet_orbits'] = len(reps)
        f['neighbours'] = []
        for (j, size) in reps:
            Q, mq, vq = voronoi_neighbour(Pi, m, fac[j], n)
            idx_ = find(Q, mq, vq)
            if idx_ is None:
                forms.append(dict(gram=Q, m=mq, s=len(vq), inv=(len(vq), Fraction(int(pari.matdet(gp(Q))), mq ** n)), vecs=vq))
                idx_ = len(forms) - 1
                todo.append(idx_)
            f['neighbours'].append([idx_, size])
        log('form %d: s=%d aut=%d facets=%d orbits=%d -> total %d (%.0fs)' % (k, f['s'], ao, len(fac), len(reps), len(forms), time.time() - t0))
    return forms


if __name__ == '__main__':
    n = int(sys.argv[1]); out = sys.argv[2]
    tl = float(sys.argv[3]) if len(sys.argv) > 3 else 1200
    if len(sys.argv) > 4:
        FACET_TIMEOUT = float(sys.argv[4])
    pari.setrand(1)
    forms = enumerate_forms(n, tl)
    for f in forms:
        f['inv'] = [f['inv'][0], str(f['inv'][1])]
        del f['vecs']
    json.dump(forms, open(out, 'w'), indent=1)
    print('number of forms', len(forms))
