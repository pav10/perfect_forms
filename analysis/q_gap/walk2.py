"""Simplicial-preferring random walk on the Voronoi graph (exact flips).
From a simplicial form (s = N) the N facets (columns of W^-1) are tried in random order and
the walk moves to the first simplicial neighbour; if none of the N neighbours is simplicial
it moves to the neighbour with the fewest minimal vectors (a 'bridge').  From a non-simplicial
form, K facets are drawn (random LP over the polar cone / ray shooting) and the walk moves to
the drawn neighbour with the fewest minimal vectors.  Start: A_n.
Biased: the walk is confined to (near-)simplicial forms; it is NOT uniform over classes.
usage: python walk2.py n steps seed out.jsonl [wall_s] [K] [nu_timeout] [start_mass]
(start_mass: start from the sampled mass-typical form with the fewest minimal vectors)"""
import sys, os, json, time
import os as _os
QGAP = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))), 'data', 'derived', 'q_gap') + '/'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfcore import *
from voronoi import A_n
from walk import lll_reduce


FT = 10


def main():
    n, steps, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    wall = float(sys.argv[5]) if len(sys.argv) > 5 else 2400
    K = int(sys.argv[6]) if len(sys.argv) > 6 else 6
    ntime = float(sys.argv[7]) if len(sys.argv) > 7 else 5
    N = Nof(n)
    rng = np.random.default_rng(seed)
    pari.setrand(1)
    t0 = time.time()
    Pi = A_n(n)
    if len(sys.argv) > 8 and sys.argv[8] == 'start_mass':
        # start from the sampled mass-typical form with the fewest minimal vectors
        Rm = [json.loads(l) for l in open(QGAP + 'mass_n%d.jsonl' % n)]
        Rm = [r for r in Rm if 's' in r]
        Pi = min(Rm, key=lambda r: r['s'])['gram']
    m, vecs = minvecs(Pi)
    f = open(out, 'w')
    for step in range(steps + 1):
        if time.time() - t0 > wall:
            break
        r = record(Pi, m, vecs, nu_timeout=ntime, want_aut=(len(vecs) <= 3 * N), place_time=ntime)
        r.update(step=step, seed=seed, gram=Pi)
        cands = []
        if len(vecs) == N:
            fac = facets_simplicial(vecs, n)
            order = list(rng.permutation(N))
            tried = []
            chosen = None
            for j in order:
                Q, mq, vq = voronoi_neighbour(Pi, m, fac[j], n)
                tried.append(len(vq))
                cands.append((len(vq), Q, mq, vq))
                if len(vq) == N:
                    chosen = cands[-1]
                    break
            if chosen is None:
                chosen = min(cands, key=lambda c: c[0]); r['move'] = 'bridge'
            else:
                r['move'] = 'simplicial'
            r['tried_s'] = tried
        else:
            fac = facets_normaliz(vecs, n, timeout=FT) if len(vecs) <= N + 20 else None
            if fac is not None:
                # prefer facets with N-1 rays (only these can have a simplicial neighbour)
                R_ = [ray(v) for v in vecs]
                inc = [sum(1 for x in R_ if sum(p * q for p, q in zip(a, x)) == 0) for a in fac]
                small = [a for a, c in zip(fac, inc) if c == N - 1] or fac
                pick = [small[int(rng.integers(len(small)))] for _ in range(K)]
                r['facet_sampler'] = 'normaliz_minimal_incidence'
            else:
                pick = []
                R_ = np.array([ray(v) for v in vecs], dtype=float)
                for _ in range(K):
                    try:
                        if _ % 2:
                            # shoot from a point near a random ray
                            k0 = int(rng.integers(len(vecs)))
                            x0 = 0.9 * R_[k0] + 0.1 * R_.mean(0)
                            pick.append(random_facet_shoot(vecs, n, rng, x0=x0))
                        else:
                            pick.append(random_facet_shoot(vecs, n, rng))
                    except RuntimeError:
                        continue
                r['facet_sampler'] = 'shoot'
            for a in pick:
                Q, mq, vq = voronoi_neighbour(Pi, m, a, n)
                cands.append((len(vq), Q, mq, vq))
                if len(vq) == N:
                    break
            chosen = min(cands, key=lambda c: c[0]); r['move'] = 'from_nonsimplicial'
            r['tried_s'] = [c[0] for c in cands]
        r['t'] = time.time() - t0
        f.write(json.dumps(r) + '\n'); f.flush()
        print(step, 's=%d' % r['s'], 'logh=%.3f' % r['logh'], 'nu=%s' % r['nu'],
              'exc/N=%s' % (None if r.get('excess_perN') is None else round(r['excess_perN'], 3)),
              r['move'], r['tried_s'][:8], '%.0fs' % r['t'], flush=True)
        _, Q, mq, vq = chosen
        Pi = lll_reduce(Q)
        m, vecs = minvecs(Pi)
    f.close()


if __name__ == '__main__':
    main()
