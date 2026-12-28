"""Search for perfect forms with small excess (log nu - N log h)/N  (a direct test of
Conjecture G, quantitative perfection) by a walk on simplicial perfect forms: at each step all
N neighbours are computed; the walk moves to the simplicial neighbour of smallest excess if
that improves the current excess, otherwise (with prob. 1) to a uniformly random simplicial
neighbour.  Start: the sampled mass-typical form with fewest minimal vectors, then walk2-style
descent in s until simplicial.  usage: python descent.py n steps seed out.jsonl [wall_s]"""
import sys, os, json, time
import os as _os
QGAP = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))), 'data', 'derived', 'q_gap') + '/'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfcore import *
from walk import lll_reduce


def excess_simplicial(Q, mq, vq, n):
    N = Nof(n)
    nu = abs(int(flint.fmpz_mat([ray(v) for v in vq]).det()))
    lh = logh(Q, mq)
    return (math.log(nu) - N * lh) / N, nu, lh


def main():
    n, steps, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    wall = float(sys.argv[5]) if len(sys.argv) > 5 else 1500
    N = Nof(n)
    rng = np.random.default_rng(seed)
    pari.setrand(1)
    t0 = time.time()
    # start: simplicial form from the walk3 file if present
    W = [json.loads(l) for l in open(QGAP + 'walk3_n%d.jsonl' % n)]
    W = [r for r in W if 's' in r and r['s'] == N]
    Pi = W[0]['gram']
    m, vecs = minvecs(Pi)
    best = (9, None)
    f = open(out, 'w')
    seen = set()
    for step in range(steps):
        if time.time() - t0 > wall:
            break
        ex, nu, lh = excess_simplicial(Pi, m, vecs, n)
        if ex < best[0]:
            best = (ex, Pi)
        fac = facets_simplicial(vecs, n)
        nb = []
        for a in fac:
            Q, mq, vq = voronoi_neighbour(Pi, m, a, n)
            if len(vq) == N:
                e2, nu2, lh2 = excess_simplicial(Q, mq, vq, n)
                nb.append((e2, Q, mq, vq, nu2, lh2))
        rec = dict(step=step, n=n, N=N, excess_perN=ex, nu=nu, logh=lh, gram=Pi, n_simplicial_nb=len(nb), t=time.time() - t0)
        f.write(json.dumps(rec) + '\n'); f.flush()
        print(step, 'exc/N=%.4f nu=%d logh=%.4f simpl_nb=%d best=%.4f %.0fs' % (ex, nu, lh, len(nb), best[0], time.time() - t0), flush=True)
        if not nb:
            break
        nb.sort(key=lambda x: x[0])
        key = lambda Q: (round(logh(Q, minvecs(Q)[0]), 12))
        cand = [x for x in nb if round(x[5], 10) not in seen]
        if cand and cand[0][0] < ex - 1e-12:
            ch = cand[0]
        else:
            ch = nb[int(rng.integers(len(nb)))]
        seen.add(round(lh, 10))
        Pi = lll_reduce(ch[1]); m, vecs = minvecs(Pi)
    f.close()
    print('best', best[0], best[1])


if __name__ == '__main__':
    main()
