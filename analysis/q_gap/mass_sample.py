"""Mass-typical perfect forms: Haar-random lattice Gram G (Hecke points, index p = 2^61-1
sublattice of Z^n), P = exact Ryshkov vertex (G in C_P).  Sample k uses
rng = default_rng([seed, n, k]).  nu exact (det W if simplicial, Normaliz with timeout if
s <= N + smax_extra), greedy lower bound, Urysohn upper bound.
usage: python mass_sample.py n M seed out.jsonl [procs] [nu_timeout] [smax_extra] [k0] [place_time]"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfcore import *
from multiprocessing import Pool

P61 = 2 ** 61 - 1
PLACE_TIME = 15
CACHE = []   # per worker process: classes already treated (same invariants and qfisom)


def one(args):
    n, seed, k, nu_timeout, smax_extra = args
    pari.setrand(1)
    rng = np.random.default_rng([seed, n, k])
    t = time.time()
    G = hecke_gram(n, P61, rng)
    try:
        Pi, m, vecs = ryshkov_vertex2(G)
    except Exception as e:
        return dict(n=n, k=k, seed=seed, error=str(e), G=G)
    N = Nof(n)
    d = int(pari.matdet(gp(Pi)))
    inv = (len(vecs), Fraction(d, m ** n))
    for (inv2, gram2, rec2) in CACHE:
        if inv2 == inv and isom(gram2, Pi):
            r = dict(rec2)
            r.update(k=k, seed=seed, t_total=time.time() - t, inv=[len(vecs), str(inv[1])], cached=True, gram=Pi)
            return r
    r = record(Pi, m, vecs, nu_timeout=(nu_timeout if len(vecs) <= N + smax_extra else 0), place_time=PLACE_TIME)
    r.update(k=k, seed=seed, t_total=time.time() - t,
             inv=[len(vecs), str(Fraction(r['det'], m ** n))])
    CACHE.append((inv, Pi, r))
    return r


if __name__ == '__main__':
    n, M, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    procs = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    nt = float(sys.argv[6]) if len(sys.argv) > 6 else 20
    sx = int(sys.argv[7]) if len(sys.argv) > 7 else 12
    k0 = int(sys.argv[8]) if len(sys.argv) > 8 else 0
    PLACE_TIME = float(sys.argv[9]) if len(sys.argv) > 9 else PLACE_TIME
    t0 = time.time()
    with Pool(procs) as pool, open(out, 'w') as f:
        for r in pool.imap_unordered(one, [(n, seed, k, nt, sx) for k in range(k0, k0 + M)]):
            f.write(json.dumps(r) + '\n'); f.flush()
    print('done', n, M, time.time() - t0)
