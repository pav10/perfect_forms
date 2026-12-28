"""Final cone-volume runs.  usage: python volfinal.py NAME TOTAL ALPHA SEED OUT.json [REPS]
mu(C_P) = Lebesgue measure (coords q_ij, i<=j) of {Q in C_P : det Q <= 1}.
Placing triangulation; per simplex the 'region' estimator of integ.weights_radial (exact
radial integration from the vertex with the largest barycentric coordinate, Dirichlet-mixture
importance sampling of the opposite facet).  Simplices are drawn with probabilities from a
pilot run (defensive mixture with |det R_s|).  REPS independent replicates (seeds SEED+1..)
give the replicate standard error."""
import sys, json, time
import numpy as np
import integ
from integ import triangulate, weights_radial, hill
from common import minvecs, ray, aut_order, is_perfect, pari, gp
from vol import FORMS
integ.MIX = [(0.3, None), (0.2, 0.25), (0.2, 0.4), (0.15, 0.6), (0.15, 1.0)]

def run(name, total, alpha, seed, reps=10, pilot=8, chunk=100000):
    A = FORMS[name]
    n = len(A)
    t0 = time.time()
    perf, mn, vecs = is_perfect(A)
    assert perf
    V = np.array(vecs, dtype=float)
    R = np.array([ray(v) for v in vecs], dtype=float)
    T = np.array(triangulate(R), dtype=np.int16)
    S = len(T)
    detRs = np.array([abs(round(np.linalg.det(R[list(s)]))) for s in T], dtype=float)
    t_tri = time.time() - t0

    def w_for(sidx, rng):
        # gather the simplices' vectors for this batch only (memory)
        Vs = V[T[sidx]]
        return weights_radial(Vs, detRs[sidx], np.arange(len(sidx)), alpha, rng, n)

    rng = np.random.default_rng(seed)
    if S == 1:
        pi = np.ones(1)
    else:
        m = np.zeros(S)
        step = chunk // pilot
        for a in range(0, S, step):
            ids = np.repeat(np.arange(a, min(S, a + step)), pilot)
            m[a:a + len(ids) // pilot] = w_for(ids, rng).reshape(-1, pilot).mean(1)
        pi = 0.5 * m / m.sum() + 0.5 * detRs / detRs.sum()
    cum = np.cumsum(pi); cum /= cum[-1]
    per = total // reps
    means, allw = [], []
    for r in range(reps):
        rg = np.random.default_rng(seed + 1 + r)
        W = []
        done = 0
        while done < per:
            b = min(chunk, per - done)
            sidx = np.minimum(np.searchsorted(cum, rg.random(b)), S - 1)
            W.append(w_for(sidx, rg) / pi[sidx])
            done += b
        W = np.concatenate(W)
        means.append(W.mean())
        allw.append(W)
    W = np.concatenate(allw)
    means = np.array(means)
    k = max(100, len(W) // 20000)
    res = dict(name=name, n=n, gram=A, min=mn, nvec=len(vecs), aut=aut_order(A),
               det=int(pari.matdet(gp(A))), simplices=S, sum_absdet=float(detRs.sum()),
               mu=float(W.mean()), se_iid=float(W.std() / np.sqrt(len(W))),
               se_rep=float(means.std(ddof=1) / np.sqrt(reps)), rep_means=means.tolist(),
               samples=int(len(W)), alpha=alpha, mix=integ.MIX, seed=seed,
               hill_tail_index=float(hill(W, k)), hill_k=k,
               top10_share=float(np.sort(W)[-10:].sum() / W.sum()),
               time_triangulation=t_tri, time=time.time() - t0)
    return res

if __name__ == '__main__':
    name, total, alpha, seed, out = sys.argv[1], int(float(sys.argv[2])), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    reps = int(sys.argv[6]) if len(sys.argv) > 6 else 10
    r = run(name, total, alpha, seed, reps)
    json.dump(r, open(out, 'w'), indent=1)
    print(json.dumps({k: r[k] for k in ['name', 'mu', 'se_iid', 'se_rep', 'samples', 'simplices', 'hill_tail_index', 'top10_share', 'time']}))
