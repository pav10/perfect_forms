"""Random 'bulk' perfect forms: P(Q) for Haar-random Q (Hecke points), via LP over the
Ryshkov polyhedron with constraint generation from short vectors of Q^{-1}.
For each P: n, h = min/det^(1/n), s = #pairs of minimal vectors, and
  kappa = (N^N delta)^(1/(2N)),  delta = D-optimal design value of the unit vectors
  Yhat_v = P^(1/2) v v^T P^(1/2)/h in (Sym^2, Frobenius)   (kappa = 1 iff isotropic),
  logdet_greedy = log max |det W_S| found greedily (exact integer det),
  lognu_LB_CB   = Cauchy--Binet lower bound for log nu.
usage: python bulk.py n M seed out.jsonl"""
import sys, json, time, math, itertools
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'q_cones'))
from common import *
from fractions import Fraction

def short_dual(G, count):
    n = len(G)
    count = min(count, 30 * n * (n + 1) // 2)
    adj = pari.matadjoint(gp(G))
    # find a bound giving >= count vectors
    m = int(pari.qfminim(adj, None, None, 2)[1]) if False else None
    B = int(min(int(adj[i, i]) for i in range(n)))
    while True:
        r = pari.qfminim(adj, B, 4 * count, 2)
        if int(r[0]) >= 2 * count or B > 10**30:
            break
        B = int(B * 1.5) + 1
    V = r[2]
    vecs = [tuple(int(V[i, k]) for i in range(n)) for k in range(int(pari.matsize(V)[1]))]
    return vecs

def vertex(G):
    n = len(G); I = idx(n); N = len(I)
    S = short_dual(G, 3 * N)
    S += [tuple(1 if k == i else 0 for k in range(n)) for i in range(n)]
    S = [v if next(x for x in v if x) > 0 else tuple(-x for x in v) for v in S]
    S = list(dict.fromkeys(S))
    c = np.array([G[i][j] * (1 if i == j else 2) for (i, j) in I], dtype=float)
    c /= np.abs(c).max()
    Gf = np.array(G, dtype=float)
    def add(vs):
        k = 0
        for v in vs:
            if not any(v): continue
            v = v if next(x for x in v if x) > 0 else tuple(-x for x in v)
            if v not in Sset:
                S.append(v); Sset.add(v); k += 1
        return k
    Sset = set(S)
    for it in range(400):
        A = -np.array([[v[i] * v[j] * (1 if i == j else 2) for (i, j) in I] for v in S], dtype=float)
        res = linprog(c, A_ub=A, b_ub=-np.ones(len(S)), bounds=[(-1e4, 1e4)] * N, method='highs')
        x = res.x
        Pf = np.zeros((n, n))
        for (i, j), t in zip(I, x):
            Pf[i, j] = Pf[j, i] = t
        w, U = np.linalg.eigh(Pf)
        if w[0] < 1e-9 or np.abs(x).max() > 0.999e4:
            new = []
            for k in range(n):
                if w[k] >= 1e-9 and k > 0: break
                e = U[:, k] / np.abs(U[:, k]).max()
                for t in range(1, 12):
                    new.append(tuple(int(round(t * y)) for y in e))
            # also: vectors minimising Pf + small multiple of G^{-1}
            if add(new) == 0:
                raise RuntimeError('stuck')
            continue
        slack = -A @ x - 1
        order = np.argsort(slack)
        rows = []; M = np.zeros((0, N))
        for k in order:
            if slack[k] > 1e-6: break
            r = [S[k][i] * S[k][j] * (1 if i == j else 2) for (i, j) in I]
            M2 = np.vstack([M, r])
            if np.linalg.matrix_rank(M2) > M.shape[0]:
                M = M2; rows.append(r)
            if len(rows) == N: break
        if len(rows) < N:
            raise RuntimeError('degenerate')
        sol = solve_exact(rows, [1] * N)
        P = [[None] * n for _ in range(n)]
        for (i, j), s_ in zip(I, sol):
            P[i][j] = P[j][i] = s_
        Pi = primitive_integer(P)
        k0 = next(k for k in range(N) if sol[k] != 0); i0, j0 = I[k0]
        scale = Fraction(Pi[i0][j0]) / P[i0][j0]
        pd = all(int(pari.matdet(gp([r[:k] for r in Pi[:k]]))) > 0 for k in range(1, n + 1))
        if not pd:
            continue
        mn, vecs = minvecs(Pi)
        if Fraction(mn) < scale:
            add(vecs)
            continue
        return Pi, mn, vecs
    raise RuntimeError('no convergence')

def yhat(Pi, mn, vecs):
    n = len(Pi)
    Pf = np.array(Pi, dtype=float)
    w, U = np.linalg.eigh(Pf)
    R = U @ np.diag(np.sqrt(w)) @ U.T
    iu = np.triu_indices(n)
    wt = np.where(iu[0] == iu[1], 1.0, math.sqrt(2.0))
    Y = []
    for v in vecs:
        y = R @ np.array(v, dtype=float)
        M = np.outer(y, y) / mn
        Y.append(M[iu] * wt)
    return np.array(Y)   # s x N, unit rows (Frobenius coordinates)

def dopt(Y, iters=20000, tol=1e-10):
    """D-optimal design (Titterington multiplicative algorithm): max log det sum c_i y_i y_i^T."""
    s, N = Y.shape
    c = np.full(s, 1.0 / s)
    for t in range(iters):
        F = (Y * c[:, None]).T @ Y
        Fi = np.linalg.inv(F)
        d = np.einsum('ij,jk,ik->i', Y, Fi, Y)
        if d.max() <= N * (1 + tol): break
        c = c * d / N
    sign, ld = np.linalg.slogdet((Y * c[:, None]).T @ Y)
    return ld, d.max() / N, c

def greedy_det(vecs, Y, c):
    """greedy basis by decreasing design weight / residual; exact |det W| of it."""
    n = len(vecs[0]); N = Y.shape[1]
    order = np.argsort(-c)
    chosen = []; Qb = np.zeros((0, N))
    rem = list(range(len(vecs)))
    # Gram-Schmidt greedy: pick max residual norm each step
    Res = Y.copy()
    for step in range(N):
        norms = np.linalg.norm(Res, axis=1)
        k = int(np.argmax(norms))
        chosen.append(k)
        q = Res[k] / norms[k]
        Res = Res - np.outer(Res @ q, q)
    W = [ray(vecs[k]) for k in chosen]
    d = abs(int(pari.matdet(gp(W))))
    return d

if __name__ == '__main__':
    n, M, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = np.random.default_rng(seed); pari.setrand(1)
    N = n * (n + 1) // 2
    f = open(out, 'w')
    for t in range(M):
        t0 = time.time()
        G = hecke_gram(n, 1000000007, rng)
        try:
            Pi, mn, vecs = vertex(G)
        except Exception as e:
            print('fail', e, flush=True); continue
        det = int(pari.matdet(gp(Pi)))
        h = mn / det ** (1.0 / n)
        Y = yhat(Pi, mn, vecs)
        ld, conv, c = dopt(Y)
        d = greedy_det(vecs, Y, c)
        logkappa = (N * math.log(N) + ld) / (2 * N)
        lgN = math.lgamma(N + 1)
        lb_cb = N * math.log(h) - (N - n) / 2 * math.log(2) + 0.5 * (lgN + ld)
        rec = dict(n=n, h=h, s=len(vecs), N=N, logkappa=logkappa, conv=conv,
                   logdet_greedy=math.log(d), lognu_LB_CB=lb_cb, det=det, mn=mn,
                   time=time.time() - t0, gram=Pi)
        f.write(json.dumps(rec) + '\n'); f.flush()
        print(n, 's=%d N=%d h=%.3f kappa=%.3f  logdet/N=%.3f  logh=%.3f  CB/N=%.3f' % (
            len(vecs), N, h, math.exp(logkappa), math.log(d) / N, math.log(h), lb_cb / N), flush=True)
