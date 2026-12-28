"""mu(C) = Lebesgue volume (coords q_ij, i<=j) of {Q in C : det Q <= 1} for a polyhedral cone
C = cone{v v^T}: placing triangulation + Monte Carlo on each simplex,
mu(simplex) = |det R| / N * int_{Delta} det(sum l_i v_i v_i^T)^{-(n+1)/2} dl,
importance sampling with Dirichlet(alpha); log det computed stably (row-sorted QR)."""
import itertools, math
import numpy as np
from scipy.special import gammaln

def triangulate(R, order=None):
    """placing triangulation of cone(R) (R: list of integer vectors in R^N, all on an affine
    hyperplane missing 0).  Returns list of tuples of indices (simplices)."""
    R = np.array(R, dtype=float)
    m, N = R.shape
    order = list(range(m)) if order is None else list(order)
    # initial simplex: greedy independent
    init = []
    for i in order:
        if np.linalg.matrix_rank(R[init + [i]]) > len(init):
            init.append(i)
        if len(init) == N:
            break
    assert len(init) == N
    simplices = [tuple(sorted(init))]
    for p in order:
        if p in init:
            continue
        # boundary facets: (N-1)-subsets in exactly one simplex
        cnt = {}
        for s in simplices:
            for k in range(N):
                F = s[:k] + s[k + 1:]
                if F in cnt:
                    cnt[F] = None
                else:
                    cnt[F] = s[k]
        new = []
        for F, opp in cnt.items():
            if opp is None:
                continue
            MF = R[list(F)]
            d1 = np.linalg.det(np.vstack([MF, R[p]]))
            d0 = np.linalg.det(np.vstack([MF, R[opp]]))
            if abs(d1) > 0.5 and np.sign(d1) != np.sign(d0):
                new.append(tuple(sorted(F + (p,))))
        simplices += new
    return simplices

def logdet_batch(V, lam):
    """V: (N, n) array of vectors; lam: (B, N) positive.  log det(sum lam_i v_i v_i^T),
    via QR of diag(sqrt lam) V with rows sorted by decreasing weight."""
    w = np.sqrt(lam)[:, :, None] * V[None, :, :]
    nrm = lam * (V * V).sum(1)[None, :]
    o = np.argsort(-nrm, axis=1)
    w = np.take_along_axis(w, o[:, :, None], axis=1)
    r = np.linalg.qr(w, mode='r')
    d = np.abs(np.diagonal(r, axis1=1, axis2=2))
    return 2 * np.log(d).sum(1)

def logdet_cb(V, loglam):
    """exact-in-log Cauchy-Binet: log sum_S prod_{S} lam * det(V_S)^2 (for testing)."""
    N, n = V.shape
    S, c = [], []
    for T in itertools.combinations(range(N), n):
        d = np.linalg.det(V[list(T)])
        if abs(d) > 0.5:
            S.append(T); c.append(2 * math.log(abs(d)))
    S = np.array(S); c = np.array(c)
    terms = loglam[:, S].sum(2) + c[None, :]
    mx = terms.max(1)
    return mx + np.log(np.exp(terms - mx[:, None]).sum(1))

def sample_dirichlet_log(rng, alpha, N, B):
    """log of Dirichlet(alpha) samples, robust for small alpha."""
    lg = np.log(rng.gamma(alpha + 1.0, size=(B, N))) + np.log(rng.random((B, N))) / alpha
    mx = lg.max(1, keepdims=True)
    lse = mx + np.log(np.exp(lg - mx).sum(1, keepdims=True))
    return lg - lse

def simplex_weights(V, alpha, rng, B, n, detR, cb=False):
    """B i.i.d. unbiased estimates of mu(simplex)."""
    N = V.shape[0]
    ll = sample_dirichlet_log(rng, alpha, N, B)
    lam = np.exp(ll)
    if cb:
        ld = logdet_cb(V, ll)
    else:
        ld = logdet_batch(V, lam)
    logp = gammaln(N * alpha) - N * gammaln(alpha) + (alpha - 1) * ll.sum(1)
    # density w.r.t. dl_1..dl_{N-1}; integrand det^{-(n+1)/2}
    return detR / N * np.exp(-(n + 1) / 2 * ld - logp)

def logdet_batchV(V, lam):
    """V: (B, N, n) per-sample vectors."""
    w = np.sqrt(lam)[:, :, None] * V
    nrm = lam * (V * V).sum(2)
    o = np.argsort(-nrm, axis=1)
    w = np.take_along_axis(w, o[:, :, None], axis=1)
    r = np.linalg.qr(w, mode='r')
    d = np.abs(np.diagonal(r, axis1=1, axis2=2))
    return 2 * np.log(d).sum(1)

MIX = [(0.5, None), (0.25, 0.5), (0.25, 1.0)]   # (weight, alpha); None = the small alpha

def weights_mixed(Vs, detRs, sidx, alpha, rng, n):
    """unbiased estimates of mu_s for samples in simplices sidx; importance density =
    mixture of symmetric Dirichlets (small alpha for the singular faces, 0.5 and 1 for the
    bulk of the simplex)."""
    B = len(sidx)
    N = Vs.shape[1]
    alphas = [alpha if a is None else a for _, a in MIX]
    probs = np.array([p for p, _ in MIX])
    comp = rng.choice(len(MIX), size=B, p=probs)
    ll = np.empty((B, N))
    for c, a in enumerate(alphas):
        k = comp == c
        ll[k] = sample_dirichlet_log(rng, a, N, int(k.sum()))
    ld = logdet_batchV(Vs[sidx], np.exp(ll))
    lps = np.stack([np.log(p) + gammaln(N * a) - N * gammaln(a) + (a - 1) * ll.sum(1)
                    for p, a in zip(probs, alphas)])
    mx = lps.max(0)
    logp = mx + np.log(np.exp(lps - mx).sum(0))
    return detRs[sidx] / N * np.exp(-(n + 1) / 2 * ld - logp)

def hill(w, k):
    s = np.sort(w)[::-1]
    return 1.0 / np.mean(np.log(s[:k] / s[k]))

def cone_mu(vecs, alpha, total, rng, pilot=8, chunk=200000, log=print):
    """Monte Carlo estimate of mu(cone{v v^T : v in vecs}).  Returns dict."""
    from common import ray
    n = len(vecs[0])
    R = np.array([ray(v) for v in vecs], dtype=float)
    T = triangulate(R)
    V = np.array(vecs, dtype=float)
    Vs = np.array([V[list(s)] for s in T])
    detRs = np.array([abs(np.linalg.det(R[list(s)])) for s in T])
    S = len(T)
    if S == 1:
        pi = np.ones(1)
    else:
        # pilot means per simplex
        m = np.zeros(S)
        for a in range(0, S, chunk // pilot):
            ids = np.repeat(np.arange(a, min(S, a + chunk // pilot)), pilot)
            w = weights_mixed(Vs, detRs, ids, alpha, rng, n)
            m[a:a + len(ids) // pilot] = w.reshape(-1, pilot).mean(1)
        pi = 0.5 * m / m.sum() + 0.5 * detRs / detRs.sum()   # defensive mixture
    cum = np.cumsum(pi); cum /= cum[-1]
    W = []
    done = 0
    while done < total:
        b = min(chunk, total - done)
        sidx = np.minimum(np.searchsorted(cum, rng.random(b)), S - 1)
        W.append(weights_mixed(Vs, detRs, sidx, alpha, rng, n) / pi[sidx])
        done += b
    W = np.concatenate(W)
    k = max(50, len(W) // 10000)
    # batch means as a second error estimate
    bm = W[: (len(W) // 20) * 20].reshape(20, -1).mean(1)
    return dict(mu=float(W.mean()), se=float(W.std() / np.sqrt(len(W))),
                se_batch=float(bm.std(ddof=1) / np.sqrt(20)), samples=int(len(W)),
                simplices=S, sum_absdet=float(detRs.sum()), hill_tail_index=float(hill(W, k)),
                hill_k=k, top10_share=float(np.sort(W)[-10:].sum() / W.sum()), alpha=alpha)

def _qr_sorted(V, lam):
    w = np.sqrt(lam)[:, :, None] * V
    nrm = lam * (V * V).sum(2)
    o = np.argsort(-nrm, axis=1)
    w = np.take_along_axis(w, o[:, :, None], axis=1)
    return np.linalg.qr(w, mode='r')

def weights_radial(Vs, detRs, sidx, alpha, rng, n, region=True, debug=False):
    """unbiased estimates of mu_s: pick a vertex i of the simplex uniformly, integrate the
    ray from v_i v_i^T exactly (closed form), sample the opposite facet point mu from the
    Dirichlet mixture.  With region=True only the part of the simplex where lambda_i is the
    largest coordinate is integrated from vertex i (t <= 1/(1 + max mu)).
    Identity used: along lambda = (1-t) e_i + t mu, det = t^(n-1) (t + b(1-t)) det M,
    b = v_i^T M^-1 v_i, M = sum mu_j v_j v_j^T, and
    int_0^T t^((n-3)/2) (b + (1-b) t)^(-(n+1)/2) dt = 2/((n-1) b) * (T/(b+(1-b)T))^((n-1)/2)."""
    B = len(sidx)
    N = Vs.shape[1]
    i = rng.integers(0, N, B)
    alphas = [alpha if a is None else a for _, a in MIX]
    probs = np.array([p for p, _ in MIX])
    comp = rng.choice(len(MIX), size=B, p=probs)
    ll = np.empty((B, N - 1))
    for c, a in enumerate(alphas):
        k = comp == c
        ll[k] = sample_dirichlet_log(rng, a, N - 1, int(k.sum()))
    lps = np.stack([np.log(p) + gammaln((N - 1) * a) - (N - 1) * gammaln(a) + (a - 1) * ll.sum(1)
                    for p, a in zip(probs, alphas)])
    logq = np.logaddexp.reduce(lps, 0)
    V = Vs[sidx]                                      # (B, N, n)
    keep = np.arange(N)[None, :] != i[:, None]        # (B, N)
    Vf = V[keep].reshape(B, N - 1, -1)
    vi = V[np.arange(B), i]                           # (B, n)
    lam = np.exp(ll)
    r = _qr_sorted(Vf, lam)
    d = np.abs(np.diagonal(r, axis1=1, axis2=2))
    ldM = 2 * np.log(d).sum(1)
    # b = |R^{-T} v_i|^2  (M = R^T R)
    y = np.linalg.solve(np.transpose(r, (0, 2, 1)), vi[:, :, None])[:, :, 0]
    b = (y * y).sum(1)
    if region:
        T = 1.0 / (1.0 + lam.max(1))
    else:
        T = np.ones(B)
    S = T / (b + (1 - b) * T)
    logg = -(n + 1) / 2 * ldM + np.log(2.0 / ((n - 1) * b)) + (n - 1) / 2 * np.log(S)
    if debug:
        return detRs[sidx] * np.exp(logg - logq), i, comp, ll, b, ldM
    return detRs[sidx] * np.exp(logg - logq)
