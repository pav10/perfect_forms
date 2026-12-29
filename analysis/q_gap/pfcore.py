"""Core tools for the lattice volume nu(P) of perfect forms over Q  (NUMERICAL experiment).

nu(P) = N! vol(conv(0, v v^T : v in Min P)),  lattice Sym^2(Z^n), coordinates q_ij (i <= j),
N = n(n+1)/2.  P is kept as a primitive integer Gram matrix Pi with minimum m; with
det normalised to 1, min = h(P) = m / det(Pi)^(1/n).

Exact tools:
  nu_normaliz(Pi, vecs)  -- exact nu via Normaliz (multiplicity of C_P w.r.t. the grading
                            Q -> tr(Pi Q)), with timeout
  facets_normaliz(vecs)  -- exact facet normals of C_P (support hyperplanes)
  voronoi_neighbour(Pi, vecs, a) -- exact Voronoi flip across the facet with normal a
  ryshkov_vertex2(G)     -- exact perfect form whose Voronoi cone contains G (cutting planes)
Bounds:
  greedy_logdet(vecs)    -- log of max|det W_B| over N-subsets found greedily (lower bound for nu)
  log_urysohn(n, h, s)   -- log of the Urysohn upper bound of Lemma E
PARI matrices are built only through engine.pari.matrix (via common.gp)."""
import sys, os, math, itertools, subprocess, tempfile, re, time
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from scipy.special import gammaln
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'q_cones'))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from common import pmatrix, gp, idx, ray, minvecs, aut_order, isom, hecke_gram, primitive_integer, pari
import flint

NMZ_TMP = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'nmz_tmp')
os.makedirs(NMZ_TMP, exist_ok=True)


def Nof(n):
    return n * (n + 1) // 2


def grading(Pi):
    """linear form on q-coordinates with <grading, ray(v)> = Pi[v]."""
    n = len(Pi)
    return [Pi[i][j] * (1 if i == j else 2) for (i, j) in idx(n)]


def logh(Pi, m=None):
    n = len(Pi)
    if m is None:
        m = minvecs(Pi)[0]
    d = int(pari.matdet(gp(Pi)))
    return math.log(m) - math.log(d) / n


def _run_nmz(text, opts, timeout):
    fd, path = tempfile.mkstemp(suffix='.in', dir=NMZ_TMP)
    os.close(fd)
    with open(path, 'w') as f:
        f.write(text)
    base = path[:-3]
    try:
        subprocess.run(['normaliz', '-x=1'] + opts + [path], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=timeout, check=True)
        out = open(base + '.out').read()
    except subprocess.TimeoutExpired:
        out = None
    finally:
        for ext in ('.in', '.out'):
            try:
                os.remove(base + ext)
            except OSError:
                pass
    return out


def nu_normaliz(Pi, vecs, timeout=600):
    """exact nu(P) (python int) or None on timeout."""
    n = len(Pi)
    N = Nof(n)
    g = grading(Pi)
    c = 0
    for x in g:
        c = math.gcd(c, x)
    g = [x // c for x in g]
    R = [ray(v) for v in vecs]
    d = sum(a * b for a, b in zip(g, R[0]))
    assert all(sum(a * b for a, b in zip(g, r)) == d for r in R)
    text = 'amb_space %d\ncone %d\n' % (N, len(R)) + '\n'.join(' '.join(map(str, r)) for r in R)
    text += '\ngrading\n' + ' '.join(map(str, g)) + '\nMultiplicity\n'
    out = _run_nmz(text, [], timeout)
    if out is None:
        return None
    mm = re.search(r'multiplicity = (\S+)', out)
    mult = Fraction(mm.group(1))
    nu = mult * d ** N
    assert nu.denominator == 1
    sd = re.search(r'resulting sum of \|det\|s = (\d+)', out)
    if sd:
        assert int(sd.group(1)) == nu, (sd.group(1), nu)
    return int(nu)


def facets_normaliz(vecs, n, timeout=600):
    """exact primitive integer facet normals a (q-coordinates) of C_P, a . ray >= 0."""
    N = Nof(n)
    R = [ray(v) for v in vecs]
    text = 'amb_space %d\ncone %d\n' % (N, len(R)) + '\n'.join(' '.join(map(str, r)) for r in R)
    text += '\nSupportHyperplanes\n'
    out = _run_nmz(text, [], timeout)
    if out is None:
        return None
    lines = out.splitlines()
    k = next(i for i, l in enumerate(lines) if l.strip().endswith('support hyperplanes:'))
    cnt = int(lines[k].split()[0])
    return [tuple(int(x) for x in lines[k + 1 + i].split()) for i in range(cnt)]


def facets_simplicial(vecs, n):
    """facet normals of a simplicial cone: rows of adj(W) (W rows = rays)."""
    W = flint.fmpz_mat([ray(v) for v in vecs])
    Wi = W.inv()  # fmpq_mat; columns are dual basis
    N = len(vecs)
    out = []
    for k in range(N):
        col = [Wi[i, k] for i in range(N)]
        den = 1
        for x in col:
            den = den * int(x.q) // math.gcd(den, int(x.q))
        a = [int(x * den) for x in col]
        g = 0
        for x in a:
            g = math.gcd(g, x)
        out.append(tuple(x // g for x in a))
    return out


def random_facet_lp(vecs, n, rng):
    """a facet of C_P via a random LP over the polar cone (biased sampling; for large cones)."""
    N = Nof(n)
    R = np.array([ray(v) for v in vecs], dtype=float)
    for _ in range(20):
        c = rng.standard_normal(N)
        s = R.sum(0)
        res = linprog(c, A_ub=-R, b_ub=np.zeros(len(R)), A_eq=s[None, :], b_eq=[1.0],
                      bounds=[(None, None)] * N, method='highs')
        if res.x is None:
            continue
        sl = R @ res.x
        act = [k for k in range(len(R)) if sl[k] < 1e-7]
        M = flint.fmpz_mat([ray(vecs[k]) for k in act])
        if M.rank() != N - 1:
            continue
        K = M.nullspace()[0]
        a = [K[i, 0] for i in range(N)]
        den = 1
        for x in a:
            den = den * int(flint.fmpq(x).q) // math.gcd(den, int(flint.fmpq(x).q))
        a = [int(flint.fmpq(x) * den) for x in a]
        g = 0
        for x in a:
            g = math.gcd(g, x)
        a = [x // g for x in a]
        vals = [sum(p * q for p, q in zip(a, ray(v))) for v in vecs]
        if all(x >= 0 for x in vals):
            return tuple(a)
        if all(x <= 0 for x in vals):
            return tuple(-x for x in a)
    raise RuntimeError('random facet LP failed')


def normal_to_matrix(a, n):
    """facet normal a (q-coords) -> integer symmetric matrix R with R[v] = 2 <a, ray(v)>."""
    R = [[0] * n for _ in range(n)]
    for (i, j), x in zip(idx(n), a):
        if i == j:
            R[i][i] = 2 * x
        else:
            R[i][j] = R[j][i] = x
    return R


def _is_pd(M):
    n = len(M)
    return all(int(pari.matdet(gp([r[:k] for r in M[:k]]))) > 0 for k in range(1, n + 1))


def _qmin(Pi, R, t):
    """min and minimal vectors of P + tR (t Fraction), exact."""
    n = len(Pi)
    den = t.denominator
    M = [[Pi[i][j] * den + t.numerator * R[i][j] for j in range(n)] for i in range(n)]
    if not _is_pd(M):
        return None, None, M
    mn, vecs = minvecs(M)
    return Fraction(mn, den), vecs, M


def voronoi_neighbour(Pi, m, a, n):
    """Voronoi neighbour of the perfect form Pi (min m) across the facet with normal a.
    Returns (primitive integer Gram, its min, its minimal vectors)."""
    R = normal_to_matrix(a, n)
    l, u = Fraction(0), Fraction(1)
    while True:
        mn, vecs, M = _qmin(Pi, R, u)
        if mn is None:
            u = (l + u) / 2
            continue
        if mn >= m:
            l, u = u, 2 * u
            continue
        break
    # now min(P+uR) < m: shrink to the first t where a new vector reaches m
    while True:
        mn, vecs, M = _qmin(Pi, R, u)
        if mn == m:
            break
        assert mn is not None and mn < m
        ts = []
        for w in vecs:
            Pw = sum(Pi[i][j] * w[i] * w[j] for i in range(n) for j in range(n))
            Rw = sum(R[i][j] * w[i] * w[j] for i in range(n) for j in range(n))
            assert Rw < 0
            ts.append(Fraction(Pw - m, -Rw))
        u = min(ts)
    Q = [[Fraction(Pi[i][j]) + u * R[i][j] for j in range(n)] for i in range(n)]
    Qi = primitive_integer(Q)
    mq, vq = minvecs(Qi)
    return Qi, mq, vq


def is_perfect_exact(vecs, n):
    return flint.fmpz_mat([ray(v) for v in vecs]).rank() == Nof(n)


def greedy_logdet(vecs, n, tries=8, rng=None):
    """lower bound log max |det W_B|: greedy pivoting (largest residual norm, i.e. max
    volume growth), started from several random first rows; exact det via flint."""
    N = Nof(n)
    R = np.array([ray(v) for v in vecs], dtype=float)
    best = -1.0
    bestB = None
    rng = rng or np.random.default_rng(0)
    starts = [None] + [int(rng.integers(len(R))) for _ in range(tries - 1)]
    for st in starts:
        X = R.copy()
        chosen = []
        res = X.copy()
        for k in range(N):
            nr = (res * res).sum(1)
            nr[chosen] = -1
            j = int(np.argmax(nr)) if (k > 0 or st is None) else st
            chosen.append(j)
            q = res[j] / np.linalg.norm(res[j])
            res = res - np.outer(res @ q, q)
        d = abs(int(flint.fmpz_mat([ray(vecs[j]) for j in chosen]).det()))
        if d > best:
            best, bestB = d, chosen
    # local improvement: swap moves (Fedorov exchange) using float logdets
    return math.log(best) if best > 0 else float('-inf'), bestB


def log_urysohn(n, logh_, s):
    """log of N! 2^(-(N-n)/2) vol(B^N) (h sqrt(2 log(s+1)) / E|g|)^N, E|g| = E||g|| for g
    standard Gaussian in R^N (mean width normalisation of Urysohn's inequality)."""
    N = Nof(n)
    logvolB = (N / 2) * math.log(math.pi) - gammaln(N / 2 + 1)
    logEg = math.log(math.sqrt(2)) + gammaln((N + 1) / 2) - gammaln(N / 2)
    return (gammaln(N + 1) - (N - n) / 2 * math.log(2) + logvolB
            + N * (logh_ + 0.5 * math.log(2 * math.log(s + 1)) - logEg))


def canon(v):
    for x in v:
        if x:
            return tuple(v) if x > 0 else tuple(-y for y in v)
    return tuple(v)


def ryshkov_vertex2(G, maxit=200):
    """exact perfect form P minimising tr(G P) over the Ryshkov polyhedron (min P >= 1);
    G integer positive definite, so G in C_P.  Cutting planes starting from short vectors
    of the dual form G^-1.  Returns (Pi primitive integer, m, minimal vectors)."""
    n = len(G)
    I = idx(n)
    N = len(I)
    Gin = gp(G) ** -1   # rational G^-1 (a computed PARI object, no clones)
    S = set()
    res = pari.qfminim(Gin, None, None, 2)
    b0 = float(res[1])
    b = b0
    while True:
        r = pari.qfminim(Gin, b, 6 * N, 2)
        if int(r[0]) >= 4 * N or b > 64 * b0:
            break
        b = b * 1.3
    V = r[2]
    for k in range(int(pari.matsize(V)[1])):
        v = tuple(int(V[i, k]) for i in range(n))
        S.add(v)
    for i in range(n):
        S.add(tuple(int(i == j) for j in range(n)))
    S = list(S)
    c = np.array([G[i][j] * (1 if i == j else 2) for (i, j) in I], dtype=float)
    c = c / np.abs(c).max()
    BOX = 1e4
    rowsS = [[v[i] * v[j] * (1 if i == j else 2) for (i, j) in I] for v in S]
    for it in range(maxit):
        A = -np.array(rowsS, dtype=float)
        res = linprog(c, A_ub=A, b_ub=-np.ones(len(S)), bounds=[(-BOX, BOX)] * N, method='highs')
        if res.x is None:
            raise RuntimeError('LP failed: status %s' % res.status)
        x = res.x
        if np.abs(x).max() > 0.99 * BOX:
            # box active: the truncated LP is unbounded; add violated vectors
            X = np.zeros((n, n))
            for (i, j), y in zip(I, x):
                X[i, j] = X[j, i] = y
            w, U = np.linalg.eigh(X)
            have = set(S)
            new = []
            if w[0] <= 1e-9:
                u = U[:, 0] / np.abs(U[:, 0]).max()
                for t in range(1, 10):
                    v = tuple(int(round(t * y)) for y in u)
                    if any(v):
                        new.append(v)
            else:
                Xp = pmatrix(n, n, [float(X[i, j]) for i in range(n) for j in range(n)])
                r = pari.qfminim(Xp, 0.999, 200, 2)
                V = r[2]
                for k in range(int(pari.matsize(V)[1])):
                    new.append(tuple(int(V[i, k]) for i in range(n)))
            added = 0
            for v in new:
                v = canon(v)
                if v not in have:
                    S.append(v); rowsS.append([v[i] * v[j] * (1 if i == j else 2) for (i, j) in I]); have.add(v); added += 1
            if added == 0:
                BOX *= 10
            continue
        x = res.x
        slack = -A @ x - 1
        order = np.argsort(slack)
        act = [k for k in order if slack[k] < 1e-6 * max(1, abs(x).max())]
        M = []
        rk = 0
        for k in act:
            cand = M + [rowsS[k]]
            if np.linalg.matrix_rank(np.array(cand, dtype=float)) > rk:
                M = cand; rk += 1
            if rk == N:
                break
        if rk < N:
            raise RuntimeError('degenerate LP vertex')
        sol = flint.fmpq_mat(M).solve(flint.fmpq_mat([[1]] * N))
        P = [[None] * n for _ in range(n)]
        for (i, j), k in zip(I, range(N)):
            s = sol[k, 0]
            P[i][j] = P[j][i] = Fraction(int(s.p), int(s.q))
        Pi = primitive_integer(P)
        k0 = next(k for k in range(N) if P[I[k][0]][I[k][1]] != 0)
        scale = Fraction(Pi[I[k0][0]][I[k0][1]]) / P[I[k0][0]][I[k0][1]]
        if not _is_pd(Pi):
            w, U = np.linalg.eigh(np.array(Pi, dtype=float))
            u = U[:, 0] / np.abs(U[:, 0]).max()
            have = set(S)
            for t in range(1, 10):
                v = tuple(int(round(t * y)) for y in u)
                if any(v) and v not in have and tuple(-y for y in v) not in have:
                    S.append(v); rowsS.append([v[i] * v[j] * (1 if i == j else 2) for (i, j) in I]); have.add(v)
            continue
        mn, vecs = minvecs(Pi)
        if Fraction(mn) < scale:
            have = set(S)
            for v in vecs:
                if v not in have and tuple(-y for y in v) not in have:
                    S.append(v); rowsS.append([v[i] * v[j] * (1 if i == j else 2) for (i, j) in I])
            continue
        assert Fraction(mn) == scale
        return Pi, mn, vecs
    raise RuntimeError('no convergence')


def record(Pi, m=None, vecs=None, nu_timeout=600, want_aut=True, greedy=True, place_time=0):
    """all statistics of a perfect form."""
    n = len(Pi)
    N = Nof(n)
    if vecs is None:
        m, vecs = minvecs(Pi)
    s = len(vecs)
    lh = logh(Pi, m)
    r = dict(n=n, N=N, gram=Pi, m=m, s=s, det=int(pari.matdet(gp(Pi))), logh=lh, NlogH=N * lh)
    if want_aut:
        r['aut'] = aut_order(Pi)
    t = time.time()
    if s == N:
        nu = abs(int(flint.fmpz_mat([ray(v) for v in vecs]).det()))
    elif nu_timeout:
        nu = nu_normaliz(Pi, vecs, timeout=nu_timeout)
    else:
        nu = None
    r['t_nu'] = time.time() - t
    r['nu'] = None if nu is None else str(nu)
    r['lognu'] = None if nu is None else math.log(nu)
    if greedy:
        lg, _ = greedy_logdet(vecs, n)
        r['loggreedy'] = lg
    if nu is None and place_time:
        tot, placed, ss, nsimp, comp = placing_nu(vecs, n, time_limit=place_time)
        if comp:
            nu = tot
            r['nu'] = str(nu); r['lognu'] = math.log(nu); r['nu_method'] = 'placing'
        else:
            r['logplace'] = math.log(tot); r['place_points'] = placed; r['place_simplices'] = nsimp
            r['pexcess_perN'] = (r['logplace'] - N * lh) / N
    r['logury'] = log_urysohn(n, lh, s)
    if r['lognu'] is not None:
        r['excess'] = r['lognu'] - r['NlogH']
        r['excess_perN'] = r['excess'] / N
    if greedy:
        r['gexcess_perN'] = (r['loggreedy'] - r['NlogH']) / N
    r['uexcess_perN'] = (r['logury'] - r['NlogH']) / N
    return r


def placing_nu(vecs, n, time_limit=60, order=None, rng=None, log_every=None):
    """beneath-beyond placing triangulation of C_P with exact integer facet normals.
    Returns (sum of |det| over the simplices built, number of points placed, total points,
    number of simplices, complete flag).  If complete, the sum is nu(P) exactly; otherwise it
    is nu of the sub-configuration placed so far, a lower bound for nu(P)."""
    t0 = time.time()
    N = Nof(n)
    R = np.array([ray(v) for v in vecs], dtype=np.int64)
    s = len(R)
    if order is None:
        order = list(range(s))
        if rng is not None:
            rng.shuffle(order)
    # initial simplex: greedy (max residual) among the first points in 'order'
    Rf = R.astype(float)
    init = []
    res = Rf.copy()
    for k in range(N):
        nr = (res * res).sum(1); nr[init] = -1
        j = int(np.argmax(nr)); init.append(j)
        q = res[j] / np.linalg.norm(res[j]); res = res - np.outer(res @ q, q)
    rest = [i for i in order if i not in init]

    def simplex_normals(S):
        W = Rf[list(S)]
        d = np.linalg.det(W)
        di = int(round(d))
        if abs(d - di) > 1e-6 * max(1, abs(d)):
            di = int(flint.fmpz_mat(R[list(S)].tolist()).det())
        inv = np.linalg.inv(W)  # columns: dual basis
        A = inv * di
        Ai = np.rint(A)
        if np.abs(A - Ai).max() > 1e-4:
            Wi = flint.fmpz_mat(R[list(S)].tolist()).inv()
            Ai = np.array([[float(Wi[i, k] * di) for k in range(N)] for i in range(N)])
        Ai = Ai.astype(np.int64)
        # orient: normal k must be positive on point S[k]
        if di < 0:
            Ai = -Ai
        return abs(di), Ai   # column k = normal of facet opposite S[k], (normal . R[S[k]]) = |d|

    total = 0
    nsimp = 0
    d0, A0 = simplex_normals(init)
    total += d0; nsimp += 1
    normals = []      # list of normal vectors (np arrays)
    keys = []         # facet key (sorted tuple)
    alive = []
    where = {}
    S0 = sorted(init)
    for k, pidx in enumerate(init):
        F = tuple(sorted(x for x in init if x != pidx))
        where[F] = len(keys); keys.append(F); normals.append(A0[:, k]); alive.append(True)
    Nm = np.array(normals); Al = np.array(alive)
    placed = N
    complete = True
    for it, p in enumerate(rest):
        if time.time() - t0 > time_limit:
            complete = False
            break
        if len(normals) != len(Nm):
            Nm = np.array(normals); Al = np.array(alive)
        vals = Nm @ R[p]
        vis = np.nonzero((vals < 0) & Al)[0]
        for fi in vis:
            F = keys[fi]
            S = F + (p,)
            d, A = simplex_normals(S)
            total += d; nsimp += 1
            alive[fi] = False
            where.pop(F, None)
            for k, q in enumerate(S):
                if q == p:
                    continue
                G = tuple(sorted(x for x in S if x != q))
                if G in where:      # shared with another new simplex: interior
                    j = where.pop(G); alive[j] = False
                else:
                    where[G] = len(keys); keys.append(G); normals.append(A[:, k]); alive.append(True)
        Al = np.array(alive)
        if len(normals) > 3 * max(1, sum(alive)) and len(normals) > 10000:
            # compact
            keep = [i for i in range(len(keys)) if alive[i]]
            keys = [keys[i] for i in keep]; normals = [normals[i] for i in keep]; alive = [True] * len(keep)
            where = {F: i for i, F in enumerate(keys)}
            Al = np.array(alive)
        Nm = np.array(normals)
        placed += 1
        if log_every and it % log_every == 0:
            print('placed', placed, 'simplices', nsimp, 'nu>=', total, 'boundary', sum(alive), '%.1fs' % (time.time() - t0), flush=True)
    return total, placed, s, nsimp, complete


def random_facet_shoot(vecs, n, rng, x0=None):
    """a facet of C_P hit by shooting from the barycentre of the rays in a random Gaussian
    direction (probability ~ visual solid angle of the facet from x0)."""
    N = Nof(n)
    R = np.array([ray(v) for v in vecs], dtype=float)
    s = len(R)
    if x0 is None:
        x0 = R.mean(0)
    for _ in range(50):
        d = rng.standard_normal(N)
        # variables lambda (s), t: sum lambda_i r_i - t d = x0, max t
        A_eq = np.hstack([R.T, -d[:, None]])
        c = np.zeros(s + 1); c[-1] = -1
        res = linprog(c, A_eq=A_eq, b_eq=x0, bounds=[(0, None)] * s + [(0, None)], method='highs')
        if res.x is None or res.status != 0:
            continue
        y = x0 + res.x[-1] * d
        # facet: rays on a supporting hyperplane through y; find via polar LP min a.y s.t. a.r>=0, a.x0=1
        res2 = linprog(y, A_ub=-R, b_ub=np.zeros(s), A_eq=x0[None, :], b_eq=[1.0], bounds=[(None, None)] * N, method='highs')
        if res2.x is None:
            continue
        sl = R @ res2.x
        act = [k for k in range(s) if sl[k] < 1e-7]
        M = flint.fmpz_mat([ray(vecs[k]) for k in act])
        if M.rank() != N - 1:
            continue
        K = M.nullspace()[0]
        a = [flint.fmpq(K[i, 0]) for i in range(N)]
        den = 1
        for x in a:
            den = den * int(x.q) // math.gcd(den, int(x.q))
        a = [int(x * den) for x in a]
        g = 0
        for x in a:
            g = math.gcd(g, x)
        a = [x // g for x in a]
        vals = [sum(p * q for p, q in zip(a, ray(v))) for v in vecs]
        if all(x >= 0 for x in vals):
            return tuple(a)
        if all(x <= 0 for x in vals):
            return tuple(-x for x in a)
    raise RuntimeError('shooting failed')
