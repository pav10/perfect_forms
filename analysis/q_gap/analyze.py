"""Tables for report.md from the data files (NUMERICAL).  usage: python analyze.py > tables.md"""
import json, glob, math, collections, statistics as st
import os as _os
QGAP = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))), 'data', 'derived', 'q_gap') + '/'
from fractions import Fraction

D = QGAP + ''


import lzma
_glob = glob.glob


def _glob_xz(p):
    # the committed records are xz-compressed; accept both forms
    return sorted(set(_glob(p)) | {x[:-3] for x in _glob(p + '.xz')})


glob.glob = _glob_xz


def _open(fn):
    return open(fn) if _os.path.exists(fn) else lzma.open(fn + '.xz', 'rt')


def load(fn):
    return [json.loads(l) for l in _open(fn)] if fn.endswith('.jsonl') else json.load(_open(fn))


exact_extra = {}
for fn in glob.glob(D + 'exact_n*.jsonl'):
    for r in load(fn):
        if r['nu'] is not None:
            exact_extra[json.dumps(r['gram'])] = int(r['nu'])
try:
    exact_extra.update({json.dumps(k['gram']): int(k['nu']) for k in load(D + 'exact_big.json')})
except Exception:
    pass


def fill(r):
    if r.get('lognu') is None:
        nu = exact_extra.get(json.dumps(r['gram']))
        if nu is not None:
            r['nu'] = str(nu); r['lognu'] = math.log(nu)
            r['excess_perN'] = (r['lognu'] - r['NlogH']) / r['N']
    return r


def f3(x):
    return '' if x is None else '%.3f' % x


print('## Table 1: all perfect forms, n <= 7 (exact)\n')
print('| form | n | s | Aut | nu | log nu | N log h | (log nu - N log h)/N | a = log nu/(N log h) |')
print('|---|---|---|---|---|---|---|---|---|')
F = load(QGAP + 'data_n2to6.json') + load(D + 'forms_n7.json')
for r in F:
    fill(r)
    a = None if r.get('lognu') is None else r['lognu'] / r['NlogH']
    lb = '' if r.get('lognu') is not None else ' (>= %.3f, partial placing)' % r['pexcess_perN']
    print('| %s | %d | %d | %d | %s | %s | %.3f | %s%s | %s |' % (r['name'], r['n'], r['s'], r['aut'], r['nu'] or '?',
          f3(r.get('lognu')), r['NlogH'], f3(r.get('excess_perN')), lb, f3(a)))


def mass_table():
    print('\n## Table 2: mass-typical forms (Haar-random G, P = Ryshkov vertex)\n')
    print('| n | N | samples | classes | s: min / median / max | P(s = N) | median log s / log n | mean log h '
          '| exact nu: share of samples | (log nu - N log h)/N exact: min / median / max | placing lower bound: median | greedy: median | Urysohn: median |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    for n in range(7, 13):
        fn = D + 'mass_n%d.jsonl' % n; extra = D + 'mass_n%db.jsonl' % n
        try:
            R = [fill(r) for r in load(fn) + (load(extra) if glob.glob(extra) else []) if 's' in r]
        except FileNotFoundError:
            continue
        if not R:
            continue
        N = R[0]['N']
        s = [r['s'] for r in R]
        cls = len(set((r['s'], r['inv'][1]) for r in R))
        ex = [r['excess_perN'] for r in R if r.get('lognu') is not None]
        pl = [r['pexcess_perN'] for r in R if r.get('lognu') is None and 'pexcess_perN' in r]
        print('| %d | %d | %d | %d | %d / %g / %d | %.3f | %.2f | %.3f | %.2f | %s | %s | %.3f | %.3f |' % (
            n, N, len(R), cls, min(s), st.median(s), max(s), sum(x == N for x in s) / len(s),
            st.median([math.log(x) / math.log(n) for x in s]), st.mean([r['logh'] for r in R]),
            len(ex) / len(R), ('%.3f / %.3f / %.3f' % (min(ex), st.median(ex), max(ex))) if ex else '-',
            ('%.3f' % st.median(pl)) if pl else '-', st.median([r['gexcess_perN'] for r in R]),
            st.median([r['uexcess_perN'] for r in R])))
    print('\nMost frequent classes per n:\n')
    for n in range(7, 13):
        fn = D + 'mass_n%d.jsonl' % n; extra = D + 'mass_n%db.jsonl' % n
        try:
            R = [fill(r) for r in load(fn) + (load(extra) if glob.glob(extra) else []) if 's' in r]
        except FileNotFoundError:
            continue
        if not R:
            continue
        c = collections.Counter((r['s'], r['inv'][1]) for r in R)
        out = []
        for k, v in c.most_common(6):
            r = next(x for x in R if (x['s'], x['inv'][1]) == k)
            e = r.get('excess_perN')
            e = ('%.3f' % e) if e is not None else ('>=%.3f' % r['pexcess_perN'] if 'pexcess_perN' in r else '?')
            out.append('s=%d (%d/%d, logh %.3f, exc/N %s)' % (k[0], v, len(R), r['logh'], e))
        print('- n = %d: ' % n + '; '.join(out))


mass_table()


def exact_scatter():
    print('\n## Table 3: mass-sampled forms with exact nu, excess vs s (distinct classes)\n')
    print('| n | s - N | log h | (log nu - N log h)/N | log nu / N | source |')
    print('|---|---|---|---|---|---|')
    rows = []
    seen = set()
    for fn in sorted(glob.glob(D + 'mass_n*.jsonl')):
        for r in load(fn):
            if 's' not in r:
                continue
            fill(r)
            if r.get('lognu') is None:
                continue
            key = (r['n'], r['s'], r['det'], r['m'])
            if key in seen:
                continue
            seen.add(key)
            rows.append((r['n'], r['s'] - r['N'], r['logh'], r['excess_perN'], r['lognu'] / r['N'], fn.split('/')[-1]))
    for x in sorted(rows):
        print('| %d | %d | %.3f | %.3f | %.3f | %s |' % x)


exact_scatter()


def walks():
    print('\n## Table 4: walks on the Voronoi graph from A_n\n')
    print('| walk | n | steps | s: min / median / max | P(s=N) | log h: median | exact nu share | exc/N exact median | placing bound median | greedy median |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for fn in sorted(glob.glob(D + 'walk*_n*.jsonl')):
        R = [fill(r) for r in load(fn) if 's' in r]
        if not R:
            continue
        N = R[0]['N']
        s = [r['s'] for r in R]
        ex = [r['excess_perN'] for r in R if r.get('lognu') is not None]
        pl = [r['pexcess_perN'] for r in R if 'pexcess_perN' in r and r.get('lognu') is None]
        print('| %s | %d | %d | %d / %g / %d | %.2f | %.3f | %.2f | %s | %s | %.3f |' % (
            fn.split('/')[-1], R[0]['n'], len(R), min(s), st.median(s), max(s), sum(x == N for x in s) / len(s),
            st.median([r['logh'] for r in R]), len(ex) / len(R), f3(st.median(ex)) if ex else '-',
            f3(st.median(pl)) if pl else '-', st.median([r['gexcess_perN'] for r in R])))


walks()

# Hermite invariant of the densest known lattice (min / det^(1/n)); n <= 8 are gamma_n
BEST = {2: (2, 3), 3: (2, 4), 4: (2, 4), 5: (2, 4), 6: (2, 3), 7: (2, 2), 8: (2, 1),
        9: (4, 512), 10: (4, 768), 11: (4, 1024), 12: (4, 729)}
def logbest(n):
    m, d = BEST[n]
    return math.log(m) - math.log(d) / n


def simplicial_walks():
    print('\n## Table 5: simplicial forms from the walks started at the sparsest mass-typical form (walk3, walk4, descent)\n')
    print('| n | N | records | distinct forms | log h: median (min-max) | log h_best | median log h - log h_best | log nu / N: median (max) | nu: median (max) | (log nu - N log h)/N: median | min | a = log nu/(N log h): median |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|')
    for n in range(7, 13):
        rows = []
        if n == 7:
            rows = [r for r in load(D + 'forms_n7.json') if r['s'] == 28]
            for r in rows:
                r['nuv'] = int(r['nu'])
        for fn in glob.glob(D + 'walk3_n%d.jsonl' % n) + glob.glob(D + 'walk4_n%d.jsonl' % n) + glob.glob(D + 'descent_n%d.jsonl' % n):
            for r in load(fn):
                if r.get('s', r.get('N')) == r.get('N') and 'logh' in r and r.get('nu') is not None and ('s' not in r or r['s'] == r['N']):
                    r['nuv'] = int(r['nu']); rows.append(r)
        if not rows:
            continue
        N = n * (n + 1) // 2
        dist = {}
        for r in rows:
            dist[(round(r['logh'], 9), r['nuv'])] = r
        D2 = list(dist.values())
        lh = [r['logh'] for r in D2]
        ln = [math.log(r['nuv']) / N for r in D2]
        ex = [math.log(r['nuv']) / N - r['logh'] for r in D2]
        aa = [math.log(r['nuv']) / (N * r['logh']) for r in D2]
        print('| %d | %d | %d | %d | %.3f (%.3f-%.3f) | %.3f | %.3f | %.3f (%.3f) | %g (%d) | %.3f | %.3f | %.3f |' % (
            n, N, len(rows), len(D2), st.median(lh), min(lh), max(lh), logbest(n), st.median(lh) - logbest(n),
            st.median(ln), max(ln), st.median([r['nuv'] for r in D2]), max(r['nuv'] for r in D2), st.median(ex), min(ex), st.median(aa)))


simplicial_walks()


def min_excess():
    print('\n## Table 6: smallest excess found per n (all forms with exact nu)\n')
    print('| n | min (log nu - N log h)/N | its log h | its nu | its s | log n | min excess / log n | source |')
    print('|---|---|---|---|---|---|---|---|')
    best = {}
    def cons(n, ex, lh, nu, s, src):
        if n not in best or ex < best[n][0]:
            best[n] = (ex, lh, nu, s, src)
    for r in load(QGAP + 'data_n2to6.json') + load(D + 'forms_n7.json'):
        if r.get('lognu') is not None:
            cons(r['n'], r['excess_perN'], r['logh'], r['nu'], r['s'], 'complete list' if r['n'] < 7 else 'list (32/33)')
    for fn in glob.glob(D + '*.jsonl'):
        if 'exact' in fn:
            continue
        for r in load(fn):
            if r.get('nu') is None or 'logh' not in r or 'N' not in r:
                continue
            n = r['n']; N = r['N']
            ex = math.log(int(r['nu'])) / N - r['logh']
            cons(n, ex, r['logh'], r['nu'], r.get('s', N), fn.split('/')[-1])
    for n in sorted(best):
        ex, lh, nu, s, src = best[n]
        print('| %d | %.4f | %.4f | %s | %d | %.3f | %.3f | %s |' % (n, ex, lh, nu, s, math.log(n), ex / math.log(n), src))


min_excess()


def mu_table():
    print('\n## Table 7: Monte Carlo mu(C_P) of simplicial walk forms vs the known p_n\n')
    print('| n | N | forms | median log(V_n/mu) (range) | log p_n | [log(V_n/mu) - log p_n]/N |')
    print('|---|---|---|---|---|---|')
    P = {7: 33, 8: 10916, 9: 2237251040}
    for n in range(7, 13):
        try:
            R = load(D + 'mu_simp_n%d.json' % n)
        except FileNotFoundError:
            continue
        N = n * (n + 1) // 2
        L = [r['log_Vn_over_mu'] for r in R]
        lp = math.log(P[n]) if n in P else None
        print('| %d | %d | %d | %.2f (%.2f..%.2f) | %s | %s |' % (n, N, len(R), st.median(L), min(L), max(L),
              '%.2f' % lp if lp else '?', '%.3f' % ((st.median(L) - lp) / N) if lp else '-'))


mu_table()
