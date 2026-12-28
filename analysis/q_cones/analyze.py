"""Collect DIR/res/*.json, DIR/res_extra/*.json and DIR/samp*.json: mass formula check over Q,
sampled frequencies of the cones, E[1/W] identity (FINDINGS section 11).
usage: python analysis/q_cones/analyze.py [DIR]   (default data/derived/q_cone_volumes)"""
import json, math, glob, os, sys
D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'derived', 'q_cone_volumes')
import numpy as np
from scipy.special import zeta, gammaln
from common import isom
def V(n):
    return math.exp(sum(math.log(zeta(k)) + gammaln(k / 2) - k / 2 * math.log(math.pi) for k in range(2, n + 1)) + math.log(2 / (n + 1)))
res = {}
for f in glob.glob(os.path.join(D, 'res', '*.json')):
    r = json.load(open(f)); res[r['name']] = r
# combine independent extra runs (inverse variance with the replicate s.e.)
for f in glob.glob(os.path.join(D, 'res_extra', '*.json')):
    e = json.load(open(f)); r = res[e['name']]
    w1, w2 = r['se_rep'] ** -2, e['se_rep'] ** -2
    r['runs'] = [(r['mu'], r['se_rep'], r['samples']), (e['mu'], e['se_rep'], e['samples'])]
    r['mu'] = (w1 * r['mu'] + w2 * e['mu']) / (w1 + w2)
    r['se_rep'] = (w1 + w2) ** -0.5
    r['se_iid'] = r['se_rep']
    r['samples'] += e['samples']
bydim = {}
for r in res.values():
    bydim.setdefault(r['n'], []).append(r)
# sampled frequencies (pool runs with the same n)
samp = {}
for f in sorted(glob.glob(os.path.join(D, 'samp*.json'))):
    s = json.load(open(f))
    d = samp.setdefault(s['n'], dict(M=0, fail=0, classes={}))
    d['M'] += s['M'] - len(s.get('failures', [])); d['fail'] += len(s.get('failures', []))
    for c in s['classes']:
        # match to a computed form by isometry
        name = next((r['name'] for r in res.values() if r['n'] == s['n'] and r['nvec'] == c['nvec'] and isom(r['gram'], c['gram'])), None)
        if name is None: name = 'unmatched_%d_%d' % (c['nvec'], c['det'])
        d['classes'][name] = d['classes'].get(name, 0) + c['count']
out = {}
lines = []
for n in sorted(bydim):
    Vn = V(n)
    rows = sorted(bydim[n], key=lambda r: -r['mu'] / (r['aut'] / 2))
    tot = sum(r['mu'] / (r['aut'] / 2) for r in rows)
    se = math.sqrt(sum((r['se_rep'] / (r['aut'] / 2)) ** 2 for r in rows))
    se_iid = math.sqrt(sum((r['se_iid'] / (r['aut'] / 2)) ** 2 for r in rows))
    lines.append('n=%d  V_n=%.8g  sum mu/|Aut/+-1| = %.8g +- %.2g (rep) / %.2g (iid)  ratio=%.5f +- %.5f  z=%.2f' % (
        n, Vn, tot, se, se_iid, tot / Vn, se / Vn, (tot - Vn) / se))
    sd = samp.get(n)
    s1 = 0.0
    for r in rows:
        a = r['aut'] / 2
        f_pred = r['mu'] / a / Vn
        cnt = sd['classes'].get(r['name'], 0) if sd else None
        txt = ''
        if sd:
            fh = cnt / sd['M']; sef = math.sqrt(max(fh * (1 - fh), 1e-12) / sd['M'])
            txt = ' sampled freq %.5f +- %.5f (%d/%d) z=%.2f' % (fh, sef, cnt, sd['M'], (fh - f_pred) / math.sqrt(sef ** 2 + (r['se_rep'] / a / Vn) ** 2))
            s1 += fh / r['mu']
        lines.append('   %-7s s=%2d |Aut|=%6d simplices=%6d mu=%.6g +- %.2g (rel %.1e, tail %.1f)  mu/|Aut/+-1|=%.4e  share pred %.5f%s' % (
            r['name'], r['nvec'], r['aut'], r['simplices'], r['mu'], r['se_rep'], r['se_rep'] / r['mu'], r['hill_tail_index'], r['mu'] / a, f_pred, txt))
    if sd:
        unm = {k: v for k, v in sd['classes'].items() if k.startswith('unmatched')}
        lhs = sum(1 / (r['aut'] / 2) for r in rows) / Vn
        lines.append('   sampled lattices: %d (+%d LP failures); unmatched classes %s' % (sd['M'], sd['fail'], unm))
        lines.append('   E[1/W]: sampled %.6g vs (sum 1/|Aut/+-1|)/V_n = %.6g' % (s1, lhs))
        fr = {r['name']: sd['classes'].get(r['name'], 0) / sd['M'] for r in rows}
        v1 = sum(fr[r['name']] / r['mu'] ** 2 for r in rows) - s1 ** 2
        lines[-1] += '  (sampling s.e. %.3g)' % math.sqrt(v1 / sd['M'])
        s2 = sum(fr[r['name']] * (r['aut'] / 2) / r['mu'] for r in rows)
        v2 = sum(fr[r['name']] * ((r['aut'] / 2) / r['mu']) ** 2 for r in rows) - s2 ** 2
        lines.append('   p_n estimate V_n E[|Aut/+-1|/W] = %.4g +- %.2g (true %d)' % (Vn * s2, Vn * math.sqrt(v2 / sd['M']), len(rows)))
    out[n] = dict(V=Vn, sum=tot, se=se, ratio=tot / Vn)
print('\n'.join(lines))
