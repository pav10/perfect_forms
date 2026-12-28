"""Monte Carlo mu(C_P) for a few simplicial walk forms (repo integ.cone_mu), to calibrate the
heuristic p_n ~ V_n / mu_typ.  usage: python mu_simp.py n k total alpha seed"""
import sys, json, math, time; sys.path.insert(0, '.')
from pfcore import *
from integ import cone_mu
from sumnu import Vn
n, k, total, alpha, seed = int(sys.argv[1]), int(sys.argv[2]), int(float(sys.argv[3])), float(sys.argv[4]), int(sys.argv[5])
fn = 'data/forms_n7.json' if n == 7 else ('data/walk4_n%d.jsonl' % n if n in (8, 9) else 'data/walk3_n%d.jsonl' % n)
R = json.load(open(fn)) if n == 7 else [json.loads(l) for l in open(fn)]
R = [r for r in R if r.get('s') == Nof(n)]
rng = np.random.default_rng(seed)
pick = [R[int(i)] for i in rng.choice(len(R), size=min(k, len(R)), replace=False)]
out = []
for r in pick:
    m, v = minvecs(r['gram'])
    t = time.time()
    res = cone_mu(v, alpha, total, rng, chunk=40000, log=lambda *a: None)
    res.update(logh=r['logh'], nu=r['nu'], gram=r['gram'], time=time.time() - t,
               log_Vn_over_mu=float(math.log(Vn(n))) - math.log(res['mu']))
    out.append(res)
    print(n, 'mu=%.4g se=%.2g tail=%.2f log(V/mu)=%.2f logh=%.3f nu=%s %.0fs' % (res['mu'], res['se'], res['hill_tail_index'], res['log_Vn_over_mu'], r['logh'], r['nu'], res['time']), flush=True)
json.dump(out, open('data/mu_simp_n%d.json' % n, 'w'), indent=1)
