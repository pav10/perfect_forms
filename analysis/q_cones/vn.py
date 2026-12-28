"""V_n = (2/(n+1)) prod_{k=2}^n zeta(k) Gamma(k/2) pi^(-k/2): Lebesgue volume (coords q_ij,
i<=j) of {Q in GL_n(Z)\\P_n : det Q <= 1}.  Table for n <= 60 (scipy, double precision)."""
import json, math
from scipy.special import zeta, gammaln
p = {1: 1, 2: 1, 3: 1, 4: 2, 5: 3, 6: 7, 7: 33, 8: 10916}
rows = []

for n in range(2, 61):
    lv = sum(math.log(zeta(k)) + gammaln(k / 2) - k / 2 * math.log(math.pi) for k in range(2, n + 1)) + math.log(2 / (n + 1))
    V = math.exp(lv)
    # leading asymptotic: sum_k log Gamma(k/2) - (k/2) log pi
    rows.append(dict(n=n, V=float(V), logV=float(lv), r=float(lv / (n * n * math.log(n))),
                     r4=float(lv / ((n * n / 4) * math.log(n))),
                     mean_weight=(V / p[n] if n in p else None)))
for r in rows:
    if r['n'] <= 20 or r['n'] % 10 == 0:
        print('%3d  V=%.6e  logV=%9.3f  logV/(n^2 log n)=%.4f  logV/((n^2/4)log n)=%.4f  %s' % (
            r['n'], r['V'], r['logV'], r['r'], r['r4'], '' if r['mean_weight'] is None else 'V/p_n=%.4e' % r['mean_weight']))
json.dump(rows, open('vn_table.json', 'w'), indent=1)
# minimum of V_n
m = min(rows, key=lambda r: r['V']); print('min V_n at n =', m['n'], m['V'])
