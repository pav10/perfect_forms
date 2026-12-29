"""Lattice volumes of perfect cones over Q (FINDINGS section 13).

nu(P) = N! vol conv(0, v v^T : v in Min P) in the coordinates q_ij (i <= j), lattice Z^N.
Theorem (PROVED, section 13):
    (1/2) d_n^N  <=  sum_{[P]} nu(P)/|Aut(P)/{+-1}|  /  (N! V_n)  <=  (4 d_n)^N,
    d_n = omega_n^(-2/n)/n -> 1/(2 pi e).
This script evaluates the bounds, checks them on the exact nu of all perfect forms with
n <= 6 (data/derived/q_cone_volumes/res/, field sum_absdet), and prints the n^2 coefficient.

    python analysis/q_volume_mass.py
"""
import glob, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from q_bounds import log_V

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def log_omega(n):
    return n / 2 * math.log(math.pi) - math.lgamma(n / 2 + 1)


def log_d(n):
    return -2 / n * log_omega(n) - math.log(n)


def log_bounds(n):
    """(lower, upper) for log sum nu/|Aut/{+-1}|."""
    N = n * (n + 1) // 2
    base = math.lgamma(N + 1) + log_V(n)
    return math.log(0.5) + N * log_d(n) + base, N * (math.log(4) + log_d(n)) + base


def log_sum_nu(n, resdir=None):
    resdir = resdir or os.path.join(ROOT, 'data', 'derived', 'q_cone_volumes', 'res')
    tot = 0.0
    for f in glob.glob(os.path.join(resdir, '*.json')):
        r = json.load(open(f))
        if r['n'] == n:
            tot += r['sum_absdet'] / (r['aut'] / 2)
    return math.log(tot) if tot else None


def main():
    print(' n   log lower   log sum nu/|Aut|   log upper')
    for n in range(2, 7):
        lo, hi = log_bounds(n)
        s = log_sum_nu(n)
        print('%2d  %10.3f  %16.3f  %10.3f' % (n, lo, s, hi))
    print('\n n^2 coefficient after (5/4) n^2 log n (lower, upper):')
    for n in (100, 1000, 10000):
        lo, hi = log_bounds(n)
        L = 1.25 * n * n * math.log(n) + 1.25 * n * math.log(n)
        print('%6d  %.4f  %.4f' % (n, (lo - L) / n ** 2, (hi - L) / n ** 2))


if __name__ == '__main__':
    main()
