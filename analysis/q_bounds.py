"""Explicit bounds for the number p_n of GL_n(Z)-classes of perfect n-ary forms obtained from the
mass formula over Q (FINDINGS section 11):

    sum over P of mu(C_P)/|Aut(P)/{+-1}| = V_n = (2/(n+1)) prod_{k=2}^n zeta(k) Gamma(k/2) pi^(-k/2),

mu(C) = Lebesgue measure (coordinates q_ij, i <= j) of {Q in C : det Q <= 1}, N = n(n+1)/2.

    lower (PROVED, given V_n and Siegel's mean value theorem):
        p_n >= V_n N! / (2 (4n)^N Gamma_n((n+1)/2)),
    upper (PROVED, given V_n):
        p_n <= 3^(n^2) N! V_n,

Gamma_n(s) = pi^(n(n-1)/4) prod_{j=0}^{n-1} Gamma(s - j/2) (multivariate gamma for this measure).
Hence (1/2) n^2 log n - 2.1121 n^2 + O(n) <= log p_n <= (5/4) n^2 log n - 0.58 n^2 + o(n^2).
van Woerden's bound (arXiv:1901.04807, Theorem 3.1) is printed for comparison.

usage: python analysis/q_bounds.py [n ...]
"""
import math
import sys

from scipy.special import zeta as _hurwitz

KNOWN = {1: 1, 2: 1, 3: 1, 4: 2, 5: 3, 6: 7, 7: 33, 8: 10916, 9: 2237251040}
# p_9: Dutour Sikiric--van Woerden, arXiv:2508.20719, Theorem 1 (as read by the literature agent)


def log_V(n):
    """log V_n (Minkowski--Siegel volume of GL_n(Z) \\ {Q > 0 : det Q <= 1})."""
    return math.log(2 / (n + 1)) + sum(math.log(_hurwitz(k, 1)) + math.lgamma(k / 2) - k / 2 * math.log(math.pi)
                                       for k in range(2, n + 1))


def log_gamma_n(n, s):
    return n * (n - 1) / 4 * math.log(math.pi) + sum(math.lgamma(s - j / 2) for j in range(n))


def log_lower(n):
    N = n * (n + 1) // 2
    return log_V(n) + math.lgamma(N + 1) - math.log(2) - N * math.log(4 * n) - log_gamma_n(n, (n + 1) / 2)


def log_upper(n):
    N = n * (n + 1) // 2
    return n * n * math.log(3) + math.lgamma(N + 1) + log_V(n)


def log_van_woerden(d):
    """Theorem 3.1 of arXiv:1901.04807, as reconstructed from the PDF:
    p_d <= (n-1)!/Gamma(n/2 + 1/2) sqrt(pi^(n-1) (d-1)^(n-1) / (2^(7n-d) d^n)) (d^3 (d+7))^n, n = d(d+1)/2."""
    n = d * (d + 1) // 2
    return (math.lgamma(n) - math.lgamma(n / 2 + 0.5)
            + 0.5 * ((n - 1) * math.log(math.pi) + (n - 1) * math.log(max(d - 1, 1)) - (7 * n - d) * math.log(2) - n * math.log(d))
            + n * math.log(d ** 3 * (d + 7)))


def main():
    ns = [int(a) for a in sys.argv[1:]] or [2, 4, 6, 8, 9, 20, 50, 70, 100, 200, 500, 1000, 3000]
    ln10 = math.log(10)
    print('%6s %12s %12s %12s %12s %10s %10s' % ('n', 'log10 lower', 'log10 p_n', 'log10 upper', 'log10 vW', 'lo coeff', 'up coeff'))
    for n in ns:
        L = n * n * math.log(n)
        lo, up = log_lower(n), log_upper(n)
        print('%6d %12.1f %12s %12.1f %12.1f %10.4f %10.4f' % (
            n, lo / ln10, '%.2f' % math.log10(KNOWN[n]) if n in KNOWN else '-', up / ln10, log_van_woerden(n) / ln10,
            (lo - L / 2) / n ** 2, (up - 5 * L / 4) / n ** 2))
    print('lo coeff = (log lower - n^2 log n / 2)/n^2,  up coeff = (log upper - 5 n^2 log n / 4)/n^2')


if __name__ == '__main__':
    main()
