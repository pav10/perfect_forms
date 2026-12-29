# Findings

Labels as in CLAUDE.md: **PROVED**, **CERTIFIED** (certified computation; the range is
stated), **CONJECTURE**.  [M] = paper/perfect-unary-cubic.tex.

## 1. Perfect forms and sails of totally real cubic fields (plan: Yasaki-type link)

Notation (all counts modulo the full unit group O^x, over all 2^3 orthants; for the
sails this is the sum over the sign classes of pav10/sails of the counts modulo totally
positive units): n = n_K, mu = mu_K (extreme squares), ell = ell_O (relative minima),
V, E, F = vertices, edges, facets of the sails (Klein polyhedra) of all sign classes.

Data: `data/derived/sails_vs_perfect_deg3_D2e4.jsonl.xz` (all 832 fields with D <= 20000,
with relative minima as elements) and `sails_vs_perfect_deg3_D1e5.jsonl.xz` (all 4804
fields with D <= 10^5; extreme squares from the census records, `--census`), produced by
`analysis/sails_elements.py` (this engine for n, mu, ell; the sails code of pav10/sails,
run read-only, for the sails; elements compared modulo units by the exact key HNF(xO));
`sails_nonvertex_extreme_deg3_D1e5.jsonl.xz` lists the facets of the extreme squares that
are not sail vertices (`--facets`).

**Summary, D <= 10^5 (4804 fields, CERTIFIED).**  mu <= V <= ell in every field (V = ell in
3054); n <= 2V and n <= E in every field, n <= F fails in 333.  Of the 202,071 classes of
extreme squares, 201,948 are sail vertices and 123 lie in the relative interior of a
triangular facet at integer distance 1 (none on an edge): 121 at the barycentre of a
triangle with 4 lattice points, and 2 (3.3.61108.1, 3.3.75425.1) at barycentric
coordinates (1/5, 2/5, 2/5) of a triangle with 5 lattice points.  Of the 2512 classes of
4-point distance-1 triangles, 121 have an extreme barycentre.  Ratios (median [min, max]):
mu/V 0.59 [0.22, 1], n/V 1.17 [0.44, 2], n/F 0.89 [0.33, 1.53], n/E 0.51 [0.19, 0.87],
stable across discriminant windows of width 2*10^4 (mu/V 0.61, 0.59, 0.59, 0.59, 0.59).
The statements below marked D <= 20000 use the relative minima as elements, which the
D <= 10^5 run does not recompute.

*Literature (checked against the texts).*  [By] V. A. Bykovskii, Local minima of lattices
and vertices of Klein polyhedra, Funct. Anal. Appl. 40 (2006) 56-57; [Ge] O. N. German,
Klein polyhedra and relative minima of lattices, Math. Notes 79 (2006) 505-510.  Both work
with a lattice in R^n and the Klein polyhedron K of an orthant; "local" = "relative"
minimum (for psi(O), K totally real, the definitions agree: |sigma_i(y)| = |sigma_i(x)|
forces y = +-x).  [Ge]'s exceptional lattices (the orbit L^3_{1/2}) have points on the
coordinate axes, so psi(O) is never exceptional, and psi(O) has no nonzero point on a
coordinate plane (N(y) != 0), so [Ge, Cor. 3] applies to every sign class.

* **PROVED** ([By, Theorem]; also [Ge, Cor. 1]).  Every sail vertex is a relative minimum,
  so V <= ell.  (Our proof: if y != +-v has |sigma_i(y)| <= |sigma_i(v)| for all i, then
  v +- y lie in the open orthant of v and v is their midpoint.)  In dimension 2 the two
  sets coincide ([By], "well known"; [Ge, Prop. 1]): for real quadratic fields the sail
  vertices of the two sign classes mod units are the ell convergents.
* **PROVED** ([Ge, Lemma 1]).  A lattice point x in the open orthant C is a relative minimum
  iff no w != 0 has x + w and x - w both in C (equivalently 2x is not a sum of two lattice
  points of C other than x, x).  Consequently a lattice point in the relative interior of
  a sail edge is never a relative minimum (its two lattice neighbours on the edge are
  x +- w).
* **PROVED** ([Ge, Thm 1]).  Every relative minimum lies on the sail of its sign class.
  (CERTIFIED independently for D <= 20000: each is a lattice point of some facet.)
* **PROVED** ([Ge, Thm 2 and Cor. 3]).  The relative minima in an orthant are exactly the
  sail vertices and German's points Xi: v = (k(u1 + u2) + u3)/(2k + 1), k >= 1, in a
  triangular face F = conv(u1, u2, u3) whose lattice points are u1, u2, u3 and the k points
  u3 + (m/k)(v - u3), m = 1..k (on the median from u3; v is the last).  Barycentric
  coordinates (k, k, 1)/(2k + 1): the barycentre for k = 1 (4 lattice points on F),
  (2/5, 2/5, 1/5) for k = 2 (5 points), (3/7, 3/7, 1/7) for k = 3 (6 points).
* **CERTIFIED** (D <= 20000; 174 fields have relative minima that are not sail vertices).
  These are German points with k = 1 (148 classes), 2 (49), 3 (14), 4 (4), 5 (2), 6 (2)
  and 7 (1; 3.3.19089.1, a 10-point triangle); e.g. k = 2 in 3.3.404.1, k = 3 in
  3.3.1257.1.  Their faces have integer distance 1, except for 17 barycentres (k = 1) on
  faces at distance 3 (3.3.3356.1, 6556.1, 7528.1, 9281.1, 10172.1, 10641.1, 10712.1,
  10949.1, 12092.1, 12284.1, 14165.1, 14316.1, 14360.1, 14769.1, 16689.1, 17581.1,
  19605.1).  Relative minima = sail vertices and barycentres (k = 1) in 763 of 832
  fields.
* **PROVED** ([Ge, Cor. 3] and [M, Lemma 6.3]).  Every extreme square is a sail vertex or a
  German point.
* **CERTIFIED** (D <= 20000).  Of the 15,090 classes of extreme squares, 15,083 are sail
  vertices.  The other 7 (one in each of 3.3.4001.1, 13877.1, 14388.1, 14408.1, 15124.1,
  17144.1, 17581.1) are German points with k = 1, the barycentre (v1 + v2 + v3)/3 of a
  triangular facet of the sail of their sign class at integer distance 1.  Example:
  3.3.4001.1 (x^3 - 11x - 7), x = -t^2 + t + 12 of norm 13: a totally positive unit
  multiple of x is (1 + v2 + v3)/3 for the facet {1, v2, v3} of the totally positive sail,
  yet q(x) is a vertex of the squared sail (the centroid of the three perfect forms at x
  has x as its only minimal vector).  So "extreme squares are sail vertices" is false.
  Such barycentres are rarely extreme: of the 190 classes of 4-point triangular
  distance-1 facets, 7 give extreme squares.
* **CERTIFIED** (D <= 10^5, summary above).  Extreme German points with k = 2 occur
  (3.3.61108.1, 3.3.75425.1), so the earlier conjecture "every extreme square is a sail
  vertex or a barycentre" is false (data/ERRATA.md); no extreme square with k >= 3 occurs.
* Open: can an extreme square be a German point with k >= 3, or lie on a face at integer
  distance > 1?  Relative minima of both kinds occur (above); for D <= 10^5 the 123
  non-vertex extreme squares all have k <= 2 and distance 1.
* **CERTIFIED** (D <= 20000), ratios: mu/V in [0.22, 1] (median 0.61); n/V in [0.44, 2]
  (median 1.2); n/F in [0.33, 1.53] (median 0.91); n/E in [0.19, 0.87].
  n <= F fails in 109 fields, n <= E holds in all.
* The 27 fields with mu = 1 fall into three sail types: (V, F) = (1, 2) for the 10
  cyclic ones (D = 49, 81, 169, 361, 1369, 3969, 6241, 9409, 13689, 19321), (3, 4) for
  the 7 Ennola fields a = 4..10 (D = 697, ..., 16609), and (4, 4) for the other 10
  (D = 985, 2597, 5521, 6809, 7249, 10309, 13801, 14945, 16357, 17609).

* **PROVED** (Bykovskii, German, Euler; manuscript Thm 7.4).  ell = V + G, where G is the
  number of German points mod units; each sail facet carries at most one German point
  (k is fixed by the number of lattice points of the facet, and for k >= 2 the interior
  points lie on one median), so G <= F <= 2V (Euler on the sail tori: V - E + F = 0, every
  facet has >= 3 sides).  Hence ell/3 <= V <= ell and, with the regulator sandwich,
  4 Reg/(3 (log 2D)^2) <= V <= 4 Reg/(log 2)^2, 2 Reg/(3 (log 2D)^2) <= F <= 8 Reg/(log 2)^2,
  and n <= 2 mu <= 2 ell <= 6V.  (For sails the volume argument alone gives facets
  O(sqrt(D) Reg); this is linear in Reg with an absolute constant, plus a lower bound.)
  CERTIFIED (D <= 10^5): E = V + F, F <= 2V, V >= ell/2 in every field.
* **PROVED** (manuscript Lemma 7.6).  A totally positive relative minimum is indecomposable
  (if x = y + z with y, z >> 0, y is dominated by x).  So totally positive extreme squares,
  sail vertices and German points are indecomposable.
* **CERTIFIED** (D <= 20000, all 832 fields).  Every relative minimum is an extreme square or
  adjacent to one (the extreme squares dominate the adjacency graph of relative minima);
  the stronger "every minimal triple contains an extreme square" fails for 135 of the
  50,176 minimal triples.  This is the local statement behind a possible lower bound
  n >= c ell (manuscript, open problem 4); the graph degrees are not bounded (26 occurs).

### Three hulls of one point set

Let P = {(|sigma_i(y)|)_i : y in O \ 0} in R^3_{>0} (all orthants folded together);
O^x acts on it by the diagonal maps diag(|sigma_i(eps)|).

1. *Klein sails*: for each orthant C, the boundary of conv(O cap C); vertices V, facets F.
2. *The squared sail* Q = conv(P^2) + R^3_{>=0} (P^2 = coordinatewise squares).  The Ryshkov
   polyhedron {a : sum a_i p_i >= 1 for all p in P^2} is its polar, so the extreme squares
   are the vertices of Q and the perfect forms its facets (a perfect form alpha is the facet
   {p : sum sigma_i(alpha) p_i = 1}): dQ/O^x is a polyhedral torus with (V, E, F) =
   (mu, e, n).
3. *The Minkowski staircase* dS, S = P + R^3_{>=0} (Karpenkov--Ustinov, JNT 176 (2017),
   Def. 2.8): its outer corners are the relative minima, its inner corners the minimal
   triples {x, y, z} (the box max(|x_i|, |y_i|, |z_i|) contains no other lattice point
   and each of x, y, z attains one of the maxima).  These are the vertices of the
   Minkowski--Voronoi complex MV(O) of KU, Def. 2.5 (2-faces = relative minima, edges =
   adjacent pairs).  A minimal triple is a box -- a tropical linear form max_i X_i/c_i --
   supporting P at three points, as a perfect form is a linear form supporting P^2.

* **PROVED.**  Every vertex of the folded hull conv(P) + R^3_{>=0} is an extreme square.
  *Proof.*  If x^2 is not extreme, q(x) = (sigma_i(x)^2) lies in conv(P^2 \ {q(x)}) +
  R^3_{>=0}: sigma_i(x)^2 >= sum_k lambda_k p_{k,i}^2 >= (sum_k lambda_k p_{k,i})^2 for each
  i (Jensen), so |sigma(x)| lies in conv(P \ {|sigma(x)|}) + R^3_{>=0} and is not a
  vertex.  []  So: vertices of the folded hull are in {extreme squares} and in {sail
  vertices}, and both are in {relative minima}.
* **PROVED.**  MV(O)/O^x has (V, E, F) = (2 ell, 3 ell, ell).
  *Proof.*  For totally real K, |sigma_i(y)| = |sigma_i(z)| forces y = +-z (sigma_i(y/z) =
  +-1), so P is in general position in KU's sense and every minimal triple has exactly
  three neighbouring triples (KU, Sec. 2.3.1): 2E = 3V.  Radial projection maps dS
  homeomorphically onto the trace-zero plane H (S is closed under scaling up, and every
  ray t*e^h enters S since the box of e^h contains lattice points for t large and none for
  N(t e^h) < 1), and units act on H by the translations Log(eps); so dS/O^x is the torus
  H/Log(O^x) and V - E + F = 0 with F = ell.  []
* **CERTIFIED** (D <= 20000, `analysis/minkowski_voronoi.py`,
  `data/derived/minkowski_voronoi_deg3_D2e4.jsonl.xz`).  Counting the minimal triples
  directly gives (V, E, F) = (2 ell, 3 ell, ell) in all 832 fields.
* **PROVED.**  n <= 2 mu <= 2 ell = V(MV): the number of perfect forms is at most the number
  of vertices of the Minkowski--Voronoi complex.  In degree 2, MV(O)/O^x is a circle with
  ell vertices and Yasaki's Thm 5.1 reads V(MV)/2 <= n <= V(MV); in degree 3 the data give
  (2/9) V(MV) <= n <= V(MV) (section 6).

## 2. Perfect unary forms, cubic census D <= 20000 (CERTIFIED)

Reproduces [M, Obs. 5.6] exactly (27 fields with mu = 1; max n = 152 at D = 16689; 68.0%
simplicial; mu/Reg median 0.616 in [0.238, 0.948] over h = 1, Reg > 10).  New:

* n_K takes the values 2, 4, 5, 6, 7, 8, ...; n_K = 1 and n_K = 3 do not occur.
* Leibak's bound gamma_K^3 <= 2 D is attained (some trace lattice is similar to A_3) in
  56 fields, all with D = 0 mod 4 (3.3.316.1, 940.1, 1708.1, ...); explained in section 7
  (2O = p q^2 is necessary).
* The three large fields of [M, Sec. 5] are reproduced: D = 676829, 58271449, 223164633
  give (mu, n) = (136, 272), (546, 1092), (1767, 3534), all simplicial.

## 3. Binary forms over real quadratic fields, additive normalisation (CERTIFIED)

Census: the GL_2(O_K)-classes of perfect binary forms Tr(v^T A v) for all 60 squarefree
d <= 100, plus d = 105, 113, 129, 141 (`data/census/binary_deg2.jsonl.xz`, 126,321 classes;
`analysis/binary_census.py`, certificates: edge balance and the mass formula
sum (-1)^dim/|Stab| = 0, both passed in every field).  Largest: d = 94 (D = 376), 18,610
classes.  This is the additive (trace) normalisation of Koecher, Leibak and Gunnells--Yasaki;
the multiplicative (Icaza) constant of pav10/hermite-humbert evaluates S1[v1] S2[v2]
instead of S1[v1] + S2[v2] and is a different theory.

* **CERTIFIED** (literature).  Gunnells--Yasaki, *Perfect forms over totally real number
  fields* (arXiv:0908.3130), Table 1, all 40 entries (D <= 264): 39 agree; for D = 184
  (d = 46) this census has 4308 classes where the table has 4306.  Rechecked independently
  (`analysis/binary_verify.py 46`: 5400 pairs not separated by qfisom-free invariants, no
  isometry in either direction); recorded in data/ERRATA.md.  Leibak's thesis Thm 3.1
  (22 classes over Q(sqrt 6)) agrees.
* **CERTIFIED** (Leibak's bound in rank 2, thesis Thm 2.2: gamma_{2,K}^4 <= gamma_4^4 D^2 =
  4 D^2).  Never violated.  Equality (a trace lattice similar to D_4) holds for all 41 fields
  with d not = 1 mod 4 (d <= 100) and, among d = 1 mod 4, exactly for d = 33, 57, 105, 129.
  Unlike rank 1 (manuscript Thm 8.1), equality does not force 2 to ramify (d = 33).
* **CONJECTURE.**  gamma_{2,K}^4 = 4 D^2 iff d is not 1 mod 4 or d = 9 mod 24 (2 split and
  3 | d).  It predicted d = 105, 129 (yes) and 113, 141 (no) before they were computed.
  Equivalently: D_4 (scaled) carries a self-adjoint endomorphism with the minimal polynomial
  of a generator of O_K that makes it a free O_K-module of rank 2; a proof would go through
  the Hurwitz-quaternion structure of D_4.
* **CERTIFIED** (pav10/hermite-humbert, read-only, `analysis/binary_compare.py`).  The
  additive constant and Icaza's multiplicative constant satisfy gamma_add >= 2 sqrt(gamma_mult)
  (AM-GM; Leibak's thesis Prop. 2.1 with n = 2).  In all 57 fields where both are certified,
  gamma_add^4 / (16 gamma_mult^2) lies in [1.56, 46.1] (min at d = 5, max at d = 73), never
  1: the additive and multiplicative extreme forms are different.
* **PROVED** in section 10 (rank-2 volume law; a conjecture when this section was written).  n_2(K) is comparable to zeta_K(-1) Reg_K, which up to a
  constant is the volume of GL_2(O_K) \ {positive binary forms over K (x) R} / R_{>0} (the
  Hilbert modular surface times the log-unit line; exact identity, numerical check and the
  proofs of both bounds in section 10: the law is now PROVED as an order of magnitude; the
  existence of a limit of the ratio is the remaining conjecture).  n_2/(zeta_K(-1) Reg_K) has median 33.7 over the 53 fields with D >= 40
  and lies in [30.2, 35.7] for the 19 fields with D > 200; the log-log slope of n_2 against
  zeta_K(-1) Reg_K is 1.03 (against zeta_K(-1) alone 1.29).  zeta_K(-1) from the classical
  formula (1/60) sum_{b^2 < D, b = D mod 2} sigma_1((D - b^2)/4), checked against PARI's
  lfun for D = 5, 8, 12, 13.  This is the rank-2 analogue of n_K comparable to Reg_K in
  rank 1, and suggests a lower bound by a covering argument as in the regulator sandwich.
* Classes with equal invariants are typically Galois conjugates (Gal(K/Q) is not in
  GL_2(O_K)); the census records the number of classes up to Galois as well.

## 4. The floor: is n_K >= 2 for totally real cubic fields? (plan C1)

* **CERTIFIED.**  n_K >= 2 for every totally real cubic field with D <= 68297 (the census
  so far); the values n_K = 1 and n_K = 3 never occur.
* **PROVED** (reduction).  If n_K = 1, then by the Euler identity n = 2 mu - sum(deg - 3)
  and n >= mu/2 [M, Thm 4.3] either
  (a) mu = 1 and the unique vertex has degree 4: the torus is one quadrilateral (V, E, F) =
      (1, 2, 1); or
  (b) mu = 2 and the unique vertex has degree 6: two triangles (V, E, F) = (1, 3, 2).
  In case (b) the trace lattice (O, Tr(alpha x^2)) has 6 pairs of minimal vectors, so it is
  similar to A_3 (the unique 3-dimensional lattice with kissing number 12), and gamma_K
  attains Leibak's bound gamma_K^3 = 2 D.
  In case (a), after multiplying alpha by x^2 for an extreme square x, the extreme minimal
  vectors are +-1, +-e1, +-e2, +-e1 e2 for a basis e1, e2 of O^x/+-1 (the face of K_1 at
  the extreme square 1 has the four vertices alpha, alpha e1^2, alpha e2^2, alpha e1^2 e2^2,
  and the side pairings of the one-square torus are the two generators), and the Voronoi
  polygon is the quadrilateral 1, e1^2, e1^2 e2^2, e2^2 (in this cyclic order).  Hence its
  diagonals meet: mu + (1 - mu) a b = nu a + (1 - nu) b in K (x) R for a = e1^2, b = e2^2
  and some mu, nu in (0, 1) -- a rational linear relation among 1, a, b, ab with
  coefficient sum 0.  Moreover |Tr(alpha y)| <= 1/2 for y = e1, e2, e1 e2, e1^2 e2, e1 e2^2
  (from Tr(alpha (z +- w)^2) >= 1 for the pairs z, w of minimal vectors).
* Open: exclude (a) and (b).  Positivity of the embeddings alone does not exclude the
  relation in (a) (it defines a curve through (1, 1) in the (log a, log b) plane), so a
  proof must use the arithmetic of the units or the minimality of alpha.

## 5. Real quadratic fields (plan B1)

Census of all 30,394 real quadratic fields with D <= 10^5 (`data/census/deg2_D1e5.jsonl.xz`,
all CERTIFIED; 1,673,343 classes of perfect forms in total, max n = 522 at 2.2.95209.1).
ell = period length of the continued fraction of omega = (D mod 2 + sqrt D)/2; omega differs
from Yasaki's c_d by an integer, so ell = Yasaki's l_d (and = the relative minima count,
checked against relmin.py for D < 200).

* **CERTIFIED.**  n_K = 1 exactly for the d of Leibak--Porter--Ling's types T1-T4
  (JTNB 35 (2023), Thm 1.2) -- 364 fields; this independently confirms their theorem in
  this range and validates the engine.
* **CERTIFIED.**  Yasaki's bound l_d/2 <= h_d <= l_d (JTNB 25 (2013), Thm 5.1; checked against
  the text) holds in every field; both ends are attained (n = l in 2497 fields, n = l/2 in
  974).  n/l has median 0.79, the same (0.79) for d = 1, 2, 3 mod 4.
* **CERTIFIED.**  Yasaki's examples (Sec. 5.4): Q(sqrt 19) has 4 classes, Q(sqrt 23) has 2, with
  exactly the minimal vectors listed there (tests/test_engine.py); every class for d < 400
  has 2 or 3 minimal vectors (his Cor. 3.1).
* ell/Reg has median 0.841 over the 23,673 fields with Reg > 20: Levy's constant
  12 log 2/pi^2 = 0.8428 of the continued fraction algorithm.  n/Reg has median 0.664.
* n = mu in every field (Euler characteristic 0 of the circle).  The fraction of eutactic
  classes per field has median 0.97; no weakly eutactic class occurs.
* Leibak's bound gamma_K^2 = (4/3) D is attained in 983 fields, all with d = 3 mod 4; the
  exact criterion is section 7.
* **CERTIFIED** (Yasaki's global count; `analysis/yasaki_count.py` on `deg2_D1e5.jsonl.xz`
  and `deg2_d2e5_rest.jsonl.xz`).  The 121,580 fields Q(sqrt d), 2 <= d <= 200000
  squarefree, carry exactly 10,732,735 classes of perfect unary forms in total, the number
  stated by Yasaki (JTNB 25 (2013), Secs. 1 and 4; the only number his paper tabulates,
  the rest being plots), from independent code: every one of the 121,580 records is
  CERTIFIED.  By d mod 4: 3,648,331 (d = 1), 3,247,134 (d = 2), 3,837,270 (d = 3);
  max h_d = 888 at d = 196771.  On this whole range his Thm 5.1 (l_d/2 <= h_d <= l_d) and
  Leibak--Porter--Ling's Thm 1.2 hold in every field (h_d = 1 in 685 fields, exactly the
  types T1-T4).

## 6. The cubic analogue of Yasaki's bound (plan Goal 1)

In degree 2, ell is the continued fraction period and l/2 <= n <= l.  In degree 3, ell is
Voronoi's period (relative minima mod units).  Cubic census D <= 10^5 (4804 fields):

* **PROVED.**  n <= 2 mu <= 2 ell (Euler bound [M, Thm 4.3] and [M, Lemma 6.3]).
* **CERTIFIED** (D <= 10^5).  (4/9) ell <= n <= 2 ell; n/ell has median 1.16 in every
  discriminant window (0.444 .. 2.0); n < ell/2 only in 4 fields (n = 4, ell = 9:
  D = 11197, 45684, 49897, 61825).  mu/ell in [2/9, 1], median 0.59.
* ell/Reg drifts slowly: medians 1.02, 0.97, 0.95, 0.94, 0.93 over D windows of width 2*10^4
  (Reg > 10) -- a "cubic Levy constant" for Voronoi's algorithm, if it converges.
* **CONJECTURE.**  c ell <= n_K for an absolute c > 0 (the data suggest c = 4/9).

## 7. Equality in Leibak's bound (plan E4)

* **PROVED** (docs/THEORY.md section 4).  For 2 <= m <= 8, gamma_K^m = gamma_m^m D iff some
  beta >> 0 in the codifferent d^-1 has N(beta d) = det Lambda_m (3, 4, 4, 4, 3, 2, 1) and
  Tr(beta x^2) even for all x in O; then 2 ramifies in K.  For m = 2: iff O has a Z-basis
  (u, v) with N(u) + N(v) + N(u - v) = 0 (so d = 3 mod 4); for m = 3: then 2O = p q^2 and
  (beta) = p^2 d^-1.
* **CERTIFIED** (D <= 10^5, `analysis/leibak_equality.py`).  The criterion and the exact
  gamma_K of the census agree in all 30,394 quadratic fields (983 attain the bound; the
  quadratic test is exact and unconditional) and all 4804 cubic fields (306 attain it, every
  one with 2O = p q^2; 959 further fields with 2O = p q^2 do not; the cubic principal ideal
  test uses bnfinit, so this half of the cross-check is GRH-conditional).
* **CERTIFIED** (D <= 10^5).  Every field attaining the bound has D = 12 mod 16, in degree 2
  (forced by the theorem) and in degree 3 (where 2O = p q^2 alone allows v_2(D) = 3 as well).
* Consequence for section 4: in case (b) of the n_K = 1 reduction the trace lattice is
  similar to A_3, so a cubic field with n_K = 1 of type (b) has 2O = p q^2 and p^2 d^-1
  narrowly principal.  Together with the observed D mod 16 this puts type (b) in a thin
  2-adic family; case (a) is not affected.

## 8. The Porter--Mendelsohn bound (plan B4)

Porter--Mendelsohn (IJNT 2024; arXiv:2208.03304), Thm 1: n_K <= e^{2 n rho} gamma_K^n /
|Delta_K|^{1/2}, rho = rho_inf(Log O^x); their conjectured improvement replaces
|Delta_K|^{1/2} by |Delta_K|.  `analysis/porter_mendelsohn.py`; gamma_K^n exact, rho
numerical (Reg/2 in degree 2), so these are numerical checks, not certificates.

* Real quadratic, D <= 10^5 (30,394 fields, `data/derived/porter_mendelsohn_deg2_D1e5.jsonl.xz`):
  the bound and the conjectured bound hold in every field.  log(bound/n_K) has median 102
  (min 1.77 at D = 5); the conjectured bound is tightest for D = 5, 8, 13, 12, 17
  (log slack 0.96, 1.76, 2.39, 2.92, 3.21).
* Totally real cubic, D <= 10^5 (4804 fields, `data/derived/porter_mendelsohn_deg3_D1e5.jsonl.xz`):
  the bound and the conjectured bound hold in every field.  log(bound/n_K) has median 38
  (min 4.18 at D = 49); the conjectured bound is tightest for D = 49, 81, 169, 148, 257 (log
  slack 2.24, 2.68, 3.85, 4.23, 4.78), i.e. for the smallest fields, as in degree 2.

## 9. Indecomposables and the "one square class" problem (cubic)

Question (user, open problem): is there a totally real cubic field with only one class of
indecomposables modulo squares of units, or (stronger, and the better target for a
nonexistence proof) one in which every indecomposable is a unit?  Ind = indecomposable
elements of O_K^+ (totally positive, not a sum of two totally positive integers).  Data: the
sails summaries of pav10/sails (read-only), all 54,600 fields with D <= 10^6.

* **PROVED (answer to the square-class version; docs/THEORY.md section 7, manuscript
  Theorem 9.4).**  In every totally real cubic field some indecomposable is not the square
  of a unit, i.e. Ind / U^2 has at least two elements.  The proof is perfect-form
  theoretic.  Lemma: if alpha >> 0 lies in the codifferent, Tr(alpha x^2) >= 1 on O \ 0 and
  Tr(alpha u_i^2) = 1 for three units with distinct squares, then (Tr(alpha u_j u_k)) is the
  identity (integral entries of absolute value <= 1/2), so {u_i} is a Z-basis and
  N(alpha) D = 1: alpha generates the codifferent, and two such alpha differ by a totally
  positive unit.  If Ind = U^2, then U+ = U^2, the totally positive sail has one vertex
  class (V = 1), its facets are empty lattice polygons, Euler gives two triangles or one
  quadrilateral, the quadrilateral forces (1 - a)(1 - b) = 0, and both triangles are
  unimodular (the half-open parallelepiped argument).  Each triangle conv(u_1^2, u_2^2,
  u_3^2) then has its functional in the codifferent with min Tr(gamma x^2) = 1, so by the
  lemma both functionals generate the codifferent and the two triangles are equivalent
  under U+: contradiction.  The real quadratic analogue is false (Q(sqrt 5)), because the
  sail modulo U+ is a circle with one edge.
* **CERTIFIED** (`analysis/one_square_class.py`, cubic census D <= 10^5).  Exactly 15 of the
  4804 fields have an integral perfect form whose minimal vectors are units; each has one
  class, the Gram matrix of the minimal vectors is I_3, they form a Z-basis and
  N(alpha) D = 1.  The 15 fields are the simplest cubic fields with O_K = Z[theta_t] and
  D <= 10^5 (t = -1, 0, 1, 2, 4 and 6 <= t <= 16, t != 12), i.e. the ell = 1 fields and D = 81.
* **PROVED.**  (i) Every unit is a relative minimum (if |sigma_i(y)| <= |sigma_i(u)| for all
  i, then |N(y)| <= 1, so y is a unit with all |sigma_i(y/u)| = 1, i.e. y = +-u).  (ii) Every
  totally positive relative minimum is indecomposable (manuscript Lemma 7.6).
* **PROVED** (one square class forces ell = 1).  If Ind = {u^2 : u in O^x} (one square class;
  1 is always indecomposable), then every totally positive unit is a square, so the sign map
  O^x -> {+-1}^3 is onto (U/U^2 has order 8), so every relative minimum is a unit times a
  totally positive one, which is indecomposable, hence a unit.  So ell_K = 1, and then:
  mu_K = 1 (K is unit reducible in the sense of Leibak--Porter--Ling), n_K <= 2, the
  Minkowski--Voronoi complex is one hexagon, every sail vertex is a unit (V = 1, F <= 2), and
  Reg_K <= (log 2D)^2/4 (regulator sandwich with mu = 1).
* **CERTIFIED** (D <= 10^6; `analysis/ell_one.py` run on the 27 fields with at most 2 sail
  facets modulo units, which by Prop. 7.1 and V = 1 contain every field with ell = 1;
  `data/derived/ell_one_candidates_deg3_D1e6.json`).  ell_K = 1 holds for exactly 26 fields,
  and they are exactly the simplest cubic fields x^3 - t x^2 - (t+3) x - 1 with O_K = Z[theta]
  for t = -1 and 1 <= t <= 29 (t = 3, 5, 12, 21 are not monogenic and do not occur).  The
  remaining candidate, t = 0 (D = 81), is monogenic but has ell = 2: its second class is a
  German point.  In all 26 fields 1 has exactly 6 Minkowski--Voronoi neighbours.
* **CERTIFIED** (sails data).  Each of these fields has a non-unit totally positive
  indecomposable (norm 2t + 3 for t >= 1, e.g. up to units theta - 1, N(theta - 1) =
  -P_t(1) = 2t + 3; norm 7 for t = -1).  No field with D <= 10^6 has only unit indecomposables.
* **CONJECTURE.**  ell_K = 1 iff K is a simplest cubic field with O_K = Z[theta_t], t != 0, -3.
  No longer needed for the square-class question (Theorem 9.4), but still open.  Partial
  results (PROVED, THEORY section 7): every minimal triple of the Minkowski--Voronoi complex is
  a Z-basis of O or degenerate, z = +-x +- y (Lemma 7.5, manuscript Lemma 7.8); if eps = N_k(1) has one positive and
  one negative small conjugate and 1 - eps is a unit, then eps is a root of P_t(x - 1), so
  K = K_t and Z[theta_t] is contained in O (Lemma 7.6).  So the "only if" part, up to
  O_K = Z[theta_t], reduces to: ell = 1 forces 1 - N_k(1) to be a relative minimum.  The data
  (CERTIFIED, D <= 10^6): in all 27 candidate fields every N_k(1) has that sign pattern and
  1 - N_k(1) is a unit adjacent to 1, and N_k(1) has characteristic polynomial P_t(x - 1)
  (`ell_one.py --structure`, stored in the candidates file); each ell = 1 field has one basis
  and one degenerate class of minimal triples, and D = 81 has four basis classes.  All 832
  fields with D <= 20000 (`minkowski_voronoi.py`, column V_degenerate): every one of the
  50,176 minimal triple classes is a basis or degenerate, 12,903 (25.7%) are degenerate, at
  most half in each field, and only D = 81 has none.  In general fields 1 - N_k(1)
  need not be a relative minimum (scratch check of the first 400 fields: 12 of 204
  mixed-pattern unit neighbours), but in those cases it was dominated only by non-units.
* **PROVED** (all indecomposables units, the stronger property).  Let S+ be the total cone
  determinant of the totally positive sail modulo totally positive units (`S` of pav10/sails,
  totally positive class).  Then S+ >= 2, and every indecomposable is a unit iff S+ = 2, iff
  the totally positive sail modulo totally positive units is the one-vertex torus made of two
  unimodular triangles conv(1, a, ab), conv(1, b, ab), where a, b generate the totally
  positive units.  *Proof.*  A triangulation of the sail torus (Euler) has 2V triangles,
  each with cone determinant >= 1, so S+ >= 2V >= 2.  If all indecomposables are units, the
  sail vertices (totally positive relative minima by Bykovskii, hence indecomposable) are
  units, so V = 1 (the totally positive units form one orbit).  If a triangle tau of a facet
  with height function s had cone determinant > 1, its half-open parallelepiped would contain
  a lattice point x != 0 with 1 <= s(x) <= 2, since s >= 1 on totally positive lattice points
  and x' = u1 + u2 + u3 - x is one too.  If s(x) < 2, x is indecomposable (a sum has s >= 2),
  and it is not a unit, because units are relative minima, which lie on the sail (German), and
  a unit on the sail is a vertex (if one totally positive unit is a vertex, all are).  If
  s(x) = 2, then x' is a non-vertex lattice point of the facet, again a non-unit
  indecomposable.  So all cones are unimodular, S+ = 2V = 2.  Conversely, if S+ = 2 the
  sail is two unimodular triangles with one vertex class; 1 is on the sail and a unimodular
  triangle has no lattice points besides its vertices, so 1 is a vertex and all vertices are
  units; every totally positive lattice point is a non-negative integer combination of the
  vertices of its cone, so the indecomposables are the vertices.  []
  Consequence: O_K = Z + Za + Zab = Z + Zb + Zab, hence b = +-a + m + n ab with m, n in Z: a
  linear relation among three totally positive units.  Sharper (PROVED): the facet functionals
  L_A, L_B are integral (they are 1 on a Z-basis), and L_A(b) >= 2, L_B(a) >= 2 give the sign
  -1 and m + n >= 3: b = -a + m + n ab.  By Theorem 9.4 moreover U+ != U^2.  The
  quadrilateral case (one facet 1, a, ab, b) is impossible, since an empty lattice
  quadrilateral is a parallelogram and 1 + ab = a + b means (1 - a)(1 - b) = 0.
* **CERTIFIED** (sails data, D <= 10^6).  S+ >= 3 in every field; S+ = 3 only for D = 49, then
  S+ = 4 (D = 257), 5 (D = 81, 697), ...  So "all indecomposables are units" is equivalent to
  the extremal value S+ = 2, which does not occur; a proof of S+ >= 3, or of the
  impossibility of the unit relation together with the two convexity conditions, would
  settle the problem.


## 10. Mass formulas: volume identities for the Voronoi cones

Notation: K real quadratic of discriminant D, O = O_K, E = O^x, Reg = Reg_K; a perfect binary
form P (minimum 1, additive normalisation, section 3) has the cone
C_P = cone{v v^T : v minimal vector of P} in Sym_2(K (x) R) = Sym_2(R)^2.  Modulo homothety
the cone of positive pairs (Q_1, Q_2) is H x H x R with coordinates (z_1, z_2, t),
t = (1/2) log(det Q_1/det Q_2); vol is the product of the two hyperbolic area forms
(curvature -1) and dt.  The certificate "mass formula" of engine/binary.py
(sum (-1)^dim/|Stab| = 0) is the Euler characteristic and says nothing about the number of
top cells; the identities below are positive.

* **PROVED** (binary volume identity).
  sum over GL_2(O)-classes [P] of vol(C_P)/|Aut(P)/{+-1}| = 8 pi^2 zeta_K(-1) Reg.
  *Proof.*  By Koecher the cones C_P tile the positive cone with disjoint interiors, the
  stabiliser of C_P is Aut(P), and only +-1 acts trivially, so the left side is
  vol(GL_2(O) \ H x H x R).  det g = u maps t to t + 2 log|sigma_1(u)|, so the translations
  of the t-line form 2 Reg Z and the kernel is {det = +-1}, which contains SL_2(O) with index
  2 (diag(1, -1) reverses both orientations).  vol(SL_2(O) \ H^2) = 8 pi^2 zeta_K(-1)
  (Siegel; Hirzebruch, *Hilbert modular surfaces*, Enseign. Math. 19 (1973)
  [REF?: theorem number], Euler form (2 pi)^-2 times the area forms, integral 2 zeta_K(-1)).
  Hence the volume is (8 pi^2 zeta_K(-1)/2)(2 Reg).  []
  The identity was proposed in the form given here in a user-supplied note; the proof above
  was checked independently.  Rank 2 over Q as a sanity check: the cone of A_2 is an ideal
  triangle (area pi) with |Aut/{+-1}| = 6, and pi/6 = vol(PGL_2(Z) \ H).
* **Numerical check** (Monte Carlo, not a certificate; `analysis/cone_volume.py`,
  `data/derived/cone_volume_deg2.jsonl.xz`, 50,000 points per cone, fixed seed).  For all 64
  fields of the binary census (126,321 cones) the two sides agree within the sampling error:
  the ratios lie in [0.983, 1.014], the standardised deviations have mean -0.12 and standard
  deviation 0.96 (max |z| = 2.07), and the pooled ratio is 0.99980 +- 0.00011.  With
  2,000,000 points per cone: d = 5: 1.2651(25) against 1.26650; d = 2: 5.805(14) against
  5.79921; d = 13: 15.724(28) against 15.72245.  This tests the census (a missing or
  duplicated class changes the left side), the constant, and the orders |Aut(P)|, and it is
  independent of the Euler characteristic.
* **Consequence** (exact reformulation of the rank-2 volume law of section 3).
  n_2(K)/(zeta_K(-1) Reg) = 8 pi^2 / (mean over the classes of vol(C_P)/|Aut(P)/{+-1}|).
  The observed range [30.2, 35.7] of the left side for D > 200 is the statement that the
  mean weighted cone volume lies in [2.21, 2.61].  So n_2(K) comparable to zeta_K(-1) Reg is equivalent to: the mean weighted cone volume is
  bounded above and below by absolute constants.  Both bounds are PROVED below.
* **PROVED** (fibre bound).  For fixed (z_1, z_2) the fibre of C_P is an interval in t (C_P is
  convex) of length l <= L_K <= min(4 Reg, 2 log(4D/3)), where
  L_K = 2 log((1 - p_K)/p_K) and [p_K, 1 - p_K] is the range of sigma_1(pi) over the totally
  positive pi in K (x) R with Tr(pi) = 1 and Tr(pi lam^2) >= 1 for all lam in O \ 0.
  *Proof.*  Let v run over the minimal vectors of P and put pi_v = P[v] in K, p_v =
  sigma_1(pi_v) in (0, 1), so sigma_2(pi_v) = 1 - p_v.  A point (rho Q_1, Q_2) =
  sum lam_v v v^T of the cone has rho tr(P_1 Q_1) = sum lam_v p_v and tr(P_2 Q_2) =
  sum lam_v (1 - p_v), so rho tr(P_1 Q_1)/tr(P_2 Q_2) lies between the least and the largest
  p_v/(1 - p_v): l <= log max_v p_v/(1 - p_v) - log min_v p_v/(1 - p_v).  For lam in O \ 0
  the vector lam v is in O^2 \ 0, so Tr(pi_v lam^2) = Tr(P[lam v]) >= 1: pi_v is a unary form
  of minimum 1 with minimal vector 1, a point of the edge Tr = 1 of the unary Ryshkov
  polygon; this gives L_K.  lam = eps^{+-1} gives p_v >= 1/(1 + eps^2), i.e. L_K <= 4 Reg.
  The Z-form lam -> Tr(pi_v lam^2) has determinant p_v (1 - p_v) D and minimum 1, so
  Hermite (gamma_2^2 = 4/3) gives p_v (1 - p_v) >= 3/(4D), i.e. L_K <= 2 log(4D/3).  []
  This links the binary cones to the unary theory: the values P[v] at minimal vectors are
  unary forms of minimum 1.  Check: the largest sampled fibre is <= L_K in all 64 fields, and
  is within 0.7% of L_K in the 14 fields with L_K = 4 Reg (d = 2, 3, 5, 10, 13, 15, 21,
  26, 29, 35, 53, 77, 82, 85); L_K itself is within 0.01 to 1.9 of 2 log(4D/3), so
  this argument cannot give better than log D.
* **PROVED** (lower bound for the number of perfect binary forms).
  n_2(K) >= 8 zeta_K(-1) Reg/(169 L_K) >= zeta_K(-1) max(2/169, (4/169) Reg/log(4D/3)).
  *Proof.*  The minimal vectors of P are minimal vectors of a positive quaternary Z-form, so
  there are at most 2^4 - 1 = 15 pairs +-v (two pairs in one class modulo 2 would give
  nonzero vectors (v + w)/2, (v - w)/2 with norms adding up to the minimum).  The projection
  of C_P to each factor H lies in the ideal polygon on the at most 15 cusps of the minimal
  vectors, of area at most 13 pi.  With the fibre bound, vol(C_P) <= 169 pi^2 L_K; divide the
  volume identity by this.  []
  The first bound 2 zeta_K(-1)/169 (from L_K <= 4 Reg) is in the user-supplied note; the
  logarithmic bound is new here.  It is within a factor log D of the conjectured order
  zeta_K(-1) Reg, and zeta_K(-1) is comparable to D^(3/2).  Using that a quaternary lattice
  has at most 12 pairs of minimal vectors (Korkine--Zolotareff [REF?]) replaces 169 by 100;
  in the census the number of cusps is indeed <= 12.  Whether the bound is new in the
  literature has not been checked.
* **PROVED** (the lower half of the volume law; mean value theorem cited, not reproved).
  n_2(K) >= c zeta_K(-1) Reg_K for every real quadratic field, with the absolute constant
  c = 1/250 (c = 0.00415 from theta = 0.27 below; 0.0070 with at most 12 rays).  Equivalently
  the mean weighted cone volume is at most 8 pi^2/c < 2 * 10^4 (observed: 2.2 to 2.6).
  *Proof.*  For Q = (Q_1, Q_2) in C_P put A = tr(P_1 Q_1), B = tr(P_2 Q_2), S = Q^{-1},
  m(S) = min of Tr S[v] on O^2 \ 0, gamma(S) = m(S)/N(det S)^(1/4) (invariant under GL_2(O)
  and homothety).
  (1) A + B <= 4/m(S): writing Q = sum lam_v v v^T over the minimal vectors of P,
  <P, Q> = sum lam_v <= <P', Q> for every P' with Tr P'[v] >= 1; take P' = S/m(S), and
  <S, Q> = 4.
  (2) A B >= (2/D) N(det Q)^(1/2): tr(P_i Q_i) >= 2 (det P_i det Q_i)^(1/2), and
  N(det P) >= 1/(4 D^2) by Hermite's gamma_4^4 = 4 for the quaternary Z-form of
  determinant N(det P) D^2 and minimum 1 (Leibak's bound, section 3).
  (3) Hence u + 1/u <= 2 sqrt(2) sqrt(D)/gamma(S) for u = (A/B)^(1/2).  Call Q good if
  gamma(S) >= theta sqrt(D); at a good point |log(A/B)| <= 2 log kappa, where
  kappa + 1/kappa = 2 sqrt(2)/theta.
  (4) Along a fibre of C_P (Q_1 scaled by rho, Q_2 fixed, P fixed) log(A/B) = t + const.
  So the good points of any fibre, however long, lie in an interval of length 4 log kappa,
  and vol(C_P meets good) <= 169 pi^2 * 4 log kappa (projection area as before).
  (5) Siegel's mean value theorem for SL_2(K_R)/SL_2(O) (Gargava--Serban--Viazovska,
  arXiv:2308.15275, Theorem 4 with n = 1, verified in the source; after Siegel, Weil) on
  each orbit of SL_2(R)^2 in the quotient: the mean number of v != 0 in O^2 with
  Tr S[v] <= theta sqrt(D) N(det S)^(1/4) is the volume (pi^2/2) theta^2 D of the ball
  divided by the covolume D of O^2.  Vectors come in pairs, so the good set has at least the
  proportion 1 - (pi^2/4) theta^2 of the total volume 8 pi^2 zeta_K(-1) Reg.
  (6) Summing (4) over the classes: n_2 * 676 pi^2 log kappa >= (1 - (pi^2/4) theta^2)
  8 pi^2 zeta_K(-1) Reg; theta = 0.27 gives c = 0.00415.  []
  So a fibre can be long (up to L_K), but only a bounded stretch of it lies where the lattice
  S has no vector much shorter than typical, and such points fill a positive proportion of
  the space.  The argument needs rank >= 2 (step 5): in rank 1 the corresponding statement
  n_K >> Reg_K fails by a factor log D.  Whether the bound is in the literature has not
  been checked.
* **Numerical check** of the steps (`analysis/fibre_average.py`,
  `data/derived/fibre_average_deg2.jsonl.xz`; Monte Carlo, not a certificate): 19 fields
  (D = 5 to 376, among them d = 94 with Reg = 15.3), 273,114 points sampled uniformly for vol.
  Inequalities (1), (2), (3) hold at every point; the ratio of the two sides of (3) is at
  most 0.87.  The good proportion for theta = 0.27 is between 0.85 and 0.93 (bound 0.82), and
  the mean number of short vectors for theta = 0.5 is between 1.16 and 1.26 for D > 30
  (Siegel: 1.234).
* **PROVED** (rank n over a totally real field of degree m, n >= 2; mean value theorem and
  Koecher's theory cited).  Let K be totally real of degree m and discriminant D, O = O_K,
  n >= 2, and N_n(K) the number of GL_n(O)-classes of perfect n-ary forms Tr P[v], v in O^n.
  Let X~ = (Sym_n^+(R))^m / R_{>0} with an invariant measure for G = GL_n(R)^m, for instance
  the product of invariant measures on m copies of SL_n(R)/SO(n) and the Euclidean measure
  of the trace-zero hyperplane in the coordinates tau_i = (1/n) log det Q_i.  Then
      N_n(K) >= c(n, m) vol(GL_n(O) \ X~),
  with c(n, m) > 0 depending only on n and m (and the normalisation of the measure).
  *Proof.*  Write N = nm.  By Koecher (Gunnells--Yasaki, arXiv:0908.3130, for totally real
  fields) the cones C_P = cone{v v^T} of the perfect forms tile the positive cone, with
  stabilisers Aut(P), and only +-1 acts trivially on X~, so
  vol(GL_n(O) \ X~) = sum vol(C_P)/|Aut(P)/{+-1}|.  For Q in C_P put S = Q^{-1} (place by
  place), m(S) = min of Tr S[v] on O^n \ 0, gamma(S) = m(S)/N(det S)^(1/N), and let
  lam_1, ..., lam_N > 0 be the eigenvalues of the m matrices P_i Q_i.
  (1) sum lam_j = <P, Q> <= <S/m(S), Q> = N/m(S), as in rank 2 (P minimises <., Q> among
  the forms that are >= 1 on its minimal vectors).
  (2) prod lam_j = N(det P) N(det Q) >= gamma_N^{-N} D^{-n} N(det Q): the Z-form Tr P[v] on
  O^n has rank N, determinant N(det P) D^n and minimum 1 (Hermite's constant gamma_N).
  (3) Hence (arithmetic mean)/(geometric mean) of the lam_j is at most
  gamma_N D^(1/m)/gamma(S).  Call Q good if gamma(S) >= theta D^(1/m).  At a good point the
  ratio is <= K_0 = gamma_N/theta, so with a the arithmetic mean every lam_j lies in
  [c_1 a, N a], c_1 = K_0^{-N} N^{-(N-1)} (the largest is <= N a, the product is
  >= (a/K_0)^N).  That is: c_1 P_i^{-1} <= Q_i/a <= N P_i^{-1} at every place, with the same
  scalar a.
  (4) So the good points of C_P lie in the set B(P) of classes [Q] with
  c_1 P_i^{-1} <= s Q_i <= N P_i^{-1} for some s > 0 and all i, which is the image of
  B(1) under an element of G; vol(B(P)) = V_0(n, m, theta) < infinity does not depend on P
  or K.
  (5) Siegel's mean value theorem for SL_n(K_R)/SL_n(O), n >= 2 (arXiv:2308.15275,
  Theorem 4 with their n = 1, t = n), applied on each orbit of SL_n(K_R) in the quotient
  exactly as in rank 2: the mean number of v != 0 in O^n with
  Tr S[v] <= theta D^(1/m) N(det S)^(1/N) is omega_N theta^(N/2), omega_N the volume of the
  unit ball of R^N (the covolume of O^n is D^(n/2)).  So the good set has at least the
  proportion 1 - omega_N theta^(N/2)/2 of the volume.
  (6) N_n(K) V_0 >= sum vol(C_P meets good)/|Aut(P)/{+-1}| >= (1 - omega_N theta^(N/2)/2)
  vol(GL_n(O) \ X~); take theta with omega_N theta^(N/2) = 1.  []
  Remarks.  (a) No fibres, polygons or convexity are used: near-equality in the inequality
  of the means forces Q^{-1} to be P up to bounded distortion.  This is a second proof in
  rank 2 over quadratic fields; there the fibre argument gives the explicit c = 1/250,
  whereas V_0 has not been computed.  (b) For K = Q the statement is empty (n fixed).
  (c) Step (5) fails for n = 1, as it must.  (d) The proof does not use that K is totally
  real beyond Koecher's tiling and the mean value theorem; the case of complex places is
  not claimed.  (e) Whether the statement is in the literature has not been checked.
* **PROVED** (the volume).  det maps GL_n(O) onto O^x, and g acts on the tau-coordinates by
  the translation (2/n) Log|det g|; the kernel {det = +-1} contains SL_n(O) with index 2 and
  contains -1, which acts trivially.  Hence, for the measure above,
  vol(GL_n(O) \ X~) = e_n (2/n)^(m-1) sqrt(m) Reg_K vol(SL_n(O) \ (SL_n(R)/SO(n))^m), with
  e_n = 1/2 for n even and 1 for n odd.  (n = m = 2: (1/2) sqrt(2) Reg * 8 pi^2 zeta_K(-1),
  which is 8 pi^2 zeta_K(-1) Reg for dt = sqrt(2) times the Euclidean measure.)
* **Consequence** (covolume formula).  vol(SL_n(O) \ (SL_n(R)/SO(n))^m) =
  C(n, m) D^((n^2-1)/2) zeta_K(2) zeta_K(3) ... zeta_K(n): Prasad's volume formula
  (*Volumes of S-arithmetic quotients of semi-simple groups*, Theorem 3.7), in the form
  quoted by Emery, arXiv:1504.01912, proof of Proposition 3.5 (checked there; Prasad's text
  itself not checked); consistent with 8 pi^2 zeta_K(-1) = (2/pi^2) D^(3/2) zeta_K(2) for
  n = m = 2.  With it,
  N_n(K) >> D^((n^2-1)/2) Reg_K zeta_K(2) ... zeta_K(n) >= D^((n^2-1)/2) Reg_K, the implied
  constant depending only on n and m.  This is the true order (upper bound below).
* **Numerical check** of steps (1)-(3) outside rank 2 over quadratic fields: only K = Q,
  n = 3, the cone of A_3 (`fibre_average.rational_check`, in the tests).  There is no engine
  for rank >= 3 over K != Q or rank 2 over cubic fields yet (plan H3), so the general
  statement rests on the proof alone.
* **PROVED** (the matching upper bound, any rank n >= 1, elementary).  With the notation of
  the rank-n statement, N_n(K) <= C(n, m) vol(GL_n(O) \ X~).
  *Proof.*  Work on the side of the forms.  For a positive form A and r > 0 let U(A) be the
  set of classes [B] with e^{-r} A_i <= s B_i <= e^r A_i for some s > 0 and all places i.
  The relation [B] in U(A) is symmetric and G-equivariant, and vol(U(A)) = v(r) in (0, inf)
  does not depend on A.
  (1) Local finiteness, uniform in K: U(A) contains at most M(n, m, r) perfect forms.
  Scale A to minimum 1 and let P' be perfect of minimum 1 with e^{-r} A <= s P' <= e^r A.
  Comparing minima, e^{-r} <= s <= e^r, so a minimal vector v of P' has
  Tr A[v] <= e^r s <= e^{2r}.  The set T of v != 0 in O^n with Tr A[v] <= e^{2r} has at most
  (1 + 2 e^r)^N elements, N = nm (balls of radius 1/2 in the Z-lattice (O^n, Tr A) of
  minimum 1), and a perfect form is determined by its minimal vectors, a subset of T.
  (2) Unfolding.  Let F be a fundamental domain.  The integral over F of the number of
  perfect forms in U(x) equals the sum over the classes [P] of v(r)/|Aut(P)/{+-1}| (the
  stabiliser of the class of a form of minimum 1 is Aut(P)), and by (1) it is at most
  M vol(GL_n(O) \ X~).
  (3) |Aut(P)| is bounded in terms of N: an automorphism permutes the minimal vectors,
  which span K^n and number at most 3^N, so |Aut(P)| <= 3^(Nn).  []
  So the upper bound is a statement of local finiteness: no ball of fixed size contains
  more than boundedly many perfect forms, however deep in a cusp.  The constant
  (2^((1 + 2 e^r)^N) 3^(Nn) / (2 v(r))) is far from the truth and was not optimised.  For
  n = 1 it gives n_K <= C(m) Reg_K, in agreement with the unary census (mu/Reg <= 0.95 for
  cubic fields) and the upper half of the regulator sandwich.
* **PROVED** (order of magnitude; citations as above).  For n >= 2 and K totally real of
  degree m:  c(n, m) vol <= N_n(K) <= C(n, m) vol, vol = vol(GL_n(O_K) \ X~), which is
  D^((n^2-1)/2) Reg_K zeta_K(2) ... zeta_K(n) up to constants (Prasad's formula, above).  In
  particular the rank-2 volume law of section 3 holds:
  zeta_K(-1) Reg_K / 250 <= n_2(K) <= C zeta_K(-1) Reg_K for every real quadratic field,
  with an absolute C that has not been computed (the census has n_2/(zeta_K(-1) Reg_K)
  between 13.7 (D = 12) and 125 (D = 5), and between 30.2 and 35.7 for D > 200).  The ratio
  n_2(K)/(zeta_K(-1) Reg_K) has a limit (CONJECTURE, with a proof sketched below,
  "equidistribution"); the limit would be 35.5 +- 0.2 (numerical).
* **Data** (same file; volumes to about 2%).  Cone volumes over the whole census: median
  1.65, 99% quantile 19.3, maximum 69.3 (d = 83, a cone with 12 cusps and 12 minimal vectors,
  i.e. of D_4 type); 72% of the cones are simplicial with 6 distinct cusps (mean volume
  1.83).  The largest volume per field grows slowly (11 for D = 5, 44 to 69 for D > 300), and
  the smallest tends to 0 (0.0045 for d = 94).  The largest sampled fibre stays between 6 and
  10 for the fields with Reg > 5, well below L_K (8.3 against 12.1 for d = 94, where
  4 Reg = 61).  In the census single fibres reach 4 Reg in the fields with eps of size
  sqrt D, where 4 Reg is about 2 log D (numerical).  **CONJECTURE**: fibres, and single cone
  volumes, are not bounded by an absolute constant; the mean is (PROVED above).
* **PROVED** (unary analogue, classical: Shintani's method on the Voronoi fan).  For a
  totally real field of degree m the cones C_alpha = cone{x^2} of the perfect unary forms
  modulo E^2 are a fundamental domain for E^2 in the totally positive orthant.  Hence
  sum over the classes of #{beta in O, beta in C*_alpha, N(beta) = n} = [E_+ : E^2] times the
  number of integral ideals of norm n in the trivial narrow class (C* the half-open cones
  of `analysis/shintani_check.py`), and, comparing residues at s = 1,
  sum over the classes of vol{x in C_alpha : prod x_i <= 1} = 2^(m-1) Reg.  The second
  identity is the covolume statement behind the regulator sandwich (manuscript, section on
  the sandwich); the first is an arithmetic check of the fan.
* **CERTIFIED relative to PARI's bnfinit** (`analysis/shintani_check.py 100 ...`, exact
  membership tests).  The coefficients a(n), n <= 100, agree with bnfisintnorm and the signs
  of units in 37 fields (28 of the first 60 cubic fields and 8 quadratic fields, among them
  narrow class number 2 (D = 229, 257, 697, ...), h = 2 (D = 1957), h = 3 (Q(sqrt 79),
  Q(sqrt 229))), and with the coefficients of zeta_K (dirzetak) in the 19 of them with
  narrow class number 1.  For D = 49: a(2), a(3), a(7), a(13) = 0, 0, 1, 3.  The other 32
  fields tried were skipped because the search box of a thin cone was too large; they are
  not counted as passed.
* **PROVED** (tail of the cone weights; corollary supplied by the user, checked here).  Write
  w_P = vol(C_P)/|Aut(P)/{+-1}| and V = sum of the w_P (K real quadratic).  For every B >= 0,
      (1/V) sum over the classes of (w_P - B)_+  <=  2 pi^2 e^(-2B/A),   A = 676 pi^2.
  *Proof.*  In the proof of n_2(K) >= zeta_K(-1) Reg_K/250, for every theta <= sqrt 2 the good
  part of C_P has volume <= 676 pi^2 log kappa <= A log(2 sqrt(2)/theta), and the bad set
  has volume <= (pi^2/4) theta^2 V in the quotient.  With theta = 2 sqrt(2) e^(-B/A) the good
  part of each cone is <= B, so (w_P - B)_+ is at most the weighted bad part of C_P; sum over
  the classes.  (For B < A log 2 the right side exceeds 1 and there is nothing to prove.)  []
  So cones much larger than A carry an exponentially small share of the mass, uniformly in
  K: cones of volume of the order of the regulator exist but cannot dominate the mean.
  Since V/n_2 <= 2000 pi^2 (lower bound) the same holds per class,
  (1/n_2) sum (w_P - B)_+ <= 4000 pi^4 e^(-2B/A): the weights w_P of a uniformly chosen
  class are uniformly integrable over all K, with uniformly bounded exponential moments
  E[e^(s w)] for s < 2/A.
* **PROVED** (reduction of the ratio conjecture).  If, along a sequence of fields, the
  distribution of w_P for a uniformly chosen class converges weakly, then
  n_2(K)/(zeta_K(-1) Reg_K) = 8 pi^2/(mean of w_P) converges, to 8 pi^2 over the mean of the
  limit law, which is finite (uniform integrability) and positive (the means are
  >= 8 pi^2/C by the upper bound).  Weak convergence follows from the equidistribution
  statement below (proof sketched, CONJECTURE until written out), which also gives the limit
  of the ratio directly.
* **Data** (same Monte Carlo volumes; numerical).  The proved tail bound is far from the
  truth at the scale of the census: it is below 1 only for B > (A/2) log(2 pi^2), about
  9950, while the largest cone has volume 69.  Observed, for the 19 fields with D > 200:
  (1/V) sum (w_P - B)_+ is at most 0.216, 0.112, 0.029, 0.0016, 0 for B = 5, 10, 20, 40, 60;
  cones with w_P > 20 carry at most 13% of the mass and cones with w_P > 40 at most 1.4%.
* **Setting for the limit** (K real quadratic).  Let X_4 be the space of lattices of
  covolume 1 in R^4 = R^2 + R^2, m its invariant probability measure, T the 6-dimensional
  space of block forms P = P_1 + P_2 and, for a lattice L,
  R(L) = {P in T : P[x] >= 1 for all x in L \ 0}.  A point Q of the quotient
  GL_2(O_K) \ X~ gives a lattice L(Q) = g O_K^2 (Q = g^T g, rescaled to covolume 1), well
  defined up to O(2) x O(2); the perfect forms are the vertices of R(L(Q)), transported by
  g, and their cones are the cones of the block rank one forms of the minimal vectors.  Let
  mu_K be the image on X_4 of the normalised invariant measure of the quotient: it is the
  invariant probability measure of the closed orbit H L_K, L_K = O_K^2 rescaled,
  H = {(g_1, g_2) in GL_2(R)^2 : |det g_1 det g_2| = 1}.  Everything in this section
  (cones, weights, numbers of perfect forms in a ball) is a function of L(Q) alone.
* **CONJECTURE** (equidistribution; proof sketched here.  An independent referee pass,
  27 December 2026, found no fatal error and no serious gap, and listed the minor points
  collected under "Referee check" below; the statement stays a CONJECTURE until the proof is
  written out in full, rule 2.)  mu_K converges weakly to m as D_K -> infinity: the
  lattices of the binary forms over O_K become equidistributed among all lattices of R^4.
  *Proof.*  (i) *No escape of mass.*  By the mean value bound used for the lower bound,
  mu_K{L : min L < theta} <= (pi^2/4) theta^2 for all K, so every weak limit nu of the
  mu_K is a probability measure (Mahler).  (ii) *Decomposition.*  H' = SL_2(R)^2 is normal
  in H and mu_K is the average, over the compact group H/(H' Stab), of the invariant
  probability measures mu_{K,c} of the closed orbits H' c L_K = SL_2(R)^2/SL_2(O_K); each is
  ergodic for a unipotent one-parameter subgroup (Moore; SL_2(O_K) is irreducible).  The
  group A = {a_t = (e^t, e^t, e^-t, e^-t)} is in H, commutes with H' and permutes the
  mu_{K,c}.  Let Theta_K be the law of mu_{K,c} for c uniform: an A-invariant probability
  measure on the compact space P(X_4 + infinity).  Take a limit Theta of the Theta_K, so
  nu = integral of mu dTheta(mu); by (i), Theta-almost every mu has no mass at infinity, and
  every mu in the support of Theta is a limit of measures mu_{K_i,c_i} with D_{K_i} ->
  infinity.  (iii) *Rigidity.*  By the theorem of Mozes--Shah (Ergodic Theory Dynam.
  Systems 15 (1995); used in the form of Gorodnik--Oh, arXiv:0803.1996, Theorem 6.2 and
  Corollary 6.4, read there; the original was not available) such a mu is the invariant
  measure of a closed orbit F x of a closed group F containing H', and
  supp mu_{K_i,c_i} is contained in supp(mu) z_i for large i, with z_i -> e.  As an
  H'-module sl_4 = h' + a + n^+ + n^-, with n^+ and n^- irreducible and isomorphic (blocks
  off the diagonal), so the Lie algebra of F is one of: h', h' + a; h' + n^+ or h' + n^-;
  sp(omega_1 + c omega_2) for some c != 0 (omega_i the area form of the i-th R^2); sl_4
  (h' + a + n^+- is not unimodular).  (iv) *Excluding the small groups.*  Lie F = h' or
  h' + a: the containment of supports forces z_i to normalise H' and the 6-dimensional
  orbit H' c_i L_{K_i} to be a translate of one closed H'-orbit in supp mu, so
  vol(SL_2(R)^2/SL_2(O_{K_i})) = 8 pi^2 zeta_{K_i}(-1) (a constant) would be constant:
  impossible.  For the two other families use that Theta is A-invariant and finite, so
  Theta-almost every mu is recurrent under a_t in both time directions (Poincare).
  Lie F = h' + n^+: F is defined over Q for the rational structure of the lattice x, so
  x meets R^2 + 0 (the fixed space of the unipotent radical) in a lattice, of the same area
  v for all points of supp mu; a_t multiplies v by e^(2t), so for t -> -infinity the
  lattices in supp(a_t mu) have a vector of length -> 0 and a_t mu leaves every compact
  set: not recurrent (same for n^-).  Lie F = sp(omega_1 + c omega_2): a_t mu is invariant
  under Sp(omega_1 + c e^(4t) omega_2) (up to the sign convention), and these groups
  converge to a group containing the unipotent group N^+ or N^-; a recurrent mu is then
  invariant under Sp(omega_1 + c omega_2) and N^+-, which generate SL_4(R), so mu = m.
  Hence Theta is the point mass at m and nu = m.  []
  Remark: the special lattices matter.  For two values of c per period the orbit
  H' c L_K lies in a closed orbit of Sp_4(R) of bounded volume (the form
  Tr(det(v, w)/sqrt D) is unimodular on O_K^2: the Hilbert modular surface as a Humbert
  surface in the Siegel threefold).  These orbits do not equidistribute in X_4; the average
  over the unit direction, of length about Reg_K, is what removes them.
* **PROVED** (almost every lattice is generic; the classification of perfect quaternary
  forms is cited [REF?: Korkine--Zolotareff 1877, forms A_4 and D_4]).  For m-almost every
  L every vertex of R(L) is simple: exactly 6 pairs of minimal vectors, with independent
  block rank one forms.  *Proof.*  If a vertex P of R(L), L = h Z^4, had 7 pairs of minimal
  vectors h n_j, the n_j would be minimal vectors of the positive form h^T P h on Z^4,
  hence of a perfect quaternary form (a vertex of the face of the Ryshkov polyhedron), so
  the 7 matrices n_j n_j^T are linearly independent (checked by machine: every 7 of the 12
  minimal vectors of D_4 have independent squares, the smallest relation has 8 terms; the
  10 of A_4 are independent).  For fixed n_1..n_7 the set of h for which some block form
  takes the value 1 at all h n_j is the image of a manifold of dimension
  8 + (16 - 7) - 2 = 15 < 16 (block group, matrices g with |g n_j| = 1, quotient by
  O(2) x O(2)), hence a null set; there are countably many 7-tuples.  []
  Consequences: at such an L, if no vertex lies on the boundary of the ball considered
  (true for all but countably many radii), the number N_r(L) of vertices P of R(L) with
  e^-r I <= s P <= e^r I for some s, and the volumes of their cones, are continuous in L
  (a limit of vertices with 6 active constraints is a vertex, since a non-vertex with 6
  minimal vectors would force a vertex with 7; the cone of 6 independent rays has bounded
  fibres, of length <= (1/2) log(max/min) of the ratios det(x_1^i, x_1^j)^2/det(x_2^i,
  x_2^j)^2, and projects into two ideal hexagons, so its volume is finite and varies
  continuously).  The lattices with a block automorphism other than +-1 fixing a positive
  block form form a closed null set.  N_r <= 2^((1 + 2 e^r)^4) on all of X_4 (the proof of
  the upper bound uses nothing about K).
* **CONJECTURE** (limit of the ratio and of the cone-weight distribution; follows from the
  equidistribution statement and the genericity lemma above by the argument given here).  Let rho = E_m[N_r]/v(r) (independent of r; the intensity of vertices of
  R(L) for a random lattice).  Then, as D_K -> infinity,
      n_2(K) / (8 pi^2 zeta_K(-1) Reg_K)  ->  rho,
  the proportion of classes with Aut(P) != +-1 and the proportion of classes with more than
  6 pairs of minimal vectors tend to 0, and the distribution of w_P for a uniformly chosen
  class converges weakly to a probability law F on (0, infinity) with mean 1/rho: F is the
  law of the volume of the cone of a typical vertex of R(L), L random.  Equivalently, for
  Q random in the quotient the weight of the cone containing Q converges in law to
  W(L) = volume of the cone of the vertex of R(L) minimising tr P, L random (the
  size-biased form of F), and rho = E_m[1/W].
  *Proof.*  Unfolding as in the upper bound, for f bounded continuous on (0, infinity),
  sum over classes of f(vol C_P)/|Aut(P)/+-1| = (V_K/v(r)) integral of
  (sum over the vertices P of R(L) in the r-ball of f(vol C(L, P))) d mu_K(L); the
  integrand is bounded and continuous m-almost everywhere, so the integral converges to
  its m-integral.  f = 1 gives the weighted count; the classes with a non-trivial
  automorphism or a non-simple vertex are counted by an integrand supported in a closed
  m-null set, bounded by N_r, so their number is o(V_K).  []
  The limit does not depend on the tail bound above, which now gives in addition the
  convergence of all moments of w_P and of E[e^(s w)], s < 2/A.
* **Numerical** (analysis/haar_cones.py, data/derived/haar_cones.jsonl.xz; floating point,
  not a certificate).  60,000 random lattices (Hecke points of level p = 1000003, rotated),
  for each the vertex P(L) by linear programming and W(L) by Monte Carlo (20,000 points,
  median relative error 5%).  59,999 vertices have exactly 6 pairs of minimal vectors and
  the identity in their cone.  Result: rho = E[1/W] = 0.4515 +- 0.0021, i.e.
      lim n_2(K)/(zeta_K(-1) Reg_K) = 8 pi^2 rho = 35.65 +- 0.17   (statistical error only),
  **corrected** (referee check): each W carries a Monte Carlo error of about 5%, and the mean
  of 1/W is biased upward by about E[se^2/W^3] = 0.00175 (Jensen); batch means give a
  standard error of 0.0025 (the lower tail P(W < e) ~ e^2.4 makes Var(1/W) barely finite).
  Corrected value: rho = 0.4497 +- 0.0025, 8 pi^2 rho = 35.5 +- 0.2.
  Census: n_2/(8 pi^2 zeta Reg) is 0.40 to 0.45 for 300 < D <= 380, rising.  Quantiles
  10/25/50/75/90/99% of w_P: predicted (F) 0.493, 0.912, 1.579, 2.646, 4.137, 13.5;
  census classes with 250 < D <= 400 (82,921 cones): 0.526, 0.905, 1.604, 2.680, 4.278,
  16.0 (100 < D <= 250: 0.551, 0.911, 1.610, 2.706, 4.391, 17.3): the bulk agrees to 2%,
  the upper tail is still heavier and decreasing.  Mean of w_P: predicted 2.215, census
  2.348 (2.416).  Share of classes with exactly 6 pairs of minimal vectors: 0.81, 0.89,
  0.91, 0.92, 0.945 for D in (0, 60], (60, 150], (150, 250], (250, 320], (320, 400]; with
  trivial automorphism group: 0.74, 0.89, 0.94, 0.95, 0.97 (predicted limit 1 for both).
  Short vectors (data/derived/fibre_average_deg2.jsonl.xz): P(min >= theta D^(1/2)-scaled)
  for theta = 0.27, 0.5, 0.7 is 0.841, 0.532, 0.251 for random lattices (20,000 lattices)
  and 0.848, 0.541, 0.249 for d = 94 (D = 376), 0.858, 0.565, 0.286 for d = 82.
* **Referee check** (27 December 2026; independent referee pass; to be built into the
  write-up).  Verified: the setting (Stab_H(L_K) = GL_2(O_K) is a lattice in H, mu_K is
  the Haar average of the mu_{K,c} over (R/Reg Z) x finite; each mu_{K,c} is ergodic for
  every unipotent one-parameter subgroup by irreducibility and Howe--Moore, which should be
  cited instead of "Moore"); Theta is A-invariant and every mu in supp Theta is a limit of
  mu_{K_i,c_i}; the list of intermediate Lie algebras (checked by machine: n^+ and n^- are
  absolutely irreducible and isomorphic as h'-modules, the other submodules are the graphs
  W_c, h' + W_c = sp(omega_1 + lambda omega_2) with c = -1/lambda, h' + a + W_c and
  h' + n^+ + n^- generate sl_4, h' + a + n^+ is not unimodular, nothing is missing); the
  exclusion of h' + n^+- and of the Sp family; the genericity lemma (every 7 of the 12
  minimal pairs of D_4 have independent squares, A_4's 10 are independent, the map
  g -> (|g n_j|^2) is a submersion); haar_cones.py (Hecke sampling, LP, LP-duality test,
  measure conventions; an independent simplex-integral computation of one cone gave
  1.0193 +- 0.0035 against 1.018 +- 0.0005).  Points to fix: (1) F contains H' by
  Gorodnik--Oh Thm 6.2(2) with generic points x z_i, z_i -> e; say so.  (2) theta bounds
  the squared length: mu_K{min |x|^2 <= theta} <= (pi^2/4) theta^2, and the mean value
  holds for every mu_{K,c}, so every mu in supp Theta has no mass at infinity (this alone
  excludes h' + n^+-; recurrence is needed only for the Sp family).  (3) h' + a is excluded
  directly by Mozes--Shah (no torus quotient); in the h' case the sentence should read: the
  orbit volumes would stay bounded, but vol(SL_2(R)^2/SL_2(O_K)) = 8 pi^2 zeta_K(-1)
  -> infinity.  (4) quantifiers: the conclusion uses Theta-almost every mu (recurrent and in
  the support), and every subsequence has the limit m.  (5) a Fubini step for the radius r.
  (6) cone-volume continuity also needs the block projections of the 6 minimal vectors to
  be non-zero and pairwise non-parallel (true off countably many proper subvarieties).
  (7) "closed null set" is wrong as stated; replace by: the integrand is locally 0 near
  m-almost every lattice (automorphisms of vertices in the r-ball are bounded and
  eventually constant).  (8) rho = E_m[1/W] needs uniform integrability of 1/W:
  E_{mu_K}[1/W; W < delta] <= #{classes with w_P < delta}/V_K, with limsup <= rho F((0, delta]).
  Also: Einsiedler--Margulis--Venkatesh's effective theorem assumes a trivial centraliser
  (their section 1.2(3)); here the centraliser of h' is a.
* **Effectiveness** (literature check, 27 December 2026).  Not applicable: Einsiedler--
  Margulis--Venkatesh (arXiv:0708.4040, Thm 1.3: trivial centraliser), Einsiedler--Margulis--
  Mohammadi--Venkatesh (arXiv:1503.05884, Thm 1.5: maximal subgroups), Aka--Einsiedler--Li--
  Mohammadi (arXiv:1607.08464, Thm 1.1: SL_k x SL_l in SL_(k+l), (k, l) = (2, 2) excluded
  because of the symplectic intermediate groups).  Applicable: A. Wieser, arXiv:2407.12760v2,
  Thm 1.2 (no centraliser assumption; error << D^-delta minht S_d(f), D a lower bound for
  the discriminants of the proper intermediate orbits, delta not explicit) [theorem read by
  the agent that checked effectiveness, not by a second reader].  Applied to each slice
  H' c L_K (the only intermediate Q-groups are Res SL_2 and Sp(Tr lambda det), lambda in
  K^x; minht is bounded by the mean value bound) and averaged over c, it should give the
  rate O(1/Reg_K + D^-delta') (CONJECTURE: two discriminant estimates are not done).
  HEURISTIC: the 1/Reg_K term is genuine (the Humbert slices lambda = +-1/sqrt D deviate from
  Haar over a window of width O(1) in the unit direction), so the ratio would be
  8 pi^2 rho + kappa_Sp/Reg_K + ..., and no rate better than 1/log D would hold for all
  fields; the 64 fields of the census cannot detect this term.
* **Scope** (rank n, degree m; agent analysis, 27 December 2026, proof sketches).  For
  n >= 3 the intermediate groups between SL_n(R)^m and SL_nm(R) are block groups and groups
  with unipotent radicals (no Sp or SO types); for n = 2 Sp-type blocks occur as well.  The
  Q-groups containing Res_K SL_n are the Res_{k/Q} SL_{n[K:k]} for subfields k of K (and Sp
  types for n = 2); no parabolic types (commutant argument).  **Correction**: for composite m
  a fixed subfield Q != k != K is excluded neither by orbit-volume growth nor by recurrence
  (A normalises Res_{k/Q} SL_{n[K:k]}(R), so the orbit of O_K^n stays in a fixed orbit of
  O_k-lattices).  CONJECTURE (proof sketch of the same standard as above): for n >= 2,
  mu_{K_i} -> Haar if D_{K_i} -> infinity and (H) every number field k != Q lies in only
  finitely many K_i; (H) is automatic for m prime.  The limit N_n(K)/vol -> rho_{n,m} needs
  in addition the genericity lemma, proved only for (n, m) = (2, 2).  The two-sided bound
  c vol <= N <= C vol needs no hypothesis.
* **Open after this.**  A closed formula for rho (it is the density of vertices of the
  Ryshkov polyhedron of a random lattice relative to the block forms; no formula is known
  to us); the full write-up of the equidistribution proof with the referee points; the two
  discriminant estimates for the rate; the genericity lemma for general (n, m); whether
  the equidistribution statement is in the literature in this form (not found; not searched
  systematically).
* **Literature** (search of 24 December 2026: web search and arXiv, statements read in the
  arXiv sources; MathSciNet and zbMATH were not available, so this is not exhaustive).  No
  source was found that states the two-sided bound N_n(K) comparable to
  vol(GL_n(O_K) \ X~), the lower bound n_2(K) >> zeta_K(-1) Reg_K, or the use of Siegel's
  mean value theorem for counting perfect forms.  What exists:
  - Lower bounds by volume: Scheckelhoff--Thalagoda--Yasaki, *Perfect forms over imaginary
    quadratic fields* (arXiv:2105.00593), Theorem 4.7: N_perf(F) >=
    |Delta|^(3/2) zeta_F(2)/(360 pi^2 Lambda(pi/3)), by dividing vol(GL_2(O_F) \ H^3) by the
    largest volume of a Voronoi polytope (an ideal polytope with at most 12 vertices).  This
    is the argument of the user-supplied note in the case with one place, where the cones
    have bounded volume; with several places the cones are unbounded in the unit directions,
    which is what the fibre bound and the mean value argument above deal with.
  - Upper bounds, general number fields: Soule (J. reine angew. Math. 517 (1999)),
    Bayer-Fluckiger--Emery--Houriet (arXiv:1406.5953; in the form of Houriet's thesis quoted
    by de la Torre Duran: e^(O(n^4 d^4 log n log d)) |D|^(O(n^4 d^3 log n))), and
    A. de la Torre Duran, *Perfect forms and torsion bounds in algebraic K-theory over
    totally real and CM fields* (arXiv:2611.06300, November 2026), Theorem 4.1 and Remark
    4.2: p_{F,n} <= e^(O(n^2 d (log n + log d))) |D_F|^beta with beta <= 4n(n+1), by van
    Woerden's volumetric method (arXiv:1901.04807).  The upper bound above has the sharp
    discriminant exponent ((n^2-1)/2, times Reg_K) but a constant C(n, m) that is not
    explicit in a useful way; theirs is explicit in n and d and covers CM fields.  The two
    are not comparable.
  - Complexity linear in the volume: Gelander's theorem, as used by Emery (arXiv:1504.01912,
    Theorem 3.2: a noncompact arithmetic quotient is homotopy equivalent to a simplicial
    complex with at most alpha vol simplices, constants not explicit), is the same principle
    as the upper bound above, for a different complex; it does not count perfect forms.
  - The covolume with the regulator: W. Huang, *Admissible decomposition and Bloch groups of
    CM fields* (arXiv:2507.05792), Theorem 13: vol(GL_2(O_F) \ X) =
    2^(1-r) r pi^r R_F |zeta_F^*(-1)| for a CM field with r complex places,
    X = (H^3)^r x R^(r-1), obtained from the Voronoi decomposition.  This is the CM analogue
    of the binary volume identity above (same mechanism: scalar units translate the
    logarithmic fibres), so the identity itself should not be presented as new in kind; the
    totally real case with H^2 factors was not found.
  - Unary forms: Porter--Mendelsohn (arXiv:2208.03304) bound the number of perfect unary
    forms by the discriminant and the regulator (compared with the census in section 8).
* Rank n over Q (context, nothing computed here).  The same argument gives
  vol(GL_n(Z) \ Sym_n^+(R)/R_{>0}) = sum vol(C_P)/|Aut(P)/{+-1}| over the perfect forms; for
  counting, Moshchevitin (arXiv:2607.04239, Theorem 1, verified in the source) proves the
  lower bound exp(n^2 log n/2 - O(n^2)) for the number of extreme forms by a construction,
  not by volumes.  F. Brown (arXiv:2309.12753) studies the integrals over single perfect
  cones [REF?: Theorem 1.5 and Remark 15.2 of the published version, not checked].
* Multiplicative normalisation (pav10/hermite-humbert): **open**.  There the two forms are
  scaled independently, the t-line disappears, and the expected scale is zeta_K(-1); but the
  additive cones are not indexed by the multiplicative perfect forms, so a mass formula
  needs a decomposition of the Hilbert modular surface attached to those forms.  Nothing is
  claimed.

## 11. Perfect forms over Q: the mass formula and the number p_n

Setting.  P_n = positive definite real n-ary forms, N = n(n+1)/2, p_n = number of
GL_n(Z)-classes of perfect forms.  For a cone C in P_n let mu(C) = Lebesgue measure
(coordinates q_ij, i <= j) of {Q in C : det Q <= 1}.  mu is invariant under GL_n(R)
(Q -> g Q g^T multiplies Lebesgue measure by |det g|^(n+1) and det by (det g)^2; rescaling
by |det g|^(-2/n) restores det <= 1 and divides by |det g|^(n+1)).  V_n = mu(a fundamental
domain of GL_n(Z)/{+-1}) = (2/(n+1)) prod_{k=2}^n zeta(k) Gamma(k/2) pi^(-k/2)
(Minkowski--Siegel [REF?: Siegel, Trans. AMS 1936, not read]; checked: quadrature of the
reduced domain for n = 2 gives pi/9 to 1e-12, and the mass formula below for n <= 6).
log V_n = (1/4) n^2 log n - ((3/2 + log 2 pi)/4) n^2 - (1/4) n log n + O(n) (Stirling).
Work of 27--28 December 2026: a literature check, four analyses and an independent referee
pass, checked here; scripts analysis/q_bounds.py and analysis/q_cones/, data
data/derived/q_cone_volumes/.

* **PROVED** (mass formula over Q, given the value of V_n).
      sum over P mod GL_n(Z) of mu(C_P)/|Aut(P)/{+-1}| = V_n,
  C_P = cone{v v^T : v in Min P}.  *Proof.*  The Voronoi cones of the perfect forms tile
  P_n (Voronoi), GL_n(Z)/{+-1} permutes them with stabiliser Aut(P)/{+-1}, and mu is
  invariant.  []  Exact values: mu(C_{A_2}) = 2 pi/3 = 6 V_2 (exact integration), and the
  formula gives mu(C_{A_3}) = 24 V_3 = zeta(3) (Monte Carlo 1.20243(31); C_{A_3} is the cone
  of Laplacians of K_4 and mu(C_{A_3}) = (1/6) of the integral of the Kirchhoff polynomial
  of K_4 to the power -2 over the simplex, compare the Feynman period 6 zeta(3) of K_4:
  Schnetz, arXiv:0801.2856, Example 2.3 (eq. (2.12), the Kirchhoff polynomial of K_4) and
  Example 2.8 (P_3 = 6 zeta(3)), read by the literature agent on 28 December 2026; with
  |det W| = 1 this gives mu(C_{A_3}) = zeta(3) independently of the mass formula).  Not found
  stated in the literature (searches of 27 and 28 December 2026).  Nearest: F. Brown,
  arXiv:2309.12753, Theorem 1.5 (integrals of canonical forms over perfect cones are finite),
  section 15 (the form eta_g = iota_E(det M^(-(g+1)/2) dM), so mu(C) = (1/N) times the integral
  of eta_n over C) and Remark 15.2 (the integral over a fundamental domain is a rational
  multiple of zeta(3) zeta(5) ... zeta(2g-1)); Brown does not state the sum over classes or
  use cone volumes to count forms.  Also van Woerden's and Moshchevitin's one-sided Euclidean
  inequality and the Euler characteristic identity of Elbaz-Vincent--Gangl--Soule,
  arXiv:1001.0789, section 4.5.
* **Numerical** (analysis/q_cones/; forms found by LP on random lattices and classified by
  qfisom, recovering p_4, p_5, p_6 = 2, 3, 7; placing triangulations; exact radial
  integration and importance sampling; 2e7 samples per form in 20 replicates).
  sum mu(C_P)/|Aut(P)/{+-1}| divided by V_n: 1.00005(12), 1.00031(26), 0.99976(31),
  1.00035(28), 1.00079(43) for n = 2, ..., 6 (z = 0.5, 1.2, -0.8, 1.3, 1.8; the weights have
  heavy tails for n = 5, 6, so the last error bars may be a little optimistic).  Share of
  V_n per form: n = 4: D_4 0.734, A_4 0.265; n = 5: D_5 0.976, A_5^3 0.013, A_5 0.012;
  n = 6: E_6 0.897, D_6 0.081, the form with 22 pairs of minimal vectors 0.011, E_6^* 0.007,
  the forms with 21 pairs 0.006 and 0.0007, A_6 0.00007.  Random lattices land in each cone
  with the predicted probability (|z| < 2), and V_n E[|Aut/{+-1}|/W] estimates
  p_4, p_5, p_6 as 2.004(3), 3.05(4), 6.8(5).  At small n the mass sits on one cone and
  says nothing about p_n: V_n divided by the largest weight is 1.36, 1.02, 1.12 for
  n = 4, 5, 6, and log p_n/(n^2 log n) is 0.07 for n = 8 and 0.12 for n = 9
  (p_9 = 2,237,251,040: Dutour Sikiric--van Woerden, arXiv:2508.20719, Theorem 1).
* **PROVED** (simplex formula and Jensen bound).  For x_1, ..., x_N in R^n with linearly
  independent x_i x_i^T, W the N x N matrix of their coordinates q_ij,
      mu(cone{x_i x_i^T}) = (|det W|/N!) E_u[det(sum u_i x_i x_i^T)^(-(n+1)/2)]
  (u uniform on the simplex), and since det^(-(n+1)/2) is convex,
      mu(cone{x_i x_i^T}) >= (N^N/N!) |det W| det(sum x_i x_i^T)^(-(n+1)/2).
  *Proof.*  Q = s u, dQ = |det W| s^(N-1) ds du, integrate s up to det(sum u_i x_i x_i^T)^(-1/n)
  and use N/n = (n+1)/2; Jensen at the barycentre.  []  The Jensen bound is tight up to
  e^(O(n)) in the examples: log mu(C_{A_n}) - log(Jensen) = 0.88, 1.55, 2.18, 2.79, 3.41,
  4.01 for n = 2, ..., 7 (numerical).
* **PROVED** (upper bound).  For every perfect form P with min P = 1,
      mu(C_P) >= (n^N/N!) |det W| gamma(P)^(-N) >= 1/N!,      gamma(P) = (det P)^(-1/n),
  and therefore
      p_n <= 3^(n^2) N! V_n,      log p_n <= (5/4) n^2 log n - 0.58 n^2 + o(n^2).
  *Proof.*  Take N minimal vectors x_i of P with independent squares (perfection) and
  A = sum x_i x_i^T.  Then tr(PA) = N, so det(P) det(A) <= (N/n)^n (AM-GM for the
  eigenvalues of P^(1/2) A P^(1/2)), and the Jensen bound gives
  mu(C_P) >= (N^N/N!) |det W| (N/n)^(-N) det(P)^((n+1)/2) = (n^N/N!) |det W| gamma(P)^(-N).
  W is an integral non-singular matrix, so |det W| >= 1; gamma(P) <= gamma_n <= 4 omega_n^(-2/n)
  (balls of radius 1/2 around the lattice points are disjoint) <= n for all n (checked for
  n < 5000; asymptotically 2n/(pi e)).  So mu(C_P) >= 1/N!.  The mass formula gives
  p_n <= N! max |Aut(P)/{+-1}| V_n, and a finite subgroup of GL_n(Z) embeds in GL_n(F_3)
  (the kernel of reduction mod 3 is torsion-free), so |Aut(P)| < 3^(n^2).  The asymptotics
  are those of log N! + log V_n (analysis/q_bounds.py).  []
  Comparison: van Woerden's bound (arXiv:1901.04807, Theorem 3.1) has leading constant 5/2
  (from its exact formula: +1 from the simplex factor, +2 from bounding the norms of the
  vertices after reduction, -1/2 from the slice volume); our bound replaces the norm bound
  by the invariance of mu.  Numerically log10 of the bounds at n = 8: ours 64.8, van
  Woerden's 135.2 (p_8 = 10916).  Moshchevitin (arXiv:2610.07375, eq. (6), (9), read by the
  literature agent only) quotes 5/2 as the best known upper constant.  No prior statement
  of a constant below 5/2 was found.
* **PROVED** (lower bound; given V_n and Siegel's mean value theorem, Gargava--Serban--
  Viazovska arXiv:2308.15275 Theorem 4 with K = Q).
      p_n >= V_n N!/(2 (4n)^N Gamma_n((n+1)/2)),      Gamma_n(s) = pi^(n(n-1)/4) prod_{j<n} Gamma(s - j/2),
  so log p_n >= (1/2) n^2 log n - 2.1121 n^2 + O(n) (the n log n terms cancel; the bound
  exceeds 1 from n = 70 on).  *Proof.*  (i) For Q in C_P (min P = 1) and S = Q^-1 with
  minimum m(S) and h(S) = m(S)/(det S)^(1/n): write Q = sum lambda_v v v^T over v in Min P;
  then n = tr(SQ) = sum lambda_v S[v] >= m(S) tr(PQ), so tr(PQ) <= n/m(S); with
  det P >= gamma_n^-n the AM/GM ratio of the eigenvalues of PQ is <= gamma_n/h(S); also
  h(P) = (det P)^(-1/n) >= h(S) (GM <= AM).  (ii) Siegel: for a Haar-random lattice of
  covolume 1 the expected number of non-zero vectors of squared length < omega_n^(-2/n) is
  1, so h(S) >= omega_n^(-2/n) on a set G of at least half of the quotient (vectors come in
  pairs; S = Q^-1 is Haar-distributed when Q is).  On G the AM/GM ratio is <= 4, by
  gamma_n <= 4 omega_n^(-2/n).  (iii) By invariance mu(C_P cap G) <= mu{Q : AM/GM(eig Q) <= 4}
  <= Lebesgue{Q >= 0 : tr Q <= 4n} = (4n)^N Gamma_n((n+1)/2)/N!, using
  integral of e^(-tr Q) dQ = Gamma_n((n+1)/2) = N! vol{tr Q <= 1}.  (iv) Summing over the
  classes, V_n/2 <= sum mu(C_P cap G)/|Aut(P)/{+-1}| <= #{P : C_P meets G} (4n)^N Gamma_n/N!.  []
  Comparison: Moshchevitin (arXiv:2607.04239, Theorem 1) proves E_n >= exp((1/2) n^2 log n -
  O(n^2)) for extreme forms (a stronger kind of form), with constant -(1/2) log(25 pi e) =
  -2.68 in the O(n^2) (reading of the literature agent).  Extreme forms are perfect, so the
  exponent 1/2 for p_n is his; the bound here gives it by a different proof with a better
  n^2 constant (-1.77 or -1.70 with the Blichfeldt
  or Kabatiansky--Levenshtein bound on gamma_n [REF?: not read]).  The forms it counts are
  dense: h(P) >= omega_n^(-2/n), about n/(2 pi e).  The method cannot give more than
  (1/2) n^2 log n: V_n/mu{AM/GM <= C} = e^((1/2 + o(1)) n^2 log n) for every fixed C (a set of
  forms of bounded shape has mu-volume e^(-(1/4) n^2 log n + O(n^2)), because mu is Lebesgue
  measure in N, about n^2/2, coordinates).
* **PROVED** (where the mass sits).  The cones of the forms with h(P) <= s carry at most
  (1/2) omega_n s^(n/2) V_n of the mass: by (i) above they lie in {Q : h(Q^-1) <= s}, whose
  share is at most (1/2) omega_n s^(n/2) by Siegel.  So almost all the mass sits on forms
  with h(P) >= (1 - o(1)) n/(2 pi e).
* **PROVED** (Moshchevitin's forms and the A_n cone).  Moshchevitin's forms are Gram
  matrices of superlattices of A_n with the same minimal vectors (reading of two agents of
  arXiv:2607.04239); so each of their cones is a GL_n(R)-image of C_{A_n} and has
  mu = mu(C_{A_n}).  The Jensen bound gives mu(C_{A_n}) >= e^(-(1/2) n^2 log n + O(n^2)), and
  the mass formula with his count gives mu(C_{A_n}) <= e^(-(1/4) n^2 log n + O(n^2)).
  Consequently at most e^((3/4) n^2 log n + O(n^2)) classes have the minimal vectors of a
  superlattice of A_n with the same minimal vectors.  Moshchevitin's index
  p = (n/(25 pi e))^(n/2 + o(n)) gives his forms the Hermite invariant
  2 p^(2/n)/(n+1)^(1/n) = (4/25 + o(1)) omega_n^(-2/n), so by the previous item they carry at
  most (1/2)(2/5 + o(1))^n of the mass (given that reading of his construction).
  Also #{P : gamma(P) <= n^beta} <= e^((1/4 + (1 + beta)/2 + o(1)) n^2 log n) (from the bound
  mu(C_P) >= (n^N/N!) gamma(P)^(-N)).
* **Summary.**  log p_n/(n^2 log n) has liminf >= 1/2 and limsup <= 5/4 (both PROVED, given
  V_n; before: [1/2, 5/2]).  The two bounds come from the two sides of the same identity:
  the lower bound from an upper bound on the good part of every cone, the upper bound from
  a lower bound on every cone.  The obstruction to going further is the size of the
  smallest cones: the route through min mu(C_P) gives at best 1/4 + c', where
  mu(C_P) >= e^(-c' n^2 log n) for all P; c' >= 1/4 because of the A_n cones (so at best
  1/2), and c' >= 1/2 (so at best 3/4) if mu(C_{A_n}) = e^(-(1/2) n^2 log n + O(n^2)).
  HEURISTIC (two agents, independently): if no cone is much smaller than C_{A_n} and
  mu(C_{A_n}) = e^(-(1/2) n^2 log n + O(n^2)) (suggested by Monte Carlo for n <= 12), then
  log p_n ~ (3/4) n^2 log n.  CONJECTURE (weak, from random simplices for n = 3, 4): among
  cones spanned by N rank one integral forms the A_n simplex has the largest mu.

## 12. Unary forms: the limit of n_K / Reg_K

Analysis of 27--28 December 2026 (agent report, checked here on the census).  For perfect
unary forms the "lattice" is O_K in R^m with the diagonal torus as block group, so the
relevant orbits are periodic torus orbits in SL_m(R)/SL_m(Z); the mass identity is the
residue identity of section 10 (sum over the cones modulo units of vol{q in C : prod q_i <= 1}
= 2^(m-1) Reg_K, checked to 6 digits on 7 cubic fields).

* **CONJECTURE** (proof sketch, agent; equidistribution of packets).  Let n(a) be the number
  of perfect unary forms on the ideal class a (n(O_K) = n_K) and kappa_m = 2^(m-1) E[1/V],
  V the weight of the cone containing (1, ..., 1) for a Haar-random lattice of R^m.  Then
  (1/h_K) sum over a in Cl(K) of n(a)/Reg_K -> kappa_m as D_K -> infinity, for m = 2 (Duke's
  theorem; effective) and m = 3 (Einsiedler--Lindenstrauss--Michel--Venkatesh, Annals 2011,
  Thm 1.4, no extra condition for maximal orders of totally real cubic fields; ineffective)
  [theorem statements read by the agent, not by a second reader].  In particular
  n_K/Reg_K -> kappa_m along fields with h_K = 1.  For single orbits: m = 2 with
  Reg_K >= D^(1/2 - eta) (Harcos--Michel as quoted in ELMV's Duke paper, section 1.6,
  [REF?]); m = 3: liminf n_K/Reg_K >= c rho kappa_3 when Reg_K >= D^rho (ELMV, Duke paper,
  Cor. 1.7), full convergence being their Conjecture 1.11.  It fails without such
  conditions: families with n_K = 1 have Reg_K of order log D, so n_K/Reg_K -> 0.
* **Numerical** (random lattices).  kappa_2 = 0.6672 +- 0.0020 (70,810 lattices),
  kappa_3 = 0.957 +- 0.009 (20,000 lattices, all vertices simple).  (6 log 3/pi^2 = 0.6679
  is close to kappa_2; no reason is known, and the closed formula tried does not hold field
  by field.)
* **Census** (certified records, data/census/deg2_D1e5.jsonl.xz and deg3_D1e5.jsonl.xz,
  maximal orders; recomputed for this section).  Mean of n_K/Reg_K over the fields with
  h_K = 1: quadratic 0.6772 +- 0.0030 (D <= 1e4, 1282 fields), 0.6697 +- 0.0013
  (1e4 < D <= 3e4, 2123), 0.6681 +- 0.0005 (3e4 < D <= 1e5, 6674): converged to kappa_2.
  Cubic: 1.194 +- 0.010 (D <= 2e4, 766), 1.091 +- 0.005 (2e4 < D <= 5e4, 1257),
  1.072 +- 0.003 (5e4 < D <= 9e4, 1727), 1.058 +- 0.006 (9e4 < D <= 1e5, 442): decreasing,
  still about 10% above kappa_3 (the excess shrinks roughly like D^-0.3, agent's fit).
  Within h_K = 1 the cubic ratio increases with Reg_K/sqrt D (correlation 0.54), which ELMV
  implies must die out.  Cubic cone weights (6084 cones, 77 fields with h_K = 1 and all
  forms simplicial): the lower half of the distribution agrees with the random-lattice law
  to 1%, the upper tail is lighter (99% quantile 15.0 against 19.6), which accounts for the
  excess (in the binary case the census tail was heavier).  Over all fields the means are
  lower (quadratic 0.61, cubic 1.03 to 1.17) and the minima 0.17 to 0.26.
* **Open.**  The limit kappa_3 against the census at larger D; single-orbit statements;
  m >= 4 (needs subconvexity for m prime; subfields obstruct for m composite); closed
  formulas for kappa_m.

## 13. Perfect forms over Q: lattice volumes of the cones and the gap 1/2 <= c <= 5/4

Question (28 December 2026): close the gap 1/2 <= c <= 5/4 of section 11, where
log p_n ~ c n^2 log n.  Answer: the gap is not closed.  It is reduced to one invariant of the
minimal vectors (the lattice volume nu, or kappa = nu/h^N below), whose total over all classes
is now known up to a factor 2*4^N.  The value c = 3/4 holds exactly when kappa is
e^(o(n^2 log n)) on the relevant forms, and the data for n <= 16 are consistent with that
but do not decide it.  Work: four analyses (referee, numerics, theory, literature), checked
here; script analysis/q_volume_mass.py, experiment code analysis/q_gap/, records
data/derived/q_gap/.  Notation as in section 11; normalise det P = 1, so min P = h = h(P)
<= gamma_n <= 4 n d_n with d_n = omega_n^(-2/n)/n -> 1/(2 pi e).

* **Definition.**  Pi_P = conv(0, v v^T : v in Min P), a lattice polytope for the lattice Z^N
  of integral symmetric matrices in the coordinates q_ij, i <= j (not the symmetric-tensor
  lattice, which has index 2^n).  nu(P) = N! vol Pi_P, the sum of |det W| over the simplices of
  any triangulation of C_P by its rays.  It is a positive integer and a class invariant
  (X -> g X g^T preserves Z^N and has determinant +-1).  Since P[v] = h on Min P,
  Pi_P = C_P cap {tr PQ <= h}.  kappa(P) = nu(P)/h^N depends only on the real configuration
  P^(1/2) Min P / sqrt(h), and is unchanged when P is replaced by a superlattice with the same
  minimal vectors (nu and h^N both scale by the index to the power n + 1).
* **PROVED** (exact formula).  Let lambda(Q) = min of tr(AQ) over the Ryshkov polyhedron
  {A : A[x] >= 1 for all x in Z^n \ 0}.  On C_P, lambda(Q) = tr(PQ)/h (C_P is the normal cone of
  the polyhedron at its vertex P/h, Voronoi), so nu(P) = integral over C_P of e^(-lambda), and
      sum over P mod GL_n(Z) of nu(P)/|Aut(P)/{+-1}| = integral over P_n/GL_n(Z) of e^(-lambda(Q)) dQ.
* **PROVED** (Lemma A: every cone).  mu(C_P) >= (n/h)^N nu(P)/N!.  *Proof.*  det P = 1 and AM-GM
  give {Q >= 0 : tr PQ <= n} inside {det Q <= 1}, so mu(C_P) >= vol(C_P cap {tr PQ <= n})
  = (n/h)^N vol Pi_P.  []  (This is the upper-bound lemma of section 11 with |det W| replaced by
  nu >= |det W|, without the Jensen step.)  Numerically it is within e^(0.15 N) to e^(0.30 N) of
  mu for all forms with n <= 6.
* **PROVED** (Lemma B: good part of every cone).  For G_d = {Q : h(Q^-1) >= d n} (invariant
  under GL_n(Z) and scaling), mu(C_P cap G_d) <= d^(-N) nu(P)/N!.  *Proof.*  For Q in C_P,
  tr(PQ)/h = lambda(Q) <= tr(Q^-1 Q)/m(Q^-1) = n/m(Q^-1).  For Q in G_d with det Q <= 1,
  m(Q^-1) >= d n, so tr PQ <= h/d and Q lies in (1/d) Pi_P.  []
* **PROVED** (theorem: mass formula for lattice volumes; given V_n and Siegel's mean value
  theorem as in section 11).
      (1/2) d_n^N <= sum_{[P]} nu(P)/|Aut(P)/{+-1}| / (N! V_n) <= (4 d_n)^N,
  so log of the sum = (5/4) n^2 log n - 3.1000 n^2 + theta n^2 + (5/4) n log n + O(n) with
  theta in [0, log 2].  *Proof.*  Upper: sum Lemma A with the mass formula and h <= 4 n d_n.
  Lower: Lemma B with d = d_n; G_{d_n} carries at least V_n/2 (section 11, lower bound, steps
  (i)-(ii)).  Equivalently: n det(Q)^(1/n)/gamma_n <= lambda(Q) everywhere and
  lambda(Q) <= det(Q)^(1/n)/d_n on G_{d_n}, in the exact formula.  []  The n^2 coefficient
  -3.1000 = -[(1 + log 2)/2 + (3/2 + log 2 pi)/4 + (1/2) log(2 pi e)] (numerically -3.0997,
  -3.1004, -3.1000 at n = 30, 300, 10^4).  Check on the exact nu of all forms with n <= 6
  (analysis/q_volume_mass.py): the sum divided by N! V_n is 8.0e-2, 1.2e-3, 2.3e-6, 5.0e-10,
  1.1e-14 for n = 2, ..., 6, inside the bounds, dominated by D_4 (77%), D_5 (98%), E_6 (92%).
* **PROVED** (reduction).  Let k+ = max of log kappa(P)/(n^2 log n) over the forms whose cone
  meets G_{d_n}, and k- = min over all perfect forms.  Then
      p_n >= (1/2) d_n^N N! V_n / max nu,       p_n <= 3^(n^2) N! V_n / min (n^N kappa),
  so in the limit c lies in [3/4 - k+, 3/4 - k-].  Unconditionally kappa >= h^(-N) (nu >= 1) and
  kappa <= Gamma_n((n+1)/2) (Pi_P lies in the PSD slice {tr PQ <= h}), so k- >= -1/2 and
  k+ <= 1/4, which gives back [1/2, 5/4].  Both values are attained by some forms: A_n has
  nu = 1 (kappa = h^(-N), but h is about 2, so its log kappa is only O(n^2)); Moshchevitin's
  superlattices of A_n (reading of section 11) have the configuration of A_n, so
  nu = p^(n+1) = e^((1/2 + o(1)) n^2 log n).  *Proof.*  Lemmas A and B with the mass formula, as
  in section 11; |Aut| < 3^(n^2).  []  Consequently c = 3/4 if and only if (along the limit)
  kappa = e^(o(n^2 log n)) for all forms and for the forms carrying the mass.
* **PROVED** (Lemma E: Urysohn bound).  With s = |Min P|/2,
  nu(P) <= N! 2^(-(N-n)/2) vol(B^N) (h sqrt(2 log(s+1))/E|g|)^N = (h sqrt(2 pi log(s+1)/e))^N
  e^(O(n)), g a standard Gaussian vector in R^N.  *Proof.*  X -> P^(1/2) X P^(1/2) has
  determinant 1 on Sym and sends v v^T to a matrix of Frobenius norm h; Lebesgue measure in
  q_ij is 2^(-(N-n)/2) times Frobenius measure; Urysohn's inequality (vol K <= vol B times
  (mean half-width)^N; Szarek, arXiv:quant-ph/0310061, Appendix A, and Aubrun--Szarek,
  arXiv:quant-ph/0503221, section 2.1, with the Gaussian form, read by the literature agent);
  E max of s + 1 centred Gaussians of variance <= h^2 is <= h sqrt(2 log(s+1)).  []  For one
  simplex Hadamard's inequality gives |det W| <= 2^(-(N-n)/2) h^N.  So if the forms carrying
  a share e^(-o(n^2 log n)) of mu(G_{d_n}) have s <= exp(n^beta), then c >= 3/4 - beta/4; in
  particular c >= 3/4 if they have polynomially many minimal vectors, or if their cones can
  be triangulated by e^(o(n^2 log n)) simplices.  Lemma E beats the PSD-slice cap only when
  log(s+1) < 0.15 n, so with s < 2^n it gives nothing unconditionally.
* **PROVED** (limits of these tools).
  (a) Lemmas A, B, the slice cap, the theorem and Siegel are all consistent with c = 1/2 (in
  principle the mass could sit on e^((1/2) n^2 log n) classes with kappa near Gamma_n), so
  c > 1/2 needs information on the forms carrying the mass, for instance their number of
  minimal vectors (by Lemma E, kappa near Gamma_n forces s >= exp(n^(1-o(1)))).
  (b) The 60-degree condition on minimal vectors does not help: for large n there are codes
  U in S^(n-1) with |<u,w>| <= 1/2 and |U| = e^(n/20) whose rank one hull satisfies
  N! vol conv(0, u u^T) >= 400^(-(N-1)) Gamma_n((n+1)/2) (random code, an anticoncentration
  bound P(g^T B g >= 0) >= 1/60 and a net argument; theory agent, proof in its report, checked
  in outline here).  So Lemma E is sharp up to C^N for such codes.
  (c) No route through min mu(C_P) can give c < 3/4 (the A_n cones), and lower bounds on nu
  from integrality are only polynomial: the lattice points of Pi_P are 0 and the v v^T (an
  integral PSD Q of rank r >= 2 has tr PQ >= r h/gamma_r > h), so nu >= iota (s - N + 1) with
  iota = [Z^N : Z<v v^T>] >= h/2 (the order of P/h in the dual quotient), and Ehrhart-type
  bounds stop at s - N + 1 < 2^n.
* **PROVED** (strongly perfect forms; Cauchy--Binet).  If Min P is a spherical 4-design,
  nu(P) >= (h/sqrt(2e))^N 2^(n/2): the frame operator of the unit rank one matrices is then a
  multiple of the identity on Sym, so the D-optimal design value is N^(-N) and some N-subset
  has det^2 >= N!/N^N.  This covers E_8 and the Leech lattice, and the Barnes--Wall lattices
  (h = sqrt(n/2) -> infinity) given their design property [REF?: Venkov; checked numerically
  here for E_8 and BW_16 only].  For these, kappa >= (2e)^(-N/2), that is the conjecture below.
* **CONJECTURE** (quantitative perfection).  kappa(P) >= C^(-N) for every perfect form.  It
  would give c <= 3/4 (by the reduction); it holds for A_n and Moshchevitin's forms (C = 2),
  for the strongly perfect forms above, and for every form with exact nu computed here
  (n <= 12; C = 1.94 suffices).  Together with "the forms carrying the mass have n^O(1) minimal vectors" it
  would give log p_n ~ (3/4) n^2 log n.
* **Numerical** (analysis/q_gap/, records in data/derived/q_gap/; not CERTIFIED records).
  - n <= 7: exact nu for all forms with n <= 6 (agrees with the stored triangulations; E_6:
    449,730) and for 31 of the 33 forms with n = 7 (Voronoi's algorithm from A_7 found 32;
    E_7 did not finish); nu(E_7) = 8.67(9)e9, nu(E_8) = 2.20(3)e16 by importance sampling
    (rough).  Simplicial forms: 17 of 33 for n = 7 (catalogue copy, literature agent), and
    60.5% of the 2,237,251,040 forms for n = 9 (Dutour Sikiric--van Woerden arXiv:2508.20719,
    Table 3).
  - Mass-typical forms (P = the perfect form whose cone contains a Haar-random Gram matrix;
    550 samples, n = 7..12, and 106 samples, n <= 16, from Hecke points): the mass sits on
    E_7 and E_8 for n = 7, 8 (138/150 and 102/150 samples), on generic forms from n = 9 on.
    log s/log n stays between 1.8 and 2.3 (s polynomial; 2^n = 4096 at n = 12); median s/N is
    1.09 at n = 12 and 1.00 at n = 14, 16 (5 of 8 and 3 of 3 simplicial).  This supports the
    hypothesis of the conditional lower bound c >= 3/4.
  - Counting-typical forms (walks on the Voronoi graph confined to simplicial forms, 16 to
    618 distinct forms per n = 7..12): (log nu - N log h)/N has median -0.42, -0.47, -0.55,
    -0.56, -0.60, -0.64 for n = 7, ..., 12 (nu^(1/N) about e^0.05 while log h rises from 0.47 to
    0.71).  The random-simplex value (N random unit vectors) is about -0.85.  Two readings fit
    these data: convergence to a bounded value (quantitative perfection, c = 3/4) or a drift
    like -0.9 log h (c near 5/4 if h of typical forms grows like a power of n).  Since
    log h <= 0.8 here, n <= 16 cannot separate them.
  - Calibration: with mu of typical simplicial forms (Monte Carlo), log(V_n/mu_typ) - log p_n
    = 0.13 N, 0.18 N, 0.15 N for n = 7, 8, 9 (p_7, p_8, p_9 known), so p_n is about
    V_n/mu_typ times e^(-(0.15 +- 0.03) N) in this range.
* **Literature** (search of 28 December 2026, literature agent).  No conjectured value of c
  was found: Bacher (arXiv:1704.02234, Theorem 1.1) proves e^(d^(1-eps)) < p_d < e^(d^(3+eps))
  and suspects exponents between 1 and 2; Andreanov--Scardicchio (arXiv:1202.5673) conjecture
  exp(A d^2), which the proved (1/2) n^2 log n lower bound rules out.  Moshchevitin
  (arXiv:2610.07375, footnote 1) mentions an unverified claim that 5/2 can be lowered to 9/4;
  the 5/4 of section 11 is stronger.  The list of the 10916 forms with n = 8 is on hosts
  blocked from this sandbox (Magdeburg, RWTH Aachen).
* **Open.**  Quantitative perfection (or a family of perfect forms with h >= n^alpha and
  kappa -> 0 exponentially; such a family must have its normalised minimal vectors in an
  exponentially flat ellipsoid, for instance near a P-orthogonal splitting); the number of
  minimal vectors of the forms carrying the mass; the n = 8 list (needs the blocked hosts) to
  test counting-typical forms exactly.
