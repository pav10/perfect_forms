# perfect_forms — perfect unary forms over number fields, exactly

Exact Voronoi theory of perfect unary (Humbert) forms over totally real number fields:
the number n_K of perfect forms modulo homothety and units, the number mu_K of extreme
squares (facets of the Ryshkov polyhedron), the whole face complex of the torus
dK_1(m_O)/O^x, the additive Hermite--Humbert constant gamma_K (exactly), and the relative
minima of O as an independent cross-check.  The research plan is [`PLAN.md`](PLAN.md); the
manuscript is [`paper/perfect-unary-cubic.tex`](paper/perfect-unary-cubic.tex); the
mathematics behind every step is in [`docs/THEORY.md`](docs/THEORY.md).

* Python on top of PARI/GP (cypari2).  Any totally real degree (tested 2--5).
* Every decision is exact; floating point only chooses starting points (`docs/THEORY.md` §6).
* Every record carries certificates (Euler characteristic, unit index, an independent
  count of mu) and provenance, and is labelled `CERTIFIED` or quarantined.
* The earlier cubic GP code [`engine/voronoi_unary.gp`](engine/voronoi_unary.gp) is kept as
  the reference implementation; the new engine reproduces all 832 records of its census.

## Installation

```bash
pip install -r requirements.txt        # cypari2 (brings PARI), numpy
python tests/test_engine.py            # 20 checks, ~2 min;  --slow adds the 832-field census
```

Tested with cypari2 2.2.4 (PARI 2.17.2; the version in the provenance of the census
records) and cypari2 2.2.9 (PARI 2.19.1), Python 3.13.  PARI matrices are built with
`engine.pari.matrix`, never with `pari.matrix`: the latter stores its entries as PARI
clones, PARI's `qflllgram` releases such clones of its argument, and with cypari2 2.2.9
this is a double free (`Unhandled SIGABRT`); see the docstring of `engine.pari.matrix`.

## Quick start

```bash
python -m engine field "x^3-x^2-5*x-1" --label 3.3.404.1 --relmin
#   n 7, e 11, mu 4, f_vector [4, 11, 7], degrees {3: 6, 4: 1}, gamma_pow 1616/3, ell 5, CERTIFIED

python -m engine fields --degree 3 --disc-max 1000000 --mirror deg3.txt --out fields/deg3_D1e6.jsonl
python -m engine run --fields fields/deg3_D1e6.jsonl.xz --disc-max 20000 \
    --out data/census/deg3_D2e4.jsonl --jobs 4 --relmin --progress 100
python -m engine summary data/census/deg3_D2e4.jsonl.xz
```

## Commands

| command | purpose |
|---|---|
| `field POL [--label L] [--json] [--no-forms] [--relmin]` | one field (polynomial in x); prints the main invariants, or the full JSON record |
| `fields --degree N --disc-max X [--disc-min Y] [--mirror FILE] --out FILE` | field list as JSONL `{"label","pol","D"}`; degree 2 generated from fundamental discriminants; degree >= 3 from the LMFDB mirror of [rvisser7/indecomposables](https://github.com/rvisser7/indecomposables) (`totally_real_fields/degN.txt`), and for degree 3 checked field by field against PARI's `nflist` (C3 and S3) |
| `run --fields FILE --out OUT [--disc-min/--disc-max] [--limit K] [--jobs J] [--timeout S] [--no-forms] [--relmin] [--retry-errors] [--progress N]` | parallel batch, resumable (labels already in OUT, OUT.quarantine or OUT.errors are skipped); certified records go to OUT, the others to OUT.quarantine, failures to OUT.errors |
| `summary FILE... [--what overview\|lines]` | overview statistics, or one line per field |

## The record (one JSON object per field)

| key | meaning |
|---|---|
| `label`, `pol`, `pol_input`, `degree`, `signature`, `disc`, `order_index` | field data (`pol` in polredabs form; `order_index` 1 = maximal order) |
| `class_number`, `regulator`, `fundamental_units`, `integral_basis` | from `bnfinit` (units certified by the unit-index certificate) |
| `n`, `e`, `mu`, `f_vector` | n_K, edges, mu_K and the face vector (f_0, ..., f_{m-1}) of the dual complex: f_0 = mu (extreme squares), f_{m-1} = n (perfect forms); for m = 3, (mu, e, n) |
| `degrees` | {vertex degree: count}: number of facets of each Voronoi cone (= edges at the vertex) |
| `facet_sizes` | {number of vertices: count} for the facets of K_1(m_O) (for m = 3 the polygon sizes) |
| `extreme_square_norms` | \|N(x)\| for one extreme square x per class |
| `gamma_pow`, `gamma`, `gamma_argmax` | gamma_K^m (exact rational), gamma_K, the maximising classes |
| `n_extreme`, `n_weakly_eutactic` | number of perfect classes that are eutactic (= extreme), and on the boundary of the cone |
| `leibak_ratio` | gamma_K^m / (gamma_m^m D), exact; 1 iff Leibak's bound is attained |
| `ell` | (with `--relmin`) number of classes of relative minima |
| `forms` | (unless `--no-forms`) per class: `alpha` (and `alpha_coords` in the integral basis), `norm` N(alpha), `degree`, `eutaxy`, `minvecs` (coordinates), `extreme` (vertex of the Voronoi polytope), `minvec_norms`, `neighbours` (class indices across the facets) |
| `certificates` | `euler` (must be 0), `unit_index` (must be 1), `mu_keys` (independent count of mu), `edges_ok`, and with `--relmin`: `relmin` {`ell`, `extreme_squares_are_relmin`, `relmin_unit_index`} |
| `status` | `CERTIFIED` or `QUARANTINE` |
| `stats`, `provenance` | counters; git hash, PARI/cypari2/Python versions, precision, seed, seconds |

## Validation (`tests/test_engine.py`, plan §7)

| check | result |
|---|---|
| exact enumerator vs brute force (random rational forms, dim 2--4) | identical |
| cubic D = 49, 257, 404 (degrees 3^6 4^1), 473, 1708, 6856, 6997, 16689 | (mu, n) = (1,2), (2,4), (4,7), (2,4), (12,21), (23,46), (13,26), (77,152) |
| Ennola a = 2..12, Shanks a = -1..11 | mu = 1 except Ennola a = 3 (mu = 2); discriminants as in [M, Obs. 5.4] |
| D = 676829 (x^3-x^2-221x+29) | (mu, n) = (136, 272), all simplicial |
| census D <= 20000 (`--slow`) | 832 fields, 27 with mu = 1, identical to the GP census |
| real quadratic, d = (2k+1)^2+1 squarefree (Yasaki, proof of Cor. 5.1) | n = mu = 1 |
| Q(sqrt 19), Q(sqrt 23) (Yasaki, Sec. 5.4) | 4 and 2 classes; each listed set of minimal vectors is that of exactly one class |
| regulator of 3.3.49.1 vs LMFDB | 0.525454682123, agrees to 1e-10 |
| degree 4 and 5 examples | Euler 0, unit index 1 |
| relative minima | extreme squares are relative minima, mu <= ell, unit index 1 |
| gamma_K | Q(sqrt 3): gamma^2 = 16 (Leibak's bound attained); D = 1708: gamma^3 = 2D |
| equality in Leibak's bound (docs/THEORY.md 4) | criterion = exact gamma_K for all real quadratic D < 1200 (19 equalities) and five cubic fields |

| mass identities (FINDINGS §10) | D = 49: zeta coefficients 0, 0, 1, 3 at 2, 3, 7, 13 from the fan; fields with h+ = 2, h = 2, 3; binary volume identity over Q(sqrt 5) within 4 standard errors; fibre bound |
| perfect forms over Q (FINDINGS §11) | V_2 = π/9, V_3 = ζ(3)/24; the proved bounds hold for p_1..p_9 and have the stated asymptotics; Monte Carlo μ(C_{A_2}) = 2π/3, μ(C_{A_3}) = ζ(3) (needs scipy, else skipped) |
| lattice volumes over Q (FINDINGS §13) | the exact ν(P) of all forms with n ≤ 6 satisfy the two-sided bound on Σ ν/|Aut|; Lemma A holds for each stored μ; the n² coefficients tend to −3.1000 and −3.1000 + log 2 (needs scipy, else skipped) |
| limit object (FINDINGS §10) | squares of any 7 minimal vectors of D_4 independent; block-perfect form of random lattices has 6 minimal vectors, identity in its cone (needs scipy, else skipped) |
| binary forms over Q(sqrt d) vs Gunnells--Yasaki Table 1 (`--slow`: all D <= 44) | identical class counts (2, 2, 3, 9, 34, 16, 22, 30, 39, 149, 97, 52, 144, 66); Leibak's 22 classes over Q(sqrt 6); edge balance and mass formula |
| real quadratic, d < 400: Leibak--Porter--Ling Thm 1.2, Yasaki Thm 5.1 and Cor. 3.1 | n_K = 1 exactly for the types T1--T4; l_d/2 <= n_K <= l_d; 2 or 3 minimal vectors per form |
| simplest cubics with monogenic O_K (Leibak--Porter--Ling Thm 1.5) | n_K = 2 |
| complex cubic v^3 + l v - 1 (Komatsu--Watanabe Thms 3.1--3.2), l = 2, 4, 5, 7, 10 | n_K = 1, the form is a_0, S(a_0) = {+-1, +-v}, unit index 1 |

Checked outside the test suite (needs the census data): Yasaki's global count, 10,732,735
perfect forms over the 121,580 fields Q(sqrt d), 2 <= d <= 200000 squarefree (JTNB 25
(2013), Sec. 4), is reproduced exactly (`analysis/yasaki_count.py`, analysis/FINDINGS.md
section 5).  Not covered: the multiplicative (Pohst--Wagner) binary benchmark, which
belongs to pav10/hermite-humbert.

## Binary forms (additive normalisation, plan H1)

`engine/binary.py`: perfect binary Humbert forms Tr(v^T A v), A in Sym_2(K), over the
maximal order of a totally real field, modulo GL_2(O_K) and homothety (Koecher/Leibak
additive normalisation; the multiplicative Icaza/BCIO normalisation of pav10/hermite-humbert
is a different theory and is never mixed with this one).

```python
from engine.field import Order
from engine.binary import BinaryVoronoi, edge_balance, mass_formula
V = BinaryVoronoi(Order('x^2-x-3')).run()        # Q(sqrt 13)
len(V.classes)                                   # 9 perfect classes mod GL_2(O_K)
edge_balance(V), mass_formula(V)[0]              # [], 0   (certificates)
V.summary()                                      # per class: minimal vectors, |Aut|, N(det A), gamma, eutaxy
```

Exact equivalence and stabilisers: PARI's `qfisom`/`qfauto` on the Z-forms
Tr(theta^k v^T A v), k < m (theta a totally positive generator), which forces O_K-linearity.
Certificates: edge balance N_ij/|Aut A_i| = N_ji/|Aut A_j|, and the mass formula
sum over interior cells mod GL_2(O_K) of (-1)^dim/|Stab| = chi_orb(GL_2(O_K)) = 0.
Results so far are in [`analysis/FINDINGS.md`](analysis/FINDINGS.md) §3.

## Analysis

* [`analysis/FINDINGS.md`](analysis/FINDINGS.md): labelled results (PROVED / CERTIFIED /
  CONJECTURE), in particular the comparison of perfect forms with the sails of pav10/sails.
* `analysis/sails_link.py CENSUS SAILS_SUMMARY.xz`: counts vs the sails summary data.
* `analysis/sails_elements.py FIELDS DISC_MAX [OUT] [--jobs J]`: element-level comparison
  (extreme squares, relative minima, sail vertices, modulo units); imports pav10/sails
  read-only from `SAILS_PATH` (default `../sails`) without writing bytecode there.
  `--census CENSUS OUT [JOBS]` reads the extreme squares from census records instead;
  `--facets CENSUS CENSUS_OUT OUT` lists the facets (shape, distance, exact barycentric
  coordinates) of the extreme squares that are not sail vertices.
* `analysis/minkowski_voronoi.py CENSUS [LIMIT] [OUT] [JOBS]`: cells (V, E, F) of the
  Minkowski--Voronoi complex modulo units (relative minima, adjacent pairs, minimal triples),
  and `V_degenerate`, the classes of linearly dependent minimal triples (every other minimal
  triple is checked to be a Z-basis of O, docs/THEORY.md Lemma 7.5).
* `analysis/cubic_census.py CENSUS...`: census statistics (Markdown).
* `analysis/binary_census.py D_MIN D_MAX OUT [--jobs J]`: certified census of perfect binary
  forms over Q(sqrt d).
* `analysis/binary_verify.py d`: independent recheck of one binary census field (classes
  separated by qfisom-free invariants, qfisom both ways on the rest).
* `analysis/binary_compare.py CENSUS [HH_TSV]`: a binary census against Gunnells--Yasaki
  Table 1, Leibak's bound gamma^4 <= 4 D^2, and the multiplicative constant of
  pav10/hermite-humbert (read-only; gamma_add >= 2 sqrt(gamma_mult) by AM-GM).
* `analysis/cone_volume.py CENSUS OUT [--d ...] [--samples N] [--jobs J]`: Monte Carlo
  volumes of the Koecher cones of the perfect binary forms and the volume identity
  sum vol(C_P)/|Aut(P)/+-1| = 8 pi^2 zeta_K(-1) Reg_K (numerical check, fixed seed; FINDINGS §10).
* `analysis/q_bounds.py [n ...]`: the bounds for the number p_n of perfect n-ary forms over Q
  from the mass formula (FINDINGS §11): (1/2) n² log n − 2.112 n² ≤ log p_n ≤ (5/4) n² log n,
  against van Woerden's bound.
* `analysis/q_cones/volfinal.py NAME TOTAL ALPHA SEED OUT.json [REPS]`: invariant volume μ(C_P) of
  the Voronoi cone of a perfect form over Q (forms in `analysis/q_cones/vol.py`, n ≤ 6);
  `analysis/q_cones/sample_cones.py n M seed OUT.json`: cones met by random lattices;
  `analysis/q_cones/analyze.py [DIR]`: the mass formula check over Q from the stored results.
* `analysis/q_volume_mass.py`: the lattice volumes ν(P) of the Voronoi cones over Q (FINDINGS §13):
  bounds on Σ ν/|Aut| and the check on the stored n ≤ 6 data.
* `analysis/q_gap/`: experiments of FINDINGS §13 (needs python-flint; exact ν of large cones
  also needs Normaliz).  `mass_sample.py` (perfect forms whose cones contain Haar-random Gram
  matrices), `walk2.py` (walks on the Voronoi graph), `voronoi.py` (Voronoi's algorithm, n ≤ 7),
  `descent.py`, `mu_simp.py`, `hecke_bulk.py` (the `hecke_b*` samples); `analyze.py` rebuilds the tables of §13 from `data/derived/q_gap/`.
  Numerical; needs `scipy`.
* `analysis/haar_cones.py OUT N [--p P] [--samples S] [--seed SEED] [--jobs J]`: the limit
  object of FINDINGS §10: for N random lattices of R^4, the block-perfect form whose cone
  contains the identity and the volume of that cone; prints the predicted limit of
  n_2(K)/(ζ_K(−1) Reg_K).  Numerical; needs `scipy` (not needed by the engine or the tests).
* `analysis/fibre_average.py CENSUS OUT SAMPLES d... [--jobs J]`: numerical check of the
  steps of the proof of n_2(K) >= zeta_K(-1) Reg_K/250 (balanced points, Siegel's mean value).
* `analysis/shintani_check.py NMAX POL...`: partial zeta coefficients counted on the unary
  Voronoi fan against bnfisintnorm/dirzetak (exact arithmetic check of the fan).
* `analysis/recheck.py CENSUS REPORT [--sample K] [--replace-dirty FIXED] [--jobs J]`:
  recompute records and compare (provenance repair, spot checks).
* `analysis/porter_mendelsohn.py CENSUS [OUT]`: n_K against the Porter--Mendelsohn bound
  (covering radius numerical).
* `analysis/leibak_equality.py CENSUS...`: the exact criterion for equality in Leibak's
  bound (docs/THEORY.md section 4) against the census values.
* `analysis/ell_one.py FIELDS DMAX OUT JOBS`: whether all relative minima are units
  (ell = 1); see analysis/FINDINGS.md section 9 (indecomposables).
* `analysis/one_square_class.py CENSUS`: the integral perfect forms (in the codifferent)
  whose minimal vectors are units, with the checks of docs/THEORY.md Lemma 7.2 (Gram matrix
  I_3, Z-basis, N(alpha) D = 1, at most [U+ : U^2] classes); FINDINGS section 9.
* `analysis/yasaki_count.py CENSUS...`: Yasaki's global count (10,732,735 perfect forms over
  the 121,580 fields Q(sqrt d), d <= 200000 squarefree) from certified records, with his
  Thm 5.1 and Leibak--Porter--Ling Thm 1.2 on the whole range.

## Data

| file | content |
|---|---|
| `fields/deg3_D1e6.jsonl.xz` | the 54,600 totally real cubic fields with D <= 10^6 (LMFDB labels; identical to nflist) |
| `fields/deg2_D4e5.jsonl.xz`, `deg4_D1e6`, `deg5_D1e7` | real quadratic (D <= 4*10^5), quartic (D <= 10^6, 13,073), quintic (D <= 10^7, 9,494) |
| `data/census/deg3_D2e4.jsonl.xz` | certified records (with forms and relative minima) of all 832 cubic fields with D <= 20000 |
| `data/census/deg3_D1e5.jsonl.xz` | certified records (with forms and relative minima) of all 4804 cubic fields with D <= 10^5; provenance re-checked, see `deg3_D1e5.recheck.json` |
| `data/census/deg2_D1e5.jsonl.xz` | certified records (no forms; ell from the continued fraction) of all 30,394 real quadratic fields with D <= 10^5 |
| `data/census/binary_deg2.jsonl.xz` | certified binary census (perfect binary forms mod GL_2(O_K), additive normalisation) for all squarefree d <= 100 and d = 105, 113, 129, 141; per class: A, |Aut|, minimal vectors, gamma, eutaxy |
| `data/census/deg2_d2e5_rest.jsonl.xz` | the other 91,186 fields Q(sqrt d), d <= 200000 squarefree (D up to 799,996), same format; with the previous file, Yasaki's range |
| `data/legacy/census_cubic_D20000_gp.jsonl` | output of `voronoi_unary.gp` on the same fields |
| `data/derived/sails_vs_perfect_deg3_D2e4.jsonl.xz` | per field: n, e, mu, ell, sail vertices/edges/facets (all sign classes, mod units), positions of the extreme squares |
| `data/derived/sails_vs_perfect_deg3_D1e5.jsonl.xz` | the same for all 4804 cubic fields with D <= 10^5 (`--census`; no relative minima as elements) |
| `data/derived/sails_nonvertex_extreme_deg3_D1e5.jsonl.xz` | the 123 extreme squares (D <= 10^5) that are not sail vertices: facet shape, distance, exact barycentric coordinates |
| `data/derived/minkowski_voronoi_deg3_D2e4.jsonl.xz` | (V, E, F) of the Minkowski--Voronoi complex mod units and the number `V_degenerate` of degenerate minimal triple classes, all 832 cubic fields with D <= 20000 |
| `data/derived/cone_volume_deg2.jsonl.xz` | per class of the binary census: Monte Carlo volume of the Koecher cone (50,000 points, standard error), cusps, largest sampled fibre; per field: both sides of the volume identity and the fibre bound L_K |
| `data/derived/q_cone_volumes/` | perfect forms over Q, n ≤ 6: μ(C_P) per form (`res/`, `res_extra/`: 2·10^7 samples in 20 replicates, Gram matrix, |Aut|, triangulation size) and the cones met by random lattices (`samp*.json`) |
| `data/derived/q_gap/` | perfect forms over Q, n ≤ 16: Gram matrix, h, s = |Min|/2, ν or bounds, for the forms with n ≤ 7, mass-typical samples (`mass_n*`, `hecke_b*`), simplicial walk forms (`walk*`, `descent_*`) and Monte Carlo μ (`mu_simp_n*`); NUMERICAL, not CERTIFIED |
| `data/derived/haar_cones.jsonl.xz` | 60,000 random lattices of R^4: number of minimal vectors of the block-perfect form at the identity, Monte Carlo volume of its cone (20,000 points), largest fibre |
| `data/derived/fibre_average_deg2.jsonl.xz` | 19 fields: inequalities of the balanced-point argument on sampled points, proportion of good points, mean number of short vectors against Siegel's formula |
| `data/derived/porter_mendelsohn_deg{2,3}_D1e5.jsonl.xz` | n_K against the Porter--Mendelsohn bound (covering radius numerical, 6 digits) |
| `data/ERRATA.md` | discrepancies between computations, and corrections |

## Status against the plan

| item | status |
|---|---|
| P0: KW citation, skeleton, port of the GP code, cubic tests | done (`paper/` fixed; `attic/` holds nothing yet) |
| E1: degree m (maximal orders) | done, tested m = 2..5 |
| E3: relative minima | done (`--relmin`), cross-checks mu <= ell |
| E4: eutaxy, gamma_K | done, exact |
| E2: non-totally-real signatures | signature (1,1) done (`engine/complexcubic.py`, Komatsu--Watanabe reproduced); (2,1), (1,2), (0,3) not started |
| B2: cubic census | D <= 10^5 done (4804 fields, analysis/FINDINGS.md); D <= 10^6 needs a go-ahead |
| B1: real quadratic census | D <= 10^5 done (30,394 fields): LPL Thm 1.2 and Yasaki Thm 5.1 confirmed in every field; d <= 200000 squarefree (121,580 fields) done: Yasaki's total of 10,732,735 perfect forms reproduced exactly |
| H1: binary forms | additive normalisation: census of all squarefree d <= 100 (126,321 classes, certified); Gunnells--Yasaki Table 1 reproduced except D = 184 (4308 vs 4306, ERRATA); rank-2 conjectures in analysis/FINDINGS.md section 3 |
| perfect forms over Q | mass formula Σ μ(C_P)/|Aut| = V_n PROVED (given the Minkowski–Siegel value) and checked numerically for n ≤ 6 (0.01–0.08%); PROVED (1/2) n² log n − 2.112 n² ≤ log p_n ≤ (5/4) n² log n − 0.58 n² (the exponent 1/2 was known from Moshchevitin's extreme forms, which are perfect; the n² constant and the upper constant 5/4 are new, van Woerden had 5/2); FINDINGS §11 |
| gap 1/2 ≤ c ≤ 5/4 over Q | not closed.  PROVED: (1/2)d_n^N ≤ Σ ν(P)/|Aut| / (N!V_n) ≤ (4d_n)^N, d_n → 1/(2πe), for the lattice volumes ν(P) of the Voronoi cones; c ∈ [3/4 − k₊, 3/4 − k₋] with k = log(ν/h^N)/(n² log n) (max over the mass-carrying forms, min over all); c ≥ 3/4 if the mass-carrying forms have polynomially many minimal vectors.  NUMERICAL: they do for n ≤ 16.  CONJECTURE: ν ≥ (h/C)^N for all perfect forms, which gives c ≤ 3/4; FINDINGS §13 |
| unary limit | CONJECTURE (proof sketch via Duke, ELMV): n_K/Reg_K → κ_m along h_K = 1 for m = 2, 3; κ_2 = 0.667, κ_3 = 0.957 (random lattices); quadratic census 0.668 (converged), cubic census 1.06 at D ≈ 10^5 (decreasing); FINDINGS §12 |
| mass formulas | binary volume identity PROVED and checked numerically on the whole binary census; PROVED order of magnitude for rank n >= 2 over totally real K: c(n, m) vol <= N_n(K) <= C(n, m) vol, vol = vol(GL_n(O_K) \ X) of order D^((n^2-1)/2) Reg_K; in particular zeta_K(-1) Reg_K/250 <= n_2(K) <= C zeta_K(-1) Reg_K (C not computed); limit of the ratio: CONJECTURE with a proof sketch (equidistribution of the lattices g O_K^2 in the space of lattices of R^4, via Mozes--Shah; an independent referee pass found no gap, write-up pending), numerically 35.5 ± 0.2; effective rate and general (n, m): FINDINGS §10 (hypothesis needed for composite m); literature compared (FINDINGS §10: no source found for the two-sided bound; closest are arXiv:2105.00593, 2611.06300, 2507.05792); unary partial zeta check (FINDINGS §10); multiplicative version open |
| sails link (cubic) | D <= 10^5 done (analysis/FINDINGS.md §1): three hulls, Minkowski--Voronoi complex (V, E, F) = (2 ell, 3 ell, ell) |
| indecomposables (cubic) | PROVED (docs/THEORY.md §7, manuscript Thm 9.4): no totally real cubic field has only squares of units as indecomposables; "only units" and the classification of ell = 1 open (FINDINGS §9) |

## Layout

```
engine/      field.py (orders, exact arithmetic, exact signs), qfmin.py (exact LLL + Fincke-Pohst),
             polyface.py (face lattices), unary.py (Voronoi), certify.py, extreme.py (eutaxy, gamma_K),
             relmin.py (relative minima), walk.py (exact neighbour walk), binary.py (binary forms),
             complexcubic.py (signature (1,1)),
             record.py, fieldlists.py, summary.py, cli.py,
             voronoi_unary.gp (reference cubic GP code)
fields/      field lists        data/      results        analysis/  scripts reading data/
docs/        THEORY.md          paper/     manuscript     attic/     superseded code
tests/       test_engine.py     PLAN.md    research plan  CLAUDE.md  rules for Claude sessions
```
