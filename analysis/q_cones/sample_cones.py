"""Task 4 / form discovery: Haar-random lattices (Hecke points, index p sublattices of Z^n),
the perfect form P whose Voronoi cone contains the Gram matrix G (exact LP over the Ryshkov
polyhedron), classified up to GL_n(Z) by qfisom.  Fixed seed.
usage: python sample_cones.py n M seed out.json"""
import sys, json, time
from common import *
n, M, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
p = 1000000007
rng = np.random.default_rng(seed)
pari.setrand(1)
failures = []
reps = []   # dicts: gram, nvec, det, aut, count
t0 = time.time()
for s in range(M):
    G = hecke_gram(n, p, rng)
    try:
        P, Pi, vecs = ryshkov_vertex(G)
    except Exception as e:      # counted and reported; never silently dropped
        failures.append([str(e), G])
        continue
    key = (len(vecs), int(pari.matdet(gp(Pi))))
    for r in reps:
        if (r['nvec'], r['det']) == key and isom(r['gram'], Pi):
            r['count'] += 1
            break
    else:
        reps.append(dict(gram=Pi, nvec=key[0], det=key[1], aut=aut_order(Pi), count=1,
                         perfect=bool(is_perfect(Pi)[0])))
        print('new class', key, Pi, flush=True)
res = dict(failures=failures, n=n, M=M, seed=seed, p=p, time=time.time() - t0, classes=reps)
json.dump(res, open(out, 'w'), indent=1)
print('failures', len(failures))
for r in reps:
    print(r['nvec'], r['det'], r['aut'], r['count'], r['count'] / M)
