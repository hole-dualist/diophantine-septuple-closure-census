import pickle, sys
from math import gcd
k, p = int(sys.argv[1]), int(sys.argv[2]); stages = list(map(int, sys.argv[3].split(',')))
cache = pickle.load(open(f'sd_{k}.pkl', 'rb'))
cons = {}
for q, (N, o, L) in cache.items():
    if q == p: continue
    A = {}
    for kk, t in L: A.setdefault(t, set()).add(kk)
    cons[q] = (o, A)
def filt(Sv, Lc):
    for q, (o, A) in sorted(cons.items()):
        g = gcd(o, Lc)
        if g == 1: continue
        proj = {t: {a % g for a in s} for t, s in A.items()}
        Sv = {(a, t) for a, t in Sv if t in proj and a % g in proj[t]}
    return Sv
Lc = 1; Sv = {(0, t) for t in range(1, 17)}
for l in stages:
    Sv = {(a + Lc * j, t) for a, t in Sv for j in range(l)}; Lc *= l; Sv = filt(Sv, Lc)
print(k, 'L', Lc, 'survivors w/o p-restriction:', len(Sv), sorted(Sv))
