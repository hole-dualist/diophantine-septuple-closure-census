"""Rerun the sieve2 filter from the cached per-q data (sd_{k}.pkl), excluding the q listed (e.g. q whose N_q has an odd
prime l not verified by satchk). Same filter as sieve2.py.  python sieve_excl.py k p Qmax stages(2:4,3:3,...) excl(733,...)"""
import sys, pickle
from math import gcd
k, p, Qmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
PP = [tuple(map(int, s.split(':'))) for s in sys.argv[4].split(',')]
excl = set(map(int, sys.argv[5].split(','))) if len(sys.argv) > 5 else set()
cache = pickle.load(open(f'sd_{k}.pkl', 'rb'))
cons = {}
for q, (N, o, L) in cache.items():
    if q > Qmax or q in excl: continue
    A = {}
    for kk, t in L: A.setdefault(t, set()).add(kk)
    cons[q] = (o, A)
assert p in cons, 'Chabauty prime missing'
def filt(Sv, Lc):
    for q, (o, A) in sorted(cons.items()):
        g = gcd(o, Lc)
        if g == 1 and q != p: continue
        proj = {t: {a % g for a in s} for t, s in A.items()}
        Sv = {(a, t) for a, t in Sv if t in proj and a % g in proj[t]}
        if not Sv: break
    return Sv
stages = [l for l, e in PP for _ in range(e)]
Lc = 1; Sv = filt({(0, t) for t in range(1, 17)}, 1)
for l in stages:
    Sv = {(a + Lc * j, t) for a, t in Sv for j in range(l)}; Lc *= l; Sv = filt(Sv, Lc)
    print(f'L={Lc} survivors {len(Sv)}', flush=True)
    if not Sv: break
print('RESULT k', k, 'L', Lc, 'survivors', len(Sv), sorted(Sv)[:10], 'excluded', sorted(excl))
print('used q:', sorted(q for q, (o, A) in cons.items() if gcd(o, Lc) > 1 or q == p))
