import sys, pickle
from math import gcd
from functools import reduce
from sympy import factorint
k = int(sys.argv[1]); used = set(map(int, sys.argv[2].split(','))) if len(sys.argv) > 2 else None
ords = pickle.load(open(f'ords_{k}.pkl', 'rb'))
print('gcd N_q =', reduce(gcd, [N for q, N, o in ords]))
def v(n, l):
    c = 0
    while n % l == 0: n //= l; c += 1
    return c
ok_l = {}
for q, N, o in ords:
    for l in factorint(N):
        if l > 2 and v(o, l) == v(N, l): ok_l.setdefault(l, q)
bad = {}
for q, N, o in ords:
    if used is not None and q not in used: continue
    for l in factorint(N):
        if l > 2 and l not in ok_l: bad.setdefault(q, []).append(l)
print('q with unverified l:', bad)
pickle.dump((ok_l, bad), open(f'sat_{k}.pkl', 'wb'))
