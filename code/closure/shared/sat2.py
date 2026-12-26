"""2-saturation check of Paper 15 (supp/code/sieve.py lines 17-44, copied unchanged): delta(D0) not in span delta(J[2]) over F2,
so D0 is not in 2J(Q) + J[2] and m is odd in D0 = mG + T0. Required for the sieve's D0-coordinates at l = 2.  usage: python sat2.py k [k ...]"""
import sys, pickle
sys.path.insert(0, '.')
from descent import model, fvalue, image_pt, F, pari
from math import isqrt
Ss = pickle.load(open('./Ss.pkl', 'rb'))
def sqvec(q):
    q = F(q); n = q.numerator * q.denominator
    fa = pari.factor(abs(n)); v = {-1: 1 if n < 0 else 0}
    for pr, e in zip(fa[0], fa[1]):
        if int(e) % 2: v[int(pr)] = 1
    return v
def dvec(vals):
    out = set()
    for i, q in enumerate(vals[:4]):
        for pr, b in sqvec(q).items():
            if b: out.add((i, pr))
    return out
for k in map(int, sys.argv[1:]):
    X = sorted(Ss[k]); W, toW = model(X)
    w0 = toW(F(0)); fv = fvalue(w0, W); y0 = F(isqrt(fv.numerator), isqrt(fv.denominator)); assert y0 * y0 == fv
    gens = [dvec(image_pt(Wi, W)) for Wi in W]; d0 = dvec(image_pt(w0, W))
    keys = sorted(set().union(d0, *gens), key=str); tob = lambda s: sum(1 << keys.index(e) for e in s)
    basis = {}
    def add(v):
        for pv in sorted(basis, reverse=True):
            if v >> pv & 1: v ^= basis[pv]
        if v: basis[v.bit_length() - 1] = v; return True
        return False
    for g in gens: add(tob(g))
    print('k', k, 'J[2] image dim', len(basis), '2-saturated:', len(basis) == 4 and add(tob(d0)), flush=True)
