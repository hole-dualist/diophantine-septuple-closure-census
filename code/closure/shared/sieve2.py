"""Adaptive MW sieve with smooth modulus.  python sieve2.py k p Qmax [Lfinal-primes e.g. 2:4,3:2,5:1,...]
Uses ords_{k}.pkl (from ords.py). Per-q allowed sets cached in sd_{k}.pkl."""
import sys, pickle, os
from math import gcd, isqrt
from multiprocessing import get_context
sys.path.insert(0, '.')
k, p, Qmax = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
PP = [tuple(map(int, s.split(':'))) for s in sys.argv[4].split(',')]
os.chdir('.')

def setup():
    global W, w0, y0, Wl, pari
    from descent import model, fvalue, F, pari as P_
    pari = P_
    Ss = pickle.load(open('Ss.pkl', 'rb')); X = sorted(Ss[k]); W, toW = model(X)
    w0 = toW(F(0)); fv = fvalue(w0, W); y0 = F(isqrt(fv.numerator), isqrt(fv.denominator))
    Wl = '[' + ','.join(map(str, W)) + ']'
    pari('read("sieve.gp")')

def unknown_discs():
    R = []
    xw0 = w0.numerator * pow(w0.denominator, -1, p) % p
    yw0 = y0.numerator * pow(y0.denominator, -1, p) % p
    for a in range(p):
        fa = 1
        for Wi in W: fa = fa * (a - Wi) % p
        if fa == 0: continue
        for b in range(p):
            if b * b % p == fa and not (a == xw0 and b in (yw0, (-yw0) % p)): R.append([a, b])
    return R

def work(q):
    setup()
    R = unknown_discs() if q == p else []
    Rs = 'Set(' + str(R) + ')' if R else '[]'
    r = pari(f'sievedata({q},{Wl},Mod({w0.numerator},{q})/{w0.denominator},Mod({y0.numerator},{q})/{y0.denominator},{Rs})')
    return q, int(r[0]), int(r[1]), [(int(a[0]), int(a[1])) for a in r[2]]

if __name__ == '__main__':
    Lf = 1
    for l, e in PP: Lf *= l ** e
    ords = pickle.load(open(f'ords_{k}.pkl', 'rb'))
    cache_f = f'sd_{k}.pkl'
    cache = pickle.load(open(cache_f, 'rb')) if os.path.exists(cache_f) else {}
    want = [q for q, N, o in ords if q <= Qmax and gcd(o, Lf) >= 6 and o <= 600000 and q not in cache]
    if p not in cache and p not in want: want = [p] + want
    print('computing', len(want), 'primes', flush=True)
    with get_context('spawn').Pool(int(os.environ.get('SIEVE_WORKERS', 5))) as pool:  # set SIEVE_WORKERS to change
        for q, N, o, L in pool.imap_unordered(work, sorted(want, key=lambda q: -q)):
            cache[q] = (N, o, L); pickle.dump(cache, open(cache_f, 'wb'))
            print(' done', q, o, len(L), flush=True)
    # constraint per q: dict t -> set of k mod o
    cons = {}
    for q, (N, o, L) in cache.items():
        if q > Qmax: continue
        A = {}
        for kk, t in L: A.setdefault(t, set()).add(kk)
        cons[q] = (o, A)
    # adaptive: grow modulus prime by prime
    stages = []
    for l, e in PP: stages += [l] * e
    Lc = 1; Sv = {(0, t) for t in range(1, 17)}
    def filt(Sv, Lc):
        for q, (o, A) in sorted(cons.items()):
            g = gcd(o, Lc)
            if g == 1 and q != p: continue
            proj = {t: {a % g for a in s} for t, s in A.items()}
            Sv = {(a, t) for a, t in Sv if t in proj and a % g in proj[t]}
            if not Sv: break
        return Sv
    Sv = filt(Sv, Lc)
    for l in stages:
        Sv = {(a + Lc * j, t) for a, t in Sv for j in range(l)}
        Lc *= l
        Sv = filt(Sv, Lc)
        print(f'L={Lc} survivors {len(Sv)}', flush=True)
        if not Sv: break
    print('RESULT k', k, 'L', Lc, 'survivors', len(Sv), sorted(Sv)[:10])
    used = sorted(q for q, (o, A) in cons.items() if gcd(o, Lc) > 1 or q == p)
    print('used q:', used)
