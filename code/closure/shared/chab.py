"""Chabauty driver: python chab.py k p [N]   (k = sextuple index in Ss.pkl, p good odd prime)"""
import sys, pickle
sys.path.insert(0, '.')
from descent import model, badprimes, fvalue, F, pari
from math import isqrt
k, p = int(sys.argv[1]), int(sys.argv[2]); N = int(sys.argv[3]) if len(sys.argv) > 3 else 40
Ss = pickle.load(open('./Ss.pkl', 'rb'))
X = sorted(Ss[k]); W, toW = model(X); S = badprimes(W)
assert p not in S and p > 2
pari('read("./chab.gp")')
Wl = '[' + ','.join(map(str, W)) + ']'
pari(f'P={p}; NP={N}; Wv={Wl}; f=prod(i=1,5,x-(Wv[i]+O(P^NP)))')
w0 = toW(F(0)); fv = fvalue(w0, W)
y0 = F(isqrt(fv.numerator), isqrt(fv.denominator)); assert y0 * y0 == fv
pari(f'w0=({w0.numerator}/{w0.denominator})+O(P^NP); y0=({y0.numerator}/{y0.denominator})+O(P^NP); D0=[x-w0, y0+0*x]')
fz = pari(f'prod(i=1,5,x-Wv[i])')
n = int(pari.subst(pari.hyperellcharpoly(pari(f'Mod(1,{p})') * fz), 'x', 1))
print('k', k, 'p', p, '#J(F_p)', n, flush=True)
K = 2 * N + 20
pari(f'KK={K}; IS=tinyser(Wv,KK+2)')
assert n % 16 == 0
pari('Tv=vector(5,i,[x-(Wv[i]+O(P^NP)), 0*x])')
from itertools import combinations
def mulgen(name, out):
    for i, j in combinations(range(1, 6), 2):
        try:
            pari(f'{out}=cmul(f,cadd(f,cadd(f,{name},Tv[{i}]),Tv[{j}]),{n}); LTMP=logD(f,{out},IS,KK)'); return (i, j)
        except Exception as ex:
            print('   shift',(i,j),'failed:',str(ex)[:150]); continue
    raise RuntimeError('all torsion shifts degenerate')
print('D0 shift', mulgen('D0', 'D1'))
print('D1', pari('[valuation(polcoef(D1[1],i),P)|i<-[0..poldegree(D1[1])]]'), pari('[valuation(polcoef(D1[2],i),P)|i<-[0..max(0,poldegree(D1[2]))]]'), flush=True)
print('D1 u', pari('D1[1]'), flush=True) if False else None
pari(f'L=logD(f,D1,IS,KK)')
L0, L1 = pari('L[1]'), pari('L[2]')
v0, v1 = int(pari.valuation(L0, p)), int(pari.valuation(L1, p))
m = min(v0, v1)
pari(f'al=L[2]/P^{m}; be=-L[1]/P^{m}')  # omega = al*w0 + be*w1 kills log(D0)
print('val L', v0, v1, ' alpha mod p', pari(f'al+O(P)'), ' beta mod p', pari(f'be+O(P)'), flush=True)
al = int(pari(f'lift(Mod(truncate(al),P))')); be = int(pari(f'lift(Mod(truncate(be),P))'))
# --- disc analysis
known = {'inf': None}
for i, Wi in enumerate(W): known[(Wi % p, 0)] = f'W{i}'
xw0 = w0.numerator * pow(w0.denominator, -1, p) % p
yw0 = y0.numerator * pow(y0.denominator, -1, p) % p
known[(xw0, yw0)] = 'e0+'; known[(xw0, (-yw0) % p)] = 'e0-'
assert len(known) == 8, ('known points collide mod p', len(known))
bad_known = []
if be % p == 0: bad_known.append('inf')
for i, Wi in enumerate(W):
    if (al + be * Wi) % p == 0: bad_known.append(f'W{i}')
if (al + be * xw0) % p == 0: bad_known.append('e0')
print('known discs with omega_bar=0:', bad_known, flush=True)
fl = [int(c) % p for c in pari.Vec(fz)][::-1]
# unknown discs: affine non-Weierstrass F_p-points other than the reductions of (w0,+-y0); handled by the MW sieve
nunk = 0
for x0 in range(p):
    fx = sum(c * pow(x0, j, p) for j, c in enumerate(fl)) % p
    if fx == 0 or pow(fx, (p - 1) // 2, p) != 1: continue
    nunk += sum(1 for yb in {int(pari.lift(pari(f'sqrt(Mod({fx},{p}))'))), (-int(pari.lift(pari(f'sqrt(Mod({fx},{p}))')))) % p} if (x0, yb) not in known)
print('unknown discs', nunk, flush=True)
