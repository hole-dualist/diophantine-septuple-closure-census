import sys, pickle
sys.path.insert(0, '.')
from descent import model, fvalue, F, pari
from math import isqrt
k, p, N = int(sys.argv[1]), int(sys.argv[2]), 40
Ss = pickle.load(open('Ss.pkl', 'rb')); X = sorted(Ss[k]); W, toW = model(X)
pari('read("chab.gp")'); Wl = '[' + ','.join(map(str, W)) + ']'
pari(f'P={p}; NP={N}; Wv={Wl}; f=prod(i=1,5,x-(Wv[i]+O(P^NP)))')
w0 = toW(F(0)); fv = fvalue(w0, W); y0 = F(isqrt(fv.numerator), isqrt(fv.denominator))
pari(f'w0=({w0.numerator}/{w0.denominator})+O(P^NP); y0=({y0.numerator}/{y0.denominator})+O(P^NP); D0=[x-w0, y0+0*x]')
n = int(pari.subst(pari.hyperellcharpoly(pari(f'Mod(1,{p})') * pari(f'prod(i=1,5,x-Wv[i])')), 'x', 1))
pari(f'KK={2*N+20}; IS=tinyser(Wv,KK+2); Tv=vector(5,i,[x-(Wv[i]+O(P^NP)), 0*x])')
Ls = []
for i, j in [(1, 2), (3, 4), (2, 5), (1, 3)]:
    try:
        pari(f'DD=cmul(f,cadd(f,cadd(f,D0,Tv[{i}]),Tv[{j}]),{n}); LL=logD(f,DD,IS,KK)')
        Ls.append(pari('LL')); print((i, j), pari('LL'))
    except Exception as e: print((i, j), 'fail', str(e)[:80])
for a in Ls[1:]: print('diff val', pari.valuation(a[0] - Ls[0][0], p), pari.valuation(a[1] - Ls[0][1], p))
pari(f'DD=cmul(f,cadd(f,cadd(f,D0,Tv[1]),Tv[2]),{2*n}); L2=logD(f,DD,IS,KK)')
print('2L diff val', pari.valuation(pari('L2[1]') - 2 * Ls[0][0], p), pari.valuation(pari('L2[2]') - 2 * Ls[0][1], p))
