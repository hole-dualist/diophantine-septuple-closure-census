import sys, pickle
sys.path.insert(0, '.')
from descent import model, badprimes, fvalue, F, pari
from math import isqrt
k, Q = int(sys.argv[1]), int(sys.argv[2])
Ss = pickle.load(open('Ss.pkl', 'rb')); X = sorted(Ss[k]); W, toW = model(X); S = badprimes(W)
pari('read("sieve.gp")')
w0 = toW(F(0)); fv = fvalue(w0, W); y0 = F(isqrt(fv.numerator), isqrt(fv.denominator))
den = w0.denominator * y0.denominator
Wl = '[' + ','.join(map(str, W)) + ']'
out = []
for q in pari.primes(int(pari.primepi(Q))):
    q = int(q)
    if q == 2 or q in S or den % q == 0: continue
    r = pari(f'QQ={q}; my(f=prod(i=1,5,x-{Wl}[i])*Mod(1,{q}),D0=[x-Mod({w0.numerator},{q})/{w0.denominator},Mod({y0.numerator},{q})/{y0.denominator}*x^0],N=subst(hyperellcharpoly(f),x,1)); [N,qorder(f,D0,N)]')
    out.append((q, int(r[0]), int(r[1])))
pickle.dump(out, open(f'ords_{k}.pkl', 'wb'))
for q, N, o in out: print(q, N, o, pari.factor(o))
