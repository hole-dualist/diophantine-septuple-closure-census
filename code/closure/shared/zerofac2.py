"""Paper 15 zero-factor check (paper4v2/supp/code/zerofac.py, same test) for chabnew Ss entries: all x_i x_j + 1 squares,
and for each i, e = -1/x_i is not in X and some x_j e + 1 (j != i) is a nonsquare; also prod x_i is not a square
(so C_X has no rational points at infinity).  usage: python zerofac2.py k [k...]"""
import pickle, sys
from fractions import Fraction as F
from math import isqrt
sq = lambda q: q >= 0 and isqrt(q.numerator) ** 2 == q.numerator and isqrt(q.denominator) ** 2 == q.denominator
Ss = pickle.load(open('Ss.pkl', 'rb'))
for k in map(int, sys.argv[1:]):
    X = sorted(Ss[k])
    assert len(set(X)) == 6 and 0 not in X and all(sq(a * b + 1) for a in X for b in X if a != b), k
    nb = []
    for x in X:
        e = -1 / x
        bad = [y for y in X if y != x and not sq(y * e + 1)]
        assert bad and e not in X, (k, x)
        nb.append(len(bad))
    P = F(1)
    for x in X: P *= x
    assert not sq(P), (k, 'prod square')
    print('k', k, 'pairwise squares OK; zero-factor excluded; #nonsquare factors per i', nb, '; prod x_i nonsquare')
