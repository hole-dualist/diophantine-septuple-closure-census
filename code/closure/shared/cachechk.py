"""Sieve-cache check. sd_{k}.pkl stores A_q per q, restricted to the unknown discs only at the q that was the Chabauty prime
of the run that computed it; the file does not record that prime. An entry at q is unrestricted iff it contains the classes
of the 8 known points: (0, t) for t = 1..6 and (1, 1), (o_q - 1, 1) (the ctrl2 labelling). Prints the q whose entry lacks a
known class. A clean cache for a run at p has exactly {p} there.  usage: python cachechk.py k p"""
import pickle, sys
k, p = int(sys.argv[1]), int(sys.argv[2])
cache = pickle.load(open(f'sd_{k}.pkl', 'rb'))
restricted = []
for q, (N, o, L) in sorted(cache.items()):
    S = set(L); want = {(0, t) for t in range(1, 7)} | {(1 % o, 1), ((o - 1) % o, 1)}
    if not want <= S: restricted.append(q)
print('k', k, 'p', p, '#q', len(cache), 'entries lacking a known class:', restricted, 'CLEAN' if restricted == [p] else 'CONTAMINATED')
