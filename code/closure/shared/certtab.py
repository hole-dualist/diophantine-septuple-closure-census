"""Certificate table for chabnew closures: k, entries, p, #J(F_p), ord D0 mod p, unknown discs, logtest, sieve L and survivors,
satchk, ctrl2 count. Reads the *_k*.out files written by chab/logtest/sieve2/satchk/ctrl2. usage: python certtab.py k:p [k:p ...]"""
import sys, pickle, re, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
Ss = pickle.load(open('Ss.pkl', 'rb'))
def rd(f): return open(f).read() if os.path.exists(f) else ''
print('| k | sextuple | p | #J(F_p) | ord D0 | unknown discs | sieve L (survivors) | max q | satchk | ctrl2 |')
for kp in sys.argv[1:]:
    k, p = map(int, kp.split(':'))
    ch = rd(f'chab_{k}_{p}.out') or rd(f'chab_{k}.out'); sv = rd(f'sieve2_{k}.out'); ct = rd(f'ctrl2_{k}.out'); sc = rd(f'satchk_{k}.out')
    nJ = re.search(r'#J\(F_p\) (\d+)', ch); ud = re.search(r'unknown discs (\d+)', ch); bad = re.search(r'omega_bar=0: (\[.*?\])', ch)
    od = [l.split() for l in rd(f'ords_{k}.out').splitlines() if l.split()[:1] == [str(p)]]
    res = re.search(r'RESULT k \d+ L (\d+) survivors (\d+)', sv); used = re.search(r'used q: \[(.*)\]', sv)
    c2 = re.search(r'survivors w/o p-restriction: (\d+)', ct)
    print(f"| {k} | {' '.join(str(x) for x in Ss[k])} | {p} | {nJ.group(1) if nJ else '?'} | {od[0][2] if od else '?'} | "
          f"{ud.group(1) if ud else '?'} (bad known {bad.group(1) if bad else '?'}) | {res.group(1) if res else '?'} ({res.group(2) if res else '?'}) | "
          f"{max(map(int, used.group(1).split(','))) if used else '?'} | {'clean' if '{}' in sc else sc.strip().splitlines()[-1] if sc else '?'} | {c2.group(1) if c2 else '?'} |")
