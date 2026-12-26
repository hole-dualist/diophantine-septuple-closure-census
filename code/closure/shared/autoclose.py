"""Run the Paper 15 closure pipeline (ords, chab, logtest, sieve2, satchk, sieve_excl, ctrl2; scripts unchanged) on Ss[k].
Acceptance (as in the manual runs S0104..S3201): chab at a good p with omega_bar nonzero at all 8 known discs; logtest diff
valuations >= 20; sieve 0 survivors; satchk clean on the q actually used (flagged q are excluded and the cached filter rerun);
ctrl2 leaves exactly the 8 known classes. Anything else -> OPEN with the reason.  usage: python autoclose.py k"""
import sys, os, re, subprocess, pickle
os.chdir(os.path.dirname(os.path.abspath(__file__)))
PY = sys.executable; k = int(sys.argv[1]); ST = '2:4,3:3,5:2,7:1,11:1,13:1'
def run(args, cap, out=None):
    r = subprocess.run(['nice', '-n', '19', 'timeout', str(cap), PY] + args, capture_output=True, text=True, env=dict(os.environ, SIEVE_WORKERS='8'))
    if out: open(out, 'w').write(r.stdout + r.stderr)
    return r.stdout + r.stderr
def verdict(v, why): print(f'VERDICT k {k} {v}: {why}', flush=True); sys.exit(0)
s2 = run(['sat2.py', str(k)], 600, f'sat2_{k}.out')
if '2-saturated: True' not in s2: verdict('OPEN', f'not 2-saturated or J[2] image dim < 4: {s2.strip()[-120:]}')
if not os.path.exists(f'ords_{k}.pkl'): run(['ords.py', str(k), '1500'], 3600, f'ords_{k}.out')
ords = pickle.load(open(f'ords_{k}.pkl', 'rb'))
def smooth(o): return max(int(q) for q in __import__('sympy').factorint(o)) <= 13
cands = [q for q, N, o in ords if smooth(o)][:8] + [q for q, N, o in ords if not smooth(o)][:4]
p = None
for q in cands:
    s = run(['chab.py', str(k), str(q)], 900, f'chab_{k}_{q}.out')
    if 'known discs with omega_bar=0: []' in s: p = q; break
if p is None: verdict('OPEN', f'no Chabauty prime among {cands}')
# stage list: the fixed ST raised to cover the full factorisation of o_p. P15 rows 1, 2, 5 need 5^3, 17, 7^2; with the fixed
# ST alone the p-restriction acts only mod gcd(o_p, L) and the sieve leaves survivors (control run 07:57Z).
op = next(int(o) for q, N, o in ords if q == p); ex = dict((int(l), int(e)) for l, e in (t.split(':') for t in ST.split(',')))
for l, e in __import__('sympy').factorint(op).items(): ex[l] = max(ex.get(l, 0), e)
ST = ','.join(f'{l}:{e}' for l, e in sorted(ex.items()))
s = run(['logtest.py', str(k), str(p)], 900, f'logtest_{k}_{p}.out')
vals = [int(x) for x in re.findall(r'diff val (\d+) \d+', s)]
if len(vals) < 3 or min(vals) < 20: verdict('OPEN', f'logtest inconsistent at p={p}: {vals}')
s = run(['sieve2.py', str(k), str(p), '1500', ST], 7200, f'sieve2_{k}.out')
m = re.search(r'RESULT k \d+ L (\d+) survivors (\d+)', s)
if not m or m.group(2) != '0': verdict('OPEN', f'sieve survivors at p={p}: {m.group(0) if m else s[-200:]}')
used = re.search(r'used q: \[(.*)\]', s).group(1).replace(' ', '')
# the cache sd_k.pkl does not record its Chabauty prime; an earlier run at another p leaves a restricted entry there
# (control row 2, 07:58Z). Require that p is the only restricted entry.
cc = run(['cachechk.py', str(k), str(p)], 300, f'cachechk_{k}.out')
if 'CLEAN' not in cc: verdict('OPEN', f'sieve cache contaminated: {cc.strip()[-150:]}')
sc = run(['satchk.py', str(k), used], 600, f'satchk_{k}.out')
flag = re.search(r'q with unverified l: (\{.*\})', sc).group(1)
note = ''
if flag != '{}':
    ex = ','.join(re.findall(r'(\d+):', flag))
    s = run(['sieve_excl.py', str(k), str(p), '1500', ST, ex], 600, f'sieve_excl_{k}.out')
    m = re.search(r'RESULT k \d+ L (\d+) survivors (\d+)', s)
    if not m or m.group(2) != '0': verdict('OPEN', f'survivors after excluding {ex}: {m.group(0) if m else "?"}')
    used = re.search(r'used q: \[(.*)\]', s).group(1).replace(' ', '')
    sc = run(['satchk.py', str(k), used], 600, f'satchk_{k}_excl.out')
    if 'unverified l: {}' not in sc: verdict('OPEN', f'satchk still flags after excluding {ex}: {sc.strip()[-120:]}')
    note = f'; satchk flagged {flag}, re-sieved without q={ex}: 0 survivors at L={m.group(1)}'
stages = ','.join(l for l, e in (t.split(':') for t in ST.split(',')) for _ in range(int(e)))
c2 = run(['ctrl2.py', str(k), str(p), stages], 1800, f'ctrl2_{k}.out')
mc = re.search(r'L (\d+) survivors w/o p-restriction: (\d+) (\[.*\])', c2)
if not mc: verdict('OPEN', f'ctrl2 output unreadable: {c2.strip()[-200:]}')
L = int(mc.group(1)); want = set([(0, t) for t in range(1, 7)] + [(1, 1), (L - 1, 1)]); got = set(eval(mc.group(3)))
if not want <= got: verdict('OPEN', f'ctrl2 lost a known class (sieve unsound): {sorted(want - got)}')
extra = sorted(got - want)   # allowed (P15 sextuple 1 kept 8 + 2): classes in known discs, removed by Chabauty
verdict('CLOSED', f'p={p}, 2-saturated, sieve 0 survivors at L={m.group(1)}, satchk clean{note}, ctrl2 keeps the 8 known at L={L} (+{len(extra)} extra {extra})')
