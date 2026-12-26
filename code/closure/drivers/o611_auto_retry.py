"""o611 closure driver: unchanged Paper 15/253 scripts with logtest prime retry.

Usage: python auto_retry.py k
Reads Ss.pkl key k; writes per-step logs and result_k.json. A row is CLOSED
only if all steps pass; otherwise OPEN with exact gate.
"""
import json
import os
import pickle
import re
import subprocess
import sys
from math import gcd

os.chdir(os.path.dirname(os.path.abspath(__file__)))
PY = sys.executable
k = int(sys.argv[1])
ST_FIXED = '2:4,3:3,5:2,7:1,11:1,13:1'
RESULT = f'result_{k}.json'
record = {'k': k, 'status': 'OPEN', 'gate': None, 'failed_primes': []}
CTRL_OVERRIDES = {}
if os.path.exists('ctrl_overrides.json'):
    CTRL_OVERRIDES = json.load(open('ctrl_overrides.json', encoding='utf-8'))


def save():
    with open(RESULT, 'w', encoding='utf-8') as f:
        json.dump(record, f, indent=2, sort_keys=True)
        f.write('\n')


def run(args, cap, out):
    try:
        cp = subprocess.run(['nice', '-n', '19', 'timeout', str(cap), PY] + args,
                            capture_output=True, text=True,
                            env=dict(os.environ, SIEVE_WORKERS='8'))
        txt = cp.stdout + cp.stderr
        rc = cp.returncode
    except Exception as e:
        txt = str(e)
        rc = -1
    with open(out, 'w', encoding='utf-8') as f:
        f.write(txt)
    return txt, rc


def open_gate(gate):
    record['status'] = 'OPEN'
    record['gate'] = gate
    save()
    print('O611_ROW', k, 'OPEN', gate, flush=True)
    sys.exit(0)


def main():
    s2, _ = run(['sat2.py', str(k)], 600, f'sat2_{k}.out')
    if '2-saturated: True' not in s2:
        open_gate('sat2_not_2_saturated_or_J2_dim_lt_4: ' + s2.strip()[-150:])
    record['sat2'] = True
    save()

    if not os.path.exists(f'ords_{k}.pkl'):
        o, _ = run(['ords.py', str(k), '1500'], 1200, f'ords_{k}.out')
        if not os.path.exists(f'ords_{k}.pkl'):
            open_gate('ords_failed: ' + o.strip()[-150:])
    ords = pickle.load(open(f'ords_{k}.pkl', 'rb'))

    def smooth(o):
        from sympy import factorint
        return max(int(x) for x in factorint(o)) <= 13

    cands = [q for q, N, o in ords if smooth(o)][:8] + \
            [q for q, N, o in ords if not smooth(o)][:4]
    p = None
    chab_failures = []
    for q in cands:
        c, _ = run(['chab.py', str(k), str(q)], 900, f'chab_{k}_{q}.out')
        if 'known discs with omega_bar=0: []' not in c:
            chab_failures.append({'p': q, 'gate': 'known_disc_omega_zero'})
            continue
        l, _ = run(['logtest.py', str(k), str(q)], 900,
                   f'logtest_{k}_{q}.out')
        vals = [int(x) for x in re.findall(r'diff val (\d+) \d+', l)]
        if len(vals) < 3 or min(vals) < 20:
            chab_failures.append({'p': q, 'gate': 'logtest_inconsistent',
                                  'vals': vals})
            record['failed_primes'].append(
                {'p': q, 'gate': 'logtest_inconsistent', 'vals': vals})
            save()
            continue
        p = q
        record['chab_logtest_vals'] = vals
        break
    if p is None:
        open_gate('no_chabauty_prime_after_logtest_retry: '
                  + json.dumps(chab_failures[-3:]))

    record['p'] = p
    chtxt = open(f'chab_{k}_{p}.out', encoding='utf-8').read()
    mj = re.search(r'#J\(F_p\) (\d+)', chtxt)
    mv = re.search(r'val L (\d+) (\d+)  alpha mod p (\d+) \+ O\(\d+\)  '
                   r'beta mod p (\d+)', chtxt)
    munk = re.search(r'unknown discs (\d+)', chtxt)
    record['chabauty'] = {
        'p': p,
        'j_fp': int(mj.group(1)) if mj else None,
        'val_L': [int(mv.group(1)), int(mv.group(2))] if mv else None,
        'alpha_beta': [int(mv.group(3)), int(mv.group(4))] if mv else None,
        'unknown_discs': int(munk.group(1)) if munk else None,
        'known_discs_omega_zero': [],
    }
    save()

    op = next(int(o) for q, N, o in ords if q == p)
    from sympy import factorint
    ex = dict((int(l), int(e)) for l, e in
              (t.split(':') for t in ST_FIXED.split(',')))
    for l, e in factorint(op).items():
        ex[l] = max(ex.get(l, 0), e)
    ST = ','.join(f'{l}:{e}' for l, e in sorted(ex.items()))
    s, _ = run(['sieve2.py', str(k), str(p), '1500', ST], 1500,
               f'sieve2_{k}_{p}.out')
    m = re.search(r'RESULT k \d+ L (\d+) survivors (\d+)', s)
    stages = [[int(a), int(b)] for a, b in
              re.findall(r'L=(\d+) survivors (\d+)', s)]
    if not m or m.group(2) != '0':
        record['stages'] = stages
        open_gate('sieve_survivors_nonzero: '
                  + (m.group(0) if m else s.strip()[-200:]))
    used = re.search(r'used q: \[(.*)\]', s).group(1).replace(' ', '')
    used_list = [int(x) for x in used.split(',') if x]
    record.update({'stages': stages, 'L': int(m.group(1)),
                   'used_q_count': len(used_list), 'used_q_hash': hash(used)})
    save()

    cc, _ = run(['cachechk.py', str(k), str(p)], 300, f'cachechk_{k}.out')
    if 'CLEAN' not in cc:
        open_gate('sieve_cache_contaminated: ' + cc.strip()[-150:])
    record['cachechk'] = 'CLEAN'

    sc, _ = run(['satchk.py', str(k), used], 600, f'satchk_{k}.out')
    fm = re.search(r'q with unverified l: (\{.*\})', sc)
    flag = fm.group(1) if fm else '{}'
    note = ''
    if flag != '{}':
        exq = ','.join(re.findall(r'(\d+):', flag))
        s, _ = run(['sieve_excl.py', str(k), str(p), '1500', ST, exq],
                   600, f'sieve_excl_{k}.out')
        m = re.search(r'RESULT k \d+ L (\d+) survivors (\d+)', s)
        if not m or m.group(2) != '0':
            open_gate('sieve_excl_survivors: ' + (m.group(0) if m else '?'))
        used = re.search(r'used q: \[(.*)\]', s).group(1).replace(' ', '')
        used_list = [int(x) for x in used.split(',') if x]
        sc, _ = run(['satchk.py', str(k), used], 600, f'satchk_{k}_excl.out')
        if 'q with unverified l: {}' not in sc:
            open_gate('satchk_still_flags_after_excl: ' + sc.strip()[-150:])
        note = f'satchk flagged {flag}; re-sieved without q={exq}'
        record['L'] = int(m.group(1))
        record['used_q_count'] = len(used_list)
        record['flagged_q_excluded'] = exq
    record['satchk_unverified'] = {}
    record['satchk_note'] = note
    save()

    rows_cfg = CTRL_OVERRIDES.get('rows', {})
    if str(k) in rows_cfg:
        entry = rows_cfg[str(k)]
        ctrl_stages = [int(x) for x in
                       (entry['stages'] if isinstance(entry, dict) else entry)]
    else:
        ctrl_stages = [int(l) for l, e in
                       (t.split(':') for t in ST.split(','))
                       for _ in range(int(e))]
    stages_flat = ','.join(str(x) for x in ctrl_stages)
    record['ctrl_stages'] = ctrl_stages
    c2, _ = run(['ctrl2.py', str(k), str(p), stages_flat], 1800,
                f'ctrl2_{k}.out')
    mc = re.search(r'L (\d+) survivors w/o p-restriction: (\d+) '
                   r'(\[.*\])', c2)
    if not mc:
        open_gate('ctrl2_output_unreadable: ' + c2.strip()[-200:])
    L = int(mc.group(1))
    got = set(eval(mc.group(3)))
    want = {(0, t) for t in range(1, 7)} | {(1, 1), (L - 1, 1)}
    if not want <= got:
        open_gate('ctrl2_lost_known_class: ' + str(sorted(want - got)))
    extra = sorted(got - want)
    record.update({'ctrl_L': L,
                   'ctrl_survivor_count': len(got),
                   'ctrl_extra_count': len(extra),
                   'ctrl_survivor_classes': [list(x) for x in sorted(got)],
                   'status': 'CLOSED', 'gate': None})
    save()
    print('O611_ROW', k, 'CLOSED', f'p={p} L={record["L"]} '
          f'extra={len(extra)}', flush=True)


if __name__ == '__main__':
    main()
