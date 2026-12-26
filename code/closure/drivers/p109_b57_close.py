"""Verify and close the 6 bound-5 RANK_ONE (ct_rank=4) Paper 109 hits in WSL."""
import json
import os
import pickle
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CLOS = ROOT / "logs" / "p109_closure"

res = json.loads((ROOT / "logs/p109_b57_ct_results.json").read_text(encoding="utf-8"))
hits = [r for r in res if r["status"] == "RANK_ONE"]
print(f"Verifying {len(hits)} bound-5 RANK_ONE certificates...", flush=True)

for r in hits:
    c = ROOT / f"evidence/p109_b57_ct/{r['id']}_cert.json"
    v = subprocess.run([sys.executable, str(ROOT / "ctpairing/verify.py"), str(c)], capture_output=True, text=True)
    assert v.returncode == 0, (r["id"], v.stdout[-200:], v.stderr[-200:])
    print(f"  VERIFY_OK {r['id']} (H={r['height']}): {v.stdout.strip().splitlines()[-1]}", flush=True)

tmap = {t["id"]: t for t in json.loads((ROOT / "logs/p109_b57_targets.json").read_text(encoding="utf-8"))["b5"]}
Ss = pickle.load(open(CLOS / "Ss.pkl", "rb"))
for r in hits:
    Ss[int(r["id"][1:])] = [Fraction(x) for x in tmap[r["id"]]["entries"]]
pickle.dump(Ss, open(CLOS / "Ss.pkl", "wb"))

keys = [int(r["id"][1:]) for r in hits]
zf = subprocess.run([sys.executable, "zerofac2.py"] + [str(k) for k in keys], cwd=str(CLOS), capture_output=True, text=True)
print(zf.stdout.strip(), flush=True)
assert zf.returncode == 0, zf.stderr


def run_one(r):
    sid = r["id"]
    key = int(sid[1:])
    log = ROOT / "logs" / f"p109_autoclose_{key}.log"
    t0 = time.time()
    env = dict(os.environ, SIEVE_WORKERS="4")
    with open(log, "w", encoding="utf-8") as f:
        pr = subprocess.run([sys.executable, "autoclose.py", str(key)], cwd=str(CLOS), stdout=f, stderr=subprocess.STDOUT, env=env, timeout=5400)
    dt = round(time.time() - t0, 1)
    txt = log.read_text(encoding="utf-8", errors="replace")
    v = [ln for ln in txt.splitlines() if ln.startswith("VERDICT")]
    return sid, key, r["height"], pr.returncode, dt, (v[-1] if v else txt[-300:])


out = []
closed = 0
with ThreadPoolExecutor(max_workers=4) as ex:
    for fut in as_completed([ex.submit(run_one, r) for r in hits]):
        sid, key, h, rc, dt, verdict = fut.result()
        if "CLOSED" in verdict:
            closed += 1
        out.append({"id": sid, "key": key, "height": h, "rc": rc, "sec": dt, "verdict": verdict})
        print(f"CLOSURE_DONE {sid} (H={h}) rc={rc} sec={dt} | {verdict}", flush=True)

out.sort(key=lambda x: (x["height"], x["id"]))
(ROOT / "logs/p109_b57_closure_results.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
print(f"B57_CLOSURE_DONE total={len(out)} closed={closed}", flush=True)
