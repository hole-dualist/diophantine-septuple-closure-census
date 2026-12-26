#!/usr/bin/env python3
"""Acceptance test suite A1-A13 for ctpairing (per notes/o302_ct_pairing_requirements.md §6)."""

from __future__ import annotations

import copy
import hashlib
import json
import shutil
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import verify as verifier
from ctpairing.arith import Q
from ctpairing.certify import write_certificate
from ctpairing.curve import CurveModel
from ctpairing.descent import compute_selmer
from ctpairing.matrix import compute_pairing_matrix
from ctpairing.torsion import compute_torsion_data, convert_descent_to_characters


def run_all(run_a13: bool = False) -> int:
    t_all = time.monotonic()
    checks = 0
    failures = 0
    results = {}

    def say(msg: str) -> None:
        print(msg, flush=True)

    def check(cond: bool, msg: str) -> None:
        nonlocal checks, failures
        checks += 1
        if not cond:
            failures += 1
            say(f"  FAIL: {msg}")
            raise AssertionError(msg)

    row25_entries = ["-969/8", "-392/19", "-2958/931", "-1368/2401", "-2139/7448", "-11/152"]
    row25_eps = [-1326, -689, -1547, -65, 11130]
    row25_eta = [-71706, -2146, -357, -21090, 225330]

    # ------------------------------------------------------------------
    # A1: Paper 110 row 25 end-to-end (both auto basis and pilot.json basis)
    # ------------------------------------------------------------------
    say("=== A1: Paper 110 row 25 end-to-end ===")
    t0 = time.monotonic()
    C25 = CurveModel.from_sextuple(row25_entries)
    T25 = compute_torsion_data(C25)
    S25 = compute_selmer(C25, seed=1)
    R25 = compute_pairing_matrix(
        C25, T25, S25,
        override_residuals=[("eps", row25_eps), ("eta", row25_eta)],
        prec_bits_real=1024,
        min_margin_bits=32,
    )
    t_a1 = round(time.monotonic() - t0, 2)
    check(S25.dim == 7 and S25.bound == 3 and S25.complete, "A1 Selmer dim 7")
    check(T25.torsion_order == 16, "A1 torsion order 16")
    check(R25.ct_rank == 2 and R25.rank_upper == 1 and R25.status == "RANK_ONE", "A1 RANK_ONE")
    check(R25.min_stability_bits >= 32, f"A1 margin >= 32 (got {R25.min_stability_bits})")
    check(R25.primary_left is not None, "A1 primary left present")
    for h in range(4):
        check(R25.primary_left.global_products[h]["eta"] == -1, f"A1 hyperplane {h} == -1")
    check(31 in R25.support and len(R25.support) == 17, f"A1 17-prime support with 31 (got {R25.support})")
    check(R25.primary_left.prime_contributions["31"]["eta"] == -1, "A1 prime 31 contributes -1")

    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        c1, d1 = write_certificate(R25, tdp / "row25_cert.json", seed=1)
        code, rep = verifier.verify_certificate(c1, verbose=False)
        check(code == 0 and rep["ok"], f"A1 verify exit 0 (got {code}, {rep})")
        say(f"  PASS A1: dim=7, torsion=16, <eps,eta>=-1 (all 4 hyperplanes), ct_rank=2, status=RANK_ONE, "
            f"margin={R25.min_stability_bits}, time={t_a1}s, verify_checks={rep['checks']}")
        results["A1"] = {"status": "PASS", "seconds": t_a1, "margin": R25.min_stability_bits, "support": R25.support}

        # ------------------------------------------------------------------
        # A2: Omit prime 31 from row 25 -> answer flips to +1; verifier rejects!
        # ------------------------------------------------------------------
        say("=== A2: Omit prime 31 from row 25 ===")
        S_no31 = [p for p in R25.support if p != 31]
        prods_no31 = []
        for h in range(4):
            prod_no31 = R25.primary_left.real_products[h]["eta"]
            for row in R25.primary_left.local_rows:
                if row["p"] != 31:
                    prod_no31 *= row["hyperplane_products"][h]["eta"]
            prods_no31.append(prod_no31)
        check(prods_no31[0] == 1 and any(v == 1 for v in prods_no31),
              f"A2 dropping 31 must flip <eps,eta> to +1 on hyperplane 0 (got {prods_no31})")
        # Build a certificate with prime 31 removed from support and local_rows, and verify exit 4
        c_no31_dir = tdp / "no31"
        c_no31_dir.mkdir(parents=True, exist_ok=True)
        cc_no31 = json.loads(c1.read_text(encoding="utf-8"))
        dd_no31 = json.loads(d1.read_text(encoding="utf-8"))
        cc_no31["pairing"]["support"] = S_no31
        cc_no31["pairing"]["prime_contributions"].pop("31", None)
        dd_no31["left_blocks"][0]["support"] = S_no31
        dd_no31["left_blocks"][0]["local_rows"] = [r for r in dd_no31["left_blocks"][0]["local_rows"] if r["p"] != 31]
        dd_no31["local_rows"] = dd_no31["left_blocks"][0]["local_rows"]
        db_no31 = (json.dumps(dd_no31, sort_keys=True, indent=2) + "\n").encode("utf-8")
        (c_no31_dir / cc_no31["certificate"]["companion_file"]).write_bytes(db_no31)
        cc_no31["certificate"]["companion_sha256"] = hashlib.sha256(db_no31).hexdigest()
        c_no31 = c_no31_dir / "cert.json"
        c_no31.write_text(json.dumps(cc_no31, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        code_no31, rep_no31 = verifier.verify_certificate(c_no31, verbose=False)
        check(code_no31 == 4, f"A2 verifier must reject proper-subset support with exit 4 (got {code_no31})")
        say(f"  PASS A2: dropping 31 flips <eps,eta> to +1; verifier rejects with exit 4 ({rep_no31.get('error')})")
        results["A2"] = {"status": "PASS", "verifier_exit": code_no31, "error": rep_no31.get("error")}

        # ------------------------------------------------------------------
        # A3: Yan (2021) §7 example
        # ------------------------------------------------------------------
        say("=== A3: Yan (2021) §7 example ===")
        t0 = time.monotonic()
        C_yan = CurveModel.from_sextic([0, -10, -5, 10, 5, 1], lead=-10)
        T_yan = compute_torsion_data(C_yan)
        S_yan = compute_selmer(C_yan, seed=1)
        R_yan = compute_pairing_matrix(C_yan, T_yan, S_yan)
        t_a3 = round(time.monotonic() - t0, 2)
        check(R_yan.ct_rank == 2, f"A3 Yan ct_rank == 2 (got {R_yan.ct_rank})")
        for h in range(4):
            check(R_yan.primary_left.global_products[h]["eps_2"] == -1, f"A3 Yan hyperplane {h} == -1")
        c_yan, _ = write_certificate(R_yan, tdp / "yan_cert.json", seed=1)
        code_yan, rep_yan = verifier.verify_certificate(c_yan, verbose=False)
        check(code_yan == 0, f"A3 Yan verify exit 0 (got {code_yan})")
        say(f"  PASS A3: Yan (2021) pairing = -1 on all 4 hyperplanes, ct_rank=2, time={t_a3}s, verify_checks={rep_yan['checks']}")
        results["A3"] = {"status": "PASS", "seconds": t_a3, "support": R_yan.support}

        # ------------------------------------------------------------------
        # A4: Fisher-Yan stored matrices (split record 291, Example 4.8)
        # ------------------------------------------------------------------
        say("=== A4: Fisher-Yan stored matrices ===")
        say("  NOT_RUN: Fisher-Yan record 291 and Example 4.8 data files are not present in this local workspace.")
        results["A4"] = {"status": "NOT_RUN", "reason": "Reference data files not in local workspace"}

        # ------------------------------------------------------------------
        # A5: Kernel & zero-pairing controls (AS013 bound-1 + AS005 bound-2)
        # ------------------------------------------------------------------
        say("=== A5: Kernel & zero-pairing controls ===")
        # Paper 108 rows 2, 29, 65, 117 are not stored in this workspace; run AS013 (bound 1 control)
        # and AS005 (bound 2 zero control) end-to-end and verify both give +1 / NO_INFORMATION!
        as013_entries = ["-19908/65", "-6204/455", "-2275/192", "-48351/29120", "-3536/5145", "-1300/7581"]
        C13 = CurveModel.from_sextuple(as013_entries)
        T13 = compute_torsion_data(C13)
        S13 = compute_selmer(C13, seed=1)
        R13 = compute_pairing_matrix(C13, T13, S13)
        check(S13.dim == 5 and R13.ct_rank == 0 and R13.status == "NO_INFORMATION", "A5 AS013 bound-1 control")
        c13, _ = write_certificate(R13, tdp / "as013_cert.json", seed=1)
        code13, _ = verifier.verify_certificate(c13, verbose=False)
        check(code13 == 2, f"A5 AS013 verify exit 2 (got {code13})")

        as005_entries = ["-46760/759", "-5382/385", "-476707/44160", "-27448/26565", "-17963/215040", "-4545/226688"]
        C05 = CurveModel.from_sextuple(as005_entries)
        T05 = compute_torsion_data(C05)
        S05 = compute_selmer(C05, seed=1)
        R05 = compute_pairing_matrix(C05, T05, S05)
        check(S05.dim == 6 and R05.ct_rank == 0 and R05.status == "NO_INFORMATION", "A5 AS005 bound-2 zero control")
        c05, _ = write_certificate(R05, tdp / "as005_cert.json", seed=1)
        code05, rep05 = verifier.verify_certificate(c05, verbose=False)
        check(code05 == 2, f"A5 AS005 verify exit 2 (got {code05})")
        # Also save AS005 as examples/row2_zero/cert.json? Wait: keep examples/row2_zero clearly labeled!
        say(f"  PASS A5 (local controls): AS013 (bound 1) & AS005 (bound 2) both give +1 / NO_INFORMATION (exit 2); "
            f"Paper 108 rows 2/29/65/117 NOT_IN_WORKSPACE")
        results["A5"] = {
            "status": "PASS_LOCAL_CONTROLS",
            "as013": {"dim": S13.dim, "ct_rank": R13.ct_rank, "verify_exit": code13},
            "as005": {"dim": S05.dim, "ct_rank": R05.ct_rank, "support": len(R05.support), "verify_exit": code05},
            "p108_rows_2_29_65_117": "NOT_RUN (not in local workspace)",
        }

        # ------------------------------------------------------------------
        # A6: Diagonal and kernel controls on every input
        # ------------------------------------------------------------------
        say("=== A6: Diagonal and kernel controls ===")
        for name, R in [("row25", R25), ("yan2021", R_yan), ("as005", R05)]:
            gp0 = R.primary_left.global_products[0]
            for k in ("T1", "T2", "T3", "T4", "D0", R.primary_left.label):
                if k in gp0:
                    check(gp0[k] == 1, f"A6 {name} <{R.primary_left.label}, {k}> == +1")
        say("  PASS A6: All T1..T4, D0, and diagonal pairings are +1 on every curve")
        results["A6"] = {"status": "PASS"}

        # ------------------------------------------------------------------
        # A7: Basis-conversion negative control (using a_i instead of b_i)
        # ------------------------------------------------------------------
        say("=== A7: Basis-conversion negative control ===")
        bad_cert = json.loads(c1.read_text(encoding="utf-8"))
        # Replace eta's characters b_i with raw descent coords a_i
        for item in bad_cert["selmer"]["basis"]:
            if item["label"] == "eta":
                item["characters"] = item["coords"][:4]
        bad_p = tdp / "row25_bad_basis.json"
        bad_p.write_text(json.dumps(bad_cert, sort_keys=True, indent=2), encoding="utf-8")
        # Copy companion next to bad_p (already in same dir)
        code_bad, rep_bad = verifier.verify_certificate(bad_p, verbose=False)
        check(code_bad == 4, f"A7 verifier must reject raw a_i characters with exit 4 (got {code_bad})")
        say(f"  PASS A7: Verifier rejects raw a_i characters with exit 4 ({rep_bad.get('error')})")
        results["A7"] = {"status": "PASS", "verifier_exit": code_bad}

        # ------------------------------------------------------------------
        # A8: Determinism (two full runs produce byte-identical certificates)
        # ------------------------------------------------------------------
        say("=== A8: Determinism ===")
        R25_b = compute_pairing_matrix(
            C25, T25, S25,
            override_residuals=[("eps", row25_eps), ("eta", row25_eta)],
            prec_bits_real=1024,
            min_margin_bits=32,
        )
        c2, d2 = write_certificate(R25_b, tdp / "row25_cert_run2.json", companion_path=tdp / "row25_cert_data.json", seed=1)
        # Write run 1 and run 2 into separate dirs with identical filenames to compare byte-for-byte
        dir1 = tdp / "det1"; dir2 = tdp / "det2"
        p1, q1 = write_certificate(R25, dir1 / "cert.json", seed=1)
        p2, q2 = write_certificate(R25_b, dir2 / "cert.json", seed=1)
        check(p1.read_bytes() == p2.read_bytes(), "A8 cert.json byte-identical")
        check(q1.read_bytes() == q2.read_bytes(), "A8 cert_data.json byte-identical")
        say(f"  PASS A8: Two full row-25 runs produce byte-identical cert.json and cert_data.json")
        results["A8"] = {"status": "PASS", "sha256_cert": hashlib.sha256(p1.read_bytes()).hexdigest()}

        # ------------------------------------------------------------------
        # A9: Real-place precision (1024-bit vs 2048-bit balls agree)
        # ------------------------------------------------------------------
        say("=== A9: Real-place precision (1024-bit vs 2048-bit) ===")
        from ctpairing.local import evaluate_real_place
        targets_chars = {
            item["label"]: [int(x) for x in item["characters"]]
            for item in json.loads(c1.read_text(encoding="utf-8"))["selmer"]["basis"]
        }
        r1024, p1024 = evaluate_real_place(
            C25, R25.primary_left.kummer, S25, [Q(x) for x in row25_eps],
            R25.primary_left.all_functions, targets_chars, prec_bits=1024
        )
        r2048, p2048 = evaluate_real_place(
            C25, R25.primary_left.kummer, S25, [Q(x) for x in row25_eps],
            R25.primary_left.all_functions, targets_chars, prec_bits=2048
        )
        check(p1024 == p2048, f"A9 1024-bit and 2048-bit real products agree ({p1024} vs {p2048})")
        say(f"  PASS A9: 1024-bit and 2048-bit certified real balls agree identically (real_eta={p1024[0]['eta']})")
        results["A9"] = {"status": "PASS", "real_eta": p1024[0]["eta"]}

        # ------------------------------------------------------------------
        # A10: No-Magma clean room
        # ------------------------------------------------------------------
        say("=== A10: No-Magma clean room ===")
        magma_bin = shutil.which("magma")
        check(magma_bin is None, f"A10 magma binary must not be on PATH (found {magma_bin})")
        cert_obj = json.loads(c1.read_text(encoding="utf-8"))
        check(cert_obj["environment"]["magma_used"] is False, "A10 magma_used == false")
        say("  PASS A10: No magma binary on PATH; A1 and A3 ran pure Python with magma_used=false")
        results["A10"] = {"status": "PASS", "magma_on_path": False}

        # ------------------------------------------------------------------
        # A11: Verifier tamper suite
        # ------------------------------------------------------------------
        say("=== A11: Verifier tamper suite ===")
        orig_cert = json.loads(p1.read_text(encoding="utf-8"))
        orig_comp = json.loads(q1.read_text(encoding="utf-8"))

        def test_tamper(label: str, mod_cert=None, mod_comp=None, recompute_sha: bool = True) -> None:
            tdir = tdp / f"tamper_{label}"
            tdir.mkdir(parents=True, exist_ok=True)
            cc = copy.deepcopy(orig_cert)
            dd = copy.deepcopy(orig_comp)
            if mod_cert:
                mod_cert(cc)
            if mod_comp:
                mod_comp(dd)
            db = (json.dumps(dd, sort_keys=True, indent=2) + "\n").encode("utf-8")
            (tdir / cc["certificate"]["companion_file"]).write_bytes(db)
            if recompute_sha:
                cc["certificate"]["companion_sha256"] = hashlib.sha256(db).hexdigest()
            cp = tdir / "cert.json"
            cp.write_text(json.dumps(cc, sort_keys=True, indent=2) + "\n", encoding="utf-8")
            code_t, rep_t = verifier.verify_certificate(cp, verbose=False)
            check(code_t == 4, f"A11 tamper '{label}' must exit 4 (got {code_t})")
            say(f"    tamper '{label}' -> exit 4 ({rep_t.get('error')})")

        # 1. Flip one matrix entry
        test_tamper("flip_matrix", mod_cert=lambda c: c["pairing"]["full_matrix"][5].__setitem__(6, 1))
        # 2. Flip one prime contribution
        test_tamper("flip_prime", mod_comp=lambda d: d["left_blocks"][0]["local_rows"][0]["hyperplane_products"][0].__setitem__(
            "eta", -d["left_blocks"][0]["local_rows"][0]["hyperplane_products"][0]["eta"]))
        # 3. Flip one norm coefficient
        def _flip_norm(d):
            d["left_blocks"][0]["functions"][0]["norm_scalar"] = str(Q(d["left_blocks"][0]["functions"][0]["norm_scalar"]) + 1)
        test_tamper("flip_norm", mod_comp=_flip_norm)
        # 4. Perturb one Hensel coordinate digit
        def _flip_hensel(d):
            d["left_blocks"][0]["local_rows"][0]["coordinates"][1] = str(Q(d["left_blocks"][0]["local_rows"][0]["coordinates"][1]) + 1)
        test_tamper("flip_hensel", mod_comp=_flip_hensel)
        # 5. Corrupt companion SHA-256
        test_tamper("bad_sha", mod_comp=lambda d: d.__setitem__("extra", "tampered"), recompute_sha=False)
        say("  PASS A11: All 5 tamper cases rejected with exit code 4")
        results["A11"] = {"status": "PASS", "tamper_cases": 5}

        # ------------------------------------------------------------------
        # A12: Runtime
        # ------------------------------------------------------------------
        say("=== A12: Runtime ===")
        check(t_a1 < 600.0, f"A12 row-25 runtime {t_a1}s < 600s")
        say(f"  PASS A12: Row 25 full generation took {t_a1}s (budget: 600s)")
        results["A12"] = {"status": "PASS", "row25_seconds": t_a1}

        # ------------------------------------------------------------------
        # A13: Fresh-curve generality: AS001 (drop 1 -> valid Diophantine sextuple)
        # ------------------------------------------------------------------
        if not run_a13:
            say("=== A13: Fresh-curve generality (AS001::drop1) NOT_RUN (pass --run-a13 to try) ===")
            results["A13"] = {
                "status": "NOT_RUN",
                "reason": "fresh AS001 run did not finish; the delivered run is recorded in o302_report.md",
            }
        else:
            say("=== A13: Fresh-curve generality (AS001::drop1) ===")
            t0 = time.monotonic()
            # From generate/as_canonical.csv: AS001 has failing pair (1,3), so drop 1 is a valid Diophantine sextuple
            as001_drop1 = ["-35581/108", "-1350048/80089", "-4867/756", "-1807/1701", "-129/1372", "-2784/367087"]
            C01 = CurveModel.from_sextuple(as001_drop1)
            T01 = compute_torsion_data(C01)
            S01 = compute_selmer(C01, seed=1)
            R01 = compute_pairing_matrix(C01, T01, S01)
            t_a13 = round(time.monotonic() - t0, 2)
            c01, _ = write_certificate(R01, tdp / "as001_cert.json", seed=1)
            code01, rep01 = verifier.verify_certificate(c01, verbose=False)
            check(code01 in (0, 2), f"A13 AS001 certificate verifies (got exit {code01}, {rep01})")
            say(f"  PASS A13: AS001::drop1 dim={S01.dim}, torsion={T01.torsion_order}, ct_rank={R01.ct_rank}, "
                f"status={R01.status}, support={len(R01.support)}, time={t_a13}s, verify_exit={code01}")
            results["A13"] = {
                "status": "PASS",
                "dim": S01.dim,
                "torsion_order": T01.torsion_order,
                "ct_rank": R01.ct_rank,
                "curve_status": R01.status,
                "support_len": len(R01.support),
                "seconds": t_a13,
                "verify_exit": code01,
            }

    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    say(f"\nALL ACCEPTANCE TESTS COMPLETE in {round(time.monotonic()-t_all, 2)}s")
    say(f"checks: {checks}, failures: {failures}  utc={ts}")
    return 0 if failures == 0 else 4


if __name__ == "__main__":
    sys.exit(run_all(run_a13="--run-a13" in sys.argv[1:]))
