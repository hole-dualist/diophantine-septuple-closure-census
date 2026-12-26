#!/usr/bin/env python3
"""Standard-library verifier for the closure-census evidence repository (o655).

Run from the repository root:
  python verify_closure.py --data .
  python verify_closure.py --row S0012
"""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import importlib.util
import io
import json
import lzma
import math
import os
import re
import sys
import tarfile
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

KNOWN_FIXED_STAGES = {2: 4, 3: 3, 5: 2, 7: 1, 11: 1, 13: 1}


class CheckError(Exception):
    pass


def need(cond, *msg) -> None:
    if not cond:
        raise CheckError(" ".join(str(x) for x in msg))


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_square_q(q) -> bool:
    q = Fraction(q)
    if q < 0:
        return False
    n, d = q.numerator, q.denominator
    return math.isqrt(n) ** 2 == n and math.isqrt(d) ** 2 == d


def sqrt_q(q) -> Fraction:
    q = Fraction(q)
    need(is_square_q(q), "not a rational square", q)
    return Fraction(math.isqrt(q.numerator), math.isqrt(q.denominator))


def is_prime(n: int) -> bool:
    n = int(n)
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def factor_small(n: int) -> dict[int, int]:
    n = abs(int(n))
    out: dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d = 3 if d == 2 else d + 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def vp(n: int, l: int) -> int:
    c = 0
    while n % l == 0:
        n //= l
        c += 1
    return c


def compute_height(entries: list[str]) -> int:
    return max(max(abs(Fraction(x).numerator), Fraction(x).denominator) for x in entries)


def gf2_rank(mat: list[list[int]]) -> int:
    basis: dict[int, int] = {}
    for row in mat:
        z = 0
        for j, v in enumerate(row):
            if v & 1:
                z |= 1 << j
        for pv in sorted(basis, reverse=True):
            if (z >> pv) & 1:
                z ^= basis[pv]
        if z:
            basis[z.bit_length() - 1] = z
    return len(basis)


# --------------------------- manifest / archives ---------------------------

def parse_manifest(text: str) -> list[tuple[str, int, str]]:
    out = []
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.split(" ", 2)
        need(len(parts) == 3, "bad manifest line", line[:80])
        hx, sz, name = parts
        need(re.fullmatch(r"[0-9a-f]{64}", hx) is not None, "bad manifest hash", hx)
        need(sz.isdigit(), "bad manifest size", sz)
        need(name and not name.startswith("/") and ".." not in name.split("/") and "\\" not in name, "bad manifest path", name)
        out.append((name, int(sz), hx))
    need(out == sorted(out, key=lambda x: x[0].encode()), "manifest not sorted by path")
    names = [x[0] for x in out]
    need(len(names) == len(set(names)), "duplicate manifest path")
    return out


def verify_outer_manifest(data: Path) -> list[tuple[str, int, str]]:
    mp = data / "MANIFEST.sha256"
    need(mp.exists(), "missing MANIFEST.sha256")
    manifest = parse_manifest(mp.read_text(encoding="utf-8"))
    expected = {name for name, _, _ in manifest}
    actual = set()
    for p in data.rglob("*"):
        if not p.is_file():
            continue
        rel = p.relative_to(data).as_posix()
        if rel == "MANIFEST.sha256" or rel.startswith(".git/"):
            continue
        actual.add(rel)
    need(actual == expected, "manifest path set mismatch", sorted(expected ^ actual)[:10])
    for name, sz, hx in manifest:
        p = data / name
        need(p.stat().st_size == sz, "manifest size mismatch", name, p.stat().st_size, sz)
        need(sha256_file(p) == hx, "manifest hash mismatch", name)
    return manifest


def load_tar_xz(path: Path) -> dict[str, bytes]:
    need(path.exists(), "missing archive", path.name)
    out: dict[str, bytes] = {}
    with tarfile.open(path, "r:xz") as tf:
        for m in tf.getmembers():
            need(m.isfile(), "non-regular archive member", path.name, m.name)
            name = m.name
            need(name and not name.startswith("/") and "\\" not in name, "unsafe member name", name)
            need(all(part not in ("", ".", "..") for part in name.split("/")), "unsafe member name", name)
            need(name not in out, "duplicate archive member", name)
            f = tf.extractfile(m)
            need(f is not None, "unreadable member", name)
            out[name] = f.read()
    return out


def verify_member_manifest(entries: dict[str, bytes], manifest_name: str) -> None:
    need(manifest_name in entries, "missing member manifest", manifest_name)
    manifest = parse_manifest(entries[manifest_name].decode("utf-8"))
    listed = {name for name, _, _ in manifest}
    actual = set(entries) - {manifest_name}
    need(listed == actual, "member manifest path mismatch", manifest_name, sorted(listed ^ actual)[:10])
    for name, sz, hx in manifest:
        b = entries[name]
        need(len(b) == sz and sha256_bytes(b) == hx, "member manifest mismatch", manifest_name, name)


# --------------------------- small helpers ---------------------------

def read_varint(buf: bytes, pos: int) -> tuple[int, int]:
    shift = 0
    val = 0
    start = pos
    while True:
        need(pos < len(buf), "varint truncated")
        b = buf[pos]
        pos += 1
        val |= (b & 127) << shift
        if not (b & 128):
            need(not (pos - start > 1 and b == 0), "non-canonical varint")
            return val, pos
        shift += 7
        need(shift <= 63, "varint too long")


def decode_constraints_bin(raw: bytes) -> dict[int, tuple[int, int, int, dict[int, set[int]]]]:
    pos = 0

    def rv() -> int:
        nonlocal pos
        v, pos = read_varint(raw, pos)
        return v

    n = rv()
    need(0 < n < 10000, "constraint table prime count", n)
    out: dict[int, tuple[int, int, int, dict[int, set[int]]]] = {}
    prev_q = 0
    for _ in range(n):
        q, N, o, g = rv(), rv(), rv(), rv()
        need(q > 1 and q > prev_q, "constraint q not increasing", q)
        need(N > 0 and o > 0 and g > 0, "invalid constraint N/o/g", q, N, o, g)
        need(g <= o and o % g == 0, "constraint g does not divide o", q, o, g)
        nt = rv()
        need(0 <= nt <= 16, "constraint torsion labels", q, nt)
        A: dict[int, set[int]] = {}
        prev_t = 0
        for _t in range(nt):
            t = rv()
            need(1 <= t <= 16 and t > prev_t, "constraint label order", q, t)
            prev_t = t
            nr = rv()
            need(0 < nr, "empty allowed residue set", q, t)
            rs: list[int] = []
            prev = 0
            for j in range(nr):
                d = rv()
                prev += d
                if j > 0:
                    need(d > 0, "residue delta not positive", q, t)
                need(prev < max(g, 1), "residue out of range", q, t, prev, g)
                rs.append(prev)
            need(rs == sorted(set(rs)), "residue not strictly increasing", q, t)
            A[t] = set(rs)
        out[q] = (N, o, g, A)
        prev_q = q
    need(pos == len(raw), "trailing bytes in constraint file", pos, len(raw))
    return out


def parse_chab(text: str, key: int, p: int, jfp: int) -> dict:
    need(re.search(r"k %d p %d #J\(F_p\) %d(?:\s|$)" % (key, p, jfp), text) is not None, "chab J line mismatch")
    m = re.search(r"val L (\d+) (\d+)\s+alpha mod p (\d+).*?beta mod p (\d+)", text)
    need(m is not None, "chab alpha/beta line missing")
    need("known discs with omega_bar=0: []" in text, "chab zero omega disc")
    munk = re.search(r"unknown discs (\d+)", text)
    need(munk is not None, "chab unknown discs line missing")
    return {
        "val_L": [int(m.group(1)), int(m.group(2))],
        "alpha_beta": [int(m.group(3)), int(m.group(4))],
        "unknown_discs": int(munk.group(1)),
    }


def parse_logtest_accepted(text: str) -> None:
    pairs = [(int(a), int(b)) for a, b in re.findall(r"(?m)^diff val (\d+) (\d+)\s*$", text)]
    pairs2 = [(int(a), int(b)) for a, b in re.findall(r"(?m)^2L diff val (\d+) (\d+)\s*$", text)]
    need(len(pairs) >= 3, "logtest fewer than three ordinary diff pairs", len(pairs))
    need(len(pairs) + len(pairs2) >= 4, "logtest fewer than four diff pairs total", len(pairs), len(pairs2))
    need(all(a >= 20 and b >= 20 for a, b in pairs + pairs2), "logtest diff val below 20", pairs, pairs2)
    need(len(pairs2) == 1, "logtest 2L diff line count", len(pairs2))


def parse_logtest_first_vals(text: str) -> list[int]:
    return [int(a) for a, b in re.findall(r"(?m)^(?:2L )?diff val (\d+) (\d+)\s*$", text)]


def parse_used_q(text: str) -> list[int]:
    m = re.search(r"used q: \[([^\]]*)\]", text)
    need(m is not None, "used q line missing")
    return [int(x) for x in m.group(1).split(",") if x.strip()]


def parse_satchk(text: str) -> dict[int, list[int]]:
    m = re.search(r"q with unverified l: (\{.*\})", text)
    need(m is not None, "satchk flags line missing")
    got = ast.literal_eval(m.group(1))
    return {int(k): sorted(int(x) for x in v) for k, v in got.items()}


def parse_ctrl_log(text: str) -> tuple[int, int, set[tuple[int, int]]]:
    m = re.search(r"L (\d+) survivors w/o p-restriction: (\d+) (\[.*\])", text)
    need(m is not None, "control log line missing")
    L = int(m.group(1))
    n = int(m.group(2))
    classes = {(int(a), int(t)) for a, t in ast.literal_eval(m.group(3))}
    need(len(classes) == n, "control log count mismatch", len(classes), n)
    return L, n, classes


def find_sieve2_name(out: dict[str, bytes], root: str, key: int) -> str:
    name = f"{root}/sieve2_{key}.out"
    need(name in out, "missing initial sieve2 log", name)
    return name


def sieve_filter(Sv, constraints, p: int, Lcur: int, use_p: bool = True, excl=()):
    excl_set = set(int(x) for x in excl)
    for q in sorted(constraints):
        if q in excl_set:
            continue
        N, o, g, A = constraints[q]
        if q == p and not use_p:
            continue
        gg = math.gcd(o, Lcur)
        if gg == 1 and q != p:
            continue
        proj = {}
        for t, rs in A.items():
            proj[t] = {r % gg for r in rs} if gg > 1 else ({0} if rs else set())
        Sv = {(a, t) for a, t in Sv if t in proj and (a % gg if gg > 1 else 0) in proj[t]}
        if not Sv:
            break
    return Sv


def sat_witnesses(ords: list) -> dict[int, int]:
    ok: dict[int, int] = {}
    for q, N, o in ords:
        for l in factor_small(int(N)):
            if l > 2 and vp(int(o), l) == vp(int(N), l):
                ok.setdefault(int(l), int(q))
    return ok


def satchk_flags(ords: list, used: set[int], ok_l: dict[int, int]) -> dict[int, list[int]]:
    flags: dict[int, list[int]] = {}
    for q, N, o in ords:
        if int(q) not in used:
            continue
        bad = [int(l) for l in factor_small(int(N)) if l > 2 and l not in ok_l]
        if bad:
            flags[int(q)] = sorted(bad)
    return flags


def check_sqclass(q: Fraction, sc) -> None:
    need(isinstance(sc, list), "squareclass not a list")
    need(len(sc) == len(set(sc)), "duplicate prime in squareclass", sc)
    prod = 1
    for pr in sc:
        need(isinstance(pr, int) and (pr == -1 or (pr > 1 and is_prime(pr))), "bad squareclass prime", pr)
        prod *= pr
    need(prod != 0 and is_square_q(q / prod), "squareclass mismatch", q, sc)


# --------------------------- point counts ---------------------------

def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def count_fp_quintic(W: list[int], p: int) -> int:
    roots = [w % p for w in W]
    total = p + 1
    for x in range(p):
        v = 1
        for w in roots:
            v = (v * (x - w)) % p
        total += legendre(v, p)
    return total


def count_fp2_quintic(W: list[int], p: int) -> int:
    roots = [w % p for w in W]
    d = 2
    while legendre(d, p) != -1:
        d += 1
    total = p * p + 1
    for a in range(p):
        for b in range(p):
            v0, v1 = 1, 0
            for w in roots:
                aw = (a - w) % p
                v0, v1 = (v0 * aw + v1 * b * d) % p, (v0 * b + v1 * aw) % p
            norm = (v0 * v0 - d * v1 * v1) % p
            total += legendre(norm, p)
    return total


# --------------------------- row checks ---------------------------

def check_sextuple(entries: list[str], height: int, sid: str) -> list[Fraction]:
    X = [Fraction(x) for x in entries]
    need(len(X) == 6 and len(set(X)) == 6 and all(x != 0 for x in X), sid, "sextuple entries")
    need(compute_height(entries) == int(height), sid, "height mismatch", compute_height(entries), height)
    for i in range(6):
        for j in range(i + 1, 6):
            need(is_square_q(X[i] * X[j] + 1), sid, "pair not square", i, j)
    for x in X:
        e = -1 / x
        need(e not in X, sid, "zero factor is in sextuple", x)
        bad = [y for y in X if y != x and not is_square_q(y * e + 1)]
        need(bool(bad), sid, "zero-factor candidate not excluded", x)
    prod = Fraction(1)
    for x in X:
        prod *= x
    need(not is_square_q(prod), sid, "product of entries is square")
    return X


def check_cert_profile(cert: dict, report: dict, code: int, X: list[Fraction], row: dict) -> None:
    sid = row["id"]
    need(code == 0 and report.get("ok") is True and report.get("failures") == 0, sid, "certificate replay failed", code, report.get("failures"), report.get("error"))
    need(report.get("min_stability_bits", 0) >= 32, sid, "stability bits", report.get("min_stability_bits"))
    need(cert.get("schema") == "ctpairing/2", sid, "certificate schema")
    c = cert.get("conclusion", {})
    curve = cert.get("curve", {})
    need(curve.get("models_verified") is True and curve.get("is_diophantine_sextuple") is True and curve.get("pair_squares") == 15, sid, "curve flags")
    need(sorted(Fraction(x) for x in curve.get("sextuple", [])) == sorted(X), sid, "certificate sextuple mismatch")
    need(cert.get("torsion", {}).get("torsion_order") == 16 and cert.get("torsion", {}).get("all_16_checked") is True, sid, "torsion profile")
    sec = row["section"]
    if sec == "bound3":
        need(c == {"ct_rank": 2, "dim_j2": 4, "dim_selmer": 7, "rank_lower": 1, "rank_upper": 1, "status": "RANK_ONE"}, sid, "conclusion", c)
        need(report.get("status") == "RANK_ONE" and report.get("ct_rank") == 2 and report.get("rank_upper") == 1, sid, "verify report bound3")
        need(cert.get("selmer", {}).get("dim") == 7 and cert.get("selmer", {}).get("complete") is True, sid, "selmer dim bound3")
        need(cert.get("pairing", {}).get("rank") == 2, sid, "pairing rank bound3")
        need(cert.get("pairing", {}).get("quotient_basis") == ["D0", "eps_1", "eps_2"], sid, "quotient basis bound3")
        M = cert.get("pairing", {}).get("matrix", [])
        need(len(M) == 3 and all(len(r) == 3 for r in M), sid, "matrix shape bound3")
        need(all(M[i][i] == 1 for i in range(3)) and all(M[0][j] == 1 and M[j][0] == 1 for j in range(3)), sid, "matrix border bound3")
        need(M[1][2] == M[2][1] == -1, sid, "matrix offdiag bound3")
        need(gf2_rank([[0 if v == 1 else 1 for v in r] for r in M]) == 2, sid, "matrix rank bound3")
    elif sec == "bound5":
        need(c == {"ct_rank": 4, "dim_j2": 4, "dim_selmer": 9, "rank_lower": 1, "rank_upper": 1, "status": "RANK_ONE"}, sid, "conclusion", c)
        need(report.get("status") == "RANK_ONE" and report.get("ct_rank") == 4 and report.get("rank_upper") == 1, sid, "verify report bound5")
        need(cert.get("selmer", {}).get("dim") == 9 and cert.get("selmer", {}).get("complete") is True, sid, "selmer dim bound5")
        need(cert.get("pairing", {}).get("rank") == 4, sid, "pairing rank bound5")
        need(cert.get("pairing", {}).get("quotient_basis") == ["D0", "eps_1", "eps_2", "eps_3", "eps_4"], sid, "quotient basis bound5")
        M = cert.get("pairing", {}).get("matrix", [])
        need(len(M) == 5 and all(len(r) == 5 for r in M), sid, "matrix shape bound5")
        need(all(M[i][i] == 1 for i in range(5)) and all(M[0][j] == 1 and M[j][0] == 1 for j in range(5)), sid, "matrix border bound5")
        need(gf2_rank([[0 if v == 1 else 1 for v in r] for r in M]) == 4, sid, "matrix rank bound5")
    elif sec == "rank_reductions":
        need(row.get("counted_as_closure") is False, sid, "rank reduction counted as closure")
        need(c == {"ct_rank": 4, "dim_j2": 4, "dim_selmer": 11, "rank_lower": 1, "rank_upper": 3, "status": "PARTIAL_IMPROVEMENT"}, sid, "conclusion", c)
        need(report.get("status") == "PARTIAL_IMPROVEMENT" and report.get("ct_rank") == 4 and report.get("rank_upper") == 3, sid, "verify report rank reduction")
        need(cert.get("selmer", {}).get("dim") == 11 and cert.get("selmer", {}).get("complete") is True, sid, "selmer dim rank reduction")
        need(cert.get("pairing", {}).get("rank") == 4, sid, "pairing rank rank reduction")
        need(cert.get("pairing", {}).get("quotient_basis") == ["D0", "eps_1", "eps_2", "eps_3", "eps_4", "eps_5", "eps_6"], sid, "quotient basis rank reduction")
        M = cert.get("pairing", {}).get("matrix", [])
        need(len(M) == 7 and all(len(r) == 7 for r in M), sid, "matrix shape rank reduction")
        need(all(M[i][i] == 1 for i in range(7)) and all(M[0][j] == 1 and M[j][0] == 1 for j in range(7)), sid, "matrix border rank reduction")
        need(gf2_rank([[0 if v == 1 else 1 for v in r] for r in M]) == 4, sid, "matrix rank rank reduction")
    else:
        raise CheckError(f"unknown section {sec}")


def check_closure_row(row: dict, cert: dict, report: dict, code: int, X: list[Fraction], entries: dict[str, bytes], outputs: dict[str, bytes], constraints_all: dict[str, bytes], d2: dict, aux: dict, td: Path) -> dict:
    sid = row["id"]
    key = int(row["key"])
    p = int(row["p"])
    root = f"outputs/{row['section']}/{sid}"
    need(sid == f"S{key:04d}", sid, "id/key mismatch", key)
    need(is_prime(p) and p % 2 == 1, sid, "p not odd prime", p)
    need(row["section"] in ("bound3", "bound5"), sid, "not a closure section")
    need(isinstance(row.get("Lneed"), int) and row["Lneed"] > 0, sid, "Lneed")
    need(row["Lneed"] % row["Lctrl"] == 0, sid, "Lneed not multiple of Lctrl")

    cert_path = td / Path(row["certificate"]).name
    comp_path = td / Path(row["companion"]).name
    cert_path.write_bytes(entries[row["certificate"]])
    comp_path.write_bytes(entries[row["companion"]])
    try:
        need(sha256_bytes(entries[row["certificate"]]) == row["certificate_sha256"], sid, "certificate sha")
        need(sha256_bytes(entries[row["companion"]]) == row["companion_sha256"], sid, "companion sha")
        need(cert.get("certificate", {}).get("companion_file") == comp_path.name, sid, "companion_file")
        need(cert.get("certificate", {}).get("companion_sha256") == row["companion_sha256"], sid, "companion sha in cert")
        check_cert_profile(cert, report, code, X, row)
    finally:
        cert_path.unlink(missing_ok=True)
        comp_path.unlink(missing_ok=True)

    # exact output files
    def out(name: str) -> bytes:
        full = f"{root}/{name}"
        need(full in outputs, sid, "missing output member", full)
        return outputs[full]

    res = json.loads(out("result.json").decode("utf-8"))
    if row["section"] == "bound3":
        need(res.get("status") == "CLOSED", sid, "result status", res.get("status"))
        if "p" in res:
            need(int(res["p"]) == p, sid, "result p mismatch")
        if "k" in res:
            need(int(res["k"]) == key, sid, "result k mismatch")
        if "L" in res:
            need(int(res["L"]) == int(row["L"]), sid, "result L mismatch")
        # result control authority vs authoritative row
        pr_L = res.get("ctrl_L")
        pr_extra = res.get("ctrl_extra_count")
        if pr_extra is None:
            ce = res.get("ctrl_extra_classes")
            pr_extra = ce if isinstance(ce, int) else (len(ce) if isinstance(ce, list) else None)
        pr_surv = res.get("ctrl_survivor_count")
        if pr_surv is None and isinstance(res.get("ctrl_survivor_classes"), list):
            pr_surv = len(res["ctrl_survivor_classes"])
        if row["control_conflicts"]:
            conf = row["control_conflicts"][0]["proof_record_control"]
            need(pr_L == conf["Lctrl"], sid, "conflict proof L mismatch", pr_L, conf)
            need(pr_extra == conf["extra"], sid, "conflict proof extra mismatch", pr_extra, conf)
            need(pr_surv == conf["survivor_count"], sid, "conflict proof survivors mismatch", pr_surv, conf)
            auth = row["control_conflicts"][0]["authoritative_control"]
            need(auth["Lctrl"] == row["Lctrl"] and auth["extra"] == row["control_extra_count"] and auth["survivor_count"] == row["control_survivor_count"], sid, "conflict authoritative mismatch")
        else:
            if pr_L is not None:
                need(pr_L == row["Lctrl"], sid, "result ctrl_L mismatch", pr_L, row["Lctrl"])
            if pr_extra is not None:
                need(pr_extra == row["control_extra_count"], sid, "result ctrl extra mismatch", pr_extra)
            if pr_surv is not None:
                need(pr_surv == row["control_survivor_count"], sid, "result ctrl survivors mismatch", pr_surv)
        if isinstance(res.get("chabauty"), dict):
            ch = res["chabauty"]
            need(ch.get("p") == p and ch.get("j_fp") == row["chabauty_j_fp"] and ch.get("unknown_discs") == row["chabauty_unknown_discs"], sid, "result chabauty mismatch")
            need(ch.get("alpha_beta") == row["chabauty_alpha_beta"] and ch.get("val_L") == row["chabauty_val_L"], sid, "result alpha_beta mismatch")
    else:
        need(res.get("id") == sid and int(res.get("key")) == key and int(res.get("height")) == int(row["height"]), sid, "b5 result id/key/height")
        need(int(res.get("p")) == p and int(res.get("nJ")) == row["chabauty_j_fp"], sid, "b5 result p/nJ")
        need(int(res.get("L")) == row["L"] and int(res.get("Lctrl")) == row["Lctrl"] and int(res.get("extra_control")) == row["control_extra_count"], sid, "b5 result L/ctrl")
        need([int(x) for x in res.get("excl_q", [])] == [int(x) for x in row["excluded_q"]], sid, "b5 result excl_q")
        need(int(res.get("ct_support")) == len(cert.get("pairing", {}).get("support", [])), sid, "b5 result ct_support")
        fprimes = {fp["p"] for ent in cert.get("pairing", {}).get("entries", []) for fp in ent.get("finite_places", [])}
        ct_sup = len(fprimes) if fprimes else len(cert.get("selmer", {}).get("support", []))
        need(int(row["ct_support"]) == ct_sup, sid, "b5 row ct_support vs certificate", row["ct_support"], ct_sup)
        need(int(row["quotient_dimension"]) == len(cert.get("pairing", {}).get("quotient_basis", [])), sid, "b5 quotient_dimension")
        need(res.get("pairing_matrix") == cert.get("pairing", {}).get("matrix"), sid, "b5 result pairing matrix")

    # orders (plain JSON evidence, parsed with json.loads only)
    ords_doc = json.loads(out(f"ords_{key}.json").decode("utf-8"))
    need(isinstance(ords_doc, dict) and set(ords_doc) == {"schema", "entries"} and ords_doc.get("schema") == "closure-census-ords/1", sid, "ords JSON schema")
    ords = ords_doc["entries"]
    need(isinstance(ords, list) and len(ords) >= 100, sid, "ords table size")
    need(all(isinstance(x, list) and len(x) == 3 and all(isinstance(v, int) and not isinstance(v, bool) for v in x) for x in ords), sid, "ords table shape")
    ords_list = [(int(q), int(N), int(o)) for q, N, o in ords]
    need(all(N > 0 and o > 0 for q, N, o in ords_list), sid, "ords invalid")
    need(len({q for q, N, o in ords_list}) == len(ords_list), sid, "ords duplicate q")
    ords_txt = out(f"ords_{key}.out").decode("utf-8", errors="replace")
    parsed_txt = []
    for line in ords_txt.splitlines():
        m = re.match(r"^(\d+) (\d+) (\d+)\b", line)
        if m:
            parsed_txt.append((int(m.group(1)), int(m.group(2)), int(m.group(3))))
    need(parsed_txt == ords_list, sid, "ords text vs JSON mismatch", len(parsed_txt), len(ords_list))
    gN = 0
    for q, N, o in ords_list:
        gN = math.gcd(gN, N)
    need(gN == 16, sid, "gcd N_q", gN)
    p_entries = [x for x in ords_list if x[0] == p]
    need(len(p_entries) == 1, sid, "p in ords")
    _, Np, op = p_entries[0]
    need(Np == row["chabauty_j_fp"], sid, "N_p vs j_fp", Np, row["chabauty_j_fp"])

    # full derived stage list and Lneed
    ex = dict(KNOWN_FIXED_STAGES)
    for l, e in factor_small(op).items():
        ex[int(l)] = max(ex.get(int(l), 0), int(e))
    full_stages = []
    for l in sorted(ex):
        full_stages += [l] * ex[l]
    Lfull = 1
    for l in full_stages:
        Lfull *= l
    Lneed = math.lcm(int(row["Lctrl"]), Lfull)
    need(Lneed == row["Lneed"], sid, "Lneed mismatch", Lneed, row["Lneed"])
    need(row["ctrl_stages"] == [int(x) for x in row["ctrl_stages"]] and all(x > 1 for x in row["ctrl_stages"]), sid, "ctrl_stages invalid")
    Lctrl_prod = 1
    for l in row["ctrl_stages"]:
        Lctrl_prod *= int(l)
    need(Lctrl_prod == row["Lctrl"], sid, "ctrl_stages product", Lctrl_prod, row["Lctrl"])

    # sat / 2-saturation (plain JSON evidence, parsed with json.loads only)
    sat_doc = json.loads(out(f"sat_{key}.json").decode("utf-8"))
    need(isinstance(sat_doc, dict) and set(sat_doc) == {"schema", "ok", "bad"} and sat_doc.get("schema") == "closure-census-sat/1", sid, "sat JSON schema")
    need(isinstance(sat_doc["ok"], dict) and isinstance(sat_doc["bad"], dict), sid, "sat JSON shape")
    need(all(isinstance(k, str) and re.fullmatch(r"[1-9][0-9]*", k) and isinstance(v, int) and not isinstance(v, bool) for k, v in sat_doc["ok"].items()), sid, "sat ok JSON shape")
    sat_bad = sat_doc["bad"]
    need(sat_bad == {}, sid, "sat bad nonzero", sat_bad)
    sat_ok_int = {int(k): v for k, v in sat_doc["ok"].items()}
    ok_l = sat_witnesses(ords_list)
    need(sat_ok_int == ok_l, sid, "sat witness map mismatch", len(sat_ok_int), len(ok_l))
    for l, q in sat_ok_int.items():
        need(1 < q, sid, "bad witness prime")
        need(any(q == qq and vp(o, l) == vp(N, l) and N % l == 0 for qq, N, o in ords_list), sid, "witness not valid", l, q)
    sat2txt = out(f"sat2_{key}.out").decode("utf-8", errors="replace")
    need(f"k {key} J[2] image dim 4 2-saturated: True" in sat2txt, sid, "sat2 log")
    d2rec = d2[sid]
    W = [int(x) for x in cert["curve"]["quintic_roots"]]
    w0 = Fraction(cert["curve"]["P0_W"])
    need(len(W) == 5 and len(set(W)) == 5, sid, "quintic roots")
    need(d2rec["W"] == W and Fraction(d2rec["w0"][0], d2rec["w0"][1]) == w0, sid, "descent W/w0")
    val0 = Fraction(1)
    for Wi in W:
        val0 *= w0 - Wi
    y0 = sqrt_q(val0)
    need(d2rec["y0"] == [y0.numerator, y0.denominator], sid, "descent y0")

    def image_pt(w: Fraction) -> list[Fraction]:
        outv = []
        for k in range(5):
            if w == W[k]:
                v = Fraction(1)
                for j in range(5):
                    if j != k:
                        v *= W[k] - W[j]
                outv.append(v)
            else:
                outv.append(Fraction(w - W[k]))
        return outv

    vectors = []
    for k in range(5):
        vals = image_pt(Fraction(W[k]))
        scs = d2rec["images"][f"T{k+1}"]
        need(len(scs) == 4, sid, "descent T length")
        vec = set()
        for i, (v, sc) in enumerate(zip(vals[:4], scs)):
            check_sqclass(v, sc)
            for pr in sc:
                vec.add((i, int(pr)))
        vectors.append(vec)
    vals0 = image_pt(w0)
    d0 = set()
    for i, (v, sc) in enumerate(zip(vals0[:4], d2rec["images"]["D0"])):
        check_sqclass(v, sc)
        for pr in sc:
            d0.add((i, int(pr)))
    keys = sorted(set().union(*vectors, d0), key=str)
    idx = {k: j for j, k in enumerate(keys)}

    def bits(s):
        z = 0
        for k in s:
            z ^= 1 << idx[k]
        return z

    basis: dict[int, int] = {}

    def add(z):
        for pv in sorted(basis, reverse=True):
            if (z >> pv) & 1:
                z ^= basis[pv]
        if z:
            basis[z.bit_length() - 1] = z
            return True
        return False

    for v in vectors:
        add(bits(v))
    rank_t = len(basis)
    d0_indep = add(bits(d0))
    need(rank_t == 4 and d0_indep is True, sid, "2-saturation rank", rank_t, d0_indep)

    # chabauty data and point counts
    chab_txt = out(f"chab_{key}_{p}.out").decode("utf-8", errors="replace")
    cp = parse_chab(chab_txt, key, p, row["chabauty_j_fp"])
    need(cp["val_L"] == [1, 1] == row["chabauty_val_L"], sid, "val_L mismatch", cp["val_L"], row["chabauty_val_L"])
    need(cp["alpha_beta"] == row["chabauty_alpha_beta"], sid, "alpha_beta row mismatch", cp["alpha_beta"], row["chabauty_alpha_beta"])
    need(cp["unknown_discs"] == row["chabauty_unknown_discs"], sid, "unknown_discs row mismatch")
    roots_mod = [w % p for w in W]
    need(len(set(roots_mod)) == 5, sid, "bad prime: roots collide", p)
    need(w0.denominator % p != 0, sid, "bad prime: w0 denominator")
    w0_mod = (w0.numerator * pow(w0.denominator, -1, p)) % p
    need(w0_mod not in roots_mod, sid, "bad prime: base point at root")
    f0 = 1
    for w in roots_mod:
        f0 = (f0 * (w0_mod - w)) % p
    need(f0 != 0 and legendre(f0, p) == 1, sid, "bad prime: base point not on curve")
    y0_mod = (y0.numerator * pow(y0.denominator, -1, p)) % p
    need((y0_mod * y0_mod - f0) % p == 0, sid, "base point y mismatch mod p")
    alpha, beta = cp["alpha_beta"]
    need(beta % p != 0, sid, "omega_bar vanishes at infinity")
    for w in roots_mod:
        need((alpha + beta * w) % p != 0, sid, "omega_bar vanishes at Weierstrass root", w)
    need((alpha + beta * w0_mod) % p != 0, sid, "omega_bar vanishes at base point")
    N1 = count_fp_quintic(W, p)
    N2 = count_fp2_quintic(W, p)
    need((N1 * N1 + N2) % 2 == 0, sid, "point count parity")
    jfp = (N1 * N1 + N2) // 2 - p
    need(jfp == row["chabauty_j_fp"], sid, "recomputed #J(F_p) mismatch", jfp, row["chabauty_j_fp"])
    need(jfp % 16 == 0, sid, "#J(F_p) not divisible by 16")
    need(cp["unknown_discs"] == N1 - 8, sid, "unknown discs vs point count", cp["unknown_discs"], N1 - 8)
    need(N1 >= 8, sid, "fewer than 8 points mod p")
    logtest_txt = out(f"logtest_{key}_{p}.out").decode("utf-8", errors="replace")
    parse_logtest_accepted(logtest_txt)
    cctxt = out(f"cachechk_{key}.out").decode("utf-8", errors="replace")
    need("CLEAN" in cctxt and f"entries lacking a known class: [{p}]" in cctxt and f"k {key} p {p} " in cctxt, sid, "cachechk log")
    if row["section"] == "bound5":
        alog = out(f"autoclose_{key}.log").decode("utf-8", errors="replace")
        need(f"VERDICT k {key} CLOSED: p={p}, 2-saturated" in alog, sid, "bound5 autoclose verdict")

    # constraints
    cons_raw = constraints_all[f"constraints/{row['section']}/{sid}.bin"]
    cons = decode_constraints_bin(cons_raw)
    ords_map = {q: (N, o) for q, N, o in ords_list}
    expected_cons = {q for q, (N, o) in ords_map.items() if math.gcd(o, Lneed) >= 6 or q == p}
    need(set(cons) == expected_cons, sid, "constraint prime set", len(cons), len(expected_cons), sorted(expected_cons - set(cons))[:5], sorted(set(cons) - expected_cons)[:5])
    for q, (N, o, g, A) in cons.items():
        need((N, o) == ords_map[q], sid, "constraint ords mismatch", q)
        need(g == math.gcd(o, Lneed), sid, "constraint g mismatch", q, g, math.gcd(o, Lneed))
        need(all(1 <= t <= 16 for t in A), sid, "constraint labels", q)
        if q != p:
            need(len(A) > 0, sid, "empty constraint for non-p prime", q)
    # cache cleanliness: known classes for every non-p constraint; p and only p lacks one
    lacking = []
    for q, (N, o, g, A) in cons.items():
        known = {(0, t) for t in range(1, 7)} | {(1, 1), ((o - 1) % g if g > 1 else 0, 1)}
        ok = True
        for a, t in known:
            rr = a % g if g > 1 else 0
            if t not in A or rr not in A[t]:
                ok = False
                break
        if not ok:
            lacking.append(q)
    need(lacking == [p], sid, "cache known-class condition", lacking, p)

    # used primes and satchk
    excl = [int(x) for x in row["excluded_q"]]
    init_name = f"sieve2_{key}.out"
    final_name = f"sieve_excl_{key}.out" if excl else f"sieve2_{key}.out"
    init_txt = out(init_name).decode("utf-8", errors="replace")
    final_txt = out(final_name).decode("utf-8", errors="replace")
    used_i = parse_used_q(init_txt)
    used_f = parse_used_q(final_txt)
    need(len(set(used_i)) == len(used_i) and len(set(used_f)) == len(used_f), sid, "used q duplicates")
    need(p in used_i and p in used_f, sid, "p missing from used q")
    need(len(used_f) == int(row["used_q_count"]), sid, "used_q_count", len(used_f), row["used_q_count"])
    need(not (set(used_f) & set(excl)), sid, "excluded prime in final used q")
    if excl:
        need(set(excl) <= set(used_i), sid, "excluded prime not in initial used q")
        need(used_f == [q for q in used_i if q not in set(excl)], sid, "final used q vs initial minus excluded")
    else:
        need(used_f == used_i, sid, "initial and final used q differ without exclusion")
    ok_l = sat_witnesses(ords_list)
    flags_i = satchk_flags(ords_list, set(used_i), ok_l)
    flags_f = satchk_flags(ords_list, set(used_f), ok_l)
    need(flags_f == {}, sid, "final satchk flags nonzero", flags_f)
    stxt = out(f"satchk_{key}.out").decode("utf-8", errors="replace")
    need(parse_satchk(stxt) == flags_i, sid, "initial satchk log mismatch")
    if excl:
        need(set(excl) == set(flags_i), sid, "excluded q vs flagged q", excl, sorted(flags_i))
        stxt2 = out(f"satchk_{key}_excl.out").decode("utf-8", errors="replace")
        need(parse_satchk(stxt2) == {}, sid, "excluded satchk log nonzero")
    else:
        need(flags_i == {}, sid, "initial satchk flags nonzero without exclusion", flags_i)
    need(set(used_f) == {q for q, (N, o, g, A) in cons.items() if (math.gcd(o, row["L"]) > 1 or q == p) and q not in set(excl)}, sid, "final used q vs constraints", len(used_f))

    # final sieve replay
    logged = [(int(a), int(b)) for a, b in re.findall(r"L=(\d+) survivors (\d+)", final_txt)]
    need(logged == [(int(a), int(b)) for a, b in row["stages"]], sid, "stages record vs final log", logged[:5], row["stages"][:5])
    Lcur = 1
    Sv = sieve_filter({(0, t) for t in range(1, 17)}, cons, p, Lcur, True, excl=excl)
    actual = []
    for l in full_stages:
        Sv = {(a + Lcur * j, t) for a, t in Sv for j in range(l)}
        Lcur *= l
        Sv = sieve_filter(Sv, cons, p, Lcur, True, excl=excl)
        actual.append((Lcur, len(Sv)))
        if not Sv:
            break
    need(actual == logged, sid, "final sieve replay mismatch", actual[:5], logged[:5], len(actual), len(logged))
    need(Lcur == row["L"] and Sv == set(), sid, "final L/survivors", Lcur, row["L"], len(Sv))
    mres = re.search(r"RESULT k %d L (\d+) survivors 0 \[\]" % key, final_txt)
    need(mres is not None and int(mres.group(1)) == row["L"], sid, "final RESULT line")
    if excl:
        need(f"excluded [{','.join(str(x) for x in excl)}]" in final_txt or ("excluded [" in final_txt and "RESULT" in final_txt), sid, "final exclusion marker")

    # control replay
    c2txt = out(f"ctrl2_{key}.out").decode("utf-8", errors="replace")
    Lc_log, n_got, got = parse_ctrl_log(c2txt)
    need(Lc_log == row["Lctrl"] and n_got == row["control_survivor_count"], sid, "control log head", Lc_log, n_got)
    Lcur2 = 1
    Sv2 = sieve_filter({(0, t) for t in range(1, 17)}, cons, p, Lcur2, False)
    for l in row["ctrl_stages"]:
        l = int(l)
        Sv2 = {(a + Lcur2 * j, t) for a, t in Sv2 for j in range(l)}
        Lcur2 *= l
        Sv2 = sieve_filter(Sv2, cons, p, Lcur2, False)
    need(Lcur2 == row["Lctrl"] and Sv2 == got, sid, "control replay mismatch", Lcur2, row["Lctrl"], len(Sv2), len(got))
    want = {(0, t) for t in range(1, 7)} | {(1, 1), (row["Lctrl"] - 1, 1)}
    need(want <= got, sid, "control lost known class")
    extras = got - want
    need(len(extras) == row["control_extra_count"], sid, "control extra count", len(extras), row["control_extra_count"])
    stored_extra = {(int(a), int(t)) for a, t in row["control_extra_classes"]}
    need(extras == stored_extra, sid, "control extra classes mismatch", len(extras), len(stored_extra))
    if extras:
        Npc, opc, gpc, Ap = cons[p]
        gp_ctrl = math.gcd(opc, row["Lctrl"])
        for a, t in extras:
            allowed = {r % gp_ctrl for r in Ap.get(t, set())} if gp_ctrl > 1 else ({0} if t in Ap else set())
            proj_a = a % gp_ctrl if gp_ctrl > 1 else 0
            need(proj_a not in allowed, sid, "extra control class passes unknown-disc test", a, t)

    reduced = [int(x) for x in row["ctrl_stages"]] != full_stages
    if reduced:
        need(row["control_fullL"] is not None, sid, "reduced control without fullL")
        fl = row["control_fullL"]
        need(fl["path"] == f"{root}/ctrl2_{key}_fullL.out", sid, "fullL path")
        ftext = out(f"ctrl2_{key}_fullL.out").decode("utf-8", errors="replace")
        Lf, nf, cl = parse_ctrl_log(ftext)
        wantf = {(0, t) for t in range(1, 7)} | {(1, 1), (Lf - 1, 1)}
        need(Lf == fl["L"] and nf == fl["survivor_count"] and len(cl - wantf) == fl["extra_count"], sid, "fullL log mismatch")
    else:
        need([int(x) for x in row["ctrl_stages"]] == full_stages, sid, "non-reduced ctrl_stages not full list")
        need(row["control_fullL"] is None, sid, "unexpected control_fullL on non-reduced row")
    if row["control_override"] is not None:
        ov = row["control_override"]
        need([int(x) for x in ov["stages"]] == [int(x) for x in row["ctrl_stages"]], sid, "override stages vs ctrl_stages")
        if "full_L" in ov or "full_survivors" in ov:
            need(row["control_fullL"] is not None and "full_L" in ov and "full_survivors" in ov, sid, "override incomplete fullL fields")
            need(ov["full_L"] == row["control_fullL"]["L"] and ov["full_survivors"] == row["control_fullL"]["survivor_count"], sid, "override fullL values")
        ov_file = json.loads(out("control_override.json").decode("utf-8"))
        need(ov_file == ov, sid, "control_override.json mismatch")
    else:
        need(f"{root}/control_override.json" not in outputs, sid, "unexpected control_override.json")

    # failed-prime retries
    failed_logs = [str(x) for x in row["failed_prime_logs"]]
    failed_primes = row["failed_primes"] or []
    fpr = row["first_prime_retry"]
    if failed_primes or fpr is not None:
        need(len(failed_logs) == 2 * ((len(failed_primes)) + (1 if fpr is not None and not failed_primes else 0)), sid, "failed log count", len(failed_logs), len(failed_primes), bool(fpr))
        for entry in failed_primes:
            q = int(entry["p"])
            need(q != p and is_prime(q) and q % 2 == 1, sid, "failed prime invalid", q)
            need(entry.get("gate") == "logtest_inconsistent", sid, "failed gate", entry.get("gate"))
            vals = [int(x) for x in entry["vals"]]
            need(len(vals) == 4 and min(vals) < 20, sid, "failed vals", vals)
            chab_f = f"{root}/failed/chab_{key}_{q}.out"
            lt_f = f"{root}/failed/logtest_{key}_{q}.out"
            need(chab_f in outputs and lt_f in outputs, sid, "missing failed logs", q)
            need(f"k {key} p {q} " in outputs[chab_f].decode("utf-8", errors="replace"), sid, "failed chab log header", q)
            fv = parse_logtest_first_vals(outputs[lt_f].decode("utf-8", errors="replace"))
            need(fv[:4] == vals, sid, "failed logtest vals", q, fv[:4], vals)
            need(f"failed/chab_{key}_{q}.out" in failed_logs and f"failed/logtest_{key}_{q}.out" in failed_logs, sid, "failed logs not recorded", q)
        if fpr is not None and not failed_primes:
            rej = int(fpr.get("rejected_p", -1))
            need(rej != p and is_prime(rej), sid, "first_prime_retry rejected p", rej)
            gate = str(fpr.get("gate", ""))
            mvals = re.search(r"diff valuations \[([0-9, ]+)\]", gate)
            need(mvals is not None, sid, "first_prime_retry gate vals")
            vals = [int(x) for x in mvals.group(1).split(",") if x.strip()]
            need(len(vals) == 4 and min(vals) < 20 and f"p={p}" in gate, sid, "first_prime_retry gate", gate)
            chab_f = f"{root}/failed/chab_{key}_{rej}.out"
            lt_f = f"{root}/failed/logtest_{key}_{rej}.out"
            need(chab_f in outputs and lt_f in outputs, sid, "missing first retry logs", rej)
            need(f"k {key} p {rej} " in outputs[chab_f].decode("utf-8", errors="replace"), sid, "first retry chab header")
            fv = parse_logtest_first_vals(outputs[lt_f].decode("utf-8", errors="replace"))
            need(fv[:4] == vals, sid, "first retry logtest vals", fv[:4], vals)
            need(f"failed/chab_{key}_{rej}.out" in failed_logs and f"failed/logtest_{key}_{rej}.out" in failed_logs, sid, "first retry logs not recorded")
    else:
        need(failed_logs == [], sid, "unexpected failed logs")
        need(row["first_prime_retry"] is None, sid, "unexpected first_prime_retry")

    # aux record cross-check
    arec = aux[sid]
    need(arec["id"] == sid and arec["section"] == row["section"] and arec["key"] == key and arec["p"] == p, sid, "aux identity")
    need(arec["L"] == row["L"] and arec["Lctrl"] == row["Lctrl"] and arec["Lneed"] == row["Lneed"], sid, "aux L fields")
    need(arec["final_stages"] == row["stages"] and arec["ctrl_stages"] == row["ctrl_stages"], sid, "aux stages")
    need(arec["used_q_initial"] == used_i and arec["used_q_final"] == used_f, sid, "aux used q")
    need(arec["excluded_q"] == excl, sid, "aux excluded")
    need({int(k): v for k, v in arec["satchk_initial"].items()} == flags_i, sid, "aux satchk initial")
    need(arec["satchk_final"] == {}, sid, "aux satchk final")
    need({int(k): int(v) for k, v in arec["sat_ok_l"].items()} == ok_l, sid, "aux sat ok")
    need(arec["sat_bad"] == {}, sid, "aux sat bad")
    need(arec["cache_restricted_q"] == [p], sid, "aux cache restricted")
    need([tuple(x) for x in arec["ords"]] == ords_list, sid, "aux ords mismatch")
    need(arec["control_log"] == row["control_log"], sid, "aux control log")
    need(arec["control_fullL_log"] == (row["control_fullL"]["path"] if row["control_fullL"] else None), sid, "aux fullL")
    need(arec["control_override"] == row["control_override"] and arec["control_conflicts"] == row["control_conflicts"], sid, "aux control fields")

    return {
        "id": sid, "section": row["section"], "p": p, "L": row["L"], "Lctrl": row["Lctrl"],
        "extra": len(extras), "excluded": len(excl), "reduced": reduced,
        "retry": 1 if (failed_primes or fpr is not None) else 0,
        "conflict": 1 if row["control_conflicts"] else 0,
    }


# --------------------------- ledger / global checks ---------------------------

def check_global(data: Path, rows_doc: dict, cert_entries: dict, out_entries: dict, cons_entries: dict) -> None:
    sections = rows_doc["sections"]
    b3 = sections["bound3"]["rows"]
    b5 = sections["bound5"]["rows"]
    rr = rows_doc["rank_reductions"]
    need(sections["bound3"]["row_count"] == 298 == len(b3), "bound3 count")
    need(sections["bound5"]["row_count"] == 12 == len(b5), "bound5 count")
    need(len(rr) == 1 and rr[0]["id"] == "S2142" and rr[0].get("bound") == 7 and rr[0].get("counted_as_closure") is False, "rank reduction roster")
    ids3 = [r["id"] for r in b3]
    ids5 = [r["id"] for r in b5]
    need(ids3 == sorted(ids3) and ids5 == sorted(ids5), "section ids not sorted")
    need(len(set(ids3)) == 298 and len(set(ids5)) == 12 and set(ids3).isdisjoint(ids5), "duplicate or overlapping ids")
    need("S2142" not in set(ids3) | set(ids5), "S2142 in closure roster")
    g3 = Counter(r["group"] for r in b3)
    need(dict(g3) == {"fast_bracket": 22, "fast_paired": 2, "fast_paired_control": 1, "grind_part1": 268, "grind_special": 5}, "bound3 group counts", dict(g3))
    need(sum(1 for r in b3 if r["id"] == "S1434" and r["group"] == "fast_paired_control") == 1, "S1434 roster")
    need(all(r["id"] != "S1434" for r in b5) and all(r["id"] != "S1434" for r in rr), "S1434 counted elsewhere")
    for r in b3:
        need(r["bound"] == 3 and r["section"] == "bound3", r["id"], "bound3 section metadata")
        need(r["id"].startswith("S") and int(r["id"][1:]) == r["key"], r["id"], "key")
    for r in b5:
        need(r["bound"] == 5 and r["section"] == "bound5", r["id"], "bound5 section metadata")
        need(r["id"].startswith("S") and int(r["id"][1:]) == r["key"], r["id"], "key")

    # exact archive member sets
    expected_certs = {"certificates/members.sha256"}
    for r in b3 + b5 + rr:
        expected_certs.add(r["certificate"])
        expected_certs.add(r["companion"])
    need(set(cert_entries) == expected_certs, "certificate archive member set", sorted(set(cert_entries) ^ expected_certs)[:10])

    expected_outs = {"outputs/members.sha256"}
    for r in b3 + b5:
        root = f"outputs/{r['section']}/{r['id']}"
        key = int(r["key"])
        p = int(r["p"])
        names = {
            "result.json", f"ords_{key}.json", f"sat_{key}.json", f"ords_{key}.out", f"sat2_{key}.out",
            f"cachechk_{key}.out", f"satchk_{key}.out", f"ctrl2_{key}.out", f"chab_{key}_{p}.out",
            f"logtest_{key}_{p}.out", "sieve2_" + str(key) + ".out",
        }
        if r["excluded_q"]:
            names |= {f"sieve_excl_{key}.out", f"satchk_{key}_excl.out"}
        if r["control_fullL"]:
            names.add(f"ctrl2_{key}_fullL.out")
        if r["control_override"]:
            names.add("control_override.json")
        if r["section"] == "bound5":
            names.add(f"autoclose_{key}.log")
        elif r.get("closure_verdict_log"):
            names.add("autoclose_wrapper.log")
        names |= set(r["failed_prime_logs"])
        expected_outs |= {f"{root}/{n}" for n in names}
    need(set(out_entries) == expected_outs, "outputs archive member set", sorted(set(out_entries) ^ expected_outs)[:10])
    need(not any(name.endswith(".pkl") for name in out_entries), "outputs archive contains a .pkl member")

    expected_cons = {"constraints/members.sha256"} | {f"constraints/bound3/{x}.bin" for x in ids3} | {f"constraints/bound5/{x}.bin" for x in ids5}
    need(set(cons_entries) == expected_cons, "constraints archive member set")

    # feature totals
    b3_excl = [r["id"] for r in b3 if r["excluded_q"]]
    b5_excl = [r["id"] for r in b5 if r["excluded_q"]]
    need(len(b3_excl) == 31 and len(b5_excl) == 3 and b5_excl == ["S0031", "S3472", "S3989"], "excluded totals", len(b3_excl), b5_excl)
    b3_extra = {r["id"]: r["control_extra_count"] for r in b3 if r["control_extra_count"]}
    b5_extra = {r["id"]: r["control_extra_count"] for r in b5 if r["control_extra_count"]}
    need(b3_extra == {"S1452": 4, "S1367": 10, "S1434": 32}, "b3 extra rows", b3_extra)
    need(b5_extra == {"S3556": 4}, "b5 extra rows", b5_extra)
    b3_retry = [r["id"] for r in b3 if r.get("failed_primes") or r.get("first_prime_retry") is not None]
    b5_retry = [r["id"] for r in b5 if r.get("failed_primes") or r.get("first_prime_retry") is not None]
    need(len(b3_retry) == 19 and b5_retry == ["S3989"], "retry totals", len(b3_retry), b5_retry)
    b3_conf = [r["id"] for r in b3 if r.get("control_conflicts")]
    b5_conf = [r["id"] for r in b5 if r.get("control_conflicts")]
    need(b3_conf == ["S1285", "S2609"] and b5_conf == [], "control conflicts", b3_conf, b5_conf)
    b3_override = [r["id"] for r in b3 if r.get("control_override")]
    need(len(b3_override) == 13, "override rows", len(b3_override))
    b3_full = [r["id"] for r in b3 if r.get("control_fullL")]
    need(len(b3_full) == 15, "fullL rows", len(b3_full))
    need(all(r.get("control_fullL") is None for r in b5), "b5 fullL unexpected")

    # ledgers
    ledger = data / "ledger"
    cand = json.loads(lzma.decompress((ledger / "candidate_ledger.json.xz").read_bytes()).decode("utf-8"))
    need(len(cand["rows"]) == 1637 and cand["counts"].get("total") == 1637, "candidate ledger rows")
    need(cand["counts"].get("available_o616") == 854, "candidate available")
    need(cand["counts"].get("excluded_by_prior_work") == 17, "candidate exclusions")
    ex17 = {r["id"] for r in cand["rows"] if r["status"] == "EXCLUDED-BY-PRIOR-WORK"}
    need(len(ex17) == 17 and ex17 == set(cand["excluded_ids"]), "o615 prior work ids")
    prior = json.loads((ledger / "prior_work.json").read_text(encoding="utf-8"))
    p3 = prior["bound3"]
    need(p3["o600_excluded_count"] == 62 and p3["o600_category_counts"] == {"o577_lane4_closed": 2, "paper224_own_closed": 5, "paper253_closed_rows": 23, "paper253_excluded_ledger_prior_work": 32}, "o600 categories", p3.get("o600_category_counts"))
    ex62 = {x for v in p3["o600_ids_by_category"].values() for x in v}
    need(len(ex62) == 62 and ex62.isdisjoint(ex17), "o600 id overlaps")
    need(p3["total_unique_ids"] == 79 == len(ex62 | ex17), "exclusion total")
    need(set(p3["o615_prior_work_ids"]) == ex17, "o615 ids in prior_work")
    need(p3["closure_overlap"] == [] and set(ids3 + ids5).isdisjoint(ex62 | ex17), "closure overlaps candidate exclusions")

    # Published earlier-table overlap (Aharodni [13], retained in Paper 225 v1 [14]).
    ahar_csv_raw = (ledger / "aharodni_225_results.csv").read_bytes()
    ahar_map_raw = (ledger / "aharodni_225_mapping.json").read_bytes()
    ahmap = json.loads(ahar_map_raw.decode("utf-8"))
    need(ahmap.get("schema") == "o665-aharodni-225-mapping/1", "aharodni mapping schema")
    need(sha256_bytes(ahar_csv_raw) == ahmap["paper225"]["comparison_results"]["sha256"], "aharodni CSV sha")
    areader = list(csv.DictReader(io.StringIO(ahar_csv_raw.decode("utf-8"))))
    need(len(areader) == 67, "aharodni comparison rows", len(areader))
    closure_by_content = {}
    for rr0 in b3 + b5:
        key = tuple(sorted(Fraction(x) for x in rr0["entries"]))
        need(key not in closure_by_content, "duplicate closure content", rr0["id"])
        closure_by_content[key] = rr0
    need(len(closure_by_content) == 310, "closure content roster")
    ahar_overlap = []
    ahar_thms = Counter()
    ahar_ext = Counter()
    for ar in areader:
        ahar_thms[ar["theorem"]] += 1
        ahar_ext[ar["extension"]] += 1
        ent = [ar[f"a{i}"].strip() for i in range(1, 7)]
        need(len(ent) == 6 and len(set(ent)) == 6, "aharodni entries", ar["id"])
        match = closure_by_content.get(tuple(sorted(Fraction(x) for x in ent)))
        if match is not None:
            need(match["id"] == ar["id"], "aharodni ID/content mismatch", ar["id"], match["id"])
            need(match["section"] == "bound3", "aharodni overlap not bound3", match["id"])
            need(ar["extension"] == "excluded" and ar["theorem"] == "2", "aharodni overlap not theorem-2 excluded", ar["id"])
            ahar_overlap.append(match["id"])
    ahar_overlap.sort()
    need(len(ahar_overlap) == 31, "aharodni overlap count", len(ahar_overlap))
    need(ahar_thms == {"1": 1, "2": 65, "5": 1}, "aharodni theorem counts", ahar_thms)
    need(ahar_ext == {"excluded": 66, "open": 1}, "aharodni extension counts", ahar_ext)
    acr = ahmap["comparison_result"]
    need((acr["rows_total"], acr["overlap_count"], acr["overlap_bound3"], acr["overlap_bound5"],
          acr["non_overlap_upper_bound_total"], acr["non_overlap_upper_bound_bound3"],
          acr["non_overlap_upper_bound_bound5"]) == (67, 31, 31, 0, 279, 267, 12), "aharodni mapping counts", acr)
    need(acr["theorem_counts"] == {"1": 1, "2": 65, "5": 1} and acr["extension_counts"] == {"excluded": 66, "open": 1}, "aharodni mapping table counts")
    need(acr["overlap_all_theorem_2_excluded"] is True and acr["overlap_all_six_entries_exact"] is True and acr["overlap_id_equals_closure_id"] is True, "aharodni mapping exactness flags")
    need(sorted(r0["id"] for r0 in ahmap["overlap_rows"]) == ahar_overlap and len(ahmap["overlap_rows"]) == 31, "aharodni overlap rows in mapping")
    need(len(ahmap["comparison_rows"]) == 67, "aharodni comparison rows in mapping")
    for rec0 in ahmap["comparison_rows"]:
        ent = [str(x) for x in rec0["entries"]]
        match = closure_by_content.get(tuple(sorted(Fraction(x) for x in ent)))
        need((match["id"] if match else None) == rec0["overlap_closure_id"], "aharodni comparison mapping", rec0["id"])
    supp_checks = ahmap["supplementary_prior_checks"]
    need(supp_checks["paper225_comparison_rows_json"]["rows_checked"] == 29 and supp_checks["paper225_comparison_rows_json"]["overlap_count"] == 0, "aharodni 222/224 extra overlap")
    need(supp_checks["paper225_orbit_fixed_rows"]["ids"] == ["V3", "V7", "V9", "V11"] and supp_checks["paper225_orbit_fixed_rows"]["rows_checked"] == 4 and supp_checks["paper225_orbit_fixed_rows"]["overlap_count"] == 0, "aharodni orbit extra overlap")
    need(set(ahar_overlap) == set(p3["aharodni_225_overlap_ids"]) and p3["aharodni_225_overlap_count"] == 31, "aharodni overlap in prior_work")
    need(set(ahar_overlap) <= set(ids3) and set(ahar_overlap).isdisjoint(ex62 | ex17), "aharodni overlap roster")
    need(p3["candidate_exclusions_plus_overlap_unique_ids"] == 110, "exclusion plus overlap total", p3.get("candidate_exclusions_plus_overlap_unique_ids"))
    need(p3["non_overlap_closure_upper_bound"] == {"bound3": 267, "bound5": 12, "total": 279}, "non-overlap upper bound in prior_work")
    pco = prior["published_closure_overlaps"]["aharodni_225"]
    need(pco["overlap_ids"] == ahar_overlap and pco["overlap_count"] == 31 and pco["table_rows"] == 67 and pco["non_overlap_upper_bound"] == {"bound3": 267, "bound5": 12, "total": 279}, "published overlap ledger")
    rpo = rows_doc.get("prior_work_overlap", {}).get("aharodni_225", {})
    need(rpo.get("overlap_ids") == ahar_overlap and rpo.get("overlap_count") == 31 and rpo.get("overlap_bound3") == 31 and rpo.get("overlap_bound5") == 0 and rpo.get("non_overlap_upper_bound") == {"bound3": 267, "bound5": 12, "total": 279}, "rows prior_work_overlap")
    p5 = prior["bound5"]
    need(p5["excluded_count"] == 11 and len(p5["excluded_ids"]) == 11, "bound5 exclusion count")
    need(set(p5["excluded_ids"]).isdisjoint(ids5), "bound5 closure overlaps exclusions")
    bench = json.loads((ledger / "benchmark_772.json").read_text(encoding="utf-8"))
    brows = bench["rows"]
    need(len(brows) == 772, "benchmark rows", len(brows))
    oc = Counter(x["outcome"] for x in brows)
    need(oc == {"CLOSED": 277, "OPEN": 495}, "benchmark outcomes", oc)
    closed_ids = [x["row_id"] for x in brows if x["outcome"] == "CLOSED"]
    need(len(closed_ids) == 277 and len(set(closed_ids)) == 273, "benchmark closed records")
    need({x for x in set(closed_ids) if closed_ids.count(x) > 1} == {"S1695", "S3092", "S1274", "S3591"}, "benchmark duplicates")
    grind_ids = {r["id"] for r in b3 if r["group"] in ("grind_part1", "grind_special")}
    need(set(closed_ids) == grind_ids, "benchmark closed ids vs grind closures", len(set(closed_ids)), len(grind_ids))
    bracket = json.loads((ledger / "bracket_62.json").read_text(encoding="utf-8"))
    bs = bracket["summary"]
    need((bs["bracket_rows_n"], bs["bracket_completed_n"], bs["bracket_closed_n"], bs["bracket_no_information_n"], bs["bracket_cap_hits_n"]) == (62, 51, 23, 28, 11), "bracket counts", bs)
    need(bs["closed_n"] == 22 and bs["completed_n"] == 47 and bs["cap_hits_n"] == 11 and bs["no_information_n"] == 25 and bs["run_n"] == 58 and bs["planned_n"] == 58, "bracket run counts")
    need(bs.get("already_closed_ids") == ["S1434"], "bracket already closed id")
    need(len(bracket["rows"]) == 58 and len(bracket["closed_ids"]) == 22, "bracket rows/ids")
    need(set(bracket["closed_ids"]) == {r["id"] for r in b3 if r["group"] == "fast_bracket"}, "bracket closed ids")
    need(len(bracket["cap_ids"]) == 11 and len(bracket["no_information_ids"]) == 25, "bracket lists")
    b5slice = json.loads((ledger / "bound5_slice.json").read_text(encoding="utf-8"))
    need((b5slice["total_in_cutoff"], b5slice["excluded_count"], b5slice["selected_count"]) == (58, 11, 47), "bound5 slice counts")
    need(len(b5slice["excluded_rows"]) == 11 and len(b5slice["selected_rows"]) == 47, "bound5 slice rows")
    sel = b5slice["selected_rows"]
    need(Counter(r["ct_status"] for r in sel) == {"RANK_ONE": 12, "PARTIAL_IMPROVEMENT": 24, "TORSION_UNRESOLVED": 1, "NO_INFORMATION": 10}, "bound5 outcomes")
    need({str(k): v for k, v in sorted(Counter(r["ct_rank"] for r in sel).items())} == {"0": 10, "2": 25, "4": 12}, "bound5 ct_rank counts")
    need(set(r["id"] for r in sel if r["ct_status"] == "RANK_ONE") == set(ids5), "bound5 closed ids vs slice")
    need(set(r["id"] for r in b5slice["excluded_rows"]) == set(p5["excluded_ids"]), "bound5 slice exclusions vs prior_work")
    for r in sel:
        need(compute_height(r["entries"]) == int(r["height"]) and int(r["height"]) <= 200000, "bound5 slice height", r["id"])
    b7slice = json.loads((ledger / "bound7_slice.json").read_text(encoding="utf-8"))
    need(b7slice["selected_count"] == 5 and len(b7slice["selected_rows"]) == 5, "bound7 slice")
    need({str(k): v for k, v in sorted(Counter(r["ct_rank"] for r in b7slice["selected_rows"]).items())} == {"0": 2, "2": 2, "4": 1}, "bound7 ct_rank counts")
    b7 = b7slice["selected_rows"]
    need({r["id"] for r in b7 if r["ct_rank"] == 4} == {"S2142"}, "bound7 ct4 id")
    need(set(r["id"] for r in b7).isdisjoint(ids3 + ids5), "bound7 overlaps closures")
    for r in b7:
        need(compute_height(r["entries"]) == int(r["height"]) and int(r["height"]) < 10000000, "bound7 slice height", r["id"])

    need(rows_doc.get("verifier_sha256") == sha256_file(data / "verify_closure.py"), "verifier sha in rows")
    need(rows_doc.get("ctpairing_verify_sha256") == sha256_file(data / "code" / "ctpairing" / "verify.py") == "86cd69d57351619399e7e7d87c503874830f88cf066a9061e80d1f2f829b8e64", "ctpairing verify sha")


# --------------------------- main ---------------------------

def load_all(data: Path):
    manifest = verify_outer_manifest(data)
    cert_entries = load_tar_xz(data / "evidence" / "certificates.tar.xz")
    out_entries = load_tar_xz(data / "evidence" / "closure_outputs.tar.xz")
    cons_entries = load_tar_xz(data / "evidence" / "constraints_all.tar.xz")
    verify_member_manifest(cert_entries, "certificates/members.sha256")
    verify_member_manifest(out_entries, "outputs/members.sha256")
    verify_member_manifest(cons_entries, "constraints/members.sha256")
    rows_doc = json.loads((data / "rows.json").read_text(encoding="utf-8"))
    need(rows_doc.get("schema") == "closure-census-rows/3", "rows schema")
    d2_doc = json.loads(lzma.decompress((data / "evidence" / "descent_2sat.json.xz").read_bytes()).decode("utf-8"))
    aux_doc = json.loads(lzma.decompress((data / "evidence" / "sieve_aux.json.xz").read_bytes()).decode("utf-8"))
    need(d2_doc.get("schema") == "closure-census-descent-2sat/1", "descent schema")
    need(aux_doc.get("schema") == "closure-census-sieve-aux/1", "aux schema")
    d2 = {r["id"]: r for r in d2_doc["rows"]}
    aux = {r["id"]: r for r in aux_doc["rows"]}
    closures = rows_doc["sections"]["bound3"]["rows"] + rows_doc["sections"]["bound5"]["rows"]
    need(set(d2) == {r["id"] for r in closures} and len(d2) == 310, "descent roster")
    need(set(aux) == {r["id"] for r in closures} and len(aux) == 310, "aux roster")
    return cert_entries, out_entries, cons_entries, rows_doc, d2, aux


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=str(Path(__file__).resolve().parent))
    ap.add_argument("--row", default=None)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    data = Path(args.data).resolve()
    try:
        cert_entries, out_entries, cons_entries, rows_doc, d2, aux = load_all(data)
    except Exception as e:
        print("CHECK_FAIL package", repr(e))
        return 1
    # load pinned verifier
    spec = importlib.util.spec_from_file_location("ctverify", data / "code" / "ctpairing" / "verify.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    all_rows = rows_doc["sections"]["bound3"]["rows"] + rows_doc["sections"]["bound5"]["rows"]
    rr_rows = rows_doc["rank_reductions"]
    if args.row:
        target = [r for r in all_rows + rr_rows if r["id"] == args.row]
        if not target:
            print("CHECK_FAIL unknown row", args.row)
            return 1
        r = target[0]
        try:
            with tempfile.TemporaryDirectory(prefix="closure_row_") as td:
                cert_path = Path(td) / Path(r["certificate"]).name
                comp_path = Path(td) / Path(r["companion"]).name
                cert_path.write_bytes(cert_entries[r["certificate"]])
                comp_path.write_bytes(cert_entries[r["companion"]])
                X = check_sextuple(r["entries"], r["height"], r["id"])
                code, report = mod.verify_certificate(cert_path, verbose=False)
                cert = json.loads(cert_entries[r["certificate"]].decode("utf-8"))
                check_cert_profile(cert, report, code, X, r)
                if r["section"] in ("bound3", "bound5"):
                    info = check_closure_row(r, cert, report, code, X, cert_entries, out_entries, cons_entries, d2, aux, Path(td))
                    print(f"ROW_OK {r['id']} {r['section']} p={info['p']} L={info['L']} Lctrl={info['Lctrl']} extra={info['extra']}")
                else:
                    print(f"ROW_OK {r['id']} rank_reduction bound={r['bound']} counted_as_closure=false")
        except Exception as e:
            print("CHECK_FAIL", args.row, repr(e))
            return 1
        return 0
    try:
        check_global(data, rows_doc, cert_entries, out_entries, cons_entries)
    except Exception as e:
        print("CHECK_FAIL global", repr(e))
        return 1
    results = []
    errors = []
    with tempfile.TemporaryDirectory(prefix="closure_certs_") as td:
        tdir = Path(td)
        for r in all_rows + rr_rows:
            try:
                cert_path = tdir / Path(r["certificate"]).name
                comp_path = tdir / Path(r["companion"]).name
                cert_path.write_bytes(cert_entries[r["certificate"]])
                comp_path.write_bytes(cert_entries[r["companion"]])
                X = check_sextuple(r["entries"], r["height"], r["id"])
                code, report = mod.verify_certificate(cert_path, verbose=False)
                cert = json.loads(cert_entries[r["certificate"]].decode("utf-8"))
                if r["section"] in ("bound3", "bound5"):
                    info = check_closure_row(r, cert, report, code, X, cert_entries, out_entries, cons_entries, d2, aux, tdir)
                    results.append(info)
                    if not args.json:
                        print(f"ROW_OK {r['id']} {r['section']} p={info['p']} L={info['L']} Lctrl={info['Lctrl']} extra={info['extra']}")
                else:
                    check_cert_profile(cert, report, code, X, r)
                    results.append({"id": r["id"], "section": "rank_reductions"})
                    if not args.json:
                        print(f"ROW_OK {r['id']} rank_reduction bound={r['bound']} counted_as_closure=false")
            except Exception as e:
                errors.append((r["id"], repr(e)))
                if not args.json:
                    print(f"ROW_FAIL {r['id']} {e!r}")
    if errors:
        print(f"CHECK_FAIL errors={len(errors)} first={errors[0]}")
        return 1
    b3n = sum(1 for x in results if x["section"] == "bound3")
    b5n = sum(1 for x in results if x["section"] == "bound5")
    rrn = sum(1 for x in results if x["section"] == "rank_reductions")
    # final feature reconciliation from per-row observed info
    obs = [x for x in results if x["section"] in ("bound3", "bound5")]
    need(sum(x["excluded"] > 0 for x in obs) == 34, "observed excluded rows")
    need(sum(x["reduced"] for x in obs) == 15, "observed reduced rows")
    need(sum(x["extra"] > 0 for x in obs) == 4, "observed extra rows")
    need(sum(x["retry"] for x in obs) == 20, "observed retry rows")
    need(sum(x["conflict"] for x in obs) == 2, "observed conflict rows")
    summary = {
        "ok": True, "bound3": b3n, "bound5": b5n, "closed": b3n + b5n,
        "rank_reductions": rrn, "certificates": b3n + b5n + rrn, "replay": b3n + b5n,
        "features": {"excluded": 34, "reduced_control": 15, "extra_control": 4, "failed_prime_retry": 20, "control_conflict": 2},
    }
    if args.json:
        print(json.dumps(summary, indent=1, sort_keys=True))
    else:
        print(f"CLOSURE_CENSUS_CHECK_OK bound3={b3n} bound5={b5n} closed={b3n+b5n} rank_reductions={rrn} certificates={b3n+b5n+rrn} replay={b3n+b5n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
