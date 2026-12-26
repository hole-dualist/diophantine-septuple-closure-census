#!/usr/bin/env python3
"""T3 tests for the ctpairing exact LLL fast backend, exact guards, and --backend toggle.

Covers:
  - backend resolution (fast default, env override, explicit auto/fast/legacy);
  - exact equivalence of legacy/fast/auto on deterministic SPD matrices n=1..6 and a
    500-digit ill-conditioned 6x6 Gram matrix;
  - Sylvester/non-PD, singular, zero-row and non-symmetric guard cases;
  - guard-input and malformed-result cases, and guard-failure fallback (det(T) != +-1,
    H' mismatch, malformed result, missing gmpy2, caller guard; caller guard inactive in legacy);
  - adaptive covariant precision branch (exact PD guard input, bounded escalation ladder,
    downward refinement, legacy bypass, auto mode, bound exhaustion, mpmath state restoration);
  - the CLI --backend {auto,fast,legacy} toggle matrix and byte-identical certificates.
"""
from __future__ import annotations

import contextlib
import hashlib
import io
import json
import os
import random
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
try:
    sys.set_int_max_str_digits(0)
except AttributeError:
    pass

import ctpairing.arith as A
import ctpairing.covers as C
import ctpairing.local as L
import verify as verifier
from ctpairing.arith import Q
from ctpairing.cli import main as cli_main

CHECKS = 0
FAILURES = 0


def check(cond: bool, msg: str) -> None:
    global CHECKS, FAILURES
    CHECKS += 1
    if not cond:
        FAILURES += 1
        print(f"FAIL: {msg}", flush=True)


def stderr_lines(func):
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err):
            out = func()
        exc = None
    except Exception as ex:  # noqa: BLE001 - test records clean exceptions
        out = None
        exc = ex
    lines = [ln for ln in err.getvalue().splitlines() if ln.strip()]
    return out, exc, lines


def clear_gram(G):
    H, _D = A._clear_gram(G)
    return H


def exact_gram_ok(G, T):
    n = len(G)
    if len(T) != n or any(len(row) != n for row in T):
        return False
    T_int = [[int(x) for x in row] for row in T]
    if any(Q(x) != t for row, trow in zip(T, T_int) for x, t in zip(row, trow)):
        return False
    if A._det_int(T_int) not in (1, -1):
        return False
    H0 = clear_gram(G)
    H_new = A._transform_gram_int(H0, T_int)
    return all(H_new[i][j] == H_new[j][i] for i in range(n) for j in range(i)) and A._det_int(H_new) == A._det_int(H0)


def spd_from_lower(L):
    n = len(L)
    return [[Q(sum(L[i][k] * L[j][k] for k in range(n))) for j in range(n)] for i in range(n)]


def exact_lll_reduced_ok(G, T, delta):
    """Exact size-reduction and Lovasz conditions for the reduced integer Gram."""
    n = len(G)
    H0 = clear_gram(G)
    H = A._transform_gram_int(H0, [[int(x) for x in row] for row in T])
    mu = [[Q(0)] * n for _ in range(n)]
    B = [Q(0)] * n
    for i in range(n):
        for j in range(i):
            s = Q(H[i][j]) - sum(mu[i][k] * mu[j][k] * B[k] for k in range(j))
            if B[j] == 0:
                return False
            mu[i][j] = s / B[j]
        Bi = Q(H[i][i]) - sum(mu[i][k] ** 2 * B[k] for k in range(i))
        if Bi <= 0:
            return False
        B[i] = Bi
    for i in range(n):
        for j in range(i):
            if abs(mu[i][j]) > Q(1, 2):
                return False
        if i > 0 and B[i] < (Q(delta) - mu[i][i - 1] ** 2) * B[i - 1]:
            return False
    return True


def test_backend_resolution():
    saved_env = os.environ.pop("CTPAIRING_LLL_FAST", None)
    saved_setting = A.get_lll_backend_setting()
    try:
        A.set_lll_backend(None)
        check(A.resolve_lll_backend() == "fast", "default backend is fast when env is unset")
        os.environ["CTPAIRING_LLL_FAST"] = "0"
        check(A.resolve_lll_backend() == "legacy", "CTPAIRING_LLL_FAST=0 forces legacy when setting is None")
        os.environ["CTPAIRING_LLL_FAST"] = "1"
        check(A.resolve_lll_backend() == "fast", "CTPAIRING_LLL_FAST=1 resolves to fast")
        A.set_lll_backend("legacy")
        check(A.resolve_lll_backend() == "legacy", "explicit legacy overrides CTPAIRING_LLL_FAST=1")
        A.set_lll_backend("fast")
        check(A.resolve_lll_backend() == "fast", "explicit fast resolves to fast")
        A.set_lll_backend("auto")
        check(A.resolve_lll_backend() == "fast", "explicit auto resolves to fast")
        os.environ.pop("CTPAIRING_LLL_FAST", None)
        bad = False
        try:
            A.set_lll_backend("bogus")
        except ValueError:
            bad = True
        check(bad, "unknown backend setting raises ValueError")
    finally:
        if saved_env is not None:
            os.environ["CTPAIRING_LLL_FAST"] = saved_env
        else:
            os.environ.pop("CTPAIRING_LLL_FAST", None)
        A.set_lll_backend(saved_setting)


def test_spd_exact_equivalence():
    saved = A.get_lll_backend_setting()
    try:
        rng = random.Random(629)
        for n in range(1, 7):
            for trial in range(4):
                L = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
                for i in range(n):
                    L[i][i] = rng.randint(1, 9)
                G = spd_from_lower(L)
                # Add a rational variant on some trials.
                if trial % 2 == 1:
                    den = rng.randint(2, 7)
                    G = [[Q(x, den) for x in row] for row in G]
                A.set_lll_backend("legacy")
                T0, exc0, err0 = stderr_lines(lambda: A.lll_gram(G))
                check(exc0 is None and err0 == [], f"legacy SPD n={n} trial={trial} no warning")
                for mode in ("fast", "auto"):
                    A.set_lll_backend(mode)
                    T, exc, err = stderr_lines(lambda: A.lll_gram(G))
                    check(exc is None and err == [], f"{mode} SPD n={n} trial={trial} clean")
                    check(T == T0, f"{mode} SPD n={n} trial={trial} T identical to legacy")
                    check(exact_gram_ok(G, T), f"{mode} SPD n={n} trial={trial} det/H' exact")

        # 500-digit ill-conditioned 6x6 SPD Gram matrix (condition number ~10^1000).
        rng = random.Random(629)
        diag = [10 ** 250, 10 ** 200, 10 ** 150, 10 ** 100, 10 ** 50, 1]
        L = [[0] * 6 for _ in range(6)]
        for i in range(6):
            L[i][i] = diag[i]
            for j in range(i):
                L[i][j] = rng.randint(-3, 3)
        G = spd_from_lower(L)
        check(max(abs(x.numerator).bit_length() for row in G for x in row) > 1500,
              "500-digit matrix has >1500-bit entries")
        T_out = {}
        for mode in ("legacy", "fast", "auto"):
            A.set_lll_backend(mode)
            T, exc, err = stderr_lines(lambda: A.lll_gram(G))
            check(exc is None and err == [], f"500-digit SPD {mode} no crash/warning")
            check(exact_gram_ok(G, T), f"500-digit SPD {mode} det/H' exact")
            T_out[mode] = T
        check(T_out["legacy"] == T_out["fast"] == T_out["auto"],
              "500-digit SPD T identical across legacy/fast/auto")
    finally:
        A.set_lll_backend(saved)


def test_non_pd_edge_cases():
    saved = A.get_lll_backend_setting()
    try:
        cases = {
            "indefinite2": [[1, 2], [2, 1]],
            "indefinite3": [[1, 0, 0], [0, 1, 0], [0, 0, -1]],
            "singular2": [[1, 1], [1, 1]],
            "zero2": [[1, 0], [0, 0]],
            "zero_row3": [[2, 1, 0], [1, 2, 0], [0, 0, 0]],
            "zero6": [[0] * 6 for _ in range(6)],
            "nonsymmetric2": [[1, 2], [3, 4]],
        }
        for name, raw in cases.items():
            G = [[Q(x) for x in row] for row in raw]
            A.set_lll_backend("legacy")
            out0, exc0, err0 = stderr_lines(lambda: A.lll_gram(G))
            check(err0 == [], f"legacy {name} emits no warning")
            if exc0 is None:
                check(exact_gram_ok(G, out0), f"legacy {name} output has det +-1 and exact H'")
            for mode in ("fast", "auto"):
                A.set_lll_backend(mode)
                out, exc, lines = stderr_lines(lambda: A.lll_gram(G))
                check(len(lines) == 1, f"{mode} {name} logs exactly one warning line (got {len(lines)})")
                if exc0 is None:
                    check(exc is None and out == out0,
                          f"{mode} {name} falls back to identical legacy output")
                    check(exact_gram_ok(G, out), f"{mode} {name} output has det +-1")
                else:
                    check(isinstance(exc0, ZeroDivisionError), f"legacy {name} raises ZeroDivisionError")
                    check(isinstance(exc, ValueError) and "not positive definite" in str(exc),
                          f"{mode} {name} refuses non-PD with clean ValueError")
        # Empty matrix stays valid in every mode.
        for mode in ("legacy", "fast", "auto"):
            A.set_lll_backend(mode)
            check(A.lll_gram([]) == [], f"{mode} empty Gram returns []")
    finally:
        A.set_lll_backend(saved)


def test_guard_failure_fallbacks():
    saved = A.get_lll_backend_setting()
    orig_fast = A._lll_gram_fast
    orig_covers_lll = C.lll_gram
    G = [[Q(4), Q(1), Q(2)], [Q(1), Q(3), Q(1)], [Q(2), Q(1), Q(5)]]
    delta = Q(99, 100)
    A.set_lll_backend("legacy")
    T_legacy = A.lll_gram(G, delta)
    ok_ns, reason_ns = A._lll_input_guard([[Q(1), Q(0)], [Q(0), Q(1), Q(0)]])
    check(not ok_ns and "not square" in reason_ns, "guard rejects non-square Gram")
    ok_nr, reason_nr = A._lll_input_guard([[Q(1), "x"], ["x", Q(1)]])
    check(not ok_nr and "non-rational" in reason_nr, "guard rejects non-rational entry")
    G_float = [[10.9, 3.1], [3.1, 1.9]]
    ok_fl, reason_fl = A._lll_input_guard(G_float)
    check(not ok_fl and "non-rational" in reason_fl,
          "guard rejects floating-point/non-rational Gram entries")
    A.set_lll_backend("legacy")
    T_fl_legacy, exc_fl_legacy, err_fl_legacy = stderr_lines(lambda: A.lll_gram(G_float, delta))
    check(exc_fl_legacy is None and err_fl_legacy == [],
          "legacy float Gram path unchanged and emits no warning")
    A.set_lll_backend("fast")
    out_fl, exc_fl, lines_fl = stderr_lines(lambda: A.lll_gram(G_float, delta))
    check(exc_fl is None and out_fl == T_fl_legacy,
          "fast float Gram falls back to identical legacy output")
    check(len(lines_fl) == 1 and "non-rational" in lines_fl[0],
          "fast float Gram logs one non-rational warning line")
    try:
        # 1. det(T) guard failure: fast returns T with det != +-1.
        def fake_det(G_in, delta=Q(3, 4), _return_gram=False):
            T, H = orig_fast(G_in, delta, _return_gram=True)
            T_bad = [row[:] for row in T]
            T_bad[0] = [2 * x for x in T_bad[0]]
            return (T_bad, H) if _return_gram else T_bad

        A._lll_gram_fast = fake_det
        A.set_lll_backend("fast")
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy, "det guard failure falls back to legacy T")
        check(len(lines) == 1 and "det(T)" in lines[0], "det guard failure logs one warning line")

        # 2. H' guard failure: fast returns a perturbed reduced Gram.
        def fake_h(G_in, delta=Q(3, 4), _return_gram=False):
            T, H = orig_fast(G_in, delta, _return_gram=True)
            H_bad = [row[:] for row in H]
            H_bad[0][0] += 1
            return (T, H_bad) if _return_gram else T

        A._lll_gram_fast = fake_h
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy, "H' guard failure falls back to legacy T")
        check(len(lines) == 1 and "H'" in lines[0], "H' guard failure logs one warning line")

        # 3. Missing fast backend (gmpy2 ImportError) falls back cleanly.
        def fake_import(G_in, delta=Q(3, 4), _return_gram=False):
            raise ImportError("gmpy2 missing (test)")

        A._lll_gram_fast = fake_import
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy, "missing gmpy2 falls back to legacy T")
        check(len(lines) == 1 and "unavailable" in lines[0], "missing gmpy2 logs one warning line")

        # 4. Malformed fast result (not a (T, H') tuple despite _return_gram=True).
        def fake_malformed(G_in, delta=Q(3, 4), _return_gram=False):
            T, _H = orig_fast(G_in, delta, _return_gram=True)
            return T

        A._lll_gram_fast = fake_malformed
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy, "malformed fast result falls back to legacy T")
        check(len(lines) == 1 and "malformed" in lines[0], "malformed fast result logs one warning line")

        # 5. Caller guard failure in covers._lll_gram_checked (fast mode only).
        C.lll_gram = lambda G_in, delta=Q(3, 4): [[2, 0, 0], [0, 1, 0], [0, 0, 1]]
        out, exc, lines = stderr_lines(lambda: C._lll_gram_checked(G, delta))
        check(exc is None and out == T_legacy, "caller guard failure falls back to legacy T")
        check(len(lines) == 1 and "guard" in lines[0], "caller guard failure logs one warning line")
        A._lll_gram_fast = orig_fast
        C.lll_gram = orig_covers_lll
        out, exc, lines = stderr_lines(lambda: C._lll_gram_checked(G, delta))
        check(exc is None and out == T_legacy and lines == [], "caller guard passes clean fast T")

        # 6. Legacy mode bypasses the caller guard and warning path.
        bad_T = [[2, 0, 0], [0, 1, 0], [0, 0, 1]]
        C.lll_gram = lambda G_in, delta=Q(3, 4): bad_T
        A.set_lll_backend("legacy")
        out, exc, lines = stderr_lines(lambda: C._lll_gram_checked(G, delta))
        check(exc is None and out == bad_T and lines == [], "caller guard inactive in legacy mode")
    finally:
        A._lll_gram_fast = orig_fast
        C.lll_gram = orig_covers_lll
        A.set_lll_backend(saved)


def test_adaptive_covariant_precision():
    saved = A.get_lll_backend_setting()
    orig_builder = C._covariant_gram_at_dps
    try:
        non_pd = [[Q(1), Q(2)], [Q(2), Q(1)]]
        pd = [[Q(2), Q(0)], [Q(0), Q(2)]]
        calls = []

        def make_builder(threshold):
            def fake_builder(A_star_list, A_list, dps):
                calls.append(dps)
                return pd if dps >= threshold else non_pd
            return fake_builder

        # Fast tall-branch escalation starts above the historical 1600-dps attempt.
        C._covariant_gram_at_dps = make_builder(3200)
        A.set_lll_backend("fast")
        calls.clear()
        G_out = C._adaptive_covariant_gram([], [], non_pd, lam_bits=900)
        check(G_out == pd, "adaptive fast tall Gram returns first PD level")
        check(calls[0] == 3200, f"adaptive fast tall starts at 3200 (got {calls})")
        check(all(1600 <= c <= 25600 for c in calls), "adaptive calls stay bounded")

        # Small-branch escalation includes full 1600 dps before 3200.
        C._covariant_gram_at_dps = make_builder(3200)
        calls.clear()
        G_out = C._adaptive_covariant_gram([], [], non_pd, lam_bits=700)
        check(G_out == pd, "adaptive fast small-branch Gram returns PD at 3200")
        check(calls[:2] == [1600, 3200],
              f"adaptive fast small-branch starts 1600 then 3200 (got {calls})")

        # Auto mode uses the same adaptive branch; downward bisection is exercised.
        C._covariant_gram_at_dps = make_builder(2000)
        A.set_lll_backend("fast")
        calls.clear()
        G_out = C._adaptive_covariant_gram([], [], non_pd, lam_bits=700)
        check(G_out == pd, "adaptive downward refinement returns a PD Gram")
        check(calls[:2] == [1600, 3200] and any(1600 < c < 3200 for c in calls),
              f"adaptive escalates down after first PD level (got {calls})")

        C._covariant_gram_at_dps = make_builder(12800)
        A.set_lll_backend("auto")
        calls.clear()
        G_out = C._adaptive_covariant_gram([], [], non_pd, lam_bits=900)
        check(G_out == pd, "adaptive auto Gram escalates to 12800")
        check(calls[:3] == [3200, 6400, 12800],
              f"adaptive auto walks ladder in order (got {calls})")

        # Bound exhaustion returns the original historical Gram for the normal guard/fallback.
        C._covariant_gram_at_dps = make_builder(10**9)
        A.set_lll_backend("fast")
        calls.clear()
        G_out = C._adaptive_covariant_gram([], [], non_pd, lam_bits=900)
        check(G_out is non_pd, "adaptive bound exhaustion returns original Gram")
        check(calls == [3200, 6400, 12800, 25600],
              f"adaptive bound exhaustion stops at 25600 (got {calls})")
        out, exc, lines = stderr_lines(lambda: C._lll_gram_checked(non_pd, Q(99, 100)))
        check(exc is None and len(lines) == 1,
              "bound-exhausted non-PD Gram still takes one-line guard fallback path")

        # Already-PD historical Gram short-circuits without any precision rebuild.
        C._covariant_gram_at_dps = make_builder(0)
        calls.clear()
        G_out = C._adaptive_covariant_gram([], [], pd, lam_bits=900)
        check(G_out is pd and calls == [], "adaptive skips rebuild when historical Gram is PD")

        # Legacy mode bypasses the adaptive branch entirely (and emits no warning).
        A.set_lll_backend("legacy")
        calls.clear()
        out, exc, lines = stderr_lines(lambda: C._adaptive_covariant_gram([], [], non_pd, lam_bits=900))
        check(exc is None and out is non_pd and calls == [] and lines == [],
              "adaptive branch inactive in legacy mode")

        # Real helper restores the global mpmath precision (small-branch 1600-bit state).
        C._covariant_gram_at_dps = orig_builder
        import mpmath
        zero4 = [[Q(0)] * 4 for _ in range(4)]
        A_star_zero = [zero4 for _ in range(6)]
        A_zero = [zero4 for _ in range(6)]
        saved_prec = mpmath.mp.prec
        try:
            mpmath.mp.prec = 1600
            G0 = C._covariant_gram_at_dps(A_star_zero, A_zero, 3200)
            check(G0 == [[Q(2 if i == j else 0) for j in range(4)] for i in range(4)],
                  "covariant helper returns 2*identity matrix for zero kernels")
            check(mpmath.mp.prec == 1600, "covariant helper restores mpmath prec after rebuild")
        finally:
            mpmath.mp.prec = saved_prec
    finally:
        C._covariant_gram_at_dps = orig_builder
        A.set_lll_backend(saved)


def test_c_lll_tier():
    saved_setting = A.get_lll_backend_setting()
    saved_env_c = os.environ.pop("CTPAIRING_LLL_C", None)
    saved_avail = A._C_LLL_AVAILABLE
    orig_c = A._lll_gram_fast_c
    real_c_available = bool(saved_avail)
    try:
        delta = Q(99, 100)
        G = [[Q(4), Q(1), Q(2)], [Q(1), Q(3), Q(1)], [Q(2), Q(1), Q(5)]]
        A.set_lll_backend("legacy")
        T_legacy = A.lll_gram(G, delta)
        T_py, H_py = A._lll_gram_fast_py(G, delta, _return_gram=True)
        check(T_legacy == T_py, "C-tier test Gram: pure fast T equals legacy T")
        check(isinstance(saved_avail, bool), "C-tier capability flag is boolean")

        # 1. Library unavailable: silent fallback to pure-Python fast path.
        A._C_LLL_AVAILABLE = False
        A.set_lll_backend("fast")

        def unexpected_c(G_in, d=Q(99, 100)):
            raise AssertionError("C tier called while unavailable")

        A._lll_gram_fast_c = unexpected_c
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and lines == [] and out == T_py,
              "missing C library silently uses pure-Python fast path")
        check(A._c_lll_enabled() is False, "missing C library reports C tier disabled")

        # 2. Library present but forced off via CTPAIRING_LLL_C=0: silent pure fast.
        A._C_LLL_AVAILABLE = True
        calls = {"n": 0}

        def fake_valid(G_in, d=Q(99, 100)):
            calls["n"] += 1
            return A._lll_gram_fast_py(G_in, d, _return_gram=True)

        A._lll_gram_fast_c = fake_valid
        os.environ["CTPAIRING_LLL_C"] = "0"
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and lines == [] and out == T_py and calls["n"] == 0,
              "CTPAIRING_LLL_C=0 silently uses pure-Python fast path")
        check(A._c_lll_enabled() is False, "CTPAIRING_LLL_C=0 reports C tier disabled")
        os.environ.pop("CTPAIRING_LLL_C", None)

        # 3. Enabled C tier dispatches to C and passes the exact guards.
        calls["n"] = 0
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and lines == [] and out == T_py and calls["n"] == 1,
              "enabled C tier is called and passes det/H' guard")
        # The generic default delta=3/4 stays on the pure-Python fast LLL.
        calls["n"] = 0
        out34, exc, lines = stderr_lines(lambda: A.lll_gram(G))
        check(exc is None and lines == [] and calls["n"] == 0,
              "C tier is skipped for delta=3/4 (pure fast LLL)")
        check(out34 == A._lll_gram_fast_py(G, Q(3, 4)),
              "default-delta fast T equals pure-Python fast LLL")
        # Legacy mode never calls C even when enabled.
        A.set_lll_backend("legacy")
        calls["n"] = 0
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and lines == [] and out == T_legacy and calls["n"] == 0,
              "legacy mode bypasses C tier")
        A.set_lll_backend("fast")

        # 4. Guard behaviour on C results: bad det(T), bad H', non-integer T, C exception.
        def fake_bad_det(G_in, d=Q(99, 100)):
            T, H = A._lll_gram_fast_py(G_in, d, _return_gram=True)
            T_bad = [row[:] for row in T]
            T_bad[0] = [2 * x for x in T_bad[0]]
            return T_bad, H

        A._lll_gram_fast_c = fake_bad_det
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy,
              "C-tier det guard failure falls back to legacy T")
        check(len(lines) == 1 and "det(T)" in lines[0],
              "C-tier det guard failure logs one warning line")

        def fake_bad_h(G_in, d=Q(99, 100)):
            T, H = A._lll_gram_fast_py(G_in, d, _return_gram=True)
            H_bad = [row[:] for row in H]
            H_bad[0][0] += 1
            return T, H_bad

        A._lll_gram_fast_c = fake_bad_h
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy,
              "C-tier H' guard failure falls back to legacy T")
        check(len(lines) == 1 and "H'" in lines[0],
              "C-tier H' guard failure logs one warning line")

        def fake_nonint(G_in, d=Q(99, 100)):
            T, H = A._lll_gram_fast_py(G_in, d, _return_gram=True)
            T_bad = [row[:] for row in T]
            T_bad[0][0] = Q(T_bad[0][0]) + Q(1, 2)
            return T_bad, H

        A._lll_gram_fast_c = fake_nonint
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy,
              "C-tier non-integer T falls back to legacy T")
        check(len(lines) == 1 and "non-integer" in lines[0],
              "C-tier non-integer T logs one warning line")

        def fake_raise(G_in, d=Q(99, 100)):
            raise RuntimeError("synthetic C failure")

        A._lll_gram_fast_c = fake_raise
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
        check(exc is None and out == T_legacy,
              "C-tier runtime failure falls back to legacy T")
        check(len(lines) == 1 and "C LLL failed" in lines[0],
              "C-tier runtime failure logs one warning line")

        # Non-PD input is rejected by the input guard before the C tier is called.
        calls["n"] = 0
        A._lll_gram_fast_c = fake_valid
        G_nonpd = [[Q(1), Q(2)], [Q(2), Q(1)]]
        A.set_lll_backend("legacy")
        out0, exc0, _ = stderr_lines(lambda: A.lll_gram(G_nonpd, delta))
        A.set_lll_backend("fast")
        out, exc, lines = stderr_lines(lambda: A.lll_gram(G_nonpd, delta))
        check(calls["n"] == 0 and len(lines) == 1,
              "non-PD input rejected before C-tier call with one warning")
        if exc0 is None:
            check(exc is None and out == out0,
                  "non-PD input goes through legacy fallback after guard rejection")
        else:
            check(exc is not None and isinstance(exc, ValueError),
                  "non-PD input under fast C tier gives clean ValueError after fallback")

        # 4b. Float/non-exact entries are rejected before any C call with fallback.
        calls["n"] = 0
        A._lll_gram_fast_c = fake_valid
        G_float = [[10.9, 3.1], [3.1, 1.9]]
        A.set_lll_backend("legacy")
        out_fl_leg, _, _ = stderr_lines(lambda: A.lll_gram(G_float, delta))
        A.set_lll_backend("fast")
        out_fl, exc_fl, lines_fl = stderr_lines(lambda: A.lll_gram(G_float, delta))
        check(calls["n"] == 0 and exc_fl is None and out_fl == out_fl_leg,
              "float input rejected before C call and falls back to identical legacy output")
        check(len(lines_fl) == 1 and "non-rational" in lines_fl[0],
              "float input logs one non-rational warning line in C-enabled fast mode")

        # 5. Stored profile-row Grams: active C tier versus pure-Python fast path.
        gdir = ROOT.parent / "logs" / "o621_deep_gmats"
        files = sorted(gdir.glob("lll4_*.json")) if gdir.is_dir() else []
        stored_pd = []
        for path in files:
            data = json.loads(path.read_text(encoding="utf-8"))
            G_s = [[Q(int(x[0]), int(x[1])) for x in row] for row in data["G"]]
            ok, _ = A._lll_input_guard(G_s)
            if ok:
                stored_pd.append((path.name, G_s))
        check(len(files) == 27 and len(stored_pd) == 12,
              f"stored profile Grams: 12 PD of 27 found (got {len(stored_pd)}/{len(files)})")
        A._C_LLL_AVAILABLE = real_c_available
        if real_c_available:
            A._lll_gram_fast_c = orig_c
            A.set_lll_backend("fast")
            # fplll global MPFR precision is restored and failed real reductions fall back.
            prec_before = A._FpylllFPLLL.get_precision()
            T_dir, H_dir = A._lll_gram_fast_c(G, delta)
            check(A._FpylllFPLLL.get_precision() == prec_before,
                  "C tier restores fplll MPFR precision after a call")
            check(H_dir == A._transform_gram_int(clear_gram(G), T_dir),
                  "C tier returns the fplll reduced Gram consistent with T H T^T")
            saved_reduce = A._FpylllLLL.Reduction
            try:
                def raise_reduction(*args, **kwargs):
                    from fpylll.util import ReductionError
                    raise ReductionError(b"infinite loop in babai")

                A._FpylllLLL.Reduction = raise_reduction
                out, exc, lines = stderr_lines(lambda: A.lll_gram(G, delta))
                check(exc is None and out == T_legacy and len(lines) == 1
                      and "C LLL failed" in lines[0] and "ReductionError" in lines[0],
                      "real fpylll ReductionError falls back to legacy with one warning")
                check(A._FpylllFPLLL.get_precision() == prec_before,
                      "C tier restores fplll MPFR precision after a failure")
            finally:
                A._FpylllLLL.Reduction = saved_reduce
            # Documented synthetic tie case: C picks an alternate exact LLL-reduced basis.
            rng = random.Random(632)
            G_diff = None
            for idx in range(4):
                n = 2 + (idx % 5)
                L = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)]
                for i in range(n):
                    for j in range(i + 1, n):
                        L[i][j] = 0
                    L[i][i] = rng.randint(1, 4)
                G_diff = spd_from_lower(L)
            T_py_d, H_py_d = A._lll_gram_fast_py(G_diff, delta, _return_gram=True)
            T_c_d, H_c_d = A._lll_gram_fast_c(G_diff, delta)
            check((T_c_d != T_py_d or H_c_d != H_py_d)
                  and exact_lll_reduced_ok(G_diff, T_c_d, delta),
                  "synthetic tie Gram: C gives a different but exact LLL-reduced basis")
            out, exc, lines = stderr_lines(lambda: A.lll_gram(G_diff, delta))
            check(exc is None and lines == [] and exact_gram_ok(G_diff, out),
                  "synthetic tie Gram: C alternate reduction passes exact fast guards cleanly")
            for label, G_s in stored_pd:
                T_py_s, H_py_s = A._lll_gram_fast_py(G_s, delta, _return_gram=True)
                out, exc, lines = stderr_lines(lambda G_s=G_s: A._lll_gram_fast(G_s, delta, _return_gram=True))
                check(exc is None and lines == [] and isinstance(out, tuple),
                      f"C tier stored {label} runs cleanly")
                if not (exc is None and lines == [] and isinstance(out, tuple)):
                    continue
                T_c_s, H_c_s = out
                check(T_c_s == T_py_s or H_c_s == H_py_s,
                      f"C tier stored {label}: same T or equivalent reduced Gram")
                check(exact_gram_ok(G_s, T_c_s),
                      f"C tier stored {label}: exact det/H' guard")
                check(H_c_s == A._transform_gram_int(clear_gram(G_s), T_c_s),
                      f"C tier stored {label}: H' exact transform")
                check(A._det_int(H_c_s) == A._det_int(H_py_s),
                      f"C tier stored {label}: det(H') unchanged")
            # Public guarded entry point on the largest stored PD Gram.
            label_big, G_big = max(stored_pd, key=lambda kv: max(abs(x).bit_length() for row in clear_gram(kv[1]) for x in row))
            T_py_big = A._lll_gram_fast_py(G_big, delta)
            out, exc, lines = stderr_lines(lambda: A.lll_gram(G_big, delta))
            check(exc is None and lines == [] and out == T_py_big,
                  f"C tier guarded lll_gram matches pure T on {label_big}")
        else:
            check(A._c_lll_enabled() is False,
                  "C tier disabled by capability detection when fpylll is absent")
    finally:
        A._lll_gram_fast_c = orig_c
        A._C_LLL_AVAILABLE = saved_avail
        if saved_env_c is not None:
            os.environ["CTPAIRING_LLL_C"] = saved_env_c
        else:
            os.environ.pop("CTPAIRING_LLL_C", None)
        A.set_lll_backend(saved_setting)


def test_backend2_items():
    saved = A.get_lll_backend_setting()
    orig_q = C._qform_transform_cleared
    orig_poly = C._poly_mat_det6_cleared
    orig_mm = C._mat_mul_cleared
    orig_mpz = C._mpz
    orig_gmpy2_avail = C._GMPY2_AVAILABLE
    try:
        # Prime-factor cache: fast/auto only, exact values, safe copies.
        A._FACTORINT_CACHE.clear()
        A.set_lll_backend("legacy")
        r_legacy = A.factorint_exact(1620)
        check(r_legacy == {2: 2, 3: 4, 5: 1}, "factorint_exact legacy exact value")
        check(not A._FACTORINT_CACHE, "legacy factorint_exact leaves cache empty")
        check(A.factorint_exact(1) == {}, "factorint_exact(1) is empty")
        got_zero = False
        try:
            A.factorint_exact(0)
        except ValueError:
            got_zero = True
        check(got_zero, "factorint_exact(0) still raises ValueError")
        A._FACTORINT_CACHE.clear()
        A.set_lll_backend("fast")
        r_fast = A.factorint_exact(1620)
        check(r_fast == r_legacy, "fast factorint_exact matches legacy value")
        check(1620 in A._FACTORINT_CACHE, "fast factorint_exact populates cache")
        r_mut = A.factorint_exact(1620)
        r_mut[2] = 99
        check(A.factorint_exact(1620) == r_legacy, "cache returns fresh dict copy")
        check(A.factorint_exact(-1620) == r_legacy, "cache handles negative input as |n|")
        A.set_lll_backend("auto")
        A._FACTORINT_CACHE.clear()
        check(A.factorint_exact(3600) == {2: 4, 3: 2, 5: 2}
              and 3600 in A._FACTORINT_CACHE, "auto factorint_exact caches exact value")
        A.set_lll_backend("legacy")

        # Cleared-integer 6x6 helpers: exact equality with legacy on rational inputs.
        rng = random.Random(633)

        def rand_mat(n, lo=-11, hi=11, dmax=9):
            return [[Q(rng.randint(lo, hi), rng.randint(1, dmax)) for _ in range(n)] for _ in range(n)]

        q_pairs = []
        for trial in range(4):
            T = rand_mat(6)
            G = rand_mat(6)
            H = rand_mat(6)
            if trial % 2 == 0:
                H = [[G[i][j] + G[j][i] for j in range(6)] for i in range(6)]
            lam = Q(rng.randint(-5, 5), rng.randint(1, 7))
            A.set_lll_backend("legacy")
            q0 = C.qform_transform(H, T)
            d0 = C._poly_mat_det6(lam, G, H)
            A.set_lll_backend("fast")
            q1 = C.qform_transform(H, T)
            d1 = C._poly_mat_det6(lam, G, H)
            check(q1 == q0, f"qform_transform fast exact equality trial={trial}")
            check(d1 == d0, f"_poly_mat_det6 fast exact equality trial={trial}")
            A.set_lll_backend("auto")
            check(C.qform_transform(H, T) == q0, f"qform_transform auto exact trial={trial}")
            check(C._poly_mat_det6(lam, G, H) == d0, f"_poly_mat_det6 auto exact trial={trial}")
            if trial == 0:
                q_pairs.append((H, T, q0, G, lam, d0))
        H0, T0, q0, G0, lam0, d0 = q_pairs[0]
        check(all(q0[i][j] == q0[j][i] for i in range(6) for j in range(6)),
              "symmetric qform_transform result is symmetric")

        # Exact fallback when a cleared helper raises (legacy Fraction result identical).
        def boom(*args, **kwargs):
            raise RuntimeError("synthetic backend2 failure")

        A.set_lll_backend("fast")
        C._qform_transform_cleared = boom
        q_fb, exc_fb, lines_fb = stderr_lines(lambda: C.qform_transform(H0, T0))
        check(exc_fb is None and q_fb == q0,
              "qform_transform fallback returns exact legacy result")
        check(len(lines_fb) == 1 and "WARNING" in lines_fb[0],
              "qform_transform fallback logs one warning line")
        C._qform_transform_cleared = orig_q
        C._poly_mat_det6_cleared = boom
        d_fb, exc_fb, lines_fb = stderr_lines(lambda: C._poly_mat_det6(lam0, G0, H0))
        check(exc_fb is None and d_fb == d0,
              "_poly_mat_det6 fallback returns exact legacy result")
        check(len(lines_fb) == 1 and "WARNING" in lines_fb[0],
              "_poly_mat_det6 fallback logs one warning line")
        C._poly_mat_det6_cleared = orig_poly

        # Real non-integer/non-rational (float) inputs: one warning + legacy result.
        A.set_lll_backend("legacy")
        H_id = [[Q(1 if i == j else 0) for j in range(6)] for i in range(6)]
        T_float = [[0.5 if i == j else 0.0 for j in range(6)] for i in range(6)]
        q_old_float = C.qform_transform(H_id, T_float)
        G_float = [[0.5 if i == j else 0.0 for j in range(6)] for i in range(6)]
        d_old_float = C._poly_mat_det6(Q(1), G_float, H_id)
        A.set_lll_backend("fast")
        q_fl, exc_fl, lines_fl = stderr_lines(lambda: C.qform_transform(H_id, T_float))
        check(exc_fl is None and q_fl == q_old_float,
              "float qform_transform returns exact legacy fallback result")
        check(len(lines_fl) == 1 and "WARNING" in lines_fl[0],
              "float qform_transform logs one warning line")
        d_fl, exc_fl, lines_fl = stderr_lines(lambda: C._poly_mat_det6(Q(1), G_float, H_id))
        check(exc_fl is None and d_fl == d_old_float,
              "float _poly_mat_det6 returns exact legacy fallback result")
        check(len(lines_fl) == 1 and "WARNING" in lines_fl[0],
              "float _poly_mat_det6 logs one warning line")
        T_bad = [[Q(1 if i == j else 0) for j in range(6)] for i in range(6)]
        T_bad[0][1] = "x"
        A.set_lll_backend("legacy")
        _, exc_old_bad, _ = stderr_lines(lambda: C.qform_transform(H_id, T_bad))
        A.set_lll_backend("fast")
        _, exc_bad, lines_bad = stderr_lines(lambda: C.qform_transform(H_id, T_bad))
        check(type(exc_bad) is type(exc_old_bad) and len(lines_bad) == 1
              and "WARNING" in lines_bad[0],
              "non-rational qform_transform logs one warning and keeps legacy exception")

        # Missing gmpy2: one warning plus legacy fallback for each operation.
        Gdiag = C.fixed_G_matrix(False)
        C._mpz = int
        C._GMPY2_AVAILABLE = False
        A.set_lll_backend("fast")
        q_ng, exc_ng, lines_ng = stderr_lines(lambda: C.qform_transform(H0, T0))
        check(exc_ng is None and q_ng == q0 and len(lines_ng) == 1
              and "WARNING" in lines_ng[0] and "gmpy2" in lines_ng[0],
              "missing gmpy2 qform_transform warns once and returns legacy result")
        d_ng, exc_ng, lines_ng = stderr_lines(lambda: C._poly_mat_det6(lam0, G0, H0))
        check(exc_ng is None and d_ng == d0 and len(lines_ng) == 1
              and "WARNING" in lines_ng[0] and "gmpy2" in lines_ng[0],
              "missing gmpy2 _poly_mat_det6 warns once and returns legacy result")
        A.set_lll_backend("legacy")
        j0 = C.standardise_quadratic_form(Gdiag, 1)
        A.set_lll_backend("fast")
        j_ng_s, exc_ng, lines_ng = stderr_lines(lambda: C.standardise_quadratic_form(Gdiag, 1))
        check(exc_ng is None and j_ng_s == j0 and len(lines_ng) == 1
              and "WARNING" in lines_ng[0] and "gmpy2" in lines_ng[0],
              "missing gmpy2 standardise warns once and returns legacy result")
        C._mpz = orig_mpz
        C._GMPY2_AVAILABLE = orig_gmpy2_avail

        # standardise_quadratic_form fast/auto equal legacy, including fallbacks,
        # on both the fixed form and a nontrivial split diagonal form.
        G_split = [[Q(d) if i == j else Q(0) for j in range(6)]
                   for i, d in enumerate([1, -1, 1, -1, 1, -1])]
        A.set_lll_backend("legacy")
        s0 = C.standardise_quadratic_form(Gdiag, 1)
        s_split0 = C.standardise_quadratic_form(G_split, 1)
        eye6 = [[Q(1 if i == j else 0) for j in range(6)] for i in range(6)]
        check(s_split0 != eye6, "nontrivial split form standardisation is not identity")
        check(C.qform_transform(G_split, s_split0) == Gdiag,
              "nontrivial split form standardises exactly to fixed G")
        for mode in ("fast", "auto"):
            A.set_lll_backend(mode)
            check(C.standardise_quadratic_form(Gdiag, 1) == s0,
                  f"standardise_quadratic_form {mode} equals legacy")
            check(C.standardise_quadratic_form(G_split, 1) == s_split0,
                  f"standardise_quadratic_form {mode} nontrivial equals legacy")
        A.set_lll_backend("fast")
        C._mat_mul_cleared = boom
        s_fb, exc_fb, lines_fb = stderr_lines(lambda: C.standardise_quadratic_form(Gdiag, 1))
        check(exc_fb is None and s_fb == s0,
              "standardise matmul fallback equals legacy")
        check(len(lines_fb) == 1 and "WARNING" in lines_fb[0],
              "standardise matmul fallback logs one warning line")
        C._mat_mul_cleared = orig_mm
        C._qform_transform_cleared = boom
        s_fb, exc_fb, lines_fb = stderr_lines(lambda: C.standardise_quadratic_form(G_split, 1))
        check(exc_fb is None and s_fb == s_split0,
              "standardise qform fallback equals legacy")
        check(len(lines_fb) == 1 and "WARNING" in lines_fb[0],
              "standardise qform fallback logs exactly one warning line")
        C._qform_transform_cleared = orig_q
    finally:
        C._qform_transform_cleared = orig_q
        C._poly_mat_det6_cleared = orig_poly
        C._mat_mul_cleared = orig_mm
        C._mpz = orig_mpz
        C._GMPY2_AVAILABLE = orig_gmpy2_avail
        A.set_lll_backend(saved)


def test_backend3_items():
    saved = A.get_lll_backend_setting()
    saved_env_c = os.environ.pop("CTPAIRING_LLL_C", None)
    saved_env_fast = os.environ.pop("CTPAIRING_LLL_FAST", None)
    orig_pre = A._lll_pre_reduce_c
    orig_fpy = A._fpylll_reduce_int_gram
    orig_body = L._build_finite_local_certificate_body
    orig_eval = L._eval_p4_local
    orig_gmpy = L._GMPY2_OK
    orig_cache_max = L._PADIC_MOD_CACHE_MAX
    orig_force = L._LOCAL_FORCE_LEGACY
    try:
        # ---- Item 1: low-precision fpylll pre-reduction before exact high-precision LLL.
        check(A._C_LLL_PRE_MIN_BITS == 4096 and A._C_LLL_PRE_PREC == 512,
              "o634 pre-reduction threshold/precision constants are pinned")
        G_small = [[Q(4), Q(1)], [Q(1), Q(1)]]
        check(orig_pre(clear_gram(G_small), Q(99, 100)) is None,
              "o634 pre-reduction skips Grams below the 4096-bit threshold")
        B = 2 ** 3000
        G_big = [[Q(B * B + 1), Q(B)], [Q(B), Q(B * B)]]
        H_big = clear_gram(G_big)
        T_big_legacy = A.lll_gram_legacy(G_big, Q(99, 100))
        check(max(abs(x).bit_length() for row in H_big for x in row) >= 4096,
              "o634 synthetic pre-reduction Gram exceeds threshold")

        def boom_pre(*args, **kwargs):
            raise RuntimeError("synthetic pre-reduction failure")

        A.set_lll_backend("fast")
        if A._c_lll_enabled():
            # Exact pre-reduction transform and the historical direct path agree on a
            # stored large Gram; fplll precision is restored after both passes.
            gpath = ROOT.parent / "logs" / "o621_deep_gmats" / "lll4_12_S0807.json"
            if gpath.exists():
                gdata = json.loads(gpath.read_text(encoding="utf-8"))
                G_s = [[Q(int(x[0]), int(x[1])) for x in row] for row in gdata["G"]]
                H_s = clear_gram(G_s)
                T_pre = orig_pre(H_s, Q(99, 100))
                check(T_pre is not None and A._det_int(T_pre) in (1, -1),
                      "o634 pre-reduction returns a unimodular integer transform")
                A._lll_pre_reduce_c = lambda H, delta: None
                T_off, H_off = A._lll_gram_fast_c(G_s, Q(99, 100))
                A._lll_pre_reduce_c = orig_pre
                prec_before = A._FpylllFPLLL.get_precision()
                T_on, H_on = A._lll_gram_fast_c(G_s, Q(99, 100))
                check(T_on == T_off and H_on == H_off,
                      "o634 pre-reduction + exact LLL gives same T/H as direct C LLL")
                check(exact_gram_ok(G_s, T_on),
                      "o634 pre-reduced transform passes exact det/H' guard")
                check(A._FpylllFPLLL.get_precision() == prec_before,
                      "o634 pre-reduction restores fplll MPFR precision")
            # Pre-reduction failure -> exactly one warning plus exact legacy fallback.
            A._fpylll_reduce_int_gram = boom_pre
            out, exc, lines = stderr_lines(lambda: A.lll_gram(G_big, Q(99, 100)))
            check(exc is None and out == T_big_legacy,
                  "o634 pre-reduction failure falls back to exact legacy T")
            check(len(lines) == 1 and "pre-reduction failed" in lines[0]
                  and "WARNING" in lines[0],
                  "o634 pre-reduction failure logs exactly one warning line")
            # Non-unimodular pre-reduction transform -> one warning plus legacy fallback.
            A._fpylll_reduce_int_gram = lambda H, delta, precision: ([[2, 0], [0, 1]], H)
            out, exc, lines = stderr_lines(lambda: A.lll_gram(G_big, Q(99, 100)))
            check(exc is None and out == T_big_legacy,
                  "o634 non-unimodular pre-transform falls back to exact legacy T")
            check(len(lines) == 1 and "not +-1" in lines[0]
                  and "WARNING" in lines[0],
                  "o634 non-unimodular pre-transform logs exactly one warning line")
            A._fpylll_reduce_int_gram = orig_fpy
        else:
            check(A._C_LLL_AVAILABLE is False,
                  "o634 C pre-reduction skipped cleanly when fpylll is absent")

        # CTPAIRING_LLL_C=0 bypasses the C tier including pre-reduction.
        pre_calls = {"n": 0}

        def count_pre(H, delta):
            pre_calls["n"] += 1
            return orig_pre(H, delta)

        A._lll_pre_reduce_c = count_pre
        os.environ["CTPAIRING_LLL_C"] = "0"
        A.set_lll_backend("fast")
        out_c0, exc_c0, lines_c0 = stderr_lines(lambda: A.lll_gram(G_big, Q(99, 100)))
        check(exc_c0 is None and lines_c0 == [] and pre_calls["n"] == 0,
              "o634 CTPAIRING_LLL_C=0 bypasses pre-reduction")
        if A._c_lll_enabled() is False and not A._C_LLL_AVAILABLE:
            check(exact_gram_ok(G_big, out_c0),
                  "o634 pure-Python fast fallback exact when C disabled")
        os.environ.pop("CTPAIRING_LLL_C", None)
        A._lll_pre_reduce_c = orig_pre
        pre_calls["n"] = 0
        A._lll_pre_reduce_c = count_pre
        A.set_lll_backend("legacy")
        out_leg, exc_leg, lines_leg = stderr_lines(lambda: A.lll_gram(G_small))
        check(exc_leg is None and lines_leg == [] and pre_calls["n"] == 0
              and out_leg == A.lll_gram_legacy(G_small),
              "o634 legacy LLL bypasses pre-reduction and is unchanged")
        A._lll_pre_reduce_c = orig_pre

        # ---- Item 3: fast local Padic arithmetic, modulus cache and p4_eval.
        L._PADIC_MOD_CACHE.clear()
        L._LOCAL_FORCE_LEGACY = False
        A.set_lll_backend("legacy")
        a_leg = L.Padic.from_q(Q(7, 3), 101, 20)
        check(not L._PADIC_MOD_CACHE, "o634 legacy Padic bypasses modulus cache")
        A.set_lll_backend("fast")
        if L._GMPY2_OK:
            check(L._local_fast_active(), "o634 fast Padic path active with gmpy2")
            a_fast = L.Padic.from_q(Q(7, 3), 101, 20)
            check((101, 20) in L._PADIC_MOD_CACHE,
                  "o634 fast Padic populates modulus cache")
            check(int(L._padic_modulus(101, 20)) == 101 ** 20,
                  "o634 cached modulus is exact p**prec")
            check((a_fast.p, a_fast.prec, a_fast.val, int(a_fast.u))
                  == (a_leg.p, a_leg.prec, a_leg.val, int(a_leg.u)),
                  "o634 fast Padic.from_q matches legacy value")
            L._PADIC_MOD_CACHE_MAX = 2
            L._PADIC_MOD_CACHE.clear()
            for p_key in (2, 3, 5):
                L._padic_modulus(p_key, 7)
            check(len(L._PADIC_MOD_CACHE) <= 2 and (5, 7) in L._PADIC_MOD_CACHE,
                  "o634 Padic modulus cache stays bounded")
            L._PADIC_MOD_CACHE_MAX = orig_cache_max
            L._PADIC_MOD_CACHE.clear()
            A.set_lll_backend("auto")
            L.Padic.from_q(Q(5, 2), 7, 9)
            check((7, 9) in L._PADIC_MOD_CACHE,
                  "o634 auto backend uses fast Padic cache")
            A.set_lll_backend("fast")

        def ptup(x):
            return (x.p, x.prec, x.val, int(x.u))

        rng = random.Random(634)

        def rand_q(p):
            if rng.random() < 0.08:
                return Q(0)
            num = rng.randint(-10**4, 10**4) or 1
            if rng.random() < 0.3:
                num *= p ** rng.randint(1, 3)
            den = rng.randint(1, 10**4)
            if rng.random() < 0.4:
                den *= p ** rng.randint(1, 3)
            return Q(num, den)

        padic_checks = 0
        for p, prec in ((2, 12), (3, 18), (101, 20), (1000003, 16)):
            for _ in range(20):
                q1, q2 = rand_q(p), rand_q(p)
                A.set_lll_backend("legacy")
                a_l, b_l = L.Padic.from_q(q1, p, prec), L.Padic.from_q(q2, p, prec)
                got_l = [ptup(a_l), ptup(b_l), ptup(a_l + b_l), ptup(a_l - b_l),
                         ptup(a_l * b_l), ptup(-a_l), a_l.lift_q(35),
                         ptup(a_l.inv()) if a_l.u != 0 else None,
                         a_l.is_square()]
                A.set_lll_backend("fast")
                a_f, b_f = L.Padic.from_q(q1, p, prec), L.Padic.from_q(q2, p, prec)
                got_f = [ptup(a_f), ptup(b_f), ptup(a_f + b_f), ptup(a_f - b_f),
                         ptup(a_f * b_f), ptup(-a_f), a_f.lift_q(35),
                         ptup(a_f.inv()) if a_f.u != 0 else None,
                         a_f.is_square()]
                padic_checks += 1
                if got_f != got_l:
                    check(False, f"o634 fast Padic operations equal legacy p={p} prec={prec}")
        check(padic_checks == 80, "o634 Padic equivalence cases ran")
        # Squares exercise the sqrt path in both implementations.
        for p, prec in ((3, 20), (101, 16)):
            q = rand_q(p)
            A.set_lll_backend("legacy")
            s_l = L.Padic.from_q(q, p, prec)
            sq_l = s_l * s_l
            root_l = sq_l.sqrt() if sq_l.u != 0 else sq_l
            A.set_lll_backend("fast")
            s_f = L.Padic.from_q(q, p, prec)
            sq_f = s_f * s_f
            root_f = sq_f.sqrt() if sq_f.u != 0 else sq_f
            check(ptup(root_f) == ptup(root_l), f"o634 Padic sqrt fast equals legacy p={p}")

        # _eval_p4_local exact equality with p4_eval.
        A.set_lll_backend("fast")
        for trial in range(30):
            poly = {}
            for _ in range(rng.randint(0, 8)):
                ex = tuple(rng.randint(0, 4) for _ in range(4))
                poly[ex] = poly.get(ex, Q(0)) + Q(rng.randint(-9, 9), rng.randint(1, 9))
            poly = {ex: c for ex, c in poly.items() if c}
            pt = [rand_q(3), rand_q(3), rand_q(3), rand_q(3)]
            check(L._eval_p4_local(poly, pt) == A.p4_eval(poly, pt),
                  f"o634 fast p4_eval equals legacy trial={trial}")

        # Fallback rule: fast local failure -> one warning + exact legacy retry;
        # missing gmpy2 -> one warning + legacy body; legacy mode -> direct body.
        calls = []
        fail_first = [True]

        def fake_body(*args, **kwargs):
            calls.append(bool(L._LOCAL_FORCE_LEGACY))
            if fail_first[0]:
                fail_first[0] = False
                raise RuntimeError("synthetic local failure")
            return ("local-ok", {}, 0)

        L._build_finite_local_certificate_body = fake_body
        A.set_lll_backend("fast")
        L._GMPY2_OK = True
        L._LOCAL_FORCE_LEGACY = False
        out, exc, lines = stderr_lines(
            lambda: L.build_finite_local_certificate(None, None, None, [], [], [], {}))
        check(exc is None and out == ("local-ok", {}, 0)
              and len(lines) == 1 and "synthetic local failure" in lines[0]
              and "WARNING" in lines[0],
              "o634 local fast failure warns once and returns legacy body result")
        check(calls == [False, True] and L._LOCAL_FORCE_LEGACY is False,
              "o634 local failure retries body with legacy arithmetic forced")
        calls.clear()
        fail_first[0] = False
        L._GMPY2_OK = False
        out, exc, lines = stderr_lines(
            lambda: L.build_finite_local_certificate(None, None, None, [], [], [], {}))
        check(exc is None and out == ("local-ok", {}, 0)
              and len(lines) == 1 and "gmpy2" in lines[0] and "WARNING" in lines[0]
              and calls == [True],
              "o634 missing gmpy2 local warns once and uses legacy body")
        L._GMPY2_OK = True
        A.set_lll_backend("legacy")
        calls.clear()
        out, exc, lines = stderr_lines(
            lambda: L.build_finite_local_certificate(None, None, None, [], [], [], {}))
        check(exc is None and out == ("local-ok", {}, 0) and lines == []
              and calls == [False],
              "o634 legacy local calls body directly without warning or forcing")

        # Real body failure end to end: inject a fast-only failure in the real p4
        # evaluator, run the fast CLI on Yan, and require one warning plus the exact
        # legacy certificate/companion bytes (o631/o633 reference hashes).
        L._build_finite_local_certificate_body = orig_body
        L._GMPY2_OK = True
        L._LOCAL_FORCE_LEGACY = False

        def failing_eval(poly, pt):
            if not L._LOCAL_FORCE_LEGACY and L._local_backend_active():
                raise RuntimeError("synthetic real local p4 failure")
            return orig_eval(poly, pt)

        L._eval_p4_local = failing_eval
        A.set_lll_backend("fast")
        yan_args = ["--sextic-roots", "0,-10,-5,10,5,1", "--lead", "-10"]
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            (tdp / "fast_fail").mkdir()
            (tdp / "legacy").mkdir()
            cert = tdp / "fast_fail" / "yan.json"
            err_real = io.StringIO()
            with contextlib.redirect_stderr(err_real), contextlib.redirect_stdout(io.StringIO()):
                rc_real = cli_main(["run", *yan_args, "--out", str(cert),
                                    "--backend", "fast", "--json"])
            lines_real = [ln for ln in err_real.getvalue().splitlines() if ln.strip()]
            comp = cert.with_name("yan_data.json")
            leg_cert = tdp / "legacy" / "yan.json"
            err_leg = io.StringIO()
            with contextlib.redirect_stderr(err_leg), contextlib.redirect_stdout(io.StringIO()):
                rc_leg = cli_main(["run", *yan_args, "--out", str(leg_cert),
                                   "--backend", "legacy", "--json"])
            lines_leg = [ln for ln in err_leg.getvalue().splitlines() if ln.strip()]
            leg_comp = leg_cert.with_name("yan_data.json")
            cert_bytes = cert.read_bytes()
            comp_bytes = comp.read_bytes()
            leg_cert_bytes = leg_cert.read_bytes()
            leg_comp_bytes = leg_comp.read_bytes()
            cert_sha = hashlib.sha256(cert_bytes).hexdigest()
            comp_sha = hashlib.sha256(comp_bytes).hexdigest()
        check(rc_real == 0 and rc_leg == 0 and lines_leg == [] and len(lines_real) == 1
              and "synthetic real local p4 failure" in lines_real[0]
              and "WARNING" in lines_real[0],
              "o634 real local-body failure logs exactly one warning line")
        check(cert_bytes == leg_cert_bytes and comp_bytes == leg_comp_bytes,
              "o634 real local-body failure falls back to exact legacy certificate bytes")
        check(comp_sha == "222b8187ad22acc1001b90f6d04bf62c1abdd87b5771b9c9d94d6d55c81258bb",
              "o634 real local-body failure companion matches o631 reference")
        L._eval_p4_local = orig_eval
    finally:
        A._lll_pre_reduce_c = orig_pre
        A._fpylll_reduce_int_gram = orig_fpy
        L._build_finite_local_certificate_body = orig_body
        L._eval_p4_local = orig_eval
        L._GMPY2_OK = orig_gmpy
        L._PADIC_MOD_CACHE_MAX = orig_cache_max
        L._LOCAL_FORCE_LEGACY = orig_force
        L._PADIC_MOD_CACHE.clear()
        if saved_env_c is not None:
            os.environ["CTPAIRING_LLL_C"] = saved_env_c
        else:
            os.environ.pop("CTPAIRING_LLL_C", None)
        if saved_env_fast is not None:
            os.environ["CTPAIRING_LLL_FAST"] = saved_env_fast
        else:
            os.environ.pop("CTPAIRING_LLL_FAST", None)
        A.set_lll_backend(saved)


def test_cli_backend_toggle():
    saved_env = os.environ.pop("CTPAIRING_LLL_FAST", None)
    saved_setting = A.get_lll_backend_setting()
    orig_fast = A._lll_gram_fast
    try:
        calls = {"n": 0}

        def counted(G_in, delta=Q(3, 4), _return_gram=False):
            calls["n"] += 1
            return orig_fast(G_in, delta, _return_gram=_return_gram)

        A._lll_gram_fast = counted
        yan = ["--sextic-roots", "0,-10,-5,10,5,1", "--lead", "-10"]
        certs = {}
        companions = {}
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)

            def run_case(label, mode, env_value, expect_fast):
                if env_value is None:
                    os.environ.pop("CTPAIRING_LLL_FAST", None)
                else:
                    os.environ["CTPAIRING_LLL_FAST"] = env_value
                outdir = tdp / label
                outdir.mkdir()
                cert = outdir / "cert.json"
                calls["n"] = 0
                argv = ["run", *yan, "--out", str(cert), "--json"]
                if mode is not None:
                    argv += ["--backend", mode]
                buf_out, buf_err = io.StringIO(), io.StringIO()
                with contextlib.redirect_stdout(buf_out), contextlib.redirect_stderr(buf_err):
                    rc = cli_main(argv)
                check(rc == 0, f"CLI {label} rc 0 (got {rc})")
                check((calls["n"] > 0) == expect_fast,
                      f"CLI {label} fast calls used={calls['n']} expected={expect_fast}")
                check(A.get_lll_backend_setting() == saved_setting,
                      f"CLI {label} restores prior backend setting")
                check(cert.exists(), f"CLI {label} writes certificate")
                certs[label] = cert.read_bytes()
                companions[label] = cert.with_name("cert_data.json").read_bytes()

            run_case("legacy", "legacy", None, False)
            run_case("fast", "fast", None, True)
            run_case("auto", "auto", None, True)
            run_case("legacy_env_override", "legacy", "1", False)
            run_case("fast_env", None, "1", True)
            run_case("default_env_unset", None, None, True)
            run_case("legacy_env_zero", None, "0", False)

            # Exact equivalence: all arms emit byte-identical certificates and companions.
            first = certs["legacy"]
            first_comp = companions["legacy"]
            for label in certs:
                check(certs[label] == first, f"CLI {label} certificate byte-identical to legacy")
                check(companions[label] == first_comp, f"CLI {label} companion byte-identical to legacy")
            # The unchanged stdlib verifier accepts the fast/auto certificates.
            code, rep = verifier.verify_certificate(tdp / "fast" / "cert.json", verbose=False)
            check(code == 0 and rep.get("ok"), f"verify.py accepts fast certificate (code {code})")
            code2, rep2 = verifier.verify_certificate(tdp / "auto" / "cert.json", verbose=False)
            check(code2 == 0 and rep2.get("ok"), f"verify.py accepts auto certificate (code {code2})")
    finally:
        A._lll_gram_fast = orig_fast
        if saved_env is not None:
            os.environ["CTPAIRING_LLL_FAST"] = saved_env
        else:
            os.environ.pop("CTPAIRING_LLL_FAST", None)
        A.set_lll_backend(saved_setting)


def main() -> int:
    test_backend_resolution()
    test_spd_exact_equivalence()
    test_non_pd_edge_cases()
    test_guard_failure_fallbacks()
    test_adaptive_covariant_precision()
    test_c_lll_tier()
    test_backend2_items()
    test_backend3_items()
    test_cli_backend_toggle()
    print(f"fast_backend_tests: checks: {CHECKS}, failures: {FAILURES}", flush=True)
    return 0 if FAILURES == 0 else 4


if __name__ == "__main__":
    sys.exit(main())
