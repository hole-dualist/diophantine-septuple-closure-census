# `ctpairing` 2.1.0 — Magma-Free Cassels–Tate Pairing Kit for Split Genus-2 Jacobians

`ctpairing` is a Magma-free Python package that computes the Cassels–Tate (CT)
pairing matrix on the 2-Selmer group of a genus-2 Jacobian $J = \operatorname{Jac}(C)$
with split 2-torsion (all six Weierstrass points rational),

$$
C : y^2 = \prod_{i=1}^{6}(x_i e + 1) \qquad \text{or} \qquad y^2 = c \prod_{i=1}^{6}(e - e_i),
$$

and emits a deterministic, replayable JSON certificate (schema `ctpairing/2`)
verifiable with the **Python standard library only** (`verify.py`).
Schema 2 records the epsilon covering coefficients, the four auxiliary
covering models with auxiliary points and translation matrices, and
outward-rounded decimal endpoints for real balls and witness boxes. The
generator is the trusted construction of the covering models and theta
functions; the standard-library verifier checks their algebraic identities,
Selmer-class binding, local Hensel/Hilbert data and exact interval containment
of the recorded real balls.

Version 2.1.0 makes the guarded fast backend the default. The unchanged
legacy path remains available with `--backend legacy`. Hosts without `fpylll`
run the pure-Python fast path; WSL installations with `fpylll` use the
C-backed LLL tier.

## Quick Start

### 1. Run the Paper 110 Row-25 Oracle (A1)

```bash
python -m ctpairing run \
  --sextuple "-969/8, -392/19, -2958/931, -1368/2401, -2139/7448, -11/152" \
  --out examples/paper110_row25/cert.json
```

Plain runs use the fast default (`auto`, which resolves to `fast`). Add
`--backend legacy` to force the unchanged pre-2.1 path.

Expected output: `STATUS=RANK_ONE`, `dim_Sel2=7`, `torsion=16`, `ct_rank=2`,
`rank_upper=1`, `support=17` (including prime `31`), `min_margin >= 32`.

### 2. Verify the Certificate (Python Standard Library Only)

```bash
python verify.py examples/paper110_row25/cert.json
```

Expected output: `PASS status=RANK_ONE ct_rank=2 rank_upper=1` and exit code `0`.

The verifier also accepts a gzipped companion when the plain `.json` file is absent: it reads `<name>.json.gz` and checks the certificate SHA-256 against the decompressed bytes. Legacy `ctpairing/1` certificates remain accepted; newly generated certificates use schema `ctpairing/2` and companion schema `ctpairing-data/2`.

### 3. Run Yan (2021) §7 Example (A3)

```bash
python -m ctpairing run --sextic-roots "0, -10, -5, 10, 5, 1" --lead "-10" --out examples/yan2021/cert.json
python verify.py examples/yan2021/cert.json
```

### 4. Built-in Self-Test & Acceptance Suite

```bash
python -m ctpairing selftest
python tests/test_acceptance.py            # A1-A12; A13 is NOT_RUN
python tests/test_acceptance.py --run-a13  # include A13 (may not finish)
```

A13 passed in the delivered run; a fresh AS001 rerun did not finish after the LLL robustness
change. The default suite records it as `NOT_RUN` instead of hanging. Older
`ctpairing/1` certificates are still accepted by `verify.py`; newly generated
certificates use schema `ctpairing/2`.

## Backend Selection, Environment Tiers, and Exact Fallback

`ctpairing run` accepts `--backend {auto,fast,legacy}`:

- **Default / `--backend auto`:** resolves to the guarded `fast` path.
- **`--backend fast`:** explicit guarded `fast` path (same policy as `auto`).
- **`--backend legacy`:** the unchanged pre-2.1 exact path, byte-for-byte
  compatible with the 2.0.0 legacy output.
- **Environment compatibility:** `CTPAIRING_LLL_FAST=0` (or `false`) also
  forces legacy when `--backend` is omitted. An explicit `--backend` value
  wins over the environment. The same setting is available in-process through
  `ctpairing.arith.set_lll_backend(...)`; `resolve_lll_backend()` returns
  `fast` for `auto` and `fast`, and `legacy` for `legacy`.

### Environment tiers

| Environment | Fast tier | Notes |
|---|---|---|
| WSL miniforge with `fpylll` (tested: Python 3.14.10, fpylll 0.6.4, cypari2 2.2.9/PARI 2.19.1, gmpy2 2.4.0a1) | **C-backed LLL tier** | `fpylll` is used for the exact Gram-matrix LLL at `delta=99/100` when `CTPAIRING_LLL_C` is not `0`/`false`; optional PARI/gmpy2 paths are used when present. |
| Host Windows Python without `fpylll` (tested: Python 3.15.2, gmpy2 2.3.2, no fpylll/cypari2) | **pure-Python fast path** | No C LLL tier is available; the fast path uses exact integer Gram arithmetic and `gmpy2`/Python values. This is **not** the C tier. |

Both tiers implement the same mathematical algorithm and the same exact guards.
If `fpylll` is absent, the fast path silently uses the pure-Python fast LLL.
`CTPAIRING_LLL_C=0` disables the C LLL tier for A/B checks on a host where it
is installed.

### Exact guards and automatic fallback

Every accelerated call keeps the exact guards in place:

- Exact Sylvester positive-definiteness check on the input Gram matrix before
  fast LLL (after bounded adaptive precision escalation in the covariant Gram
  builder, when needed).
- Exact integer transform check: every returned $T$ must have
  $\det(T)=\pm 1$.
- Exact Gram identity check: $H' = T H T^T$ element by element, with equal
  determinant.
- Caller-side guard around `covers.reduce_g2_model` and exact cleared-integer
  6x6 helpers; `factorint_exact` cache is bounded and mutation-safe.
- Any fast-path guard failure, missing optional dependency (where the fast
  local arithmetic needs it), or unexpected exception writes **one warning
  line** to stderr and automatically retries with the exact legacy code path.
  A non-positive-definite Gram follows the same one-warning fallback rule. A
  singular or zero Gram keeps legacy behavior in legacy mode
  (`ZeroDivisionError`); in fast/auto mode the guard emits one warning and
  raises clean `ValueError("lll_gram: Gram matrix is not positive definite")`.
- The legacy backend bypasses the fast dispatchers and guards and is
  unchanged. `ctpairing/verify.py` is untouched, standard-library-only, and
  keeps SHA-256 `86cd69d57351619399e7e7d87c503874830f88cf066a9061e80d1f2f829b8e64`.

## Measured Speedups (per-row, machine-specific)

These numbers are medians from 3 alternating same-batch reps in `o635`
(2026-12-25) unless marked reused. They are per-row and machine-specific; they
are not universal speedups.

| Row / work | Environment / tier | Legacy median | Fast median | Speedup | Source |
|---|---|---:|---:|---:|---|
| `S2201` full pairing | WSL C tier (fpylll 0.6.4) | 63.443 s | 5.628 s | **11.27x** | o635, 3-rep same-batch |
| `paper110_row25` full pairing | WSL C tier | 27.014 s | 3.621 s | **7.46x** | o635, 3-rep same-batch |
| `Yan` full pairing | WSL C tier | 1.422 s | 1.262 s | **1.13x** | o635, 3-rep same-batch |
| `paper110_row25` full pairing | Host Windows Python, pure-Python fast (no fpylll; NOT C tier) | 29.042 s | 5.882 s | **4.94x** | o635, 3-rep same-batch |
| `Yan` full pairing | Host Windows Python, pure-Python fast (no fpylll; NOT C tier) | 1.777 s | 1.610 s | **1.10x** | o635, 3-rep same-batch |

Other source-labelled measurements:

- **T4 wall rows (fresh WSL C fast, 600 s subprocess cap):** `S4131` certified
  in **40.377 s** (`RANK_ONE`, verify exit 0, 0 failures) and `S0876` certified
  in **51.540 s** (`NO_INFORMATION`, verify exit 2, 0 failures), both under the
  300 s target. Legacy baselines are **reused** from o615 1800 s caps, so the
  reported lower bounds are 44.58x and 34.92x, not exact speedups.
- **Skipped by policy:** T4 row `S0386_sib2` was not rerun (the no-sib2/sib3
  retry rule wins over T4); no certificate was emitted and it is recorded as
  not measured. The o513 legacy 900 s timeout is reused as a reference only.
- **Reused tall-row references (o629 host, no fresh legacy rerun):**
  `S0386_sib6` legacy 3935.162 s vs fast 2170.719 s (about 1.81x);
  `p125_28/19` legacy 1279.987 s vs fast 987.706 s (about 1.30x). These are
  reused source-turn numbers, not new 2.1.0 measurements.
- **Cover-model fast-only WSL medians (o635):** `p125_eps` 1.331 s and
  `s0386_eps` 2.286 s. Their legacy arms exceeded the 60 s probe timeout, so
  no speedup is claimed for them.
- **Target caveats:** the `paper110_row25` $\le 2$ s target is not met
  (3.621 s WSL C, 5.882 s host pure-Python). The `S0386_sib6` $\le 60$ s target
  is not verified by a fresh full run. `p125_eps` 1.331 s is an epsilon
  cover-model build, not the full `p125_28/19` pairing.

## What's New in 2.1.0

Version 2.1.0 makes the guarded fast backend the default and packages phases
1–6 (o629–o635). See [CHANGELOG.md](CHANGELOG.md) for the full phase list,
source turns, and caveats.

- **Fast default:** `auto` resolves to `fast`; plain CLI runs use fast; legacy
  remains available with `--backend legacy` and `CTPAIRING_LLL_FAST=0` when no
  flag is given.
- **Exact fast tiers:** adaptive covariant precision (o631), C-backed fpylll
  Gram LLL (o632), bounded prime cache and cleared-integer 6x6 matrix paths
  (o633), fpylll pre-reduction and gmpy2 local arithmetic (o634), all behind
  the existing exact guards and one-warning automatic legacy fallback.
- **Measured benchmark evidence:** reproducible T1–T4 and same-batch table in
  `logs/o635_fast_backend_bench.py` / `.json` and report
  `notes/o635_benchmark_report.md`; release report in
  `notes/o636_release_2_1_0.md`.
- **Unchanged verifier:** `verify.py`, certificate schemas `ctpairing/2` and
  `ctpairing-data/2`, exact guards, the 1800 s cap, and the S4133/S0348 rows
  are untouched.

## What's New in 2.0.0

Version 2.0.0 packaged the schema-2 certificate and the fixes made during the
Paper 109 closure runs. Highlights:

- Schema `ctpairing/2` with companion `ctpairing-data/2`; the stdlib verifier
  now checks epsilon and auxiliary covering models, translation data, real-ball
  containment, and exact $\mathbb Q_2$ quadratic-extension witnesses.
- Faster exact arithmetic: integer Hilbert symbols, fraction-free determinant
  and RREF, a shared PARI/GP instance, corrected PARI `qfsolve` matrix input,
  and height-sensitive cover conversion for tall curves.
- Local-image fixes: exact $p=2$ witnesses over quadratic extensions of
  $\mathbb Q_2(i), \mathbb Q_2(\sqrt{3})$, and related quadratic fields; more
  local-shift retries; a torsion good-prime default of 32; and common-gcd
  stripping in the four-variable CRT step.
- The verifier accepts general split-sextuple curves by checking their actual
  pair-square count, not only full 15/15 Diophantine sextuples.

## CLI Modes and Exit Codes

Both `python -m ctpairing ...` and `python verify.py ...` support `--json` for
machine-readable output and use stable exit codes:

| Exit code | Meaning |
|---:|---|
| `0` | Certificate verified and stated rank reduction / conclusion follows |
| `2` | Certificate verified, pairing is zero (`NO_INFORMATION`); not an error |
| `3` | Refused input (missing witness, torsion unresolved, stability margin `< 32` bits, etc.) |
| `4` | Certificate failed verification (tampered data, failed norm identity, omitted support prime, etc.) |

## Scope

After proving $J(\mathbb{Q})_{\mathrm{tors}} = J[2]$ (order 16), the pairing can
fully decide **only bound-3 rows** (`AS004`, `AS062`): a rank-2 alternating pairing
gives $\operatorname{rank} \le 1$, which together with $\operatorname{rank} \ge 1$
from $D_0 = [(0,1) - \infty]$ proves $\operatorname{rank} = 1$. Bound-4 rows
(`AS024`, `AS066`) can improve to $\operatorname{rank} \le 2$ at best. Bound-2 rows
(`AS005`, `AS046`, `AS053`, `AS075`, `AS077`, `AS086`) have a forced zero pairing
and yield `NO_INFORMATION`. See [SCOPE.md](SCOPE.md) and [PORT_MAP.md](PORT_MAP.md).

## Dependencies & License

- **Generator (`ctpairing`):** Python 3.11+, `sympy`, `mpmath`; optional
  `gmpy2`, `fpylll` (C-backed LLL tier in WSL), and `cypari2`/PARI for speed.
  Host Windows Python without `fpylll` uses the pure-Python fast path. No
  Magma, no network, no floats in exact arithmetic.
- **Verifier (`verify.py`):** Python standard library only.
- **License:** MIT ([LICENSE](LICENSE)); Fisher–Yan MIT notice and commit pin preserved in [THIRD_PARTY.md](THIRD_PARTY.md).
- **Release history:** [CHANGELOG.md](CHANGELOG.md).
