# Changelog

## 2.1.0 — 2026-12-25

This release makes the guarded fast backend the default and packages phases
1–6 (turns `o629`, `o631`, `o632`, `o633`, `o634`, `o635`), then cuts version
2.1.0 in phase 7 (`o636`). Certificate schemas `ctpairing/2` and
`ctpairing-data/2` are unchanged. `ctpairing/verify.py` is untouched and its
SHA-256 remains
`86cd69d57351619399e7e7d87c503874830f88cf066a9061e80d1f2f829b8e64`.

### Default backend and compatibility

- `--backend auto` now resolves to `fast`. Plain runs without `--backend` also
  use the fast path. `--backend fast` stays explicit. `--backend legacy` runs
  the unchanged pre-2.1 legacy code path.
- Backward-compatible environment control: `CTPAIRING_LLL_FAST=0` (or
  `false`) forces legacy when no `--backend` flag is given; an explicit flag
  wins. `resolve_lll_backend()` returns `fast` for `auto` and `fast`, and
  `legacy` for legacy or the falsey environment override.
- The package version is `2.1.0` in `ctpairing/ctpairing/__init__.py`. README
  documents the fast default, how to force legacy, environment tiers, guards,
  automatic fallback, and the per-row machine-specific speedups.
- All exact guards remain in place: Sylvester positive-definiteness input
  guard, exact integer $T$ with $\det(T)=\pm1$, exact $H'=T H T^T$ and equal
  determinant, caller-side guard, and bounded exact helper checks. Any
  fast-path failure emits one warning line and automatically falls back to
  the exact legacy path. No guard was weakened.
- `o636` re-ran T2-style parity on the five `o635` rows with `--backend auto`:
  four fresh WSL auto runs plus the reused `S0386_sib6` stored fast arm.
  All five have identical `(status, dim_Sel2, ct_rank, rank_upper)` and
  verify.py exit 0/2 with 0 failures; the four fresh auto certificates and
  companions are byte-identical to the `o635` fast artefacts (same basenames;
  auto differs from legacy certificates by equivalent models as in `o635`).

### Phases included (measured speedups and source turns)

- **Phase 1 (`o629`): exact guarded fast LLL and backend toggle.** Added the
  fast backend state/guards, exact integer LLL, caller guard, `--backend`
  toggle, and tall-row profiling. Source-turn measurements (host, concurrent
  profile; see `notes/o629_phase1_report.md`): `S0386_sib6` legacy 3935.162 s
  vs fast 2170.719 s (about **1.81x**), `p125_28/19` legacy 1279.987 s vs
  fast 987.706 s (about **1.30x**); both pairs byte-identical. These numbers
  are reused references, not fresh 2.1.0 measurements.
- **Phase 2 (`o631`): adaptive covariant precision fix.** Bounded escalation
  through 1600/3200/6400/12800/25600 dps with downward refinement cleared all
  80 phase-1 non-PD refusals (38 `S0386_sib6`, 42 `p125_28/19`); the legacy
  path bypasses the adaptive branch and is unchanged. Source turn: S2201 fast fell from 50.1 s
  pre-refinement to 32.0 s with 0 warnings, and the `p125_eps` smoke was
  25.34 s with 0 warnings and matching stored model (`notes/o631_precision_fix_report.md`);
  full tall-row re-profile was not rerun.
- **Phase 3 (`o632`): C-backed `fpylll` exact-integer LLL tier.** Hard
  `p125_28/19` refusal Gram: 8000 dps 21.513 s → 1.562 s (**13.77x**), 12800
  dps 50.261 s → 3.111 s (**16.15x**); 12 stored PD profile Grams total
  12.1708 s → 5.2279 s (**2.33x**); WSL S2201 C-on 8.18 s vs C-off 24.17 s
  with byte-identical output (source `o632`, `notes/o632_c_tier_probe.md`).
  The host without `fpylll` stays on the pure-Python fast path. C tier is
  used at `delta=99/100`; synthetic tie cases can differ but every result
  passes exact guards.
- **Phase 4 (`o633`): Backend 2 prime cache and cleared-integer 6x6 paths.**
  Paired 4-rep WSL C-tier measurements (`notes/o633_backend2_report.md`):
  `p125_eps` 3.012 s → 2.661 s (**1.13x**), S2201 8.074 s → 7.497 s
  (**1.08x**), `paper110_row25` 4.084 s → 3.762 s (**1.09x**), Yan
  1.293 s → 1.170 s (**1.11x**). The factorization stage had 417/598
  repeated calls; the determinant-valuation skip was dropped because the
  measured trigger count was 0/206.
- **Phase 5 (`o634`): Backend 3 pre-LLL, qfsolve audit, local gmpy2.**
  Paired 4-rep WSL C-tier pre-reduction measurements
  (`notes/o634_backend3_report.md`): `p125_eps` 2.779 s → 1.378 s
  (**2.016x**), `s0386_eps` 5.746 s → 2.195 s (**2.618x**), S2201 7.457 s →
  5.517 s (**1.352x**), `paper110_row25` 3.784 s → 3.728 s (**1.015x**),
  Yan 1.334 s → 1.299 s (**1.027x**). Local-stage speedups were 2.28x S2201,
  1.94x row25, 1.29x Yan; paired full-row S2201 local fast was 5.462 s →
  5.153 s (**1.060x**). Factored-discriminant qfsolve was dropped by
  measurement (about 45x slower and different rows on S0386).
- **Phase 6 (`o635`): reproducible T1–T4 benchmarks and same-batch timing.**
  T1: ctpairing selftest 5/0, acceptance 53/0 (183.32 s), g2seconddescent
  selftest 3/0. T2: five curves matched legacy/fast tuples and verified;
  `S0386_sib6` reused the stored `o629` pair. T3: 43 checks each host/WSL,
  0 failures, 0 segfaults; full `test_fast_backend.py` host 435/0, WSL 507/0.
  T4: WSL C fast `S4131` **40.377 s** certified `RANK_ONE` and `S0876`
  **51.540 s** certified `NO_INFORMATION`, both under the 300 s target and
  600 s cap; legacy baselines were reused from `o615` 1800 s caps, so
  speedups are lower bounds **44.5802x** and **34.9247x**, not exact.
  Same-batch 3-rep medians (`notes/o635_benchmark_report.md`): WSL C tier
  S2201 63.443 s → 5.628 s (**11.27x**), `paper110_row25` 27.014 s →
  3.621 s (**7.46x**), Yan 1.422 s → 1.262 s (**1.13x**); host Windows
  pure-Python fast (no fpylll, not C tier) `paper110_row25` 29.042 s →
  5.882 s (**4.94x**), Yan 1.777 s → 1.610 s (**1.10x**). Fast-only WSL
  cover-model medians: `p125_eps` 1.331 s, `s0386_eps` 2.286 s (legacy arms
  exceeded the 60 s probe; no speedup claimed). Full `p125_28/19` and
  `S0386_sib6` timing were not measured fresh; their `o629` references are
  reused and labeled.
- **Phase 7 (`o636`): default switch and 2.1.0 documentation.** Reran the
  listed checks, added `logs/o636_auto_equiv.py` / `.json` for `auto` parity,
  cut version 2.1.0, and added `notes/o636_release_2_1_0.md`.

### Policy skips and honest limits

- **T4 `S0386_sib2` skipped by policy:** the no-sib2/sib3-retry rule wins over
  T4. The row was not rerun, no certificate was emitted, and it is recorded as
  not measured; the `o513` legacy 900 s timeout is a reused reference only.
- **No fresh expensive legacy baselines:** the `o615` 1800 s T4 baselines and
  the 65.6-minute `S0386_sib6` legacy arm were not rerun. Reused numbers keep
  their source labels; T4 speedups from timeout caps are lower bounds.
- **No further optimization:** the `paper110_row25` $\le 2$ s target and a
  fresh fast-only full `S0386_sib6` target check were not chased in this
  block. Row25 measured 3.621 s on WSL C and 5.882 s on host pure-Python
  (target not met); `S0386_sib6` $\le 60$ s is not verified fresh.
- **No forbidden work:** no bounded point search, no $B=10^7$ work, no
  sib2/sib3 retry, no widening of the `o591` box, no 1800 s cap change, no
  S4133/S0348 edits, no mask parameter or probes, no release/ZIP, no rStation
  post, no paper, and no research-lane work.

## 2.0.0 — 2026-12-24

This release packages the changes made to `ctpairing` after the initial kit
posted on rStation post 225. Certificates written by this version use schema
`ctpairing/2` with companion schema `ctpairing-data/2`; the standard-library
verifier continues to accept legacy `ctpairing/1` certificates and companions.

### Certificate schema and verifier

- The schema-2 companion records the epsilon covering model, all four auxiliary
  covering models (torsion-sum and sum coefficients), auxiliary points,
  translation matrices and their orientation, and the polynomial data needed to
  replay the pairing. Model hashes are bound into the certificate.
- The standard-library verifier now checks the epsilon and auxiliary covering
  model identities, translation matrices and auxiliary points, the binding of
  left Selmer labels to the certificate basis, and the recorded witness boxes.
- Schema-2 real balls are stored as outward-rounded decimal intervals and are
  checked by exact interval evaluation of the recorded functions on the
  witness boxes, in addition to the nonzero and sign checks.
- The verifier checks local witnesses over quadratic extensions of
  $\mathbb Q_2$: it tests $a+b\sqrt d$ on the curve with an exact
  $\mathbb Q_2(\sqrt d)$ square test, recomputes the norm image and vector,
  and rejects zero image coordinates.
- Split-sextuple curves that are not Diophantine sextuples are accepted when
  their recorded pair-square count matches the actual count; the verifier no
  longer requires all 15 pairs to satisfy $1+x_i x_j\in\mathbb Q^{\times 2}$.
- Schema-2 certificates for zero-pairing controls with no left covering block
  are accepted when `left_blocks` is empty, `model_hashes` is empty, and the
  stability margin is `0`.
- The verifier can read a gzip-compressed companion (`<name>.json.gz`) when
  the plain companion is absent, checking the SHA-256 of the decompressed
  bytes.
- Degenerate or narrower-than-resolution real witness intervals are widened
  outward by relative decimal slack so schema-2 witness boxes always have
  strict nonempty endpoints.
- The writer records `verifier_version = "2.0"` and the package version is
  `2.0.0`.

### Exact arithmetic, height handling, and performance

- Added an integer Hilbert-symbol fast path used in the 2-adic and CRT local
  image tests; it agrees with the rational Hilbert symbol.
- Replaced rational determinant and RREF elimination with fraction-free
  integer Bareiss determinant and primitive fraction-free RREF, reducing
  coefficient growth on large local-image matrices.
- Factoring tries a shared `cypari2.Pari` instance first (with a 128 MB PARI
  stack allocation), then falls back to SymPy or the pure-Python path.
- Added one shared PARI/GP singleton and fixed the `qfsolve` call to pass a
  PARI matrix rather than a nested Python list.
- Cover reduction is height-sensitive: tall curves use the full 1600-decimal
  digit reduction covariant (with the PARI `qfsolve` path for large entries),
  while small-height models retain the historical 1600-bit conversion so
  stored certificates stay reproducible.
- The four-variable CRT isotropic-vector search strips the known common gcd of
  $a_0$ and $a_1$ before applying the easy-factor test, fixing spurious
  factored-diagonal failures.

### Local images, torsion, and tall-row robustness

- Torsion resolution now tries up to 32 good primes by default (was 12), so
  curves such as S1826, S3165, and S3473 can prove the full order-16 torsion
  subgroup before a smaller cap would stop.
- Finite-place lifting retries up to 64 admissible next local shifts across
  the precision tiers. This fixes rows where the first admissible shift had
  a bad local stability margin (for example S2857 and S3132).
- Added the exact $p=2$ degree-2 divisor fallback for the 2-Selmer local image.
  Candidate divisors are tested over $\mathbb Q_2(\sqrt d)$ for
  $d\in\{-1,2,-2,3,-3,6,-6\}$; witnesses record `quadratic` data and are
  emitted in certificates and checked by the verifier.
- Local point construction now handles quadratic factors in the Mumford
  polynomial product, including the doubled generic point $w_0$ and extra
  witness points, and propagates their square-class data into the pairing
  rows.
- On S3024, the old rational-only $p=2$ local image had dimension 5 against
  target 6 and the pairing refused. The quadratic witness over
  $\mathbb Q_2(i)$ completes the image at all 36 places, raises the Selmer
  bound from 2 to 3, and yields a verified rank-one closure.

### Compatibility notes

- `verify.py` remains Python-standard-library-only.
- Legacy `ctpairing/1` certificates and `ctpairing-data/1` companions remain
  verifiable; the schema-2 checks apply only to `ctpairing/2` certificates.
- The scope and imported theorems are unchanged: a zero pairing is
  `NO_INFORMATION`, not an exclusion, and the kit does not perform
  Chabauty–Coleman or Mordell–Weil sieving.
