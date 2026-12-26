# SCOPE.md — What `ctpairing` Does and Does Not Prove

## 1. Reachability for Split-Torsion Diophantine Sextuple Curves

Every curve $C_X : y^2 = \prod_{i=1}^6 (x_i e + 1)$ from a rational Diophantine
sextuple has all 16 two-torsion points rational ($\dim_{\mathbb{F}_2} J[2] = 4$)
and the rational non-Weierstrass point $P_0 = (0, 1)$, giving $D_0 = [P_0 - \infty]$.
Once good-reduction point counts prove $J(\mathbb{Q})_{\mathrm{tors}} = J[2]$
(order 16), $D_0$ has infinite order, so $\operatorname{rank} J(\mathbb{Q}) \ge 1$.

Because the Cassels–Tate (CT) pairing on $\operatorname{Sel}^2(J)/\delta(J[2])$
is alternating (hence has even rank) and vanishes on the image of $J(\mathbb{Q})/2J(\mathbb{Q})$,
its rank satisfies $\operatorname{rank}(\mathrm{CT}) \le b - \operatorname{rank} J(\mathbb{Q}) \le b - 1$,
where $b = \dim_{\mathbb{F}_2}\operatorname{Sel}^2(J) - 4$ is the 2-Selmer rank bound:

| $b$ | Max CT rank | Best rank bound | Complete verdict possible? |
|---:|---:|---:|---|
| 2 | 0 | $\operatorname{rank} \le 2$ (no change) | **No.** $b - 1 = 1$ and the rank is even, forcing a zero form. |
| 3 | 2 | $\operatorname{rank} \le 1$ | **Yes.** Together with $\operatorname{rank} \ge 1$ from $D_0$, this proves $\operatorname{rank} = 1$, enabling Chabauty. |
| 4 | 2 | $\operatorname{rank} \le 2$ | **No.** Partial rank-bound improvement only. |

For the ten open Gibbs-regular bank92 rows:

- **Bound-3 targets (only full targets):** `AS004`, `AS062`.
- **Bound-4 rows (partial improvement at best):** `AS024`, `AS066`.
- **Bound-2 rows (forced zero pairing, no information):** `AS005`, `AS046`, `AS053`, `AS075`, `AS077`, `AS086`.

`ctpairing` is **not** a ten-row solver. It never claims a rank from a zero pairing,
and it never claims rank 0.

## 2. Exactness and Verification Boundaries

- **Exact finite arithmetic:** curve birational identities, good-prime Jacobian counts,
  2-descent linear algebra, Weil matrix and dual-basis conversion, 16 polynomial norm
  identities $E^2 - v^{\mathsf T} N v = k q^2 + t F_K$, support completeness checks,
  exact integer Hilbert symbols, and $\mathbb{F}_2$ matrix rank.
- **Certified Hensel data:** rational approximations on the Kummer quartic with explicit
  error valuations and squareclass-stability margins $\ge 32$ bits.
- **Certified real ball:** 1024-bit (cross-checked at 2048-bit) interval arithmetic
  (`mpmath.iv`), failing closed if any ball contains zero.
- **Imported theorems:**
  1. Poonen–Stoll (1999): alternation of the Cassels–Tate pairing on curves with rational points.
  2. Yan (2021, arXiv:2109.08258, Lemmas 3.1, 4.2, Theorem 3.3): direct split-torsion pairing
     functions $\operatorname{div}(f_i) = 2 D_i - 2 D$ and local-point independence.
  3. Fisher–Yan (2023, arXiv:2306.06011, Lemma 3.7, Theorem 3.20, Theorem 4.4): twisted
     addition formulas and good-reduction Lang–Weil omission argument.
  4. Paper 110 Appendices A–B: divisor identification via rank-one odd-section lifts and
     omitted-prime certification from the sixteen norm identities.
- **What this kit is not:** `ctpairing` replays exact arithmetic certificates; it is not
  a formal proof-assistant proof, and it does not perform Chabauty–Coleman integration or
  Mordell–Weil sieving.
