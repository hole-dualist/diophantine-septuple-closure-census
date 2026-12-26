# PORT_MAP.md — Fisher–Yan and Paper 110 Magma-to-Python Port Map

This document maps every Magma routine from the pinned Fisher–Yan package
(`TomAFisher/Cassels-Tate-pairing--Genus-2`, MIT license, commit
`56c26b9fd2f0ca88b4d6612f82db335638d6eec6`) and the Paper 110 adapter scripts
to its exact Magma-free Python implementation in `ctpairing`.

Because all six roots of the sextic $f(e) = f_6 \prod_{i=1}^6 (e - e_i)$ are
rational, the degree-6 étale algebra splits as $L = \mathbb{Q}[x]/(f/f_6) \cong \mathbb{Q}^6$
and the degree-10 étale algebra splits as $L_{10} \cong \mathbb{Q}^{10}$ (the 10
unordered $\{3,3\}$-partitions of the six rational roots). Every routine below
operates strictly over $\mathbb{Q}$, $\mathbb{Z}$, and $\mathbb{F}_p$ with exact
arithmetic (plus certified `mpmath.iv` interval balls at the real place).

## 0. Routine-level contract

The tables in §1–§5 are the group-level map. This section gives the callable contract for the
geometry routines that `functions.py` consumes. A 4-vector is `(x_0,x_1,x_2,x_3)`; a 6-vector is
`(u_0,...,u_5)`. `MatQ` is a list of rows of `Fraction`; `Poly4` is a sparse dictionary with
keys `(e_0,e_1,e_2,e_3)` and `Fraction` values. No routine returns a float. A failed exact
identity raises `ValueError` or `AssertionError`; a refused local computation raises
`RuntimeError`; only `verify.py` raises `VerifyError`.

| callable | signature | output and error contract |
|---|---|---|
| `covers.fixed_G_matrix` | `fixed_G_matrix(pf: bool = False) -> MatQ` | `2*Sym(u0*u5 ± u1*u4 + u2*u3)`; the `pf` sign is the Fisher–Yan convention. No error. |
| `covers.standardise_quadratic_form` | `standardise_quadratic_form(GG: MatQ, target_det: Fraction) -> MatQ` | `T in GL_6(Q)` with `T^T GG T = fixed_G_matrix()` and `det(T)=target_det`; raises `ValueError` if no isotropic subspace is found. |
| `covers.minimise_g2_model` | `minimise_g2_model(f_coeffs, lam, HH) -> (Fraction, MatQ, (Fraction, MatQ))` | `f_coeffs` low-to-high degree 6; returns minimised `(lam,H)` and exact tracking `(scale,P)`; asserts `is_model`. |
| `covers.reduce_g2_model` | `reduce_g2_model(f_coeffs, roots_e, lam, HH) -> (Fraction, MatQ, (Fraction, MatQ))` | returns the reduced model and `(1,T)`, `T in SL_4(Z)`; if the truncated reduction covariant is not positive definite, it adds a power-of-two diagonal perturbation before LLL and rechecks `is_model`. |
| `covers.build_cover_model` | `build_cover_model(curve: CurveModel, class5: Sequence[Fraction], do_minred: bool = True) -> CoverModel` | `class5=(a_1,...,a_5)`; appends `a_6=prod(a_i)`, interpolates `xi`, standardises `G`, and runs reduce/minimise/reduce. Returns `lam,HH,coefficients,xi_vals,T_track`; raises `ValueError` if `prod(a_i)` is not the norm square or the model identity fails. |
| `covers.torsion_auxiliary_point` | `torsion_auxiliary_point(curve, tor_model, torsion_index) -> list[Fraction]` | lifts the half-torsion point for `T_i` to the odd-coordinate cover; returns `z in K_{delta(T_i)}(Q)`; raises `RuntimeError` if neither sign parity lifts. |
| `covers.twisted_addition_biform` | `twisted_addition_biform(curve, k_eps, k_tor, k_sum, pt_tor) -> list[list[Poly4]]` | returns the `4x4` matrix of quadratic forms `B(x)` on `K_epsilon`; raises `ValueError` if the split-algebra product norm is not a square. |
| `kummer.cubic_partitions` | `cubic_partitions(roots_e) -> list[(s1,s2,c1,c2)]` | the 10 unordered `{3,3}` partitions with monic cubics; no error for six distinct roots. |
| `kummer.get_lambdas` | `get_lambdas(f6, c1, c2) -> list[Fraction]` | returns `[lambda2^2-lambda1*lambda3, lambda1, lambda2, lambda3, 1]`; asserts monic cubics. |
| `kummer.quartic_square_root` | `quartic_square_root(poly: Poly4) -> (Fraction, Poly4)` | returns `(alpha,Q)` with `poly = alpha*Q^2`; raises `ValueError` if no exact square root. |
| `kummer.build_kummer` | `build_kummer(curve, cover: CoverModel) -> KummerModel` | returns `pushout,F_K,fk_scale,N,covariants,selmer,partitions,quadforms`; raises `ValueError` if `F_K` is not divisible by `x_3^2`. |
| `functions.build_odd_lift_cache` | `build_odd_lift_cache(kummer) -> OddLiftCache` | exact simultaneous diagonalisation of the net of odd relations; no floats. |
| `functions.lift_odd_terms` | `lift_odd_terms(kummer, B_mat, cache=None) -> list[MatQ]` | returns the six odd matrices `O`; reuses `cache` when given. |
| `functions.extract_and_certify_functions` | `extract_and_certify_functions(curve, kummer, B_mat, O_mats, sum_model, torsion_index) -> (list[PairingFunctionData], MatQ, str)` | returns the four hyperplane functions, the translation matrix, and the orientation; raises `RuntimeError` if a norm identity fails. |
| `functions.derive_evaluation_support` | `derive_evaluation_support(curve, kummer, all_functions, aux_models, character_values) -> (list[int], list[dict])` | returns sorted `S'` and per-prime provenance; the verifier independently checks the necessary primes. |
| `local.build_finite_local_certificate` | `build_finite_local_certificate(curve, kummer, selmer, eps5, all_functions, primes, targets, min_margin_bits=32) -> (rows, products, min_margin)` | exact Hensel rows; raises `RuntimeError` if a prime cannot reach the margin. |
| `local.evaluate_real_place` | `evaluate_real_place(curve, kummer, selmer, eps5, all_functions, targets, prec_bits=1024) -> (rows, products)` | `mpmath.iv` balls; raises if a ball contains zero. |
| `matrix.compute_pairing_matrix` | `compute_pairing_matrix(curve, torsion, selmer, override_residuals=None, prec_bits_real=1024, min_margin_bits=32, override_primes=None, compute_all_rows=False) -> PairingResult` | assembles the matrix, checks the kernel and diagonal controls, and returns the rank and status; raises `RuntimeError` on a control failure. |

## 1. Linear & Quadratic Algebra Primitives

| Magma source (`genus2ctp_calculator_1175.m` / `genus2_model_tracking_1186.m`) | Python function | Module | Notes |
|---|---|---|---|
| `wedge(M)` (lines 21–23) | `wedge6(M, pf=False)` | `ctpairing.arith` | Exterior square $\Lambda^2 M$ in index order `[(0,1),(0,2),(1,2),(0,3),(3,1),(2,3)]` (`pf=False`) or `[(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)]` (`pf=True`). |
| `ASM(x)` (lines 24–28) | `asm4(x, pf=False)` | `ctpairing.arith` | $4\times 4$ skew-symmetric matrix from 6-vector. |
| `star(A)` (lines 29–33) | `star4(A)` | `ctpairing.arith` | Hodge dual of $4\times 4$ skew-symmetric matrix. |
| `FixedQuadraticForm(R:pf)` (tracking lines 7–9) | `fixed_G_matrix(pf=False)` | `ctpairing.covers` | $2\cdot\text{Sym}(u_0 u_5 \pm u_1 u_4 + u_2 u_3)$. |
| `IsModel(f, model)` (lines 178–187) | `is_model(f_coeffs, lam, H_mat)` | `ctpairing.covers` | Verifies $\det(\lambda x G - H) = -\lambda^6 f(x)/f_6$ coefficient by coefficient. |
| `IsotropicSubspace(G)` (tracking line 460) | `isotropic_subspace_3(G)` | `ctpairing.arith` | Pure-Python exact Legendre/Cremona–Rusin + diagonal reduction (or `cypari2.qfsolve` when available) returning a 3D maximal isotropic subspace of a 6-variable hyperbolic form over $\mathbb{Q}$. |
| `StandardiseQuadraticForm(G, det)` (tracking lines 455–481) | `standardise_quadratic_form(G_mat, target_det)` | `ctpairing.covers` | Maps $G$ to $u_0 u_5 + u_1 u_4 + u_2 u_3$ with exact determinant `target_det`. |

## 2. Model Construction, Minimisation, and Reduction

| Magma source (`genus2_model_tracking_1186.m`) | Python function | Module | Notes |
|---|---|---|---|
| `MinRedQuadricIntersection(C, eps)` (lines 482–528) | `build_cover_model(curve, xi_vals)` | `ctpairing.covers` | Builds $(G, H)$ from $\xi \in L \cong \mathbb{Q}^6$, standardises $G$, then runs `reduce_g2_model` → `minimise_g2_model` → `reduce_g2_model`, tracking exact $T \in \text{GL}_6(\mathbb{Q})$. |
| `RankAndKernel(H)` (lines 85–103) | `rank_and_kernel_modp(H_mat, p)` | `ctpairing.covers` | Rank and kernel of quadratic form over $\mathbb{F}_p$, including characteristic $p=2$ radical refinement. |
| `IsIsotropic` (lines 34–60) | `_is_isotropic_modp(mat, p)` | `ctpairing.covers` | Tests a quadratic form over $\mathbb{F}_p$ for an isotropic vector; characteristic 2 uses radical refinement. |
| `CodimensionOneSubspaces` (lines 61–84) | `_codim1_subspaces_modp(mat, p)` | `ctpairing.covers` | Enumerates the codimension-one subspaces over $\mathbb{F}_p$. |
| `Remark3pt2` (lines 105–140) | `_remark_3pt2(HH, p)` | `ctpairing.covers` | Applies the Remark 3.2 criterion and returns a matrix when it applies. |
| `ChangeOfCoordinates` (lines 141–160) | `_change_of_coordinates(mat, p)` | `ctpairing.covers` | Returns the change-of-coordinates matrix and its denominator at $p$. |
| `Operation` (lines 161–190) | `_operation(m, HH, p)` | `ctpairing.covers` | Applies one elementary minimisation operation. |
| `TryOperation` (lines 191–220) | `_try_operation(HH, p, mat)` | `ctpairing.covers` | Enumerates the trial operations at $p$. |
| `Algorithm2pt3` (lines 221–260) | `_alg_2pt3(HH, p, mat)` | `ctpairing.covers` | Returns the candidate matrices from Algorithm 2.3. |
| `Algorithm2pt4` (lines 261–291) | `_alg_2pt4(HH, p)` | `ctpairing.covers` | Returns the minimisation flag and matrix from Algorithm 2.4. |
| `MinimiseAtp` (lines 34–291, per-prime loop) | `minimise_g2_model` (inner prime loop) | `ctpairing.covers` | The per-prime loop is inlined at the top of `minimise_g2_model`; it is not a separate Python function. |
| `MinimiseG2Model` (lines 34–291) | `minimise_g2_model(f_coeffs, lam, H_mat)` | `ctpairing.covers` | Faithful port of Fisher–Liu–Yan minimisation at every prime dividing $2 f_6 \lambda$, returning minimised $(\lambda, H)$ and exact $4\times 4$ transformation $P$. |
| `ReductionCovariant`, `RationalRedCov`, `ReduceG2Model` (lines 292–364) | `reduce_g2_model(f_coeffs, roots_e, lam, H_mat)` | `ctpairing.covers` | Evaluates reduction covariant at the 6 rational roots $e_i$, runs LLL on the $4\times 4$ Gram matrix to produce $T \in \text{SL}_4(\mathbb{Z})$, applies $\Lambda^2 T$ to $H$. |

## 3. Twisted Kummer Surface and Twisted Addition

| Magma source (`genus2ctp_calculator_1175.m` / Paper 110 scripts) | Python function | Module | Notes |
|---|---|---|---|
| `Degree6Algebra(C)` (lines 104–117) | `CurveModel` (`roots_e`, Lagrange basis) | `ctpairing.curve` | Split algebra $\mathbb{Q}^6$ with exact Lagrange interpolation. |
| `Degree10Algebra(C)` (lines 118–177) | `cubic_partitions(roots_e)` | `ctpairing.kummer` | Exact enumeration of the 10 unordered $\{3,3\}$-partitions of the 6 rational roots $(c_1, c_2)$. |
| `GetLambdas(F, f6, cubics)` (lines 473–482) | `get_lambdas(f6, c1, c2)` | `ctpairing.kummer` | Computes $[\lambda_2^2 - \lambda_1\lambda_3, \lambda_1, \lambda_2, \lambda_3, 1]$ over $\mathbb{Q}$. |
| `MySquareRoot(quartic)` (lines 483–497) | `quartic_square_root(poly)` | `ctpairing.kummer` | Exact rational square root $\text{quartic} = \alpha Q^2$ of a 4-variable quartic form. |
| `TwistedKummerSurface(J, model)` (lines 546–680) | `build_kummer(curve, cover_model)` | `ctpairing.kummer` | Builds pushout $B(x) = \Lambda H \Lambda^T$, Kummer quartic $F_K = \text{adj}(B)_{3,3}/x_3^2$, odd-product matrix $N = -f_6 \Lambda^2 B$, covariants $F_0,\dots,F_4$, covering map, Selmer element $\langle\xi, m\rangle$, and the 10 triples $(\chi, \alpha, Q_\epsilon)$. |
| `CTP_QuadraticForm` / `CTP_FullForm` (lines 681–718; `half_torsion_pairing_form_1196.py`) | `twisted_addition_biform(curve, k_eps, k_tor, k_sum, pt_tor)` | `ctpairing.covers` | Computes the full $4\times 4$ symmetric matrix $B(x)$ of quadratic forms on $K_\epsilon$ from the 10 split-algebra resultant terms. |
| `half_torsion_control_*_1195.m` (torsion point lift) | `torsion_auxiliary_point(curve, tor_model, T_tr, i)` | `ctpairing.covers` | Pulls back $U(e) = (e - e_i)(e - e_6)$ to the quadric intersection, chooses the lifting sign parity, transforms via $T^{-T}$, and lifts to $z \in K_{\delta(T_i)}(\mathbb{Q})$. |

## 4. Odd-Coordinate Lift, Pairing Functions, and Norm Identities

| Paper 110 script | Python function | Module | Notes |
|---|---|---|---|
| `half_torsion_odd_lift_1197.py` | `lift_odd_terms(kummer, B_mat)` | `ctpairing.functions` | Simultaneous rational diagonalization of the 3-dimensional net of quadratic relations on $N$, rank-1 lifting of $B_{ab}^2 - B_{aa}B_{bb}$, and coherent cross-product sign fixing. |
| `half_torsion_function_1198.py` | `extract_pairing_functions(curve, kummer, B_mat, odd_mats, sum_model, idx)` | `ctpairing.functions` | Computes translation matrix $M_i = A_i^* A_5$, verifies symmetry of $(B + D) M_i^T$, extracts all 4 hyperplane numerators $E + v^T z$. |
| `verify_norm_support.py` | `certify_norm_identities(curve, kummer, B_mat, functions, aux_models, classes)` | `ctpairing.functions` | Primitivises numerators and $q$, solves $E^2 - v^T N v = k q^2 + t F_K$ exactly over $\mathbb{Q}$, derives evaluation support $S'$ with per-prime provenance. |

## 5. Curve Models, Torsion, Descent, and Local Evaluation

| Paper 110 / o300 script | Python function | Module | Notes |
|---|---|---|---|
| `descent.py` (`model`, `selmer`, `local_image`) | `CurveModel.from_sextuple`, `CurveModel.from_sextic`, `compute_selmer` | `ctpairing.curve`, `ctpairing.descent` | Exact quintic/sextic models, complete local images with recorded witnesses, explicit $\mathbb{F}_2$ Selmer basis, $\delta(T_i)$, $\delta(D_0)$, and dependency rank. |
| `verify_torsion.py` | `compute_torsion_order`, `weil_pairing_matrix` | `ctpairing.torsion` | Good-prime Frobenius point counts `#J(F_p) = (#C(F_p)^2 + #C(F_{p^2}))/2 - p`, two-prime gcd check requiring order 16, explicit Weil matrix and basis conversion $b_i = \prod_{j\neq i} a_j$. |
| `direct_pairing_local_points_1213.py` & `direct_pairing_local_certificate_1222.py` | `build_finite_local_certificate` | `ctpairing.local` | Exact $p$-adic Mumford reduction, Kummer lift, rational Hensel approximation with $\ge 32$-bit stability margin, and exact Hilbert symbols. |
| `direct_pairing_real_1221.py` | `evaluate_real_place` | `ctpairing.local` | Certified 1024-bit (and optional 2048-bit) `mpmath.iv` interval ball evaluation across all 4 variants and both odd sheets. |
| `direct_pairing_fraction_audit_1223.py` & `direct_pairing_norm_audit_1246.py` | `verify_certificate` | `verify.py` | Pure Python standard-library verifier checking all curve identities, torsion, pair squares, Selmer witnesses, the global 2-Selmer dimension recomputed from the local witnesses, basis conversion, 16 norm identities, Hensel margins, Hilbert symbols, real balls, support $S'$, and rank arithmetic. |
