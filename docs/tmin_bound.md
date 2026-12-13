# The multi-revolution time bound T_min(M) > Mπ: proof and prior art

**Status:** [E] proven, and verified numerically at 50 digits (`validation/verify_tmin.py`).
**Novelty:** **[P], not new.** The bound is elementary, and Izzo's 2015 algorithm already
relies on it implicitly (see §4). g-lam does not claim it. What this document adds is an
explicit statement and proof of the bound and of the three consequences g-lam relies on.

Notation is that of `docs/tof_formulation.md` §1: λ ∈ (−1, 1), σ = sqrt(1 − λ²),
x ∈ (−1, 1) for M ≥ 1, s_r = sqrt(1 − x²), T the non-dimensional time of flight
T = sqrt(2μ/s³)·t, and T00 = acos λ + λσ.

---

## 1. Statement

**Theorem 1.** For every M ≥ 1, every λ ∈ (−1, 1) and every x ∈ (−1, 1),

  T(x; M) > Mπ.

**Corollary 2 (two-sided bracket).** Let T_min(M) = min over x of T(x; M). Then

  Mπ < T_min(M) ≤ Mπ + T00(λ) ≤ (M + 1)π.

**Corollary 3 (monotonicity in M).** T_min(M + 1) ≥ T_min(M) + π. In particular T_min
strictly increases with M.

**Corollary 4 (number of revolutions).** Let K = floor(T*/π). The feasible revolution counts
for a given T* are exactly {0, 1, …, M_max}, a contiguous set, and M_max ∈ {K − 1, K}.

---

## 2. Proofs

### 2.1 Theorem 1, algebraic proof (from g-lam's decomposition)
On the ellipse (`docs/tof_formulation.md` §3–5):

  T = ηK + G, with G = (ψ + Mπ − w)/s_r³ and w = η s_r = sin ψ.

1. η ≥ 0 and K ≥ 0 over the whole domain (tof_formulation.md §5), so ηK ≥ 0.
2. Because sin ψ = η s_r ≥ 0 and ψ is determined by (cos ψ, sin ψ), ψ ∈ [0, π]. Since
   ψ ≥ sin ψ for ψ ≥ 0, ψ − w ≥ 0.
3. Since 0 < s_r ≤ 1, G ≥ Mπ/s_r³ ≥ Mπ.

Equality would need s_r = 1 (so x = 0), ψ = sin ψ (so ψ = 0) and ηK = 0. At x = 0,
cos ψ = λ, so ψ = acos λ > 0 for λ < 1. The inequality is therefore strict. ∎

### 2.2 Theorem 1, physical proof (independent of the decomposition)
1. Every ellipse through the two points has semi-major axis a ≥ a_m = s/2. This is the
   classical minimum-energy result: a = a_m/(1 − x²) in Lancaster's variable.
2. An M-revolution arc sweeps 2πM plus the transfer angle (or plus 2π minus the transfer
   angle), which is more than 2πM of true anomaly. So t > M·P(a) ≥ M·P(a_m), where
   P(a) = 2π sqrt(a³/μ).
3. Non-dimensionalising:

   T = sqrt(2μ/s³)·t > M · 2π · sqrt(2μ/s³) · sqrt(s³/(8μ)) = M · 2π · (1/2) = Mπ. ∎

**The two proofs are the same identity.** Since P(a) = P(a_m)(1 − x²)^(−3/2), the term
Mπ/s_r³ in G is exactly M full periods in non-dimensional units. The rest of T, namely
ηK + (ψ − w)/s_r³, is the time on the fractional arc, which is non-negative.

### 2.3 Corollary 2
- **Lower bound:** take the minimum of Theorem 1 over x.
- **Upper bound:** T_min(M) ≤ T(0; M) = T00 + Mπ (Izzo 2015, Eq. 19).
- **T00 ≤ π:** d/dλ (acos λ + λσ) = (−1 + σ² − λ²)/σ = −2λ²/σ ≤ 0. So T00 decreases in λ,
  and its supremum is the limit at λ → −1, which equals π. ∎

### 2.4 Corollary 3
For every x, T(x; M + 1) − T(x; M) = π/s_r³ ≥ π. Hence
min T(·; M + 1) ≥ min T(·; M) + π. ∎

### 2.5 Corollary 4
- **Contiguity.** By Corollary 3, if T* ≥ T_min(M) fails for some M, it fails for every
  larger M. (M = 0 always has a solution.)
- **M_max ≤ K.** If M > K then Mπ ≥ (K + 1)π > T*, so T_min(M) > Mπ > T*, which is
  infeasible.
- **M_max ≥ K − 1** (for K ≥ 1). T_min(K − 1) ≤ (K − 1)π + T00 ≤ Kπ ≤ T* by Corollary 2.
  ∎

---

## 3. Where g-lam uses this
- **`glam::solve_all`** (`include/glam/glam.hpp`):
  - it caps the search at floor(T/π) (Corollary 4, upper end);
  - it stops at the first M with no solution (Corollary 4, contiguity).
  The result is exact, not heuristic. Measured: bitwise identical to separate per-M calls on
  20,000 geometries, 6.1 M solutions, zero mismatches, Apple clang on the M2. Builds that
  contract multiply-adds into FMA differently per call path (seen with GCC) can differ by a few
  units in the last place.
- **Removing a cancellation.** On the multi-revolution branches, G contains Mπ/s_r³ ≥ π, so
  ψ + Mπ − w never cancels. The series for G (needed when M = 0) is never used for M ≥ 1.

---

## 4. Prior art
| source | what it contains | consequence |
|---|---|---|
| Izzo (2015), *Revisiting Lambert's problem*, Algorithm 2; kep3/pykep `lambert_problem.cpp`; the Fortran Astrodynamics Toolkit port (`lambert_module.f90`, lines 128–156) | Sets M_max = floor(T/π), checks T_min only at that M (Halley from x = 0), and decrements **at most once** | This procedure is correct exactly because of Theorem 1 (M_max ≤ K) and Corollary 2 (M_max ≥ K − 1). The bound is used implicitly. In the text we read, the paper does not state it as a proposition. |
| Izzo (2015), Eq. 19 | T(x = 0) = T00 + Mπ | The upper half of Corollary 2. |
| Classical two-body mechanics: minimum-energy ellipse a_m = s/2; period P(a) | §2.2 is a two-line consequence | The bound "M periods of the minimum-energy orbit" is textbook-level. |
| Prussing (1979, J. Guidance & Control); Shen & Tsiotras (2003, J. Guidance, Control, and Dynamics) — Shen & Tsiotras attribute the minimum-time analysis to Stern | Find N_max by increasing N until t_min,N > t_f | Monotonicity in N is used there. Their full texts were not read, so whether they state an explicit period bound is open. **[O]** |

**Conclusion.** The bound is **not new**, and g-lam does not claim it. Corollaries 2–4 are
also elementary. Every proof here is short and self-contained, so reviewers can check it
directly. Sources checked on 2026-11-26: Izzo (2015) in full (arXiv version) and literature
searches on multi-revolution minimum-time bounds.

---

## 5. Numerical verification
`validation/verify_tmin.py`:
- 50-digit arithmetic, using Lagrange's equation with atan2, **not** g-lam's ηK + G.
- λ ∈ {−0.999999, …, 0.999999}, 13 values; M ∈ {1, 2, 3, 4, 5, 10, 30, 100, 1000}.
- (c) uses 300 random (λ, T*) pairs.

| check | worst margin | result |
|---|---|---|
| (a) T_min − Mπ | 4.98e-4 | > 0 everywhere |
| (a) Mπ + T00 − T_min | 1.85e-4 | ≥ 0 everywhere |
| (b) T_min(M+1) − T_min(M) − π | 5.71e-5 | ≥ 0 everywhere |
| (c) floor(T/π) − 1 ≤ M_max ≤ floor(T/π) | — | 0 violations in 300 cases |

The small margins occur at |λ| → 1, where the bracket in Corollary 2 is tight. This
confirms the bounds cannot be improved by a constant.
