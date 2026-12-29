# A non-negative decomposition of the Lambert time-of-flight equation

This document covers the time-of-flight evaluation used in g-lam
(`include/glam/tof.hpp`). It sets out how the formula was obtained, the proof of
each identity, how every term is evaluated without cancellation, how the
formula compares with the existing ones, and how to reproduce the
verification. The parts taken from prior work are separated explicitly from
the parts added here.

---

## 1. Setting and notation

We use the non-dimensional Lancaster–Blanchard variables as presented by
Izzo (2015), "Revisiting Lambert's problem", *CMDA* 121, arXiv:1403.2705. The
equation numbers (Iz-n) below refer to that paper.

| symbol | definition |
|---|---|
| c, s | chord \|r2 − r1\|, semi-perimeter (r1 + r2 + c)/2 |
| σ² | c/s, computed from the geometry (exact up to one rounding) |
| λ | ±sqrt(1 − σ²): the sign is + for transfer angle θ < π, − for θ > π |
| T | sqrt(2μ/s³)·t, the non-dimensional time of flight |
| x | Lancaster's iteration variable: x = cos(α/2) (ellipse), cosh(α/2) (hyperbola) (Iz-14) |
| E | x² − 1, computed as (x − 1)(x + 1) |
| y | sqrt(1 − λ²(1 − x²)) = sqrt(σ² + λ²x²) |
| s_r | sqrt(\|1 − x²\|) = sqrt(\|E\|) |
| η | y − λx |
| M | number of complete revolutions |

Gooding (1990) uses the same quantities under different names: q = λ,
qsqfm1 = σ², z = y, his y = s_r, u = 1 − x². His time is t_G = 2T.

Izzo defines the two auxiliary angles ψ and φ through (Iz-17) and (Iz-16):

- ellipse: cos ψ = xy + λ(1 − x²), sin ψ = (y − λx)·s_r = η·s_r;
  cos φ = xy − λ(1 − x²), sin φ = (y + λx)·s_r
- hyperbola: cosh ψ = xy − λ(x² − 1), sinh ψ = η·s_r;
  cosh φ = xy + λ(x² − 1)

and gives the time of flight (Iz-5, divided through by the semi-major axis
scaling; equivalently Iz-18) as

- ellipse:   T · s_r³ = ψ + Mπ − cos φ · sin ψ                  (1)
- hyperbola: T · s_r³ = cosh φ · sinh ψ − ψ                      (2)

Equation (1) is Lagrange's time equation written with ψ = (α − β)/2 and
φ = (α + β)/2. Izzo also writes it as (Iz-18):
T = [ (ψ + Mπ)/s_r − x + λy ] / (1 − x²), using cos φ sin ψ = (x − λy) s_r.

**Everything in this section is prior work.**

## 2. Where the standard forms lose accuracy

In (1)–(2), and in the equivalent (Iz-18), T is the difference of two
positive quantities. Their difference becomes small relative to the
quantities themselves in two regimes:

- **Near the parabola (x → 1):** ψ → 0 and s_r → 0, so ψ and cos φ sin ψ ≈ ψ
  cancel. Izzo notes this (after Iz-18) and switches to Battin's
  hypergeometric series (Iz-20). The kep3/pykep implementation also switches to
  Lagrange's α/β form for 0.01 < |x − 1| < 0.2.
- **Near-coincident endpoints (λ → ±1, σ → 0):** ψ → 0 even far from the
  parabola, because sin ψ = η s_r and η → 0. The two terms cancel again. Izzo
  reports "a distinct rise in the absolute error" near λ = 1 (Sec. 5) and
  attributes part of it to computing y from λ. He notes this can be avoided by
  computing y from the geometry, which we do: y = sqrt(σ² + λ²x²).

Gooding (1990) already removes both problems, by a different route:
1. He rewrites a = z − qx (our η) as σ²/(z + qx) when qx > 0.
2. He rewrites b = qz − x (our λy − x) as σ²(q²u − x²)/(qz + x).
3. He rewrites g (our cos ψ) when qx·u < 0.
4. He replaces the whole expression by an iteratively summed power series
   in u = 1 − x² when |u| ≤ 0.4 and x ≥ 0 (zero rev).

Section 6 shows numerically that Gooding's TLAMB is accurate to a few ulp
everywhere we tested. **The formulation below is not more accurate than
Gooding's. It reaches the same accuracy with a short, closed-form structure
and at lower cost.**

## 3. The decomposition (derivation)

**Step 1 (regroup).** Add and subtract sin ψ in (1):

  ψ + Mπ − cos φ sin ψ = (ψ + Mπ − sin ψ) + sin ψ · (1 − cos φ).

Do the same in (2):

  cosh φ sinh ψ − ψ = (sinh ψ − ψ) + sinh ψ · (cosh φ − 1).

**Step 2 (factor 1 − cos φ).** Ellipse: 1 − cos φ = (1 − xy) + λ(1 − x²).

*Lemma 1.* 1 − x²y² = (1 − x²)(1 + λ²x²).
*Proof.* y² = 1 − λ²(1 − x²), so x²y² = x² − λ²x²(1 − x²). Then
1 − x²y² = (1 − x²) + λ²x²(1 − x²) = (1 − x²)(1 + λ²x²). ∎

Hence, when 1 + xy ≠ 0, 1 − xy = (1 − x²)(1 + λ²x²)/(1 + xy), and

  1 − cos φ = (1 − x²) · K,   K := (1 + λ²x²)/(1 + xy) + λ.          (3)

Hyperbola: cosh φ − 1 = (xy − 1) + λ(x² − 1). Lemma 1 gives
xy − 1 = (x² − 1)(1 + λ²x²)/(1 + xy), so cosh φ − 1 = (x² − 1)·K with
**the same K**.

**Step 3 (divide by s_r³).** Use sin ψ = η s_r (ellipse), sinh ψ = η s_r
(hyperbola), and s_r² = |1 − x²|:

  **T = η·K + G**,                                                  (4)

  G = (ψ + Mπ − sin ψ)/s_r³   (ellipse),
  G = (sinh ψ − ψ)/s_r³        (hyperbola; M = 0).

Writing w := η s_r (= sin ψ or sinh ψ) gives G = (ψ + Mπ − w)/s_r³ or
(w − asinh w)/s_r³.

**Step 4 (series for small ψ, zero rev).** For ψ ≤ π/2, ψ = asin w, and

  asin w − w = Σ_{k≥1} c_k w^{2k+1},   c_k = (2k)! / (4^k (k!)² (2k+1)),

which converges for |w| < 1. Similarly w − asinh w = Σ_{k≥1} c_k (−1)^{k+1} w^{2k+1}.
Since w³/s_r³ = η³, both cases are captured by one formula in the signed
variable u := (1 − x²) η² (= +w² on the ellipse, −w² on the hyperbola):

  G = η³ · P(u),   P(u) = Σ_{k≥1} c_k u^{k−1}.                       (5)

P is analytic across the parabola (u = 0), so (4)–(5) are smooth through
x = 1 and contain no division by s_r.

The coefficients satisfy c_1 = 1/6 and c_{k+1} = c_k (2k+1)² / ((2k+2)(2k+3)).
This recurrence was checked against the closed form for k ≤ 50 at 30 digits.
At u = 0.35 the series agrees with (asin w − w)/w³ to 3e-31.

**Consistency check.** At x = 1 (so y = 1, η = 1 − λ, u = 0):
T = (1 − λ)(1 + λ)²/2 + (1 − λ)³/6 = (2/3)(1 − λ³), which is Izzo's
parabolic time T1 (Iz-21).

## 4. Non-negativity, and why it gives accuracy

Each term of (4) is non-negative over the whole domain:
- **η ≥ 0**, because y² − λ²x² = σ² ≥ 0, so y ≥ |λx|.
- **K ≥ 0**, because by (3) K = (1 − cos φ)/(1 − x²) on the ellipse and
  (cosh φ − 1)/(x² − 1) on the hyperbola, both ≥ 0.
- **G ≥ 0**, because ψ + Mπ ≥ sin ψ for ψ ≥ 0, and sinh ψ ≥ ψ.

The final sum is a sum of non-negative floating-point numbers. Its relative
error is therefore bounded by the largest relative error of its two
summands, plus one rounding. Accuracy then reduces to evaluating η, K and G
each to small relative error, which Section 5 shows how to do. **This
structural property is the main point of the decomposition.** In (1), (2) and
(Iz-18), the subtraction of two large quantities is the final operation, and
no evaluation order can avoid it.

## 5. Evaluating each term without cancellation

**y** = sqrt(σ² + λ²x²) is a sum of non-negatives. σ² comes from the geometry
(Izzo's remark, Sec. 5).

**η** (Gooding's rewrite):
- if λx > 0, η = σ²/(y + λx), since (y − λx)(y + λx) = y² − λ²x² = σ²;
- otherwise η = y − λx is a sum of non-negatives.

**K**, three exhaustive cases:
1. **λ < 0 and x > 0.** Here the numerator N = (1 + xy)K = (1 + λ) + λx(λx + y)
   has two terms of opposite sign. Rewrite it exactly:
   - 1 + λ = σ²/(1 − λ);
   - λx + y = σ²/(y − λx) (difference of squares, y − λx > 0);
   - so N = σ²[(y − λx) + λx(1 − λ)] / ((1 − λ)(y − λx)) = σ²(y − λ²x) / ((1 − λ)(y − λx));
   - and y − λ²x = (y² − λ⁴x²)/(y + λ²x) = σ²(1 + λ²x²)/(y + λ²x), since
     y² − λ⁴x² = σ² + λ²x² − λ⁴x² = σ²(1 + λ²x²).

   Hence K = σ⁴(1 + λ²x²) / [(1 − λ)(y − λx)(y + λ²x)(1 + xy)]. Every
   factor is a sum of non-negatives.
2. **Otherwise, if xy > 0.** K = (1 + λ²x²)/(1 + xy) + λ. If λ ≥ 0, this is a
   sum of non-negatives. If λ < 0, then xy > 0 with y > 0 means x > 0, which
   is case 1, so this case never meets λ < 0 here.
3. **Otherwise (xy ≤ 0, so x ≤ 0 and |x| < 1).** Use K = (1 − xy + λ(1 − x²))/(1 − x²).
   - If λ ≥ 0, the numerator is a sum of non-negatives.
   - If λ < 0, then λx ≥ 0, and the numerator rearranges as
     (1 + λ) − x(y + λx) = (1 + λ) + |x|(y + λx). Here y + λx ≥ 0 and 1 + λ ≥ 0,
     so it is again a sum of non-negatives.

**G:**
- **Series region** |u| < 0.35 (and, on the ellipse, cos ψ > 0, i.e. ψ < π/2):
  G = η³P(u), evaluated by Estrin's scheme. The double-precision path uses tiered truncations:

  | range | terms | truncation error |
  |---|---|---|
  | \|u\| < 0.02 | 10 | below 4.5e-19 |
  | \|u\| < 0.1 | 17 | below 2.3e-19 |
  | \|u\| ≤ 0.35 | 40 | below 4.6e-21 |

  All three were checked at 40 digits at both signs of u.
  - **Truncation bound:** the tail after 40 terms at |u| = 0.35 is
    ≤ 9.3e-22 absolute. For |u| ≤ 0.35, P ≥ c_1 − c_2·0.35 = 0.140, so the
    relative error is ≤ 6.6e-21.
  - **Rounding:** with |u| ≤ 0.35 and decreasing positive c_k, the evaluation
    is well conditioned.
- **Ellipse, outside the series region.** G = (ψ + Mπ − w)/s_r³ with w = η s_r
  (a product of accurate factors). ψ is computed by the best-conditioned
  inverse for its range:
  - ψ = asin(w) when cos ψ ≥ 0.6;
  - ψ = acos(cos ψ) when −0.7 < cos ψ < 0.6;
  - ψ = π − asin(w) when cos ψ ≤ −0.7, where w is small and ψ ≈ π.

  The remaining subtraction ψ − w cancels only mildly: outside the series
  region w ≥ 0.59, so (ψ − w)/ψ ≥ 0.06, and that factor bounds the
  amplification. Here cos ψ = xy − λE.
- **Hyperbola, outside the series region.** G = (w − ln(w + cosh ψ))/s_r³, with
  cosh ψ = xy − λE ≥ 1. This uses asinh(w) = ln(w + sqrt(1 + w²)) and
  sqrt(1 + w²) = cosh ψ. The log argument is a sum of positives.
- **Multi-revolution (M ≥ 1).** G = (ψ + Mπ − w)/s_r³ with Mπ ≥ π, so no
  cancellation arises in G, and the series is not needed.

**Cost.** One sqrt for y. In the series region there is no transcendental
function at all. Elsewhere there is one sqrt for s_r and one asin, acos or log.
The divisions number at most three.

## 6. Verification (reproducible)

Reference: 80-digit mpmath evaluation of (Iz-18) with ψ from (Iz-17)
(atan2 / asinh), using the same double σ² as input. λ is derived from σ² at
80 digits, so the reference solves exactly the problem the double inputs
describe. Each region has 3000 random samples, seed 20261126. Entries are the
**relative error in T, median / max**.

| region | this work | Izzo 2015 (kep3 port) | Gooding 1990 (TLAMB port) |
|---|---|---|---|
| typical: σ ∈ [0.1, 1], x ∈ (−0.95, 3) | 1.0e-16 / 3.1e-15 | 1.6e-16 / 1.9e-12 | 1.1e-16 / 1.3e-15 |
| near-parabolic: \|x − 1\| ∈ [1e-10, 1e-2] | 1.1e-16 / 8.3e-16 | 3.9e-16 / 5.2e-13 | 9.6e-17 / 5.4e-16 |
| long TOF: 1 + x ∈ [1e-10, 1e-2] | 9.9e-17 / 5.2e-16 | 1.5e-14 / 3.4e-10 | 9.6e-17 / 4.8e-16 |
| strongly hyperbolic: x ∈ [3, 1e4] | 9.0e-17 / 5.3e-16 | 1.1e-16 / 3.5e-14 | 7.6e-17 / 4.2e-16 |
| near-coincident: σ ∈ [1e-8, 1e-2], x ∈ (−0.95, 3) | 1.1e-16 / 5.3e-15 | 2.0e-15 / **1.7e+08** | 1.1e-16 / 7.7e-16 |
| near-coincident and near-parabolic | 1.2e-16 / 1.1e-15 | 1.5e-13 / **1.2e+00** | 9.9e-17 / 5.1e-16 |

Cost of one T evaluation: Apple M2, clang -O3, throughput over 10⁶ random
(λ, x) with σ ∈ [0.1, 1], best of 5 runs, ns.

| x range | this work | Izzo 2015 | Gooding 1990 |
|---|---|---|---|
| (−0.95, 3) | 21.2 | 20.1 | 39.4 |
| (0.6, 1.4), near-parabolic band | 21.8 | 33.5 | 72.1 |
| (−0.95, 0.5) | 22.3 | 18.1 | 32.1 |
| (1.5, 20) | 16.7 | 11.9 | 22.3 |

**Summary.**
- **Accuracy:** same level as Gooding, at a few ulp everywhere. Izzo's switching
  scheme loses up to 3e-10 for long flight times. It loses all significance for
  near-coincident endpoints, where it is wrong by a factor of up to 1.7e8 in the
  regions above.
- **Cost:** 1.3–3.3× cheaper than Gooding. Comparable to Izzo away from the
  parabola, and 1.5× cheaper than Izzo in the near-parabolic band, where Izzo
  calls four transcendentals.

Reproduce:

```
clang++ -std=c++20 -O2 tools/tablegen/verify/tof_dump.cpp -o build/tof_dump
python tools/tablegen/verify/verify_tof.py build/tof_dump 3000
clang++ -std=c++20 -O3 -mcpu=native tools/tablegen/verify/tof_timing.cpp -o build/tof_timing
build/tof_timing -0.95 3      # timing; the other rows use the x ranges of the cost table
```

The Gooding port is in `tools/tablegen/verify/gooding_tlamb.hpp`. It is
transcribed line by line from TLAMB in the Fortran Astrodynamics Toolkit.

## 7. What is prior work and what is added here

| ingredient | source |
|---|---|
| Variables λ, x, T, ψ, φ and equations (1), (2), (Iz-18) | Lancaster & Blanchard (1969), Izzo (2015) |
| y from σ² (geometry) rather than from λ | suggested by Izzo (2015), Sec. 5 |
| η = σ²/(y + λx) when λx > 0 | Gooding (1990) |
| λy − x written as σ²(λ²u − x²)/(λy + x), used in our velocity reconstruction | Gooding (1990) |
| Removing near-parabolic cancellation with a series | Battin (series in S1, Iz-20); Gooding (series in u) |
| **Regrouping T = ηK + G into non-negative terms; K in closed form via Lemma 1; one K for ellipse and hyperbola** | this work |
| **Cancellation-free K for λ < 0, x > 0 (Section 5, case 1)** | this work |
| **Fixed-length asin/asinh series P(u) in u = (1 − x²)η², one polynomial for both conic types, with an a-priori truncation bound** | this work |
| **Branch rules giving one cheap inverse function (asin / acos / log) instead of atan2** | this work (engineering) |

**Novelty statement.** We did not find the decomposition (4) or the
closed-form K in the sources we checked:
- Izzo (2015);
- Gooding's TLAMB as distributed;
- the review by de la Torre Sangrà & Fantino (arXiv:2104.05283);
- the Russell papers' public descriptions.

It is an elementary regrouping of Lagrange's equation, so it may appear in
literature not checked here, for example Battin (1987/1999) or
Lancaster & Blanchard (1969). **None of g-lam's claims depends on this
novelty.** The claims rest only on the measured accuracy and cost above, and
any reader can reproduce those.

## 8. Limitations

- **λ = ±1 exactly (c = 0):** the physical singularity; excluded. At
  θ = π exactly, the transfer plane is undefined. This affects the
  velocity directions, not T.
- **Derivatives:** dT/dx and higher still come from Izzo's recursions (Iz-22),
  which are 0/0 at x = 1. The solver evaluates them 1e-6 away from x = 1 in
  that zone. Small derivative errors affect only the convergence rate, not the
  converged accuracy: the converged x satisfies T(x) = T* to the accuracy of
  T itself. The solver tightens its stopping test in that zone. Large ones can
  stop convergence altogether: for λ → 1 the term 2 − 2λ³x/y of dT/dx (≈ 3σ²)
  had no correct digits, until it was rewritten as 2(η + σ²λx)/y
  (`docs/failure_analysis.md` §3, B).
- **Region switching:** the fixed branch thresholds (0.35, 0.6, −0.7) are
  tuned for accuracy. They give continuity only to rounding level, not
  exactly. This is harmless for a root finder that is safeguarded by a bracket.
