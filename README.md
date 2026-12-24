# Exact Lower-Bound Certificate for $C_{47}$ (Centered Hardy–Littlewood Maximal Constant in $\mathbb{R}^2$)

- **Author:** Theo Coleman (BespokeWorks AI Ltd, `theo@bespokeworks.ai`, `@c1theo`)
- **Date:** 24 December 2026
- **Bound:** $C_{47} > 1708561680189499838 / 10^{18} = 1.708561680189499838$
- **Parent construction:** Refines `[Tir2026-47a-v5]` ($> 1.7085241729946^*$, Nakul Tiruviluamala) by $+3.7507195 \times 10^{-5}$ ($+5.2838019 \times 10^{-4}$ above the Palomar-verified `[Du2026-47a-LB]` bound $1.7080333$).
- **Status:** Unrefereed computer-assisted certificate; marked `*` on `teorth/optimizationproblems` pending independent third-party replay.

## Mathematical Summary

The certificate (`c47a_lb_certificate.json`, format `c47a-periodic-witness-int-v5`) specifies an explicit integer periodic point-mass measure and witness boxes on the fundamental cell $[0, P_x/D) \times [0, P_y/D)$:

- Grid scale $D = 10^{14}$, mass scale $D_M = 10^{12}$, $Q = D^2 / D_M = 10^{16}$.
- Periods $P_x = 328869436759599$ ($3.28869436759599$) and $P_y = 274663140534910$ ($2.74663140534910$) — unchanged from `[Tir2026-47a-v5]`.
- $4{,}682$ exact integer periodic atoms (total integer mass $M_{\mathrm{tot}} = 5283680924379$, i.e. $5.283680924379$; $3{,}984$ positions and $2{,}385$ masses adjusted from `[Tir2026-47a-v5]`).
- $20{,}642$ distinct exact integer witness boxes.
- Exact union area on the fundamental cell: $90274947577422011022022185227$ (in grid$^2$ units, verified identically by both $x$-sweep and $y$-sweep).
- Exact periodic ratio:
  $$q = \frac{90274947577422011022022185227}{52836809243790000000000000000} \approx 1.70856168018950120565\ldots$$
- Maximum witness radius $R_{\max} = 278450012675502$ ($\approx 2.78450013$ physical), minimum strict integer slack $\delta_{\min} = 42596976$ ($\approx 4.26 \times 10^{-21}$ physical).
- Finite truncation and smearing via Tomar (2026) Lemma 6.2 (following Lin 2026, re-derived in `[Can2026]`) with $N = 10^{16}$, $h = 2$, $\varepsilon = 10^{-30}$:
  - Margin condition: $h \min(P_x, P_y) = 549326281069820 > R_{\max} = 278450012675502$.
  - Smearing condition: $4 (2 R_{\max}/D + 1) \varepsilon < \delta_{\min}/D^2$ (exact rationals).
  - Certified integrable $L^1(\mathbb{R}^2)$ lower bound:
    $$q \left(\frac{N - 2h}{N}\right)^2 \approx 1.70856168018949983880\ldots > \frac{1708561680189499838}{10^{18}} = 1.708561680189499838.$$

## Method & Gain Attribution

Starting from `[Tir2026-47a-v5]`'s 4,682-atom configuration, the improvement combines:
1. **Hole harvesting** ($\approx +3.706 \times 10^{-5}$, $98.8\%$ of the gain): sampling uncovered points weighted by exact hole area, finding strict witness clusters over periodic atom images, and adding tight witness boxes.
2. **Exposed-edge subgradient ascent** ($\approx +4.4 \times 10^{-7}$, $1.2\%$ of the gain): small adjustments to atom coordinates ($\le 7.12 \times 10^{-7}$) and masses (total mass change $-1.238 \times 10^{-6}$).

## Standalone Verification

Both verifiers use **pure Python 3 standard library only** (`fractions.Fraction` and arbitrary-precision integers), with **0 float literals**, **0 `float()` calls**, **0 `assert` statements**, and **0 `math`/`decimal`/`numpy`/`scipy` imports** (self-checked by an AST audit on every run and safe under `python3 -W error -I -O`).

```bash
python3 -W error -I -O verify_c47a_lb.py
python3 -W error -I -O verify_c47a_independent.py
```

- `verify_c47a_lb.py` (sweep-line + Fenwick tree box-mass summation, two-direction segment-tree union area, exact rational truncation checks, and **8/8 planted-error negative controls rejected**).
- `verify_c47a_independent.py` (algorithmically distinct per-box binary-search strip mass summation, two-direction segment-tree union area, exact rational truncation checks).

## SHA-256 Checksums

| File | SHA-256 |
| --- | --- |
| `c47a_lb_certificate.json` | `ae2d2800a6ad703b09a882cc3852eb326587b24f1fdbd157445a22c4f07e2b40` |
| `verify_c47a_lb.py` | `6add36e84a3706c89876a9b240baeafe9697a9d48507f265222905ee69872143` |
| `verify_c47a_independent.py` | `d1b06a87b2dc1c4a8def055bf0e0a14c012f4299c6c46ff6c590fa7ff02171db` |

## Provenance & AI Assistance Disclosure

This certificate refines the periodic point-mass measure of `[Tir2026-47a-v5]` (Nakul Tiruviluamala, building on `[Kawane47a2026]`, `[NW2026-47a]`, `[Wei2026]`, `[Pinho2026d]`, `[Tom2026]`, and `[Lin2026]`) and relies on the same finite truncation and smearing lemma (Tomar 2026, Lemma 6.2). The search, certificate generation, independent exact verifiers, and adversarial audit were prepared with AI assistance under Theo Coleman's direction and review.
