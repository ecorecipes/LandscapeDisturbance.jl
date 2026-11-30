# Cross-language validation against R and Python

Independent numerical cross-validation of `LandscapeDisturbance.jl` against:

1. **R** (`R version 4.6.0`):
   - **`Rothermel` 1.4.1** (`ros` across 6 standard Anderson fuel models — A1, A2, A4, A8,
     A10, A12 — under 4 weather/slope/moisture regimes = 24 cases, validating rate of spread
     $R$, reaction intensity $I_R$, wind factor $\phi_w$, slope factor $\phi_s$,
     characteristic SAV, and Albini live moisture of extinction).
   - **`terra` 1.9.60** (`terrain(..., neighbors = 8)`: Horn 1981 3×3 slope and downslope
     aspect in radians and degrees across both square $30 \times 30\text{ m}$ and
     rectangular $25 \times 40\text{ m}$ rasters).
   - **`markovchain` 1.2.3** (empirical 4-class LUCC transition matrix estimation and 1-,
     5-, and 20-step Chapman–Kolmogorov projections).
   - **`igraph` 2.3.4** (`distances(..., mode = "out")` verifying exact directed
     anisotropic 8-neighbour minimum-travel-time wildfire arrival times across
     heterogeneous fuel models with a fuel-break barrier wall).
2. **Python** (`Python 3.9.6`, `numpy` 2.0.2, `scipy` 1.13.1):
   - Independent implementations of Barnes, Lehman & Mulla (2014) Priority-Flood depression
     filling, O'Callaghan & Mark (1984) D8 and Tarboton (1997) $D_\infty$ flow routing and
     accumulation, Beven & Kirkby (1979) TWI, Horton–Strahler stream ordering, USDA NRCS
     SCS-CN storm runoff, Green & Ampt (1911) ponding time and infiltration (`brentq`),
     Johnson & Gutsell (1994) Weibull fire-return-interval MLE (`scipy.stats.weibull_min`
     and BFGS right-censored MLE), Verburg et al. (2002) CLUE-S iterative demand-constrained
     allocation, and disturbance recovery metrics.

The scripts in this directory write provenance-stamped JSON fixtures into
`test/fixtures/validation/`; `test/test_validation.jl` reads only those JSON fixtures so
`Pkg.test()` stays 100% pure Julia with zero R or Python runtime dependency.

**Licence boundary:** `Rothermel`, `terra`, `markovchain`, and `igraph` are licensed under
GPL / LGPL, whereas `LandscapeDisturbance.jl` is licensed under the MIT licence. Zero R or
C source code is copied or translated; only public API numerical outputs are compared
through the fixture JSON files.

## What is compared

| Quantity | Reference | Script | Fixture |
|:--|:--|:--|:--|
| Rothermel (1972) surface fire `ROS`, `I_R`, `phi_w`, `phi_s`, `SAV`, `M_x,l` (24 cases) | R `Rothermel` 1.4.1 | `validation/disturbance_reference.R` | `test/fixtures/validation/r_disturbance_reference.json` |
| Horn (1981) 3×3 terrain slope & aspect (square & rectangular cells) | R `terra` 1.9.60 | `validation/disturbance_reference.R` | `test/fixtures/validation/r_disturbance_reference.json` |
| Empirical Markov LUCC `P` and 1-, 5-, 20-step projections | R `markovchain` 1.2.3 | `validation/disturbance_reference.R` | `test/fixtures/validation/r_disturbance_reference.json` |
| Directed anisotropic MTT wildfire arrival times (6×6 + fuel break) | R `igraph` 2.3.4 | `validation/disturbance_reference.R` | `test/fixtures/validation/r_disturbance_reference.json` |
| Priority-Flood, D8 & Tarboton $D_\infty$ accumulation, TWI, Strahler order | Python `numpy` 2.0.2 / `scipy` 1.13.1 | `validation/scipy_disturbance_reference.py` | `test/fixtures/validation/scipy_disturbance_reference.json` |
| SCS-CN runoff, Green–Ampt infiltration, Weibull FRI MLE, CLUE-S, recovery | Python `numpy` 2.0.2 / `scipy` 1.13.1 | `validation/scipy_disturbance_reference.py` | `test/fixtures/validation/scipy_disturbance_reference.json` |

## How to reproduce

From the package root:

```sh
Rscript validation/disturbance_reference.R
python3 validation/scipy_disturbance_reference.py
julia +1.13 --project -e 'using Pkg; Pkg.test()'
```

## Results

### 1. R reference packages versus `LandscapeDisturbance.jl`

| Benchmark | Max abs. diff | Max rel. diff | Notes |
|:--|--:|--:|:--|
| `Rothermel::ros` ROS (24 cases: 6 models × 4 regimes) | `3.92e-2` m/min | `2.14e-3` (`ROS >= 1`) | R `Rothermel::ros` rounds outputs to 2 decimal places |
| `Rothermel::ros` reaction intensity $I_R$ (24 cases) | `4.10e-1` kW/m² | `1.81e-4` | exact Albini (1976) net-load & live-extinction equations |
| `Rothermel::ros` wind factor $\phi_w$ / slope factor $\phi_s$ | `1.26e-2` / `4.75e-3` | `< 1e-3` | matches Andrews et al. (2013) unlimited-wind convention |
| `terra::terrain` Horn slope / aspect (30×30 m) | `7.88e-15` / `3.18e-14` rad | — | exact interior match (`border = :nan`) |
| `terra::terrain` Horn slope / aspect (25×40 m) | `7.66e-15` / `3.06e-14` rad | — | non-square cell spacing verified |
| `markovchain` empirical transition matrix $P$ | `1.39e-17` | — | exact 4×4 row-stochastic counts |
| `markovchain` 1-, 5-, and 20-step projections | `5.00e-16` | — | exact Chapman–Kolmogorov semigroup match |
| `igraph` directed anisotropic MTT wildfire arrival | `2.84e-12` min | — | 6×6 heterogeneous fuels + fuel-break wall (`Inf` matched) |

### 2. Python `numpy` 2.0.2 / `scipy` 1.13.1 versus `LandscapeDisturbance.jl`

| Benchmark | Max abs. diff | Notes |
|:--|--:|:--|
| Barnes et al. (2014) Priority-Flood depression filling (10×10) | `0.0` | bit-for-bit identical filled DEM & idempotence |
| O'Callaghan & Mark (1984) D8 flow accumulation | `0.0` | exact topological accumulation & mass conservation |
| Tarboton (1997) $D_\infty$ flow accumulation | `0.0` | exact continuous-angle triangular-facet splitting |
| Beven & Kirkby (1979) Topographic Wetness Index (TWI) | `1.78e-15` | exact across all 100 cells |
| Horton–Strahler stream ordering (15×15 valley, orders 1–3) | `0` (exact) | 100% cell-for-cell integer match |
| USDA NRCS SCS-CN runoff (50 cases, $\lambda \in \{0.05, 0.2\}$) | `0.0` | exact across all CN and storm depths |
| Green & Ampt (1911) ponding & infiltration (16 cases, 4 soils) | `2.84e-14` mm | Newton–Raphson vs `scipy.optimize.brentq` |
| Johnson & Gutsell (1994) Weibull FRI MLE (uncensored) | `1.07e-5` | exact profile Newton vs `scipy.stats.weibull_min.fit` |
| Johnson & Gutsell (1994) Weibull FRI MLE (right-censored) | `3.78e-7` | exact profile Newton vs `scipy.optimize.minimize` (BFGS) |
| Verburg et al. (2002) CLUE-S allocation (12×12, 3 classes) | `0` (exact) | 100% cell-for-cell map match with urban lock-in |
| Ecological disturbance recovery metrics & recovery debt | `0.0` | exact resistance, recovery time, latitude, and debt |

## Convention findings and fixes discovered by cross-validation

1. **Andrews, Cruz & Rothermel (2013) wind-speed limit & 2-decimal rounding in R `Rothermel`**:
   Cross-validation against `Rothermel` 1.4.1 confirmed that `Rothermel::ros` follows
   Andrews, Cruz & Rothermel (2013) in applying no artificial wind-speed cap by default
   (matching `wind_limit = :none` in `rothermel_spread`, while `:rothermel1972` and
   `:andrews2013` remain selectable options) and rounds its numeric return values to 2
   decimal places (accounting for the ~0.04 m/min max absolute difference across 24 cases).
2. **IEEE-754 moisture damping residual at exact extinction (`mf >= mx`)**:
   In double precision, `1.0 - 2.59 + 5.11 - 3.52` evaluates to `4.44e-16` rather than
   exact `0.0`. Guarding `_moisture_damping` with `(mx <= 0.0 || mf >= mx) && return 0.0`
   ensures exact zero reaction intensity, rate of spread, and flame length at or above
   extinction moisture.
3. **Green–Ampt Newton–Raphson convergence tolerance**:
   Cross-validation against `scipy.optimize.brentq` caught a `4.4e-11` stopping residual
   when exiting solely on `|g(F)| <= 1e-12 * F` (because `g'(F) = F / (F + ψ Δθ) ≈ 0.5`).
   Checking both step size `|ΔF|` and residual `|g(F)|` against `1e-13 * max(1, F)`
   tightened agreement to `2.84e-14` mm with only one additional quadratic Newton step.
