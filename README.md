# Enzyme Kinetics Analysis — Alkaline Phosphatase (pNPP)

> R-based visualization pipeline for enzyme kinetics data using three classical methods: Michaelis-Menten, Lineweaver-Burk, and Eadie-Hofstee.

---

## Repository File

```
enzyme-kinetics/
│
├── README.md
└── Enzymekinetics_MM_lineweaverburq_eadiehofstee.R    # All 3 plots in one script
```

---

## Overview

This repository contains an R script to analyze and visualize the kinetics of **Alkaline Phosphatase** using **p-nitrophenyl phosphate (pNPP)** as substrate, detected spectrophotometrically at **405 nm** where the product p-nitrophenol (pNP) absorbs. Raw absorbance (OD) values are converted to velocity in **mM/min** using the Beer-Lambert Law, and three complementary kinetic plots are generated and discussed.

---

## Experimental Setup

| Parameter | Value |
|-----------|-------|
| Enzyme | Alkaline Phosphatase |
| Substrate | pNPP (p-nitrophenyl phosphate) |
| Detection wavelength | 405 nm |
| Molar extinction coefficient (ε) | 18,800 M⁻¹cm⁻¹ |
| Path length | 1 cm (standard cuvette) |
| Reaction time | 30 min *(update `reaction_time` in script as needed)* |

---

## Raw Data

### Substrate Concentration vs Absorbance

| [S] (mM) | OD (405 nm) |
|----------|-------------|
| 1.0 | 0.37 |
| 0.8 | 0.31 |
| 0.6 | 0.26 |
| 0.4 | 0.19 |
| 0.2 | 0.11 |

### Double-Reciprocal Values (Lineweaver-Burk)

| 1/[S] (mM⁻¹) | 1/OD |
|--------------|------|
| 1.00 | 2.70 |
| 1.25 | 3.22 |
| 1.67 | 3.85 |
| 2.50 | 5.26 |
| 5.00 | 9.09 |

---

## Beer-Lambert Conversion

Raw OD values are converted to reaction velocity using:

```
V (mM/min) = OD × 1000 / (ε × l × t)
```

For the double-reciprocal transformation:

```
1/V = (ε × l × t / 1000) × (1/OD)
```

---

## Plot 1 — Michaelis-Menten Curve (`nls()` Fit)

The Michaelis-Menten equation describes the hyperbolic relationship between substrate concentration and reaction velocity:

```
V = (Vmax × [S]) / (Km + [S])
```

Direct nonlinear least squares (`nls()`) fits the raw `[S]` and `V` measurements without transforming the axes, yielding **`Km = 1.57 ± 0.20 mM`** and **`Vmax = 0.00167 ± 0.00014 mM/min`** (`R² = 0.9979`).

### Experimental Coverage Caveat

All five substrate concentrations tested (`0.2–1.0 mM`) fall **below the `nls()` Km of `1.57 mM`** (the highest `[S]` of `1.0 mM` is only `~0.64 × Km`), meaning the assay operated entirely in the sub-saturating regime and never reached `Vmax/2`. Because only five sub-`Km` points are available, the nonlinear confidence interval remains wide (`95% CI` for `Km` roughly `0.9–2.2 mM`). While direct `nls()` estimation handles the raw error structure properly, extending `[S]` above `Km` (ideally `5–10 × Km`) is still needed to pin down `Vmax` tightly.

### MM Plot Output


![Michaelis-Menten Plot](mm.png)

---

## Plot 2 — Lineweaver-Burk Plot

The Lineweaver-Burk (double-reciprocal) plot linearizes the Michaelis-Menten equation:

```
1/V = (Km/Vmax) × (1/[S]) + 1/Vmax
```

This allows Km and Vmax to be determined graphically even when saturation is never experimentally achieved, by extending the regression line to its intercepts:

- **Y-intercept** = 1/Vmax
- **X-intercept** = −1/Km
- **Slope** = Km/Vmax

**Linear regression** (`lm()` in R) is applied to the 1/V vs 1/[S] data points. The fitted line is extended beyond the axis boundaries so both intercepts are clearly visible and annotated on the plot, with the Y-intercept marked in green and the X-intercept in dark red.

### Regression Output

| Parameter | Value |
|-----------|-------|
| Vmax | 0.00147 mM/min |
| Km | 1.3144 mM |
| R² | 0.9993 |

### Lineweaver-Burk Plot Output


![Lineweaver-Burk Plot](lb.png)

---

## Plot 3 — Eadie-Hofstee Plot

The Eadie-Hofstee plot rearranges the Michaelis-Menten equation as:

```
V = Vmax − Km × (V/[S])
```

Plotting **V vs V/[S]** gives a straight line where:

- **Y-intercept** = Vmax
- **Slope** = −Km

**Linear regression** is independently applied to the Eadie-Hofstee transformed data, re-deriving Km and Vmax as a cross-validation of the Lineweaver-Burk results. All regression parameters (slope, intercept, R²) are annotated directly on the plot and printed to the RStudio console. This method is statistically less biased than the Lineweaver-Burk because it does not compress low-[S] data points to the extreme end of the axis via double-reciprocal transformation.

### Eadie-Hofstee Plot Output


![Eadie-Hofstee Plot](Ehp.png)

---

## Kinetic Parameters Summary

| Method | Km (mM) | Vmax (mM/min) | R² |
|--------|---------|----------------|-----|
| Nonlinear least squares (`nls`) | **1.57 ± 0.20** | **0.00167 ± 0.00014** | 0.9979 |
| Eadie-Hofstee (`lm`) | 1.3866 | 0.00153 | 0.9770 |
| Lineweaver-Burk (`lm`) | 1.3144 | 0.00147 | 0.9993 |

---

## Why Does Km Vary Across the Three Methods?

All three plots use the same raw dataset, but only **`nls()`** fits the Michaelis–Menten hyperbola directly to untransformed `V` vs. `[S]` data. Linearized transformations change how measurement errors are weighted:

**Lineweaver-Burk** takes reciprocals of both axes, amplifying measurement noise at low substrate concentrations (`Δv / v²`). The `0.2 mM` point becomes `1/[S] = 5`, sitting far from the rest of the cluster and pulling the regression slope and intercepts downward (`Km = 1.31 mM`, `Vmax = 0.00147 mM/min`).

**Eadie-Hofstee** spreads spacing more evenly since neither axis is a double reciprocal, yielding `Km = 1.39 mM` and `Vmax = 0.00153 mM/min`, though `V` appears on both axes simultaneously (`V` vs. `V/[S]`), correlating errors across `x` and `y`.

**Nonlinear least squares (`nls`)** preserves uniform error weighting in `V` space (`Km = 1.57 ± 0.20 mM`, `Vmax = 0.00167 ± 0.00014 mM/min`), though because all five points lie below `Km` (`[S]_max = 0.64 × Km`), parameter uncertainty remains wide (`95% CI` for `Km`: `~0.9–2.2 mM`). Linearized estimates can systematically bias parameters in the same direction, so nothing guarantees that the true `Km` lies inside the bounds of the linearized estimates.

---

## Dependencies

```r
install.packages("ggplot2")
```

Only `ggplot2` is required. All other functions (`nls`, `lm`, `coef`, `seq`) are from base R.

---

## How to Use

1. Clone or download this repository
2. Open `Enzymekinetics_MM_lineweaverburq_eadiehofstee.R` in **RStudio**
3. Update the reaction time at the top of the script:
## Source Code

The complete analysis script can be found here:
 [Enzymekinetics_MM_lineweaverburq_eadiehofstee.R](Enzymekinetics_MM_lineweaverburq_eadiehofstee.R)

```r
reaction_time <- 30   # Replace with your actual assay incubation time in minutes
```

4. Run the entire script — all three plots and console parameter outputs generate automatically
5. Export plots from RStudio and save them into a `/screenshots` folder in the repo
6. The image placeholders in this README will render automatically once screenshots are added

---

## Notes

- `ε = 18,800 M⁻¹cm⁻¹` is the accepted standard molar extinction coefficient for pNP at `405 nm`
- The Michaelis–Menten curve is fitted directly to raw `(S, V)` data via **`nls()`**, while **Lineweaver–Burk** and **Eadie–Hofstee** are included as linear diagnostic comparisons
- To tighten the `nls()` confidence interval and experimentally reach `Vmax/2` and saturation, future assays should extend `[S]` above `Km` (up to `~8–15 mM`)

---

## License

MIT License — free to use and modify for academic and research purposes.

## Author
 
**Arunabha Pal**
BSc Microbiology
_St. Xavier's College (Autonomous) Kolkata_
