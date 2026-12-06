# Lab1_MVN_HighDim: The "Financial Crisis" Portfolio Architecture

**Course:** STA504B-8 High Dimensional Data Analysis | **Author:** Hannah Mary Joy

## 1. Scenario
A boutique investment firm manages **p = 50 sector ETFs** but has only **n = 40 months** of return history.
Markowitz mean-variance optimisation needs the inverse covariance matrix Σ⁻¹. Because p > n, the classical
Maximum Likelihood Estimator (MLE) of Σ is **singular**, so the optimiser crashes. This project diagnoses the
problem and fixes it with two regularised estimators under the Multivariate Normal (MVN) model.

## 2. Mathematical Theory

### 2.1 Why the likelihood is unbounded when p > n
Profiling out μ (the maximiser is x̄), the log-likelihood is:

```text
ℓ(Σ) = const − (n/2) · [ log|Σ| + tr(Σ⁻¹ S) ]
where S = (1/n) Σᵢ (xᵢ − x̄)(xᵢ − x̄)ᵀ
```

Since rank(S) = r ≤ n − 1 < p, S has a null space. Let P₀ be the projector onto it and set
Σ_ε = S + ε·P₀, which is positive definite for every ε > 0. Then tr(Σ_ε⁻¹ S) = r is constant, while:

```text
log|Σ_ε| = Σⱼ log λⱼ + (p − r)·log ε  →  −∞   as ε ↓ 0
```

so ℓ(Σ_ε) → +∞. The likelihood has no finite maximum inside the positive-definite cone.
The "MLE" S is the **limit point** of this sequence. It is singular (det S = 0), so it lies on the
**boundary** of the cone and S⁻¹ does not exist.

### 2.2 Marchenko-Pastur and the condition number
With γ = p/n = 1.25 and true covariance σ²I, the non-zero sample eigenvalues spread over:

```text
[ σ²(1 − √γ)² ,  σ²(1 + √γ)² ]  ≈  [ 0.014 , 4.49 ] · σ²
```

plus a point mass at zero when γ > 1. So the condition number κ(S) = λmax / λmin = ∞.
Estimation error is amplified by the condition number:

```text
‖δw‖ / ‖w‖  ≲  κ(Σ) · ‖δΣ‖ / ‖Σ‖
```

so the Markowitz weights w = Σ⁻¹1 / (1ᵀΣ⁻¹1) become unreliable and ill-conditioned. The optimiser
loads positions on directions that look risk-free but are pure noise.

### 2.3 The fixes
1. **Ledoit-Wolf linear shrinkage:** Σ̂_LW = (1 − α)·S + α·m·I, with m = tr(S)/p and analytic α*.
   Every eigenvalue is at least α·m > 0, so the estimate is positive definite with bounded condition number.
2. **Graphical lasso:** maximise log det Θ − tr(SΘ) − ρ‖Θ‖₁(off-diagonal) over Θ ≻ 0, then Σ̂ = Θ̂⁻¹.
   The ℓ₁ penalty makes the objective bounded and strictly concave, giving a unique positive-definite
   solution and a sparse precision matrix. ρ is chosen by 5-fold cross-validation.

## 3. Proposed 2026 Methodology: "Shrink-then-Sparsify"
A cross-validated MVN pipeline that (i) stabilises the **spectrum** with analytic shrinkage
(nonlinear shrinkage as the production upgrade) and (ii) recovers a **sparse conditional-dependence
structure** with the graphical lasso, with the penalty chosen by held-out likelihood. Both steps guarantee
a positive-definite Σ̂, both are tuned automatically from the data, and both are interpretable.
In this lab the two components are implemented and benchmarked side by side against the MLE; combining
them in a single sequential pipeline is the proposed deployment. This is a design proposal built from
established methods, not a specific published 2026 paper.

## 4. How to Run
1. Install **R** (version 4.0 or later) and, optionally, **RStudio**.
2. Download this repository: green **Code** button, then **Download ZIP**, then unzip.
3. Open `Lab1_MVN_HighDim.R` in RStudio.
4. Set the working directory: **Session → Set Working Directory → To Source File Location**.
5. Run everything: **Ctrl+A**, then **Ctrl+Enter** (Mac: Cmd+A, Cmd+Enter). Packages `MASS` and `glasso` are used (`glasso` installs automatically).
6. Runtime is about 1-3 minutes. For a quick test, change `B <- 100` to `B <- 30` near the top. Plots appear in the Plots pane and are saved to `plots/`.

## 5. Results

All results come from a simulation with p = 50, n = 40, seed 504. The true Σ has 5 sectors of 10 ETFs
(within-sector correlation 0.55, between-sector 0.25, monthly volatility 3-7%). Part 5.1 uses one sample;
parts 5.2-5.3 average over B = 100 Monte-Carlo replications. Errors are squared Frobenius norms.

### 5.1 Markowitz on the classical MLE (single sample)
- Numerical rank of the MLE = **39** (theory: ≤ n − 1 = 39), so **11 eigenvalues are numerically zero**.
- Smallest eigenvalue ≈ 5.6e-20 and condition number ≈ **7.62e+17**. The computed determinant is about -6.65e-317, which is rounding noise (a covariance matrix cannot have a negative determinant).
- `solve(S_mle)` **fails**: *"system is computationally singular: reciprocal condition number = 2.94e-20"*.
- Forcing an inverse gives numbers, but not reliable ones. A tiny ridge of 1e-12 gives gross leverage 4.43 (max |w| = 0.42), and the Moore-Penrose pseudo-inverse gives gross leverage 5.96.
- The pseudo-inverse weights change little when one month is dropped (correlation 0.986), because the pseudo-inverse itself acts as a crude regulariser. They are still far from optimal: the true variance of that portfolio is 1.36e-03, about **5.4x** the oracle's 2.50e-04, compared with 4.37e-04 (Ledoit-Wolf, 1.7x) and 3.86e-04 (graphical lasso, 1.5x).
- Estimated tuning values: Ledoit-Wolf shrinkage intensity α* = 0.191; graphical lasso ρ = 0.2 (chosen by 5-fold CV).

### 5.2 Covariance estimation error (B = 100)

| Estimator | In-sample MSE | Out-of-sample MSE | OOS Bias² | OOS Variance | Condition number |
|---|---|---|---|---|---|
| MLE | 0 | 5.52e-04 | 7.41e-06 | 5.45e-04 | 7.62e+17 (singular) |
| Ledoit-Wolf | 1.09e-04 | 4.91e-04 | 1.25e-04 | 3.66e-04 | 74.9 |
| Graphical lasso | 3.17e-04 | 4.63e-04 | 2.14e-04 | 2.49e-04 | 69.6 |
| True Σ (reference) | n/a | n/a | n/a | n/a | 104.3 |

*How to read this:* In-sample error is measured against the training sample covariance, so the MLE scores 0
by definition. This illustrates overfitting, not accuracy. Out-of-sample error is measured against the true Σ,
and MSE = Bias² + Variance (verified numerically in the script).

### 5.3 Portfolio-level results (global minimum-variance portfolio, B = 100)

| Estimator | Mean gross leverage (sum of absolute weights) | Mean true portfolio variance | Multiple of oracle variance |
|---|---|---|---|
| MLE (pseudo-inverse) | 5.77 | 1.52e-03 | 6.1x |
| Ledoit-Wolf | 2.36 | 4.87e-04 | 1.9x |
| Graphical lasso | 1.94 | 3.89e-04 | 1.6x |
| Oracle (true Σ) | n/a | 2.50e-04 | 1.0x |

### 5.4 Figures

**Scree plot (eigenvalues, log scale):** the MLE collapses to zero after index 39, while the regularised estimators track the true spectrum.

![Scree plot](plots/01_scree_plot.png)

**Gross leverage of the minimum-variance weights across 100 resampled histories:**

![Weight instability](plots/02_weight_instability.png)

**Out-of-sample Bias² + Variance:**

![Bias-variance](plots/03_bias_variance.png)

**In-sample vs out-of-sample Frobenius MSE:**

![In vs out-of-sample MSE](plots/04_insample_vs_outsample_mse.png)

### 5.5 Key findings
- The classical MLE is singular: rank 39, 11 zero eigenvalues, condition number about 7.6 × 10¹⁷ (numerically infinite) versus 104 for the true Σ. `solve()` refuses to invert it.
- The MLE has zero in-sample error but the highest out-of-sample error (5.52e-04). This is overfitting.
- The regularised estimators accept some bias (MLE 7.4e-06 → Ledoit-Wolf 1.25e-04 → graphical lasso 2.14e-04) in exchange for a large variance reduction: about **33%** for Ledoit-Wolf and **54%** for the graphical lasso.
- Net out-of-sample Frobenius error falls by about **11%** (Ledoit-Wolf) and **16%** (graphical lasso).
- Their condition numbers (74.9 and 69.6) are close to the truth (104.3), so the matrices are invertible and stable.
- The practical payoff is largest in the portfolio. The true variance of the minimum-variance portfolio falls by about **68%** (Ledoit-Wolf) and **74%** (graphical lasso) versus the MLE, and gross leverage drops from 5.8 to 2.4 and 1.9.
- In this simulation the graphical lasso performs best on every out-of-sample metric. The true Σ has a block (sector) structure, which suits a sparse-precision model, so results on real market data may differ.

## 6. References
- Ledoit, O. & Wolf, M. (2004). A well-conditioned estimator for large-dimensional covariance matrices. *Journal of Multivariate Analysis*.
- Friedman, J., Hastie, T. & Tibshirani, R. (2008). Sparse inverse covariance estimation with the graphical lasso. *Biostatistics*.
- Marchenko, V. & Pastur, L. (1967). Distribution of eigenvalues for some sets of random matrices.
- Markowitz, H. (1952). Portfolio selection. *Journal of Finance*.
