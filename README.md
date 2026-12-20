# Symmetrised-target skew variational Bayes in Bayesian adaptive trials

This repository is used to show a minimal implementation and application of STS-VB and the other methods used within the *Statistics in Medicine* submitted paper **Symmetrised-target skew variational Bayes in Bayesian adaptive trials**. 

The file of interest is `sts-vb.R`, aiming to show the methods utilised as well as replicating Case Study results.

---

### Key files

#### `sts-vb.R`

The main R file defining the key functions and applying approximate (and quadrature) methods on the ACT case study example, alongside printing Table 1, Figure 2 and the Supporting Information's table for the control log odds from the 'Symmetrised-target skew variational Bayes in Bayesian adaptive trials' manuscript.

#### `logistic.stan`

Stan file for construction of HMC (NUTS) and ADVI (full-rank and mean-field) estimation methods.

### Requirements

This code uses the following packages

- `tidyverse`: data manipulation and figures
- `rstan`: HMC (NUTS) and ADVI fits of `logistic.stan`
- `this.path`: file paths relative to `sts-vb.R`, so the script runs from wherever the repository is unzipped

These may be installed through
```r
install.packages(c("tidyverse", "rstan", "this.path"))
```

---

### Case Study

The Anticoagulation of Calf Thrombosis (ACT) trial [[Horner et al., 2014](#references)] was a pilot trial that randomised 70 participants with isolated distal deep vein thrombosis to therapeutic anticoagulation or conservative management. This trial used a composite clinical endpoint assessed within 3 months. Using this binary endpoint, a simple logistic regression may describe the effect of treatment,

$$
y_{a}\sim\mathrm{Bin}\left(n_{a},p_{a}\right),
\qquad
\mathrm{logit} p_{a}=\beta_{0}+\beta_{1}\cdot\mathbb{I}\lbrace a=1\rbrace,
\qquad
\beta_{0},\beta_{1}\sim\mathcal{N}\left(0,2.5^{2}\right),
$$

such that $a\in\lbrace 0,1\rbrace$ indexes the conservative control and anticoagulation treatment arms, $\beta_{0}$ represents the control-arm log odds and $\beta_{1}$ is the treatment effect as a log odds ratio. In this case, a negative $\beta_{1}$ favours the use of therapeutic anticoagulation.

Of interest, this endpoint occurred in 4 out of 35 participants within the conservative management group, and none of the 35 participants randomised to therapeutic anticoagulation. This imbalance, although not uncommon, induces skewness within the posterior estimate for the treatment effect $\beta_{1}$.

---

### Results

As seen within the manuscript case study, seven estimation methods were fit on the ACT data alongside an exact (quadrature) method as a reference. The model fit results on the ACT data in `sts-vb.R` are given as follows. For the treatment effect $\beta_{1}$ (Table 1), the tail is the mass below the exact posterior's 2.5th percentile of -6.289, and the seconds are medians on an idle machine, cumulative for the variational rows (each includes the fits it starts from),

| Method | Mean | SD | Skewness | 2.5th pct. | Tail | Secs |
|---|---|---|---|---|---|---|
| Exact (quadrature) | -2.917 | 1.517 | -0.558 | -6.289 | 0.025 | — |
| HMC (NUTS) | -2.898 | 1.511 | -0.542 | -6.247 | 0.024 | 0.144 |
| VB (reverse KL) | -2.913 | 1.346 | 0.000 | -5.551 | 0.006 | 0.009 |
| VB + skew | -2.850 | 1.345 | -0.354 | -5.762 | 0.010 | 0.009 |
| STS-VB (α = 1) | -2.919 | 1.491 | -0.425 | -6.187 | 0.021 | 0.020 |
| STS-VB (α = 0.5) | -2.928 | 1.502 | -0.437 | -6.237 | 0.023 | 0.041 |
| ADVI (full-rank) | -2.922 | 1.350 | 0.000 | -5.567 | 0.006 | 1.075 |
| ADVI (mean-field) | -2.988 | 1.274 | 0.000 | -5.484 | 0.005 | 0.455 |

For the control log odds $\beta_{0}$ (Supporting Information), the tail is the mass below the exact posterior's 2.5th percentile of -3.354,

| Method | Mean | SD | Skewness | 2.5th pct. | Tail |
|---|---|---|---|---|---|
| Exact (quadrature) | -2.189 | 0.544 | -0.393 | -3.354 | 0.025 |
| HMC (NUTS) | -2.199 | 0.547 | -0.401 | -3.375 | 0.027 |
| VB (reverse KL) | -2.185 | 0.525 | 0.000 | -3.213 | 0.013 |
| VB + skew | -2.178 | 0.524 | -0.277 | -3.286 | 0.019 |
| STS-VB (α = 1) | -2.189 | 0.540 | -0.306 | -3.342 | 0.024 |
| STS-VB (α = 0.5) | -2.190 | 0.542 | -0.309 | -3.348 | 0.025 |
| ADVI (full-rank) | -2.194 | 0.572 | 0.000 | -3.315 | 0.021 |
| ADVI (mean-field) | -2.193 | 0.504 | 0.000 | -3.180 | 0.011 |

Figure 2 may also be constructed from the file,

![Figure 2: marginal posteriors of the treatment log odds ratio and the control log odds on the ACT data, for each method](act-marginal.png)

Machine specification: Dell Latitude 5440, Intel Core i5-1345U (10 cores), 16 GB RAM, Windows 11, R 4.5.0, rstan 2.32.7. 
Total execution time: 71–90 seconds (whole script, including compiling the Stan model; four runs).

MCMC sampling and ADVI have slight machine-dependent variability, so there may be minor variability in results. Runtime is also contingent on the machine running it, and thus subject to variability.

---

### References

Horner, D., Hogg, K., Body, R., Nash, M. J., Baglin, T. and Mackway-Jones, K. (2014). The anticoagulation of calf thrombosis (ACT) project: results from the randomized controlled external pilot trial. *Chest*, 146(6), 1468–1477. https://doi.org/10.1378/chest.14-0235





