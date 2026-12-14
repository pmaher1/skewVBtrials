# Symmetrised-target skew variational Bayes in Bayesian adaptive trials

This repository is used to show a minimal implementation and application of STS-VB and the other methods used within the *Statistics in Medicine* submitted paper **Symmetrised-target skew variational Bayes in Bayesian adaptive trials**. 

The file of interest is `sts-vb.R`, aiming to show the methods utilised as well as replicating Case Study results.

---

### Key files

#### `sts-vb.R`

The main R file defining the key functions and applying approximate (and quadrature) methods on the ACT case study example, alongside printing Table 1 and Figure 2 from the 'Symmetrised-target skew variational Bayes in Bayesian adaptive trials' manuscript.

#### `logistic.stan`

Stan file for construction of HMC (NUTS) and ADVI (full-rank and mean-field) estimation methods.

### Requirements

This code uses the following packages

- `tidyverse`: data manipulation and figures
- `rstan`: HMC (NUTS) and ADVI fits of `logistic.stan`
- `here`: file paths

These may be installed through
```r
install.packages(c("tidyverse", "rstan", "here"))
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

As seen within the manuscript case study, seven estimation methods were fit on the ACT data alongside an exact (quadrature) method as a reference. The model fit results on the ACT data in `sts-vb.R` are given as follows,

| Method | Mean | SD | Skewness | 2.5th pct. | Tail | Secs |
|---|---|---|---|---|---|---|
| Exact (quadrature) | -2.917 | 1.517 | -0.558 | -6.289 | 0.025 | — |
| HMC (NUTS) | -2.898 | 1.511 | -0.542 | -6.247 | 0.024 | 0.14 |
| VB (reverse KL) | -2.913 | 1.346 | 0.000 | -5.551 | 0.006 | <0.01 |
| VB + skew | -2.850 | 1.345 | -0.354 | -5.762 | 0.010 | <0.01 |
| STS-VB (α = 1) | -2.919 | 1.491 | -0.425 | -6.187 | 0.021 | 0.01 |
| STS-VB (α = 0.5) | -2.928 | 1.502 | -0.437 | -6.237 | 0.023 | 0.03 |
| ADVI (full-rank) | -2.902 | 1.339 | 0.000 | -5.526 | 0.006 | 0.38 |
| ADVI (mean-field) | -2.975 | 1.273 | 0.000 | -5.471 | 0.005 | 0.36 |

Figure 2 may also be constructed from the file,

![Figure 2: marginal posteriors of the treatment log odds ratio and the control log odds on the ACT data, for each method](act-marginal.png)

Machine specification: Dell Latitude 5440, Intel Core i5-1345U (10 cores), 16 GB RAM, Windows 11, R 4.5.0, rstan 2.32.7. 
Total execution time: 85–116 seconds (whole script, including compiling the Stan model; two runs).

MCMC sampling and ADVI have slight machine-dependent variability, so there may be minor variability in results. Runtime is also contingent on the machine running it, and thus subject to variability.

---

### References

Horner, D., Hogg, K., Body, R., Nash, M. J., Baglin, T. and Mackway-Jones, K. (2014). The anticoagulation of calf thrombosis (ACT) project: results from the randomized controlled external pilot trial. *Chest*, 146(6), 1468–1477. https://doi.org/10.1378/chest.14-0235





