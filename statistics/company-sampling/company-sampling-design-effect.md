# Sampling by company and the design effect

> [!NOTE]
> This simulation is cited in a blog post. The link will be added here once the post is published.

## Setup

Suppose we want to estimate an acceptance rate $p$ to within a margin of $\pm 3$ percentage points at 95% confidence. With independent records, the required sample size is

```math
n_0=\frac{z_{0.975}^2\,p(1-p)}{e^2}
=\frac{1.96^2\times0.5\times0.5}{0.03^2}\approx1068.
```

In practice we often sample companies and take $m$ records from each. Outcomes within a company are correlated (intra-class correlation $\rho$), so each record carries less information. The variance inflates by the design effect

```math
\mathrm{DEFF}=1+(m-1)\rho.
```

With $m=20$ and $\rho=0.2$, $\mathrm{DEFF}=4.8$.

## Simulation

[`company-sampling-simulation.R`](company-sampling-simulation.R) compares three designs over 10,000 simulations each. Within a company, the acceptance probability is drawn from a beta distribution with mean $p=0.5$ and intra-class correlation $\rho=0.2$.

| Design | Sample | Estimates within 47–53% |
| --- | --- | --- |
| Independent records | 1,068 records | 95.1% |
| Unadjusted clusters | 54 companies × 20 records | 62.8% |
| Adjusted clusters | 257 companies × 20 records | 95.0% |

![How does sampling by company affect precision?](company-sampling-simulation.png)

If you sample about the same number of records but group them by company, coverage falls well short of 95%. Multiplying the number of companies by $\mathrm{DEFF}$ restores it.

To reproduce, run `Rscript company-sampling-simulation.R` from this directory (requires `ggplot2`).
