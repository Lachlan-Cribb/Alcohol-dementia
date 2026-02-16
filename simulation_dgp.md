---
title: "Simulation Data Generating Process"
---

Longitudinal data are generated over $t = 1, \ldots, T$ discrete time points ($T = 8$ by default). Within each time point, variables are generated in the order $L_{1,t}, \ldots, L_{6,t}, A_t, C_t, D_t, Y_t$. Binary variables use a logit link: $P(X=1) = \text{expit}(\eta)$. Continuous variables are drawn as $X \sim \mathcal{N}(\eta, \sigma^2)$. The table below shows the richest structural equation for each variable (i.e., the formula with the most lags). Lagged terms $X_{t-k}$ are set to zero when $t < k+1$.

| Variable | Linear predictor ($\eta$) | Distribution |
|:---------|:--------------------------|:-------------|
| $W_1$ | | $\mathcal{N}(0, 1)$ |
| $W_2$ | | $\text{Bernoulli}(0.5)$ |
| $W_3$ | | $\mathcal{N}(0, 1)$ |
| $L_{1,t}$ | $0.10 - 0.05\,t - 0.05\,W_1 - 0.70\,L_{1,t-1}$ | $\mathcal{N}(\eta, 0.5^2)^a$ |
| $L_{2,t}$ | $-0.20 - 0.05\,W_1 + 0.10\,W_2 - 0.05\,L_{1,t-1} + 0.30\,L_{2,t-1} - 0.20\,L_{3,t-1} + 0.15\,L_{5,t-1}$ | $\mathcal{N}(\eta, 0.8^2)^a$ |
| $L_{3,t}$ | $-3.50 + 0.15\,t - 0.20\,W_1 - 1.20\,W_2 - 0.30\,L_{1,t} - 0.30\,L_{2,t} - 0.30\,L_{2,t-1} + 0.50\,L_{6,t-1} + 0.50\,A_{t-1}$ | $\text{Bernoulli}(\text{expit}(\eta))^b$ |
| $L_{4,t}$ | $-3.50 + 0.50\,t - 0.03\,t^2 - 0.10\,W_1 - 0.50\,W_2 - 0.20\,L_{1,t} + 0.25\,L_{6,t-1}$ | $\text{Bernoulli}(\text{expit}(\eta))^b$ |
| $L_{5,t}$ | $-0.10 - 0.10\,W_1 + 0.10\,W_2 + 0.20\,L_{2,t} + 0.40\,L_{5,t-1}$ | $\mathcal{N}(\eta, 0.7^2)^a$ |
| $L_{6,t}$ | $-0.50 + 0.10\,t + 0.10\,W_1 + 0.15\,W_2 + 0.20\,L_{1,t} + 0.30\,L_{3,t} + 0.15\,L_{4,t} + 0.60\,L_{6,t-1} + 0.05\,A_{t-1}$ | $\mathcal{N}(\eta, 0.6^2)^a$ |
| $A_t$ | $-0.20 - 0.50\,t + 0.05\,t^2 + 0.05\,W_1 + 0.10\,W_2 - 0.25\,W_3 + 0.40\,L_{3,t} + 0.15\,L_{4,t} + 0.03\,L_{6,t} + 1.50\,A_{t-1} + 0.05\,L_{5,t-2} + 0.90\,A_{t-2} - 0.05\,L_{1,t-3} + 0.80\,A_{t-3}$ | $\text{Bernoulli}(\text{expit}(\eta))$ |
| $C_t$ | $-2.50 - 0.50\,t + 0.075\,t^2 - 0.10\,W_2 - 0.10\,L_{1,t} - 0.30\,L_{3,t} + 0.20\,L_{6,t} + 0.10\,A_t - 0.05\,L_{1,t-1} - 0.10\,L_{2,t-1} + 0.20\,L_{6,t-1} - 0.20\,A_{t-1}$ | $\text{Bernoulli}(\text{expit}(\eta))$ |
| $D_t$ | $-3.20 + 0.30\,t + 0.20\,W_1 - 0.70\,W_2 + 0.10\,W_3 + 0.10\,L_{1,t} - 0.15\,L_{2,t} + 1.30\,L_{4,t} - 0.15\,L_{5,t} + 0.50\,L_{6,t} - 0.05\,A_t - 0.50\,L_{1,t-1} - 0.20\,L_{2,t-1} + 0.30\,L_{5,t-1} - 0.25\,A_{t-1}$ | $\text{Bernoulli}(\text{expit}(\eta))$ |
| $Y_t$ | $-3.75 - 0.04\,t + 0.025\,t^2 + 0.15\,W_1 + 0.05\,W_2 + 0.05\,W_3 - 0.30\,L_{1,t} - 0.15\,L_{2,t} - 0.30\,L_{3,t} - 0.20\,L_{5,t} + 0.30\,L_{6,t} - 0.20\,A_t - 0.20\,L_{1,t-1} - 0.20\,L_{2,t-1} - 0.20\,L_{5,t-1} + 0.30\,L_{2,t-2} + 0.15\,L_{5,t-2} - 0.15\,A_{t-2} + 0.30\,A_{t-3}$ | $\text{Bernoulli}((1-D_t)\,\text{expit}(\eta))^c$ |

$^a$ At $t = 1$, $\sigma = 1$ for all continuous covariates.
$^b$ Absorbing: $L_{j,t} = 1$ if $L_{j,t-1} = 1$; otherwise drawn from the logistic model.
$^c$ $Y_t = 0$ deterministically when $D_t = 1$. $Y$ triggers end of follow-up: once $Y_t = 1$, all subsequent variables are unobserved. $C$, $D$, and $Y$ are made absorbing by post-simulation processing.
