# Peer Effects from ARD with Two-Stage Least Squares

``` r

library(spectralard)
```

## The linear-in-means model

We consider the linear-in-means model without contextual peer effects,
``` math
y_i = \beta_0 + W_i \beta_W + x_i^\top \beta_X + \beta_{gy} G_{i \cdot} y + \epsilon_i,
```
where $`G = D^{-1} A`$ averages over each node’s neighbors, $`W_i`$ are
observed traits, and $`x_i`$ is node $`i`$’s latent position in a random
dot product graph. The peer average $`G y`$ is endogenous and requires
the network $`A`$, which we do not observe. Instead we observe
Aggregated Relational Data (ARD) $`Y = A W`$, the degrees $`d_i`$, the
traits, and the outcomes.

[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
replaces $`G`$ with $`\tilde G = D^{-1} \tilde P`$, where
$`\tilde P = \tilde U \tilde \Sigma \tilde U^\top`$ is the
edge-probability matrix estimated from ARD, and uses powers of
$`\tilde G`$ applied to the traits and estimated latent positions as
instruments.

## Simulating data

We simulate a degree-corrected blockmodel with two blocks. The theory
for
[`ard_tsls()`](https://alexpghayes.github.io/spectralard/reference/ard_tsls.md)
requires a fairly dense network, so we set the expected degree to 15% of
the number of nodes.

``` r

set.seed(27)
n <- 1500

sim <- simulate_ard_data(
  n = n, k = 2, corr = 0.8,
  num_good_traits = 3, num_bad_traits = 0,
  expected_degree = 0.15 * n
)

A <- sim$A
W <- sim$traits
degrees <- Matrix::rowSums(A)
G <- A / degrees

# Latent positions on a fixed scale, so their effect on outcomes does not
# shrink with the network density
X <- sim$s_pop$u %*% diag(sqrt(sim$s_pop$d) / sqrt(mean(sim$s_pop$d) / n))

beta_gy <- 0.4
rhs <- 1 + W %*% c(0.5, -0.5, 0.2) + X %*% c(0.5, -0.5) + rnorm(n, sd = 0.5)
y <- as.numeric(Matrix::solve(Matrix::Diagonal(n) - beta_gy * G, rhs))
```

From here on we use only `sim$ard`, `W`, `degrees`, and `y`.

## Estimating the network model

The rank `khat` must be chosen. The singular values of the ARD matrix
suggest two dimensions.

``` r

round(svd(sim$ard)$d, 1)
#> [1] 8366.6 4241.0   46.5
```

``` r

estimate <- estimate_spectrum(sim$ard, W, khat = 2)
estimate
#> 
#> ── Spectral ARD Estimate ───────────────────────────────────────────────────────
#> ℹ Nodes: 1500
#> ℹ Latent dimensions: 2
#> ℹ Estimated eigenvalues: 234 and 191.7
#> ℹ Trait coverage sigma_k(U'W) / sigma_1(W): 0.614
#> ✔ Estimated components (access with `$`):
#> • Utilde: 1500 x 2 matrix
#> • Sigmatilde: 2 x 2 matrix
```

## Estimating the peer effect

``` r

fit <- ard_tsls(estimate, y, W, degrees)
fit
#> 
#> ── ARD-based 2SLS (linear-in-means) ────────────────────────────────────────────
#> ℹ Estimator: baseline
#> ℹ Nodes: 1500
#> ℹ Standard errors: HC1
#> ℹ Degrees: observed
#> ℹ Peer effect: 0.4101 (SE 0.0712)
#> ℹ 95% CI: [0.2706, 0.5496]
confint(fit, "peer_effect")
#>                 2.5 %    97.5 %
#> peer_effect 0.2705697 0.5495707
```

The confidence interval for the peer effect should cover the true value
0.4 about 95% of the time. The intercept and trait coefficients are also
consistently estimated, although here they are imprecise because the
simulated traits are strongly correlated with the latent positions. The
coefficients on the estimated latent positions are identified only up to
a rotation.

``` r

coef(fit)
#>   intercept       good1       good2       good3     latent1     latent2 
#>   1.0344690   0.6606318  -0.5206667   0.5239253  -0.3859458  -1.2326663 
#> peer_effect 
#>   0.4100702
```
