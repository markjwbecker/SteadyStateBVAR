# Conditional forecasts from a fitted steady-state BVAR model

Computes and plots conditional forecasts from a fitted steady-state
`bvar` object. Conditions are imposed on specific variables at specific
horizons using Algorithm 3.3.1 from Dieppe, Legrand, and van Roye
(2016). Both conditional and unconditional forecasts are plotted for
comparison. Please note that for the moment, conditional forecasting is
only enabled for the homoscedastic steady-state BVAR, i.e. when
`SV=FALSE` in
[`priors()`](https://markjwbecker.github.io/SteadyStateBVAR/reference/priors.md).

## Usage

``` r
conditional_forecast(
  x,
  conditions,
  pi = 0.95,
  fcst_type = c("mean", "median"),
  growth_rate_idx = NULL,
  plot_idx = NULL
)
```

## Arguments

- x:

  A steady-state `bvar` object that has been passed through
  [`fit`](https://markjwbecker.github.io/SteadyStateBVAR/reference/fit.md).

- conditions:

  A data frame with three columns: `var` (integer index of the
  conditioned variable), `horizon` (integer forecast horizon at which
  the condition is imposed), and `value` (numeric, the imposed
  condition). Note that `var` and `horizon` must be integers, as they
  are used for indexing.

- pi:

  Numeric. The prediction interval width. Default `0.95`, i.e. 95%
  prediction interval.

- fcst_type:

  Character. Whether to use `"mean"` or `"median"` as the point
  forecast. Default `"mean"`.

- growth_rate_idx:

  Integer vector. Indices of variables of which to convert forecasts to
  annual growth rates \\100 (\ln x\_{t} - \ln x\_{t-f})\\, where \\f\\
  is the frequency of the data (4 for quarterly, 12 for monthly). Only
  suitable for variables specified as \\100 (\ln x\_{t} - \ln
  x\_{t-1})\\, i.e. `100*diff(log(x))`. Computed by summing up to \\f\\
  log first differences. Default is `NULL`.

- plot_idx:

  Integer vector. Indices of variables to plot. If `NULL` (default), all
  variables are plotted. Forecasts are always computed and returned for
  all variables, regardless of `plot_idx`.

## Value

Invisibly returns a list with three matrices: `forecast`, `lower`, and
`upper`, each of dimension `H x k`.

## Details

See Section 5.3 of Dieppe, Legrand, and van Roye (2016) for more
details. Please note the limitations of this method, see the detailed
discussion in Section 5.4 of Dieppe, Legrand, and van Roye (2016).

## References

Dieppe, A., Legrand, R., and van Roye, B. (2016). The BEAR toolbox.
Working Paper Series, No. 1934. European Central Bank.

## Examples

``` r
# \donttest{
#homoscedastic with Jeffreys prior
yt <- matrix(rnorm(50), 25, 2)

bvar_obj <- bvar(data = yt)

bvar_obj <- setup(bvar_obj, p=1, deterministic = "constant")

bvar_obj <- priors(bvar_obj,
                   lambda_1 = 0.2,
                   lambda_2 = 0.5,
                   lambda_3 = 1,
                   first_own_lag_prior_mean = rep(1,2),
                   theta_Psi = rep(0, 2),
                   Omega_Psi = diag(0.1, 2, 2),
                   Jeffreys = TRUE,
                   SV = FALSE,
                   SV_type = NULL,
                   SV_priors = NULL)
                   
bvar_obj <- fit(bvar_obj,
                H = 8,
                iter = 200,
                warmup = 50,
                chains = 1,
                cores = 1)
#> ------------------------------------------------------------
#> Forecast horizon:
#> 8
#> 
#> Future deterministic variables (d_pred):
#>     constant
#> h=1        1
#> h=2        1
#> h=3        1
#> h=4        1
#> h=5        1
#> h=6        1
#> h=7        1
#> h=8        1
#> ------------------------------------------------------------
#> Estimating Stan model:
#> steady_state_bvar_homoscedastic_jeffreys_prior
#> 
#> Also generating draws from the joint predictive distribution
#> 
#> ...
#> 
#> SAMPLING FOR MODEL 'steady_state_bvar_homoscedastic_jeffreys_prior' NOW (CHAIN 1).
#> Chain 1: 
#> Chain 1: Gradient evaluation took 7e-05 seconds
#> Chain 1: 1000 transitions using 10 leapfrog steps per transition would take 0.7 seconds.
#> Chain 1: Adjust your expectations accordingly!
#> Chain 1: 
#> Chain 1: 
#> Chain 1: WARNING: There aren't enough warmup iterations to fit the
#> Chain 1:          three stages of adaptation as currently configured.
#> Chain 1:          Reducing each adaptation stage to 15%/75%/10% of
#> Chain 1:          the given number of warmup iterations:
#> Chain 1:            init_buffer = 7
#> Chain 1:            adapt_window = 38
#> Chain 1:            term_buffer = 5
#> Chain 1: 
#> Chain 1: Iteration:   1 / 200 [  0%]  (Warmup)
#> Chain 1: Iteration:  20 / 200 [ 10%]  (Warmup)
#> Chain 1: Iteration:  40 / 200 [ 20%]  (Warmup)
#> Chain 1: Iteration:  51 / 200 [ 25%]  (Sampling)
#> Chain 1: Iteration:  70 / 200 [ 35%]  (Sampling)
#> Chain 1: Iteration:  90 / 200 [ 45%]  (Sampling)
#> Chain 1: Iteration: 110 / 200 [ 55%]  (Sampling)
#> Chain 1: Iteration: 130 / 200 [ 65%]  (Sampling)
#> Chain 1: Iteration: 150 / 200 [ 75%]  (Sampling)
#> Chain 1: Iteration: 170 / 200 [ 85%]  (Sampling)
#> Chain 1: Iteration: 190 / 200 [ 95%]  (Sampling)
#> Chain 1: Iteration: 200 / 200 [100%]  (Sampling)
#> Chain 1: 
#> Chain 1:  Elapsed Time: 0.016 seconds (Warm-up)
#> Chain 1:                0.042 seconds (Sampling)
#> Chain 1:                0.058 seconds (Total)
#> Chain 1: 
#> Warning: The largest R-hat is NA, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
#> SAMPLING FINISHED
                
conditions <- data.frame(var = rep(2,8),
                         horizon = rep(1:8),
                         value   = rep(1,8))
                         
(cond_fcst <- conditional_forecast(bvar_obj,
                                  conditions,
                                  pi=0.68,
                                  fcst_type = "mean"))


#> $forecast
#>             [,1] [,2]
#> [1,] -0.05200912    1
#> [2,] -0.03640572    1
#> [3,] -0.06048413    1
#> [4,] -0.09910521    1
#> [5,] -0.27631669    1
#> [6,] -0.08034512    1
#> [7,] -0.02264814    1
#> [8,] -0.13351244    1
#> 
#> $lower
#>           [,1] [,2]
#> [1,] -1.504493    1
#> [2,] -1.337011    1
#> [3,] -1.312363    1
#> [4,] -1.415059    1
#> [5,] -1.312549    1
#> [6,] -1.427734    1
#> [7,] -1.856743    1
#> [8,] -1.695726    1
#> 
#> $upper
#>          [,1] [,2]
#> [1,] 1.243678    1
#> [2,] 1.201409    1
#> [3,] 1.399708    1
#> [4,] 1.324553    1
#> [5,] 1.065131    1
#> [6,] 1.248727    1
#> [7,] 1.726286    1
#> [8,] 1.258378    1
#> 
# }
```
