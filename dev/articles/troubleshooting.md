# What to try when a fit looks wrong

Between 1790 and 1940 the population of the United States increased by
approximately one person. Or so you might conclude from the first fit in
this article. What’s particularly pleasing about this result is that
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
converged and the fitted populations add up to the right total.

Before changing anything, pick something you need the fit to get right
that the starting values could get wrong. For a population trend, how
much growth is there? If the result already meets your needs, a warning
about a difficult step may be of little practical consequence.

## Where to look

Start with `fit$message` and `fit$terminate`. Use
`store_progress = TRUE` to see what happened on individual iterations.

| What you see | What to check or try |
|:---|:---|
| A small change after an improving fallback | Compare the predictions with those at the start. If `ls_reason` is `"budget_exhausted"`, compare `ls_nf` and `ls_ng` with the line search limits. Check what a larger step would do to the model. |
| Tiny steps even when the Wolfe conditions hold | Could one parameter still improve the fit substantially? Try `parscale` so that comparable moves have comparable effects on the model. |
| The gradient tolerance was met but the gradient looks large | Check `best_iter` against `iter`. The test applies to `last_par`. Evaluate the gradient at `par` and check which norm and units you need. |
| An evaluation limit was reached | Check the returned fit against your accuracy requirement. If you retry, keep the original fit for comparison. |

## A remarkably stable population

Let’s fit an exponential trend to the first 16 entries of R’s `uspop`.
We’ll use a Poisson loss as a convenient way of fitting a curve to
counts. The data in R are in millions.

``` r

library(mize)

i <- 1:16
year <- as.numeric(time(uspop))[i]
y <- as.numeric(uspop)[i] * 1e6
z <- year - mean(year)
mu <- function(b, time = z) {
  mean(y) * exp(b[1] + b[2] * time)
}
start <- c(0, 0)
```

At the start the fitted population is the observed mean in every year.
The first coefficient adjusts the overall level. The second is the
annual change in log population.

The negative log likelihood, dropping the log factorials, is
`sum(mu(b) - y * log(mu(b)))`. We’ll use the equivalent expression
below, where `h` is the log of the fitted count divided by the observed
count. This lets us use `expm1(h)` for an accurate value of `exp(h) - 1`
when the two counts are close.

``` r

offset <- log(mean(y) / y)
constant <- sum(y * (1 - log(y)))
log_ratio <- function(b) {
  offset + b[1] + b[2] * z
}
fg <- list(
  fn = function(b) {
    h <- log_ratio(b)
    sum(y * (expm1(h) - h)) + constant
  },
  gr = function(b) {
    r <- y * expm1(log_ratio(b))
    c(sum(r), sum(z * r))
  }
)
```

To make it easy to see what happens when a search runs out of trials,
I’ll give each line search only two function evaluations. The usual
limit is 20. I’ll also allow up to 40 function and gradient evaluations
combined for each fit.

``` r

fit <- function(...) {
  mize(
    start,
    fg,
    method = "L-BFGS",
    ls_max_fn = 2,
    max_fg = 40,
    store_progress = TRUE,
    ...
  )
}
first <- fit()
writeLines(strwrap(first$message))
#> Parameter displacement met step_tol
#> (line search used an improving
#> fallback, budget_exhausted).
first$progress[c("step", "ls_nf")]
#>           step ls_nf
#> 0 0.000000e+00    NA
#> 1 1.675425e-10     2
fields <- c("ls_reason", "ls_outcome")
first$progress[fields]
#>          ls_reason         ls_outcome
#> 0             <NA>               <NA>
#> 1 budget_exhausted improving_fallback
diff(range(mu(first$par)))
#> [1] 1.243721
first$nf + first$ng
#> [1] 6
```

The line search spent both trials and kept an improvement. The objective
dropped by about 5 on a magnitude of 13 billion. That’s a tiny relative
change, but it accounts for all the progress so far, so `progress_tol`
rules out an objective stop. What stopped us was `step_tol`. The
parameters moved by less than a billionth. Increasing `max_fg` won’t
help here. We had 34 evaluations left.

We can check the fit without knowing either coefficient in advance. Look
at the two sums in the gradient. At a minimum the fitted and observed
counts should have the same total and the same sum when multiplied by
the centered years. Equivalently, they should agree on both the total
and the average year weighted by population.

``` r

check <- function(counts) {
  c(
    total_millions = sum(counts) / 1e6,
    year = weighted.mean(year, counts)
  )
}
trend <- rbind(
  observed = check(y),
  first = check(mu(first$par))
)
round(trend, 3)
#>          total_millions     year
#> observed         791.82 1903.066
#> first            791.82 1865.000
```

The flat starting curve got the total right for free. It puts the
average year 38 years too early.

## How big is a step?

The initial gradient is almost entirely in the slope direction. One way
to get a bigger first step is `step0 = "scipy"`. Here that would try
moving about one unit along the negative gradient. A slope of one would
increase the log population in 1940 by about 75, which is quite a lot of
people. Let’s see how the line search copes.

``` r

bigger <- fit(step0 = "scipy")
bigger$progress[fields]
#>          ls_reason ls_outcome
#> 0             <NA>       <NA>
#> 1 budget_exhausted    no_step
```

It couldn’t find an improvement in two trials. The useful question is
what a unit change in each coefficient ought to do.

- Adding one to the intercept adds one to every log population.
- Adding one to the slope adds `z` to the log populations. A typical
  change, measured by the root mean square of `z`, is about 46. So a
  change of about 1/46 in the slope has the same typical effect as a
  change of one in the intercept.

``` r

rms <- function(x) sqrt(mean(x^2))
d <- c(1, 1 / rms(z))
s <- sum(y)
d
#> [1] 1.00000000 0.02169305
s
#> [1] 791820000
```

Why divide the objective by the total count? Imagine counting everyone
twice. The starting predictions double and so does every component of
the gradient, even though we’d like exactly the same growth rate.
Dividing by the total removes that factor. In fact, at our flat start
the second derivatives for the intercept and slope are `sum(y)` and
`sum(y) * mean(z^2)`. With both changes of units they are each one.

``` r

scaled <- fit(parscale = d, fnscale = s)
note <- scaled$scaling$units
writeLines(strwrap(note))
#> Parameters and objective values in
#> original units. Gradient norms,
#> steps, slopes and tolerance checks
#> in solver units.
scaled$par
#> [1] -0.43386050  0.02107868
scaled$f < first$f
#> [1] TRUE
100 * expm1(scaled$par[2])
#> [1] 2.130241
round(check(mu(scaled$par)), 3)
#> total_millions           year 
#>        791.820       1903.066
```

We now get about 2.13% annual growth. The weighted year agrees with the
data to three decimal places. We can pass `scaled$par` straight to
`mu()` because
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
returns the coefficients in the units we started with.

![Census counts rise from about 4 to 132 million. The first fit stays
flat near 49 million. The scaled fit follows the rise but overshoots the
last census.](troubleshooting_files/figure-html/population-plot-1.png)

## Did we need both scales?

For this example we can get an independent fit from
[`glm()`](https://rdrr.io/r/stats/glm.html). Let’s compare the root mean
square difference in predictions with the mean population. Each row
counts the function and gradient evaluations for that fit alone.

``` r

ref <- fitted(glm(
  y ~ z,
  family = poisson(),
  control = glm.control(epsilon = 1e-12)
))
compare <- function(fit) {
  error <- mu(fit$par) - ref
  c(
    evaluations = fit$nf + fit$ng,
    relative_rms = rms(error) / mean(y)
  )
}
results <- rbind(
  first = compare(first),
  parscale = compare(fit(parscale = d)),
  fnscale = compare(fit(fnscale = s)),
  both = compare(scaled)
)
signif(results, 4)
#>          evaluations relative_rms
#> first              6    8.941e-01
#> parscale           6    8.941e-01
#> fnscale           40    1.596e-02
#> both              16    1.163e-08
```

`parscale` alone barely changed the predictions. With `fnscale` alone
the fit improved but spent the whole budget. Going straight from the
original fit to the retry with both scales costs 6 + 16 = 22
evaluations. The scaled fit stopped on absolute objective change. It has
the lower objective and closely reproduces the predictions from
[`glm()`](https://rdrr.io/r/stats/glm.html).

What if we just let
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) use
its defaults?

``` r

usual <- mize(
  start,
  fg,
  store_progress = TRUE
)
usual$progress$ls_nf[2]
#> [1] 14
compare(usual)
#>  evaluations relative_rms 
#> 7.200000e+01 1.509957e-08
```

The first line search alone used 14 function evaluations. Given the room
to do so, L-BFGS gets an excellent answer in the original units in 72
evaluations. If you started with that fit, there would be little reason
to retry. It too overestimates the population in 1940. To improve that
part of the fit I’d look at the model.

## What units do the tolerances use?

[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
shows the original objective in `progress$f` and returns it in `f`. The
optimizer uses `par / parscale` and `f / fnscale`. Its steps, slopes,
gradient norms and stopping tests use those units.

If you want to stop at an absolute change of `A` in the original loss,
set `abs_tol = A / fnscale` and specify `rel_tol` separately because its
default is `abs_tol`. A positive divisor cancels out of the relative
change between two given points. In this example scaling changed which
points the optimizer visited.

For a gradient check, the solver sees `d * fg$gr(scaled$par) / s` at the
returned point. If you need the original gradient, evaluate
`fg$gr(scaled$par)`. See
[`vignette("convergence", package = "mize")`](https://jlmelville.github.io/mize/dev/articles/convergence.md)
for more on stopping and the choice of which point to return.
