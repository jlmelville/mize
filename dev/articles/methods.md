# Choosing methods and tuning

This guide helps you decide whether a concrete problem or diagnostic
justifies changing the default optimizer. Start with [Getting
started](https://jlmelville.github.io/mize/dev/articles/mize.md) for a
first optimization, then return here to choose a direction method,
investigate a line search, or run a controlled experiment with a
specialized update.

## Start here

For a smooth objective with an analytic gradient, begin with the default
`"L-BFGS"` method and `"More-Thuente"` line search. Record the metric
that matters for your application, such as callback count, elapsed time
or objective value at a fixed budget, before comparing alternatives.

## Before changing the method

Check the problem setup and the evidence first:

- Validate the analytic gradient at representative points.
- Check parameter and objective scaling. [What to try when a fit looks
  wrong](https://jlmelville.github.io/mize/dev/articles/troubleshooting.html)
  shows how to choose `parscale` and `fnscale` for a Poisson regression
  and how they affect the stopping tests.
- Distinguish an expensive line search from a failed search by
  inspecting its diagnostic fields.
- Confirm that memory or derivative availability is the actual
  constraint.
- Decide whether the comparison concerns iterations, callbacks, elapsed
  time, best objective, or the final iterate.

These checks often identify a local tuning problem without changing the
direction method. The [Convergence
guide](https://jlmelville.github.io/mize/dev/articles/convergence.md)
explains how stopping rules and budgets affect the result being
compared.

## Change the direction method when

| Method | Consider it when | Main trade-off or diagnostic |
|----|----|----|
| `"L-BFGS"` | You need a general smooth-problem baseline | `memory` trades curvature history for storage |
| `"BFGS"` | Dense state is affordable | Inverse-Hessian storage is quadratic in the parameter count |
| `"SR1"` | You want a dense alternative to BFGS | Safeguards may fall back to BFGS or steepest descent |
| `"NEWTON"` | You can supply a Hessian, its inverse or a useful approximation | Building and factoring the matrix can be expensive. Check `direction_reason` for fallbacks. |
| `"TN"` | The problem is large and Hessian-free inner work is acceptable | Supply `fg$hvp` or allow extra gradients for difference estimates |
| `"CG"` | Low storage matters and you can tune a nonlinear-CG configuration | Update choice, scaling, and line-search behavior all matter |
| `"SD"` | You need a baseline or know a suitable learning rate | Progress depends strongly on the step-size strategy |
| `"NAG"` or `"Momentum"` | Momentum behavior is the subject of the experiment | Define a schedule and compare nonmonotone trajectories explicitly |
| `"DBD"` | You want a per-coordinate adaptive learning-rate experiment | Its update controls both direction scaling and step size |

For nonlinear least squares you may already have all the derivatives you
need for `"NEWTON"`. [Gauss-Newton for nonlinear least
squares](https://jlmelville.github.io/mize/dev/articles/gauss-newton.html)
shows how to use the derivatives of the residuals to approximate the
Hessian.

The experimental `"PHESS"` method requires a positive-definite Hessian
from `fg$hs` at the starting point. It reuses the Cholesky factorization
on later steps. For background on the direction methods, see [Nocedal
and Wright](https://doi.org/10.1007/978-0-387-40065-5).

### How much should L-BFGS remember?

By default L-BFGS keeps up to five pairs of vectors. Each pair records a
change in the parameters and the corresponding change in the gradient.
If function or gradient evaluations are expensive, or it takes a lot of
iterations to get the gradient as small as you want, try `memory = 20`.

With a full history that’s four times as many vectors to store and use
each time you calculate a direction. If you have a lot of parameters and
a cheap gradient, five pairs can be faster even if you need more
evaluations. Compare the two fits from the same starting point with the
same stopping rules. Check the loss and gradient at the returned `par`
before comparing elapsed times.

### Hessian-vector products for truncated Newton

Suppose the objective is the sum of the squares of the parameters plus
the square of their sum. Every pair of parameters interacts, so the
Hessian is dense. Multiplying it by a vector takes just one sum and a
few vector operations.

``` r

quadratic <- list(
  fn = function(x) sum(x^2) + sum(x)^2,
  gr = function(x) 2 * (x + sum(x)),
  hvp = function(x, v) 2 * (v + sum(v))
)
start <- c(1, -2, 3)
direct <- mize(start, quadratic, method = "TN")
estimated <- mize(start, quadratic[c("fn", "gr")], method = "TN")
rbind(
  supplied = unlist(direct[c("nf", "ng", "nhvp")]),
  estimated = unlist(estimated[c("nf", "ng", "nhvp")])
)
#>           nf ng nhvp
#> supplied   6  6    8
#> estimated  6 14    0
```

In general the product depends on both `x` and `v`. At a single `x`, TN
can take up to 40 inner conjugate gradient iterations. With
`tn_init = "previous"`, it can also request a product to initialize the
solve. Count the cost of those products (`nhvp`) when comparing with the
extra gradient evaluations (`ng`) in the second run. `nh` counts Hessian
calls. `nhi` counts inverse-Hessian calls and custom preconditioner
setups. Internal quasi-Newton updates leave those counts unchanged. See
the [`mize()` result
reference](https://jlmelville.github.io/mize/dev/reference/mize.html#value)
for the counting contract and the [Convergence
guide](https://jlmelville.github.io/mize/dev/articles/convergence.html#evaluation-budgets)
for its relationship to callback budgets.

### Preconditioning CG and TN

When coordinates differ in scale, try a function that returns one
positive multiplier per coordinate, such as the reciprocal of the
corresponding Hessian diagonal. Pass it as `preconditioner` to CG or TN.
If you don’t have a curvature estimate, `preconditioner = "L-BFGS"` uses
information from previous steps.

[Preconditioning CG and truncated
Newton](https://jlmelville.github.io/mize/dev/articles/preconditioning.md)
shows how to calculate the multipliers for logistic regression and how
to handle interactions between variables without forming a dense matrix.

### Which controls apply?

| Method | Controls and defaults |
|----|----|
| L-BFGS | `memory = 5` pairs and `scale_hess = TRUE` |
| BFGS, SR1 | `scale_hess = TRUE` for the first curvature update |
| CG | `cg_update = "PR+"` and `preconditioner = NULL` |
| TN | `tn_init = 0`, `tn_exit = "curvature"` and `preconditioner = NULL` |
| NEWTON, PHESS | Supply curvature through `fg`. PHESS requires `hs` |
| SD, Momentum, NAG, DBD | `norm_direction = FALSE` |
| Momentum, NAG | Default `mom_schedule` is 0.9 for Momentum and `"nsconvex"` for NAG |
| DBD | `step0 = "rasmussen"`, `step_up = 1.1`, `step_down = 0.5`, `dbd_weight = 0.1` |

CG and TN use `memory` when `preconditioner = "L-BFGS"`. You can add
momentum with `mom_schedule` unless you use BB steps, a nonmonotone
Armijo window or AdGD. DBD uses its own step controls. See the [function
reference](https://jlmelville.github.io/mize/dev/reference/mize.md) for
the complete argument list.

## Tune the line search when

With `store_progress = TRUE`, inspect `res$progress`. In a stateful
loop,
[`mize_step_summary()`](https://jlmelville.github.io/mize/dev/reference/mize_step_summary.md)
returns the same diagnostics.

| Symptom | First evidence to inspect | Possible next action |
|----|----|----|
| Many evaluations inside each search | `ls_nf`, `ls_ng`, `alpha_init` and `alpha` | Check scaling, [initial step estimates](#initial-step-estimates) and `c2` |
| Repeated searches find no usable step | Gradient accuracy, `ls_outcome`, and `direction_reason` | Correct the gradient or scaling; then reconsider method/search compatibility |
| Quasi-Newton steps are repeatedly shortened | Accepted `alpha`, local model quality, and parameter scaling | Compare `try_newton_step` policies or rescale the problem |
| A stable learning rate is already known | Whether a search supplies useful adaptation | Use a constant step in a controlled run |
| Callback cost must be capped per search | `ls_nf`, `ls_ng`, and the global callback totals | Set local search budgets while retaining global hard budgets |

For CG, compare the default `"More-Thuente"` with
`line_search = "Hager-Zhang"`, keeping `cg_update` fixed. Hager-Zhang
uses different initial step estimates and can accept a steeper uphill
slope or a small increase in the objective.

| Choice | What it accepts | Useful starting context |
|----|----|----|
| `"More-Thuente"` | Strong Wolfe conditions by default | Default for direction methods, including quasi-Newton and CG |
| `"Rasmussen"` or `"Schmidt"` | Strong Wolfe conditions by default | Alternative Wolfe implementations for comparison or troubleshooting |
| `"Hager-Zhang"` | Standard curvature plus approximate Armijo by default | CG-oriented Wolfe search with Hager-Zhang initializers |
| `"Backtracking"` | Armijo sufficient decrease | Simpler search when a curvature condition is unnecessary |
| `"Bold Driver"` | Any finite objective decrease | Heuristic adaptation from the preceding accepted step |
| `"AdGD"` | No search. Supply a positive numeric `step0`, then adapt to gradient changes | Unnormalized SD without momentum when objective trials are expensive |
| `"Constant"` | No search; always uses numeric `step0` | Known learning rate or a controlled experiment |

`strong_curvature` and `approx_armijo` override the default Wolfe
conditions in the table. Like `c2`, they apply only to Wolfe searches.
`c1` also applies to Armijo backtracking. Bold driver, AdGD and constant
steps ignore those controls, and `ls_max_alpha` and `ls_safe_cubic` are
More-Thuente-specific. The default `c2` is 0.9 for NEWTON, PHESS, BFGS,
L-BFGS and TN, and 0.1 for other methods, including SR1. If SR1 spends
many evaluations in the line search, try `c2 = 0.9`. This relaxes the
curvature test. Compare the stopping reason and the gradient at the
returned point as well as the evaluation counts.

### Hager-Zhang options

Option values are case insensitive. `"HZ"` and `"hz"` are equivalent.

| Option | What it selects |
|----|----|
| `cg_update = "HZ"` | The [2005 CG update](https://doi.org/10.1137/030601880). `"HZ+"` adds the lower bound in equation (1.6). |
| `cg_update = "HZ2013"` | The [2013 full-space update](https://doi.org/10.1137/120898097) for unpreconditioned CG |
| `line_search = "HZ"` | The [2005 line search](https://doi.org/10.1137/030601880), with both estimates below by default |
| `step0 = "HZ"` | First search estimate from [Algorithm 851 (2006), step I0](https://doi.org/10.1145/1132973.1132979) |
| `step_next_init = "HZ"` | Quadratic estimate and fallback for later searches from [Algorithm 851 (2006), steps I1 and I2](https://doi.org/10.1145/1132973.1132979) |

### Wolfe conditions and `c2`

For a direction p, define the line function \phi(\alpha) = f(x + \alpha
p) and assume the initial slope \phi'(0) = g(x)^T p is negative. Wolfe
searches require sufficient decrease and a curvature condition. Under
the strong curvature condition,

\|\phi'(\alpha)\| \leq c_2 \|\phi'(0)\|.

A smaller `c2` makes the right-hand side smaller and the condition
stricter; a larger `c2` makes it looser. The same relationship holds for
the standard curvature condition because the initial slope is negative.
`c2` must lie strictly between `c1` and 1.

The CG default is `c2 = 0.1`. The next comparison changes only `c2`,
holding the start, direction update, line search, initializer, and
four-iteration budget fixed. Proposed and selected step lengths show how
the search responded; local work reports function and gradient callbacks
owned by that outer search.

``` r

c2_runs <- lapply(c(`0.1` = 0.1, `0.5` = 0.5), function(c2_value) {
  mize(
    rb0,
    rb_fg,
    method = "CG",
    cg_update = "HZ+",
    line_search = "More-Thuente",
    c2 = c2_value,
    step_next_init = "HZ",
    max_iter = 4,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL,
    step_tol = NULL,
    store_progress = TRUE
  )
})

c2_diagnostics <- do.call(
  rbind,
  lapply(seq_along(c2_runs), function(i) {
    progress <- c2_runs[[i]]$progress
    progress <- progress[!is.na(progress$ls_reason), , drop = FALSE]
    data.frame(
      `c2` = names(c2_runs)[i],
      Iteration = seq_len(nrow(progress)),
      `Proposed alpha` = progress$alpha_init,
      `Selected alpha` = progress$alpha,
      `Reason / outcome` = paste(
        progress$ls_reason,
        progress$ls_outcome,
        sep = " / "
      ),
      `Local work (fn / gr)` = paste(
        progress$ls_nf,
        progress$ls_ng,
        sep = " / "
      ),
      check.names = FALSE
    )
  })
)
rownames(c2_diagnostics) <- NULL
c2_display <- c2_diagnostics
c2_display[["Proposed alpha"]] <- formatC(
  c2_display[["Proposed alpha"]],
  format = "g",
  digits = 4
)
c2_display[["Selected alpha"]] <- formatC(
  c2_display[["Selected alpha"]],
  format = "g",
  digits = 4
)
knitr::kable(c2_display)
```

| c2 | Iteration | Proposed alpha | Selected alpha | Reason / outcome | Local work (fn / gr) |
|:---|---:|:---|:---|:---|:---|
| 0.1 | 1 | 1.844e-05 | 0.0007904 | wolfe / wolfe | 4 / 4 |
| 0.1 | 2 | 0.002405 | 0.002405 | wolfe / wolfe | 2 / 1 |
| 0.1 | 3 | 1.857 | 0.09192 | wolfe / wolfe | 6 / 5 |
| 0.1 | 4 | 0.1838 | 0.001197 | wolfe / wolfe | 6 / 5 |
| 0.5 | 1 | 1.844e-05 | 0.0003873 | wolfe / wolfe | 3 / 3 |
| 0.5 | 2 | 0.0003956 | 0.0003956 | wolfe / wolfe | 2 / 1 |
| 0.5 | 3 | 0.000479 | 0.000479 | wolfe / wolfe | 2 / 1 |
| 0.5 | 4 | 0.148 | 0.494 | wolfe / wolfe | 5 / 4 |

For this run, changing the curvature tolerance changes accepted step
lengths and callback work. `ls_reason` records why a search stopped,
while `ls_outcome` classifies the point it selected; the two fields
answer different diagnostic questions. The callback counts exclude the
cached starting point and belong only to the current outer line search.

### Can a line search accept a local maximum?

If we make `c2` small enough, shouldn’t we end up very close to a
minimum along the search direction? There’s the slight problem that the
slope at a maximum is also zero. But surely the sufficient decrease
condition will save us?

Let’s take two L-BFGS steps on the Wood function, starting at
`c(-3, -1, -3, -1)`. We’ll use the Hager-Zhang search but ask for strong
curvature with `c2 = 0.1` and the usual Armijo condition.

Wood function and how to reproduce the second search

``` r

library(mize)

wood <- list(
  fn = function(x) {
    a <- x[2] - x[1]^2
    b <- x[4] - x[3]^2
    valleys <- 100 * a^2 + (1 - x[1])^2 + 90 * b^2 + (1 - x[3])^2
    valleys + 10 * (x[2] + x[4] - 2)^2 + (x[2] - x[4])^2 / 10
  },
  gr = function(x) {
    a <- x[2] - x[1]^2
    b <- x[4] - x[3]^2
    s <- 20 * (x[2] + x[4] - 2)
    d <- (x[2] - x[4]) / 5
    c(
      2 * (x[1] - 1) - 400 * x[1] * a,
      200 * a + s + d,
      2 * (x[3] - 1) - 360 * x[3] * b,
      180 * b + s - d
    )
  }
)

wood_run <- function(init = NULL, n = 2) {
  mize(
    c(-3, -1, -3, -1),
    wood,
    method = "L-BFGS",
    line_search = "Hager-Zhang",
    strong_curvature = TRUE,
    approx_armijo = FALSE,
    c2 = 0.1,
    try_newton_step = FALSE,
    step_next_init = init,
    max_iter = n,
    store_progress = TRUE
  )
}
```

We can recover the second search direction p by dividing the step we
took by the value of \alpha the search accepted.

``` r

x <- wood_run(n = 1)$last_par
two <- wood_run()
search2 <- tail(two$progress, 1)
p <- (two$last_par - x) / search2$alpha
phi <- function(alpha) wood$fn(x + alpha * p)
slope <- function(alpha) sum(wood$gr(x + alpha * p) * p)
```

At the start of the second search the function value is 187.75. Let’s
zoom in on the interesting part of the line.

![Wood objective along the second search direction. The first trial is
on the initial descent. The search jumps over two minima and a peak to
accept a step just past the second
minimum.](methods_files/figure-html/wood-trials-1.png)

The slope at the first trial was still too negative. Multiplying the
proposed step length by five took us past *both* minima. What if we
offered the search the local maximum between them as its first trial
instead? We can find it by looking for a zero of the slope between 12
and 18, then supply it via `step_next_init`.

``` r

peak <- uniroot(slope, c(12, 18))$root
result <- wood_run(init = peak)
at_peak <- tail(result$progress, 1)
peak
#> [1] 14.87034
at_peak[c("alpha", "f", "ls_outcome")]
#>      alpha        f ls_outcome
#> 2 14.87034 45.76148      wolfe
```

The search accepted the maximum straight away. It would also have
accepted either minimum. The Armijo bound depends on where we *started*
the search. At the peak it allows a function value as high as 187.68, so
even the top of that little hill qualifies. Tightening `c2` can rule out
a step on the side of the hill, but it can’t rule out the top.

### When the objective stops changing

Suppose a nonnegative objective has rounded to zero, but the gradient is
still larger than you want. Check `res$terminate$what` first. If
`abs_tol` or `rel_tol` stopped the run, changing the line search alone
may make no difference. To test just the largest absolute gradient
component, set `ginf_tol` to your target and set `abs_tol`, `rel_tol`,
`grad_tol` and `step_tol` to `NULL`.

What if you get `line_search_failed` with More-Thuente? Its usual Armijo
test can ask for a decrease that would take the objective below zero. If
you can, rewrite the objective to preserve small differences. Otherwise,
with a reliable gradient, try the same run with `approx_armijo = TRUE`.
This lets the search use the slopes to accept a step even when the
objective values tie. It can also allow a small increase. Compare both
`res$last_f` and the gradient at `res$last_par` between runs.

### Initial step estimates

`step0` sets the initial estimate for the first search. `step_next_init`
sets it for later searches. The defaults are `"rasmussen"` and
`"quadratic"` for More-Thuente, Rasmussen, Schmidt and Armijo
backtracking. Hager-Zhang defaults to `"HZ"` for both. To compare
estimates, keep `line_search` fixed.

What happens if a step moves the parameters but the objective values are
exactly equal? A quadratic estimate based on the observed decrease would
start the next search at machine epsilon. When both `abs_tol` and
`rel_tol` are `NULL`, L-BFGS with More-Thuente tries 1 instead after a
positive step ends in a tie. The usual step limits and Wolfe tests still
apply. After a decrease, the next estimate is quadratic again.

For example, adding a large constant to x^2/2 hides the decrease from x
= 1 to x = 0.5. The gradient still tells us which way to move.

``` r

tied <- mize(
  1,
  list(
    fn = function(x) 2^53 + x^2 / 2,
    gr = identity
  ),
  step0 = 0.5,
  abs_tol = NULL,
  rel_tol = NULL,
  ginf_tol = 1e-6,
  store_progress = TRUE
)
tied$progress[c("alpha_init", "alpha")]
#>   alpha_init alpha
#> 0         NA   0.0
#> 1        0.5   0.5
#> 2        1.0   1.0
tied$par
#> [1] 0
```

Here the full step takes us to the minimum. Rounding can also hide an
increase, so remove large constants from the objective when you can. An
explicit `step_next_init` takes precedence. Choose `"quadratic"` to keep
the quadratic estimate even after a tie, or `1` to try a full step on
every later search.

With `store_progress = TRUE`, compare the initial and accepted
multipliers (`alpha_init` and `alpha`) in `res$progress`. `step` gives
the distance moved in scaled parameter units. `ls_nf` and `ls_ng` count
function and gradient evaluations per search.

| Observation | Setting to try |
|----|----|
| The first search repeatedly lengthens a tiny step | Check scaling first. Along the negative gradient, `step0 = "scipy"` proposes a move of one unit before any `try_newton_step` adjustment. |
| L-BFGS or TN often increases `alpha` to about 1 | `step_next_init = 1` tries the full step first. The search can still shorten it. |
| CG takes several trials to recover a similar `alpha` each time | With a Wolfe search and directions of similar lengths, try `step_next_init = "previous"`. |
| The length of the direction varies widely | `"quadratic"` uses the last actual decrease and `"slope ratio"` the predicted decrease. Both adjust for the new initial slope. |
| A gradient costs much more than a function value | With More-Thuente, `step_next_init = "HZ"` can save gradient evaluations while retaining the strong Wolfe conditions. |

Compare the final objective, gradient and stopping reason as well as the
evaluation counts. If `fg` computes both values together, check how much
work a function-only call saves.

Exact initial-step formulas

On the first outer iteration, the named `step0` choices use the starting
gradient g and direction p. Write the directional derivative as \phi'(0)
= g^T p.

- `"rasmussen"`: 1 / (1 - \phi'(0)). For steepest descent, this becomes
  1 / (1 + \lVert g \rVert_2^2).
- `"scipy"`: -\lVert g \rVert_2 / \phi'(0). For steepest descent, where
  p = -g, this reduces to 1 / \lVert g \rVert_2.
- `"schmidt"`: 1 / \lVert g \rVert_1; there is no added 1 in the
  denominator.
- `"HZ"`: Hager-Zhang scaling based first on the relative infinity norms
  of the parameters and gradient, then on the objective and squared
  gradient norm, with a safeguarded fallback.

A positive finite number for `step0` or `step_next_init` bypasses the
named estimates. With `"previous"`, if the search shortened a trial from
1 to 0.25, the next search starts at 0.25. Doubling the length of the
direction doubles the distance moved at that multiplier.

What if a full step would now take you straight to the minimum? For
Newton’s method on f(x) = x^2/2, a multiplier of 0.25 takes you a
quarter of the way there. The magnitude of the slope drops by 25%, well
above the 10% needed to pass the curvature test with `c2 = 0.9`. With
`"previous"`, the search can keep accepting 0.25 at every iteration.
With `step_next_init = 1`, the next search tries the full Newton step
first.

Avoid `"previous"` with Armijo backtracking. Once the search has
shortened a step, it has no way to increase the multiplier on subsequent
iterations until the step history is reset.

If the previous search returned a zero step, the named rules use `step0`
again. This matters for momentum methods, which can move the parameters
even when the gradient search fails. After a momentum restart, both
`"previous"` and `"quadratic"` reuse `step0`. Rolling back the move
leaves neither an accepted multiplier nor a change in the objective.

With unnormalized SD and no momentum, backtracking also accepts `"BB1"`,
`"BB2"`, or `"BB-alt"`. These estimate a step from the last change in
gradient. To allow uphill steps, try `step_next_init = "BB-alt"` with
`nonmonotone_window = 10`. The default quadratic initializer relies on a
decrease and falls back to `step0` after an uphill step. See [Spectral
steps](https://jlmelville.github.io/mize/dev/articles/spectral.md) for a
comparison with ordinary Armijo and with `"AdGD"`, which skips the
search altogether.

After a nonzero step, `step_next_init = "HZ"` can use one function
evaluation to fit a quadratic. Both the search and overall budgets must
allow for the probe and a subsequent trial. Otherwise the estimate is an
enlarged, safeguarded multiple of the previous step. `ls_nf` includes
the probe.

`try_newton_step` multiplies a named first-step estimate or a later
`"quadratic"` estimate by 1.01 and caps it at 1. It defaults to `TRUE`
for `"NEWTON"`, `"PHESS"`, `"BFGS"`, `"SR1"`, `"L-BFGS"` and `"TN"`, and
`FALSE` otherwise.

### Backtracking, constant, and bold-driver steps

Armijo backtracking repeatedly reduces the candidate until it provides
the decrease controlled by `c1`. With `step_down = NULL`, the
implementation uses cubic interpolation and evaluates function and
gradient at candidate points. A numeric `step_down` instead multiplies
the candidate by that factor and uses function-only candidate
evaluations.

``` r

backtracking_res <- mize(
  rb0,
  rb_fg,
  method = "SD",
  line_search = "Backtracking",
  step0 = 1,
  step_down = 0.5,
  max_iter = 10
)

constant_res <- mize(
  rb0,
  rb_fg,
  method = "SD",
  line_search = "Constant",
  norm_direction = TRUE,
  step0 = 0.01,
  max_iter = 10
)

bold_res <- mize(
  rb0,
  rb_fg,
  method = "SD",
  line_search = "Bold Driver",
  step_down = 0.5,
  step_up = 1.1,
  max_iter = 10
)
```

The constant strategy requires a numeric `step0` and performs no search.
With steepest descent, `norm_direction = TRUE` makes `step0` the
parameter-update length directly.

Bold driver accepts the first tested point with a lower objective,
reduces failed proposals by `step_down`, and initializes the next
iteration by multiplying the last accepted step by `step_up`. The first
proposal is `step0`, which defaults to 1. Bold Driver ignores `c1`,
`c2`, and `step_up_fun`. `ls_max_fn` is its local callback limit. In
stored progress and
[`mize_step_summary()`](https://jlmelville.github.io/mize/dev/reference/mize_step_summary.md),
`alpha` is the step length selected for the completed gradient step. The
outcome is `objective_decrease` when a point is accepted, or `no_step`
with `alpha = 0` when no movement is selected. A zero Bold Driver
sub-step does not cancel a nonzero update from a later momentum stage;
it becomes a line-search failure only when the complete optimizer step
is also zero.

For Wolfe and backtracking searches, `ls_max_fn`, `ls_max_gr`, and
`ls_max_fg` limit callbacks within one outer line search. The optimizer
budgets `max_fn`, `max_gr`, and `max_fg` remain hard limits for the
entire run. See the [line-search
reference](https://jlmelville.github.io/mize/dev/reference/mize.html#line-search)
for specialized safeguards and defaults.

## Momentum and adaptive learning-rate methods

The trajectory comparisons below use a fixed outer-iteration budget.
`abs_tol = 0` asks the high-level loop to observe the objective at every
iteration so the tables and plots describe the accepted trajectory; the
other ordinary tolerances are disabled. They illustrate one problem and
do not establish convergence or a generally superior configuration.
Comparison tables report both best and last objectives because momentum
trajectories may be nonmonotone.

### Nesterov Accelerated Gradient (`"NAG"`)

NAG takes a steepest-descent step and then applies a momentum update.
Its current objective can increase on an iteration, so inspect the full
trajectory and the returned best result.

`nest_q` controls the `"nsconvex"` NAG schedule. It ranges from `0`, the
non-strongly-convex limit and largest momentum, to `1`, zero momentum.
The default is `0`. With `nest_q = 1` and `nest_convex_approx = FALSE`,
callback counts match `method = "SD"` and progress data have no `mu`
column.

``` r

nag_runs <- list(
  `q = 0` = run_bounded("NAG", nest_q = 0),
  `q = 0.001` = run_bounded("NAG", nest_q = 0.001)
)
assert_bounded_runs(nag_runs)
knitr::kable(summarize_runs(nag_runs), digits = 6)
```

| Run | Best objective | Last objective | Function callbacks | Gradient callbacks | Status | Termination |
|:---|---:|---:|---:|---:|:---|:---|
| q = 0 | 1.054056 | 6.056640 | 994 | 993 | budget_exhausted | max_iter |
| q = 0.001 | 1.147505 | 2.765938 | 835 | 834 | budget_exhausted | max_iter |

``` r

plot_current_objective(nag_runs)
```

![Log-scale line plot of objective against function callbacks. Both NAG
paths rise and fall sharply; q = 0 has larger peaks, while q = 0.001
ends at a lower
objective.](methods_files/figure-html/nag-q-comparison-1.png)

Current objective against cumulative function callbacks for two NAG
schedules. Both runs use the same start and fixed 100-iteration budget.

The objective paths are nonmonotone, so the final value does not
summarize every iterate a run visited. Choose either the best or last
objective before the comparison and use that metric consistently.

The theoretical step-size and momentum guarantees require assumptions
and problem constants that this Rosenbrock example does not supply. For
derivations and historical context, see the [Nesterov background
note](https://jlmelville.github.io/mize/articles/nesterov.html).

### Momentum schedules and update order

With `method = "Momentum"`, `mom_schedule` defines the momentum
fraction:

| Value | Schedule |
|----|----|
| A finite number such as `0.9` | Constant momentum |
| `"switch"` | Change from finite `mom_init` to finite `mom_final` at `mom_switch_iter` |
| `"ramp"` | Increase linearly from finite `mom_init` to finite `mom_final` |
| `"nsconvex"` | Use the NAG schedule, controlled by the `nest_*` arguments |
| A function | Compute a finite numeric scalar from the iteration, optionally also `max_iter` |

Numeric schedule values and function results are clamped to the interval
`[0, 1]`. The `"switch"` and `"ramp"` schedules require both `mom_init`
and `mom_final`.

A deterministic custom schedule is easiest to inspect independently of
an optimizer trajectory:

``` r

cosine_schedule <- function(iter, max_iter) {
  phase <- min(iter / max_iter, 1)
  0.4 + 0.2 * (1 - cos(pi * phase))
}

schedule_values <- data.frame(
  Iteration = c(1, 5, 10),
  Momentum = vapply(
    c(1, 5, 10),
    cosine_schedule,
    numeric(1),
    max_iter = 10
  )
)
knitr::kable(schedule_values, digits = 3)
```

| Iteration | Momentum |
|----------:|---------:|
|         1 |     0.41 |
|         5 |     0.60 |
|        10 |     0.80 |

The values show the intended smooth increase over the ten-iteration
schedule. `mize` clamps custom schedules to the supported momentum
range. Prefer a built-in schedule when it already expresses the intended
experiment.

All three momentum types evaluate the gradient at the current `par`.
Write `s` for the gradient step and `mu` for the momentum coefficient.
Classical momentum adds `s` and `mu` times the previous complete
displacement to `par`.

With `mom_type = "nesterov"` or `method = "NAG"`, first form
`y = par + s`. The next `par` is the extrapolated point
`y + mu * (y - y_old)`. On the first step, `y_old` is the starting
point. Setting `mom_linear_weight = TRUE` replaces `s` with
`(1 - mu) * s` in all three methods. Each saved `y` uses the coefficient
in effect when it was formed.

Unified momentum adds `mom_lambda * mu * (s - s_old)` to the classical
update. The difference uses the actual step lengths chosen by the two
line searches. Try `method = "Momentum", mom_lambda = 0.5` for half the
Nesterov correction. Set the weight to 0 for classical momentum or 1 for
Nesterov momentum. Keep `mom_schedule` fixed when comparing weights. For
the NAG schedule, use `mom_schedule = "nsconvex"`.

The next comparison holds the schedule, start, objective, and budget
fixed at the two endpoints.

``` r

momentum_runs <- list(
  Classical = run_bounded("Momentum", mom_schedule = 0.9),
  Nesterov = run_bounded(
    "Momentum",
    mom_schedule = 0.9,
    mom_type = "nesterov"
  )
)
assert_bounded_runs(momentum_runs)
knitr::kable(summarize_runs(momentum_runs), digits = 6)
```

| Run | Best objective | Last objective | Function callbacks | Gradient callbacks | Status | Termination |
|:---|---:|---:|---:|---:|:---|:---|
| Classical | 3.423736 | 20.331401 | 1272 | 1271 | budget_exhausted | max_iter |
| Nesterov | 0.353595 | 0.584473 | 1088 | 1087 | budget_exhausted | max_iter |

``` r

plot_current_objective(momentum_runs)
```

![Log-scale line plot of objective against function callbacks. Classical
momentum oscillates at much higher objective values than Nesterov
momentum, which ends below
one.](methods_files/figure-html/momentum-type-comparison-1.png)

Current objective for classical and Nesterov-style momentum under one
fixed schedule and 100-iteration budget.

The table and trajectories show how update order changes this bounded
run. Treat both orders as choices to test on the problem at hand. With
`mom_schedule = "nsconvex"`, `nest_convex_approx = TRUE` selects
Sutskever’s approximation for the `nest_q = 0` case and causes `nest_q`
to be ignored.

### Delta-Bar-Delta learning rates

`method = "DBD"` changes a per-coordinate learning rate according to
agreement in sign between the current gradient and a weighted history.
Because DBD chooses both direction scaling and step size, it ignores
`line_search`.

The main controls are:

- `step0`, the initial per-coordinate learning rate;
- `step_down`, the multiplicative decrease when signs disagree;
- `step_up`, the increase when signs agree;
- `step_up_fun`, either `"*"` for a proportional increase or `"+"` for
  an additive increase; and
- `dbd_weight`, the gradient-history weight when no momentum schedule is
  used.

`step0` must be a positive finite numeric scalar or one of the named
first-step initializers described above. Named estimates are safeguarded
before DBD uses them, and the `"HZ"` estimate uses the current parameter
scale.

The following configuration uses the additive update associated with the
t-SNE-style variant. It demonstrates control semantics; adopting it for
a smooth optimization problem requires problem-specific evidence.

``` r

dbd_res <- mize(
  rb0,
  rb_fg,
  method = "DBD",
  step0 = "rasmussen",
  step_down = 0.8,
  step_up = 0.2,
  step_up_fun = "+",
  dbd_weight = 0.5,
  max_iter = 10
)
```

If a momentum schedule is supplied with DBD, `dbd_weight` is ignored and
the previous complete update supplies the history for all three types.
DBD’s step calculation is gradient-based, although function-based
convergence criteria and best-result reporting may still request
objective evaluations. Budget explicitly for the observations selected
by the convergence controls.

### Adaptive restart

[O’Donoghue and Candes](https://arxiv.org/abs/1204.3982) proposed
restarting accelerated schemes when momentum appears unhelpful. A
restart discards the stored momentum update and resets
iteration-dependent momentum schedules. In `mize`, it can be applied to
any optimizer configuration that uses momentum.

| `restart` | Trigger                                                   |
|-----------|-----------------------------------------------------------|
| `"fn"`    | The objective does not decrease on consecutive iterations |
| `"gr"`    | The proposed update is not a descent direction            |
| `"speed"` | The update vector does not grow in Euclidean norm         |

For all three types, gradient restart compares the proposed complete
displacement with the gradient at the starting `par`. A zero or positive
inner product triggers a restart. The optimizer discards the proposal
and resets the schedule. `restart_wait` defaults to 10 iterations before
another restart is allowed.

The comparison below uses classical momentum and varies only restart
type and waiting period. The no-restart result is reused from the
preceding comparison.

``` r

restart_runs <- list(
  None = momentum_runs[["Classical"]],
  `fn, wait = 10` = run_bounded(
    "Momentum",
    mom_schedule = 0.9,
    restart = "fn",
    restart_wait = 10
  ),
  `gr, wait = 10` = run_bounded(
    "Momentum",
    mom_schedule = 0.9,
    restart = "gr",
    restart_wait = 10
  ),
  `fn, wait = 1` = run_bounded(
    "Momentum",
    mom_schedule = 0.9,
    restart = "fn",
    restart_wait = 1
  ),
  `gr, wait = 1` = run_bounded(
    "Momentum",
    mom_schedule = 0.9,
    restart = "gr",
    restart_wait = 1
  )
)
assert_bounded_runs(restart_runs)
knitr::kable(summarize_runs(restart_runs), digits = 6)
```

| Run | Best objective | Last objective | Function callbacks | Gradient callbacks | Status | Termination |
|:---|---:|---:|---:|---:|:---|:---|
| None | 3.423736 | 20.331401 | 1272 | 1271 | budget_exhausted | max_iter |
| fn, wait = 10 | 0.002472 | 0.002472 | 302 | 299 | budget_exhausted | max_iter |
| gr, wait = 10 | 0.019920 | 110.588600 | 1057 | 1056 | budget_exhausted | max_iter |
| fn, wait = 1 | 0.002472 | 0.002472 | 302 | 299 | budget_exhausted | max_iter |
| gr, wait = 1 | 0.000000 | 0.000000 | 408 | 407 | budget_exhausted | max_iter |

``` r

plot_current_objective(restart_runs)
```

![Log-scale objective against function callbacks. The two function
restart curves overlap. Gradient restart with a one-iteration wait ends
lowest. With a ten-iteration wait it oscillates and uses more callbacks
than either function restart
run.](methods_files/figure-html/adaptive-restart-comparison-1.png)

Current objective for classical momentum with no restart and four
adaptive-restart configurations under the same 100-iteration budget.

The table places trajectory summaries beside callback demand.
Function-based validation may add an objective callback when the value
is not cached; gradient validation has the same relationship to
available gradients. Compare both callback columns and tune restart
policy under the budget and metric that matter for the application.

## See also

- [Getting
  started](https://jlmelville.github.io/mize/dev/articles/mize.md)
  provides the shortest route to a first result.
- [Convergence](https://jlmelville.github.io/mize/dev/articles/convergence.md)
  explains the status and termination fields used in every bounded
  comparison.
- [Nesterov accelerated gradient and
  momentum](https://jlmelville.github.io/mize/articles/nesterov.html)
  develops the schedule derivations and historical background.
- [Quasi-hyperbolic
  momentum](https://jlmelville.github.io/mize/articles/qhm.html) covers
  another momentum formulation.
