# Convergence

An optimization can stop for three importantly different reasons:

| Outcome | `status` | `converged` | Typical termination reasons |
|:---|:---|:---|:---|
| A tolerance was satisfied | `"converged"` | `TRUE` | `abs_tol`, `rel_tol`, `grad_tol`, `ginf_tol`, `step_tol` |
| A hard limit was exhausted | `"budget_exhausted"` | `FALSE` | `max_iter`, `max_fn`, `max_gr`, `max_fg` |
| The optimization failed | `"failed"` | `FALSE` | a non-finite callback or a failed line search |

The result contract also reserves `status = "terminated"` for other
terminal reasons.

A limit often marks the intended end of a bounded run. It leaves
convergence unestablished. Inspect `status` and `converged` for the
broad outcome and `terminate$what` and `terminate$val` for the detailed
reason. This article shows how to choose among the controls and
interpret tolerance, budget, and failure outcomes.

## Choose stopping controls

Each control answers a different question:

| Control | What it detects | Main limitation | Quantity required |
|:---|:---|:---|:---|
| `abs_tol` / `rel_tol` | Little change in the objective | Stagnation need not mean stationarity | Objective |
| `grad_tol` / `ginf_tol` | A small gradient | Stationary points include saddles and maxima; absolute thresholds depend on scaling | Gradient |
| `step_tol` | Little movement in the parameters | May reflect poor scaling or a rejected step | Parameter update |
| `max_iter` | An outer iteration limit | Iterations can contain different amounts of work | None |
| `max_fn` / `max_gr` / `max_fg` | A callback cost limit | Says nothing about convergence | None |

Out of the box,
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
checks for small absolute and relative changes in the objective and for
a small parameter update; all three tolerances use
`sqrt(.Machine$double.eps)`. Gradient-based stopping is disabled. A run
is capped at 100 outer iterations, while `max_fn`, `max_gr`, and
`max_fg` do not impose finite run-wide limits unless you set them. Those
run-wide callback limits are separate from the controls applied within
an individual line search.

For a general smooth problem, enable a gradient criterion when its scale
is meaningful, retain callback or iteration limits as safety bounds, and
treat objective-change or step tolerances as evidence of stagnation
rather than proof of stationarity.

We’ll use the two-dimensional Rosenbrock function, which has a minimum
at `c(1, 1)` where the function equals zero.

``` r

rb_fg <- list(
  fn = function(x) {
    100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2
  },
  gr = function(x) {
    c(
      -400 * x[1] * (x[2] - x[1] * x[1]) - 2 * (1 - x[1]),
      200 * (x[2] - x[1] * x[1])
    )
  }
)
rb0 <- c(-1.2, 1)
```

## Iteration limit

`max_iter` bounds the number of optimizer iterations. Disable the
tolerances when the purpose of an example is to demonstrate that limit:

``` r

res <- mize(
  rb0,
  rb_fg,
  max_iter = 10,
  abs_tol = NULL,
  rel_tol = NULL,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = NULL
)
result_summary(res)
#>             status terminate iter nf ng objective
#> 1 budget_exhausted  max_iter   10 18 18    2.5526
```

Iteration counts are method-specific: one method may perform much more
work inside an iteration than another. For comparisons, report callback
counts and elapsed time as appropriate. Equal iteration limits do not
imply equal computational effort.

## Function-change tolerances

`abs_tol` compares consecutive function values and is reached when
`abs(fn_old - fn_new) < abs_tol`.

``` r

res <- mize(
  rb0,
  rb_fg,
  abs_tol = 1e-8,
  rel_tol = NULL,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = NULL
)
result_summary(res)
#>      status terminate iter nf ng   objective
#> 1 converged   abs_tol   38 50 50 4.62269e-11
```

At a [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
call, `rel_tol` defaults to the value supplied for `abs_tol`. Set
`rel_tol = NULL` explicitly when you want the absolute criterion alone;
similarly, set `abs_tol = NULL` when isolating relative change.

Relative change is calculated as
`abs(fn_old - fn_new) / min(abs(fn_old), abs(fn_new))`. If the
denominator is zero, the relative change is zero when the values are
equal and `Inf` otherwise.

Consecutive objective values can become similar because a run has
approached a solution or because its steps have become too small. The
following one-dimensional quadratic isolates that distinction. Its
minimizer is 10, and a deliberately small constant step produces little
relative change while the parameter remains far away:

``` r

slow_minimum <- 10
slow_fg <- list(
  fn = function(x) (x - slow_minimum)^2,
  gr = function(x) 2 * (x - slow_minimum)
)

relative_result <- mize(
  0,
  slow_fg,
  method = "SD",
  line_search = "constant",
  step0 = 1e-4,
  max_iter = 5,
  abs_tol = NULL,
  rel_tol = 1e-3,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = NULL
)
```

| Reason  | Relative change | Parameter | Distance from 10 |
|:--------|----------------:|----------:|-----------------:|
| rel_tol |           4e-04 |     0.002 |            9.998 |

The relative criterion has answered its specific question: recent
objective values changed little. The distance column shows why that
observation alone does not establish that the parameter is near the
minimizer. Pair it with a stationarity criterion when that is the
conclusion the run must support.

## Gradient tolerances

`grad_tol` tests the Euclidean (2-)norm of the current gradient. If you
need the *returned* point to meet this tolerance, check its `g2n` too.
We’ll see [how rotating the axes can change which point you
get](#rotating-the-axes).

``` r

res <- mize(
  rb0,
  rb_fg,
  abs_tol = NULL,
  rel_tol = NULL,
  grad_tol = 1e-3,
  ginf_tol = NULL,
  step_tol = NULL
)
result_summary(res)
#>      status terminate iter nf ng   objective
#> 1 converged  grad_tol   37 49 49 4.54412e-10
```

A small gradient indicates approximate stationarity. It does not
distinguish a minimum from a saddle point or maximum, and an absolute
threshold depends on the scaling of both the parameters and the
objective. Gradient norms are still commonly used when comparing
optimizers; see, for example, [Nocedal and
co-workers](https://doi.org/10.1023/A:1014897230089).

`ginf_tol` instead tests the infinity norm: the largest absolute
component of the gradient. This is another common choice, particularly
for larger problems; see the [conjugate-gradient paper by Hager and
Zhang](https://doi.org/10.1137/030601880).

``` r

res <- mize(
  rb0,
  rb_fg,
  abs_tol = NULL,
  rel_tol = NULL,
  grad_tol = NULL,
  ginf_tol = 1e-3,
  step_tol = NULL
)
result_summary(res)
#>      status terminate iter nf ng   objective
#> 1 converged  ginf_tol   37 49 49 4.54412e-10
```

Checking either gradient tolerance requires a gradient at the current
position. A cached current gradient avoids an additional callback;
otherwise the check requests one. The method and line search determine
whether the value is already available.

## Step tolerance

`step_tol` detects when the Euclidean distance between consecutive
parameter vectors is small.

``` r

res <- mize(
  rb0,
  rb_fg,
  abs_tol = NULL,
  rel_tol = NULL,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = 1e-4
)
result_summary(res)
#>      status terminate iter nf ng   objective
#> 1 converged  step_tol   38 50 50 4.62269e-11
```

Some methods can reject an iteration and restart from the same
parameters with different optimizer state. `step_tol` ignores that
restart. Because the criterion uses an absolute Euclidean distance,
rescaling one parameter can also change when it triggers even when the
underlying path describes the same problem.

## Evaluation budgets

When function or gradient callbacks dominate runtime, their counts can
be a useful proxy for work. The relative costs still depend on the
problem, and methods and line searches differ in which callbacks they
need and can reuse. The limits `max_fn`, `max_gr` and `max_fg` exclude
Hessian, inverse-Hessian and Hessian-vector product calls (`nh`, `nhi`
and `nhvp`). These limits also exclude preconditioner setup (counted in
`nhi`) and applications of a returned operator. Without `fg$hvp`,
truncated Newton estimates products by taking gradient differences. Each
extra gradient evaluation uses the gradient and combined budgets.

`max_fn` caps function evaluations, `max_gr` caps gradient evaluations,
and `max_fg` caps their combined total. The following runs use the same
problem and disable every ordinary tolerance so that each budget
supplies the terminal condition:

``` r

budget_names <- c("max_fn", "max_gr", "max_fg")

run_with_budget <- function(budget) {
  arguments <- list(
    par = rb0,
    fg = rb_fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL,
    step_tol = NULL
  )
  arguments[[budget]] <- 10
  do.call(mize, arguments)
}

budget_runs <- setNames(
  lapply(budget_names, run_with_budget),
  budget_names
)
```

| Control | Reason | Function calls | Gradient calls | Total calls |
|:--------|:-------|---------------:|---------------:|------------:|
| max_fn  | max_fn |             10 |             10 |          20 |
| max_gr  | max_gr |             10 |             10 |          20 |
| max_fg  | max_fg |              5 |              5 |          10 |

The separate limits allow ten evaluations of each callback in this
example; the combined limit stops after ten callbacks in total. The
table reports the actual work because an iteration can consume different
numbers of callbacks.

Each actual callback consumes the applicable budget; reuse of a cached
value does not. Once a callback budget is exhausted, `mize` makes no
later callback covered by that cap. This is why a final objective or
requested gradient diagnostic can be absent when its value was not
already available.

## When several criteria are active

All non-`NULL` criteria are active. `terminate$what` identifies the
terminal condition reported by the optimizer; it does not imply that
every other measure was far from its threshold. Hard callback limits are
checked before a covered callback is made, so the configured cap is
respected. When the final permitted callback itself establishes
convergence or produces a non-finite result, that observed tolerance or
failure is reported. The [Convergence section of the `mize()`
reference](https://jlmelville.github.io/mize/dev/reference/mize.html#convergence)
gives the complete contract.

## Failure result

A non-finite callback produces a failure outcome. Here the objective is
finite, but the gradient callback returns `NaN`:

``` r

bad_fg <- list(
  fn = function(x) sum(x^2),
  gr = function(x) rep(NaN, length(x))
)

failure_result <- mize(c(1, 1), bad_fg)
failure_result[c("status", "message", "terminate")]
#> $status
#> [1] "failed"
#> 
#> $message
#> [1] "Failed: gr_inf encountered."
#> 
#> $terminate
#> $terminate$what
#> [1] "gr_inf"
#> 
#> $terminate$val
#> [1] Inf
```

The `gr_inf` reason identifies the non-finite gradient as the immediate
problem. Begin failure triage with `message` and `terminate`, then
inspect available progress or line-search diagnostics for the callback
and iteration that produced it.

## Checking tolerances less often

By default, `mize` checks tolerances every iteration. Function-change
tolerances need a function value at the current parameters, and gradient
tolerances need a current gradient. When the method or line search has
not already produced the needed value, checking can add a callback; when
it has, the cached value is reused.

`check_conv_every` changes the cadence of tolerance detection. For
example, this run tests the gradient criterion only every five
iterations:

``` r

res <- mize(
  rb0,
  rb_fg,
  abs_tol = NULL,
  rel_tol = NULL,
  grad_tol = 1e-3,
  ginf_tol = NULL,
  step_tol = NULL,
  check_conv_every = 5
)
result_summary(res)
#>      status terminate iter nf ng   objective
#> 1 converged  grad_tol   40 52 52 4.12327e-18
```

A larger interval can delay recognition of a satisfied tolerance and
therefore overshoot it. Callback budgets remain hard: `max_fn`,
`max_gr`, and `max_fg` are enforced when a covered callback would be
made. Non-finite callback results and line-search no-step failures are
also handled independently of the ordinary tolerance cadence.

If `verbose = TRUE` or `store_progress = TRUE`, `log_every` controls how
often the corresponding summary is emitted or stored. It defaults to
`check_conv_every` and must be an integer multiple of it; otherwise
`mize` uses `check_conv_every` for both. The final row always describes
the last iteration. With periodic checks enabled, active objective and
gradient tolerances request their observations at iteration zero. These
count against the budgets whether or not you print or store progress. A
gradient tolerance can therefore stop a run before its first step. The
zero displayed for the initial step cannot trigger a step tolerance.

## Best and last results

Stopping and point selection answer different questions. A tolerance,
limit, or failure decides when a run ends. When objective values are
available for best-result tracking, `mize` returns the observed
optimizer state with the lowest objective, even if the stopping event
occurred at a later state.

| Question | Fields | Interpretation |
|:---|:---|:---|
| Which point is the optimization result? | `par`, `f` | The returned best point and its objective |
| Which names state that choice explicitly? | `best_par`, `best_f` | Aliases for `par` and `f` |
| Which iteration supplied the result? | `best_iter` | Zero means the starting point |
| What was minimized for selection? | `best_criterion` | `"fn"` for objective, `"gr"` for gradient infinity norm, `NA` if neither was available |
| Which point ended the optimizer loop? | `last_par`, `last_f` | The final optimizer state before any best-result restoration |
| Why did the run end? | `status`, `converged`, `message`, `terminate` | The stopping event at the last state or transition |
| Where are returned gradient norms evaluated? | `g2n`, `ginfn` | At `par`, not necessarily at `last_par` |

When objective tracking is active, use `par` or `best_par` for the
lowest observed objective. Use `last_par` when you need the parameters
associated with the terminal optimizer state. If no objective value
establishes best-result tracking, `mize` may instead compare observed
infinity norms of the gradient. The first usable observation sets the
criterion, with the objective preferred when both are available. The
latest tied minimum wins. An iteration with no value for that criterion
cannot win. If no usable observations are available, the last iteration
supplies the result.

The following constructed run makes the distinction visible. Its
constant step moves from a lower objective to a stationary point with a
higher objective. The gradient tolerance stops the run at the stationary
point, but `mize` returns the lower-objective starting point.

``` r

separating_fg <- list(
  fn = function(x) -3 * x^3 + 5 * x^2 - x,
  gr = function(x) -9 * x^2 + 10 * x - 1
)

separated_result <- mize(
  0,
  separating_fg,
  method = "SD",
  line_search = "constant",
  step0 = 1,
  max_iter = 1,
  abs_tol = 0,
  rel_tol = NULL,
  grad_tol = NULL,
  ginf_tol = 0,
  step_tol = NULL,
  store_progress = TRUE
)

point_comparison <- data.frame(
  Point = c("Returned best", "Terminal"),
  Parameter = c(separated_result$best_par, separated_result$last_par),
  Objective = c(separated_result$best_f, separated_result$last_f),
  `Gradient infinity norm` = c(
    separated_result$ginfn,
    separated_result$terminate$val
  ),
  check.names = FALSE
)
knitr::kable(point_comparison, align = c("l", "r", "r", "r"))
```

| Point         | Parameter | Objective | Gradient infinity norm |
|:--------------|----------:|----------:|-----------------------:|
| Returned best |         0 |         0 |                      1 |
| Terminal      |         1 |         1 |                      0 |

Here `terminate$val = 0` is the gradient norm that satisfied `ginf_tol`
at `last_par = 1`. The returned `ginfn = 1` is evaluated at `par = 0`.
These values describe different points, so they do not conflict.

Cached function or gradient information can make the best and last
results differ even when every tolerance is disabled. A hard callback
budget can also prevent a final observation. In that case, an objective
result field can be absent, and `last_f` can be `NA` when `last_par`
differs from `par`. Check that the required field is present and
non-missing before using it programmatically.

### Why did we get the starting point back?

Suppose we take one steepest descent step and manage to find the *exact*
minimum along the search direction. Surely we can at least expect to get
that point back?

``` r

x0 <- c(1, 0.001)
quad <- list(
  fn = function(x) {
    (x[1]^2 + 100 * x[2]^2) / 2
  },
  gr = function(x) {
    c(x[1], 100 * x[2])
  }
)
```

The gradient at `x0` is `c(1, 0.1)`. If we take a step of size *t* along
the negative gradient, the objective becomes

½ \[(1 − *t*)² + 100(0.001 − 0.1*t*)²\].

Differentiating with respect to *t* gives 2*t* − 1.01, so we can do the
line search a favor and suggest `step0 = 0.505`. Let’s allow four
evaluations in total and see what happens when we switch on objective
tracking.

``` r

one_step <- function(tol) {
  mize(
    x0,
    quad,
    method = "SD",
    step0 = 0.505,
    max_iter = 1,
    max_fg = 4,
    abs_tol = tol,
    rel_tol = NULL,
    step_tol = NULL,
    ginf_tol = 1e-6
  )
}

by_gradient <- one_step(NULL)
by_objective <- one_step(0)
last <- by_gradient$last_par
identical(last, by_objective$last_par)
#> [1] TRUE

rbind(
  Gradient = by_gradient$par,
  Objective = by_objective$par,
  Last = last
)
#>            [,1]    [,2]
#> Gradient  1.000  0.0010
#> Objective 0.495 -0.0495
#> Last      0.495 -0.0495
```

Both runs got to the same place. Why did the first one give us `x0`
back? Each run used two function and two gradient evaluations. With no
budget left to evaluate the objective at the restored point,
`by_gradient` has no `f` component. Let’s compare the two points
ourselves.

``` r

values <- function(x) {
  ginfn <- max(abs(quad$gr(x)))
  c(f = quad$fn(x), ginfn = ginfn)
}
rbind(
  Start = values(x0),
  End = values(last)
)
#>              f ginfn
#> Start 0.500050  1.00
#> End   0.245025  4.95
```

We’ve more than halved the objective, but the largest absolute component
of the gradient has gone from 1 to 4.95. An exact line search makes the
new gradient perpendicular to the search direction. It can still be
quite large in another direction.

With only the gradient tolerance enabled, `mize` saw the gradient first
and stuck with it for the comparison (`by_gradient$best_criterion` is
`"gr"`). To keep the gradient as our only stopping tolerance but return
the lowest observed objective, we changed `abs_tol` from `NULL` to zero.
This requests the objective at each check, but the absolute change can
never be strictly less than zero. Those evaluations still count towards
your budget.

### Can we change the answer by rotating the axes?

In the last example we asked `mize` to check the largest absolute
component of the gradient. What if we switch to `grad_tol`? Now we’re
checking the length of the gradient, which stays the same when we rotate
the axes.

Let’s try a different quadratic, (3*x*₁² + *x*₂²) / 2, starting at
`c(1, 3)`. The gradient is `c(3, 3)`. A steepest descent step of size
0.75 takes us to `c(-1.25, 0.75)`, where the gradient is
`c(-3.75, 0.75)`. Its length has fallen from 4.24 to 3.82, just enough
to satisfy `grad_tol = 4`.

We’ll do this twice, first with the original axes and then with the axes
rotated by 45 degrees. The columns of `Q` are the new axes. We use
`crossprod(Q, x)` to express a point in the new coordinates and
`Q %*% y` to get back to the original ones.

``` r

solve_in <- function(Q) {
  H <- crossprod(Q, diag(c(3, 1)) %*% Q)
  fg <- list(
    fn = function(y) {
      sum(y * (H %*% y)) / 2
    },
    gr = function(y) drop(H %*% y)
  )
  mize(
    drop(crossprod(Q, c(1, 3))),
    fg,
    method = "SD",
    line_search = "constant",
    step0 = 0.75,
    abs_tol = NULL,
    rel_tol = NULL,
    step_tol = NULL,
    grad_tol = 4
  )
}

Q <- matrix(c(1, 1, -1, 1), 2) / sqrt(2)
original <- solve_in(diag(2))
rotated <- solve_in(Q)
back <- drop(Q %*% rotated$last_par)
all.equal(original$last_par, back)
#> [1] TRUE

gradient_lengths <- function(res) {
  c(
    Stopped = res$terminate$val,
    Returned = res$g2n
  )
}
rbind(
  Original = gradient_lengths(original),
  Rotated = gradient_lengths(rotated)
)
#>           Stopped Returned
#> Original 3.824265 4.242641
#> Rotated  3.824265 3.824265
```

Both runs stopped at the same point. But the first one returned the
starting point again! When `best_criterion` is `"gr"`, `mize` ranks the
points by the **largest absolute component** of the gradient, even when
we use its **length** to decide when to stop.

In the original coordinates the largest absolute component grew from 3
to 3.75. After rotation the entire starting gradient lies along the
first axis. Its largest absolute component is now 4.24. No component of
the new gradient can be that large because the whole vector is only 3.82
long. So this time the step wins.

If `terminate$what` is `"grad_tol"`, `last_par` gives you the point that
passed the test. Its gradient length is `terminate$val`. If you’re going
to use `par`, check `g2n` against your tolerance.

## See also

- [Getting
  started](https://jlmelville.github.io/mize/dev/articles/mize.md)
  introduces status and result fields at the first optimization call.
- [Choosing methods and
  tuning](https://jlmelville.github.io/mize/dev/articles/methods.md)
  explains method-specific work and line-search controls.
- [Stateful
  optimization](https://jlmelville.github.io/mize/dev/articles/stateful.md)
  applies these termination controls in a caller-owned loop.
