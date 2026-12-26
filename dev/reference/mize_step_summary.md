# Mize Step Summary

Produces a result summary for an optimization iteration. Information
such as function value, gradient norm and step size may be returned.

## Usage

``` r
mize_step_summary(opt, par, fg, par_old = NULL, calc_fn = NULL, calc_gr = NULL)
```

## Arguments

- opt:

  Initialized optimizer, including one returned by
  [`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md).

- par:

  Current parameter vector corresponding to `opt`. Use the initial
  parameters before the first step and the returned parameters
  afterwards.

- fg:

  Function and gradient list. See the documentation of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- par_old:

  (Optional). Vector of parameters at the end of the previous iteration.
  Supply this to measure the step for `step_tol`. Without it, the
  displacement is omitted unless
  [`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md)
  recorded it to classify a line search that selected no step.

- calc_fn:

  (Optional). If `TRUE`, force calculation of function if not already
  cached in `opt`, even if it would not be needed for convergence
  checking.

- calc_gr:

  (Optional). Set to `TRUE` to return the gradient and both norms,
  evaluating the gradient if needed. The default `NULL` lets the
  gradient tolerances determine whether to evaluate it. `FALSE` prevents
  a new gradient evaluation.

## Value

A list containing the available items below. Items whose owning method
or calculation did not supply a value are omitted.

- `opt`: Optimizer with updated state (e.g. function and gradient
  counts).

- `iter`: Iteration number.

- `f`: Function value at `par`.

- `g`: Gradient vector at `par`, only when `calc_gr = TRUE`.

- `g2n`: 2-norm of the gradient at `par`.

- `ginfn`: Infinity-norm of the gradient at `par`.

- `nf`: Number of function evaluations so far.

- `ng`: Number of gradient evaluations so far.

- `nh`: Number of accepted Hessian callback evaluations so far.

- `nhi`: Number of accepted calls to `fg$hi` or a directly supplied
  preconditioner so far, excluding applications of a returned operator.

- `nhvp`: Number of accepted Hessian-vector product callbacks so far.

- `step`: Size of the step between `par_old` and `par`, when known. An
  unmeasured displacement cannot satisfy `step_tol`.

- `alpha`: Step length selected for the completed gradient descent
  sub-step. Zero means that sub-step selected no movement; a later
  momentum stage can still produce a nonzero complete `step`. Before the
  first step, this is the initialized step length, if available.

- `mu`: Momentum coefficient for this iteration.

- `alpha_init`: Initial line-search step length after safeguards.

- `slope_init`: Directional derivative at the start of the line search.

- `ls_reason`: Reason the line search stopped.

- `ls_outcome`: Kind of point selected by the line search.

- `ls_nf`, `ls_ng`: Function and gradient callbacks owned by the line
  search.

- `direction_reason`: How `"NEWTON"` computed its direction.

See the 'Progress' section of
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) for
diagnostic value meanings.

## Details

By default, the summary returns the cached function value, or calculates
it if an absolute or relative tolerance requires it. Gradient tolerances
request the corresponding norms. Set `calc_gr = TRUE` to get the
gradient vector and both norms, for example to record the gradient
before the first call to
[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md).

The summary reuses observations cached at `par`. When both values are
needed and both fit the budget, it calls `fg$fg` if supplied. This
counts as one function and one gradient evaluation. With only one
combined evaluation left, the function takes priority. Keep the returned
`opt` so the next step can reuse the observations when applicable.

Requested objective and gradient calculations honor the optimizer's hard
callback budgets. If a request would exceed a budget, the corresponding
field is omitted and the returned `opt` records the termination. Always
retain this updated optimizer before continuing. This summary does not
apply ordinary numerical tolerances or `max_iter`; pass it to
[`check_mize_convergence()`](https://jlmelville.github.io/mize/dev/reference/check_mize_convergence.md)
for those checks. Non-finite observations are likewise interpreted
there.

## Examples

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

opt <- make_mize(method = "BFGS", par = rb0, fg = rb_fg, max_iter = 30)
mize_res <- mize_step(opt = opt, par = rb0, fg = rb_fg)
# Get info about first step, use rb0 to compare new par with initial value
step_info <- mize_step_summary(mize_res$opt, mize_res$par, rb_fg, rb0)
opt <- step_info$opt
if (!opt$is_terminated) {
  opt <- check_mize_convergence(step_info)
}
```
