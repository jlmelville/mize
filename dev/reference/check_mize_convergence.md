# Check Optimization Convergence

Updates the optimizer with information about convergence or termination,
signaling if the optimization process should stop.

## Usage

``` r
check_mize_convergence(mize_step_info)
```

## Arguments

- mize_step_info:

  Step info for this iteration, created by
  [`mize_step_summary()`](https://jlmelville.github.io/mize/dev/reference/mize_step_summary.md)

## Value

`opt` updated with convergence and termination data. See 'Details'.

## Details

On returning from this function, the updated value of `opt` will
contain:

- A boolean value `is_terminated` which is `TRUE` if termination has
  been indicated, and `FALSE` otherwise.

- A boolean value `converged` which is `TRUE` only if termination was
  caused by a convergence tolerance.

- A string `status` classifying the termination as `"converged"`,
  `"budget_exhausted"`, `"failed"`, or `"terminated"`.

- A string `message` describing the termination.

- A list `terminate` if `is_terminated` is `TRUE`. This contains two
  items: `what`, a short string describing what caused the termination,
  and `val`, the value of the termination criterion that caused
  termination. This list will not be present if `is_terminated` is
  `FALSE`.

Convergence criteria are checked here after
[`mize_step_summary()`](https://jlmelville.github.io/mize/dev/reference/mize_step_summary.md)
has gathered the observations they require. To set these criteria, use
[`make_mize()`](https://jlmelville.github.io/mize/dev/reference/make_mize.md)
or
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md).
In a stateful loop, first retain `mize_step_info$opt`; it may already be
terminal because a requested observation exhausted a hard callback
budget. Call this function only while that optimizer remains active.

The first checked objective supplies the baseline for `progress_tol`. To
measure progress from the starting point, check an initial summary
before stepping and keep the returned optimizer. Later checks compare
the current value with the previous checked objective and with that
baseline. Checking the same iteration again changes neither reference.
Reinitializing with
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md)
clears both. See the 'Convergence' section of
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) for
the objective tests.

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
step_info <- mize_step_summary(mize_res$opt, mize_res$par, rb_fg, rb0)
opt <- step_info$opt
if (!opt$is_terminated) {
  opt <- check_mize_convergence(step_info)
}
```
