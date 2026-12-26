# Create an Optimizer

Factory function for creating a (possibly uninitialized) optimizer.

## Usage

``` r
make_mize(
  method = "L-BFGS",
  norm_direction = FALSE,
  scale_hess = TRUE,
  memory = 5,
  cg_update = "PR+",
  preconditioner = NULL,
  tn_init = 0,
  tn_exit = "curvature",
  nest_q = 0,
  nest_convex_approx = FALSE,
  nest_burn_in = 0,
  step_up = 1.1,
  step_up_fun = c("*", "+"),
  step_down = NULL,
  dbd_weight = 0.1,
  line_search = "More-Thuente",
  c1 = 1e-04,
  c2 = NULL,
  step0 = NULL,
  step_next_init = NULL,
  try_newton_step = NULL,
  ls_max_fn = 20,
  ls_max_gr = Inf,
  ls_max_fg = Inf,
  ls_max_alpha_mult = Inf,
  ls_max_alpha = Inf,
  ls_safe_cubic = FALSE,
  strong_curvature = NULL,
  approx_armijo = NULL,
  mom_type = NULL,
  mom_schedule = NULL,
  mom_init = NULL,
  mom_final = NULL,
  mom_switch_iter = NULL,
  mom_linear_weight = FALSE,
  use_init_mom = FALSE,
  restart = NULL,
  restart_wait = 10,
  par = NULL,
  fg = NULL,
  max_iter = 100,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  abs_tol = NULL,
  rel_tol = abs_tol,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = NULL,
  nonmonotone_window = 1,
  mom_lambda = NULL,
  progress_tol = sqrt(.Machine$double.eps)
)
```

## Arguments

- method:

  Optimization method. See 'Details' of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- norm_direction:

  If `TRUE`, then the steepest descent direction is normalized to unit
  length. Useful for adaptive step size methods where the previous step
  size is used to initialize the next iteration.

- scale_hess:

  If `TRUE`, scale the initial inverse-Hessian approximation using the
  heuristic described by Nocedal and Wright. BFGS and SR1 apply the
  scaling before the first quasi-Newton update if it has positive
  curvature; L-BFGS applies it at every iteration with stored curvature
  history. Ignored otherwise.

- memory:

  Maximum number of curvature pairs to keep for L-BFGS or its use as a
  CG or TN preconditioner. Must be a positive integer. For
  `method = "L-BFGS"`, try `memory = 20` in place of the default 5 when
  evaluations are expensive or a tight gradient tolerance takes many
  iterations to reach. With many parameters and cheap gradients, the
  extra vector operations can make the fit slower.

- cg_update:

  Type of update to use for the `"CG"` method. See "Optimization
  Methods" in
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).
  `"HZ2013"` requires unpreconditioned CG. Ignored if `method` is not
  `"CG"`.

- preconditioner:

  For CG and TN, use `NULL` (the default) or `""` for no
  preconditioning, `"L-BFGS"` to use up to `memory` curvature pairs,
  `"hi"` to look up the current problem's `fg$hi`, or a function as
  described in
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md). A
  directly supplied function remains part of the optimizer across
  [`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md)
  calls. Other methods ignore this argument.

- tn_init:

  Type of initialization to use in inner loop of Truncated Newton. Use
  `0` to use the zero vector (the usual TN initialization), or
  `"previous"` to use the final result from the previous iteration, as
  suggested by Martens (2010). Applies only if `method = "TN"`, ignored
  otherwise.

- tn_exit:

  Stopping rule for the inner conjugate gradient iterations of `"TN"`.
  Both rules stop on nonpositive curvature or after 40 inner iterations.
  The `"strong"` rule adds a check for a worsening directional
  derivative to the default `"curvature"` rule (Xie and Schlick, 1999).

- nest_q:

  NAG momentum parameter. Must take a value between 0 (largest momentum)
  and 1 (zero momentum, giving steepest descent). Ignored unless using
  the exact `"nsconvex"` schedule.

- nest_convex_approx:

  If `TRUE`, then use an approximation due to Sutskever for calculating
  the momentum parameter in the NAG method. Only applies with the
  `"nsconvex"` schedule.

- nest_burn_in:

  Number of iterations to wait before using non-zero momentum with the
  `"nsconvex"` schedule. The wait starts again after each momentum
  restart.

- step_up:

  Value by which to increase the step size for the `"bold"` step size
  method or the `"DBD"` method.

- step_up_fun:

  Operator to use when combining the current step size with `step_up`.
  Can be one of `"*"` (to multiply the current step size with `step_up`)
  or `"+"` (to add).

- step_down:

  Step size multiplier. Delta-Bar-Delta and Bold Driver accept
  `0 <= step_down <= 1` and default to 0.5. For Armijo backtracking,
  supply `0 < step_down < 1` for a fixed reduction factor.

- dbd_weight:

  Numeric weighting value used by the `"DBD"` method only, and only if
  no momentum scheme is provided. Must be between 0 and 1, inclusive.

- line_search:

  Line search or step rule. Use `"AdGD"` for adaptive gradient descent
  with unnormalized SD and no momentum. See the Line Search section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- c1, c2:

  Line search constants. Wolfe and Armijo searches use `c1` for
  sufficient decrease, with `0 < c1 < 1`. Only Wolfe searches use `c2`
  for curvature, with `c1 < c2 < 1`.

- step0:

  Starting step length or initializer. AdGD requires a positive finite
  number. See
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for the available search initializers.

- step_next_init:

  Initial step for later Wolfe or backtracking searches. With the
  default L-BFGS and More-Thuente settings, disabling both objective
  tolerances makes the next search try 1 after a tie. See the 'Line
  Search' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).
  `"previous"` reuses the last accepted step multiplier. When `c2` is
  close to 1, a Wolfe search can accept the same small multiplier on
  many successive iterations. Avoid `"previous"` with Armijo
  backtracking, which can shorten the proposed step but cannot lengthen
  it. Plain SD with backtracking also accepts `"BB1"`, `"BB2"` and
  `"BB-alt"`.

- try_newton_step:

  Adjust calculated initial steps toward a unit step. See the line
  search defaults in
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- ls_max_fn:

  Maximum number of function evaluations allowed during a line search.

- ls_max_gr:

  Maximum number of gradient evaluations allowed during a line search.

- ls_max_fg:

  Maximum number of function or gradient evaluations allowed during a
  line search.

- ls_max_alpha_mult:

  Limit the next Wolfe or backtracking proposal to this multiple of the
  previous positive step. First-step estimates and fallbacks to `step0`
  are exempt.

- ls_max_alpha:

  Maximum value of alpha allowed during line search. Only applies for
  `line_search = "more-thuente"`.

- ls_safe_cubic:

  (Optional). If `TRUE`, check that cubic interpolation in the Wolfe
  line search does not produce too small a value, using method of Xie
  and Schlick (2002). Only applies for `line_search = "more-thuente"`.

- strong_curvature:

  (Optional). If `TRUE` use the strong curvature condition in Wolfe line
  search. See the 'Line Search' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- approx_armijo:

  (Optional). If `TRUE` use the approximate Armijo condition in Wolfe
  line search. See the 'Line Search' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- mom_type:

  Momentum type. Choose `"classical"`, `"nesterov"` or `"unified"`. See
  the Momentum section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- mom_schedule:

  Momentum schedule. See 'Details' of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- mom_init:

  Numeric initial momentum value. Required for the `"ramp"` and
  `"switch"` momentum schedules.

- mom_final:

  Numeric final momentum value. Required for the `"ramp"` and `"switch"`
  momentum schedules.

- mom_switch_iter:

  For `mom_schedule` `"switch"` only, the iteration when `mom_init` is
  changed to `mom_final`.

- mom_linear_weight:

  Multiply the gradient step by one minus the current momentum
  coefficient.

- use_init_mom:

  Use the scheduled coefficient on the first step and after a restart
  instead of forcing it to zero. The exact NAG schedule determines its
  own starting coefficient.

- restart:

  Momentum restart rule, one of `"none"`, `"fn"`, `"gr"`, or `"speed"`.
  Requires an active momentum schedule for a restart.

- restart_wait:

  Number of iterations to wait between restarts. Ignored if `restart` is
  `NULL`.

- par:

  (Optional) Initial values for the function to be optimized over.

- fg:

  (Optional). Function and gradient list. See 'Details' of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

- max_iter:

  Maximum number of outer iterations for
  [`check_mize_convergence()`](https://jlmelville.github.io/mize/dev/reference/check_mize_convergence.md).
  Supply a non-negative integer (default 100) or `Inf` to disable the
  iteration limit.

- max_fn:

  (Optional). Maximum number of function evaluations. See the
  'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- max_gr:

  (Optional). Maximum number of gradient evaluations. See the
  'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- max_fg:

  (Optional). Maximum number of function or gradient evaluations. See
  the 'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- abs_tol:

  Absolute tolerance for a change in objective value. Disabled by
  default. When enabled, `progress_tol` also applies.

- rel_tol:

  Relative tolerance for a change in objective value. Defaults to
  `abs_tol`. When enabled, `progress_tol` also applies.

- grad_tol:

  (Optional). Absolute tolerance for the length (l2-norm) of the
  gradient vector. See the 'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- ginf_tol:

  (Optional). Absolute tolerance for the infinity norm (maximum absolute
  component) of the gradient vector. See the 'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- step_tol:

  (Optional). Absolute tolerance for the size of the parameter update.
  See the 'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
  for details.

- nonmonotone_window:

  Positive integer giving the number of recent objective values in the
  Armijo reference, including the current value. The default of 1
  requires decrease from the current point. Larger windows require
  `method = "SD"` with backtracking, no normalization and no momentum.

- mom_lambda:

  Fixed unified momentum weight from 0 (classical) to 1 (Nesterov).
  Supplying it selects `mom_type = "unified"` when `mom_type` is
  omitted. Explicitly selecting `"unified"` alone uses 0.5.

- progress_tol:

  Upper bound on the last absolute objective change as a fraction of the
  net decrease since the first checked objective. Applies to both
  `abs_tol` and `rel_tol`. Use `NULL` to omit this requirement. See the
  'Convergence' section of
  [`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md).

## Details

If the function to be optimized and starting point are not present at
creation time, then the optimizer should be initialized using
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md)
before being used with
[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md).

See the documentation to
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) for
an explanation of all the parameters.

Details of the `fg` list containing the function to be optimized and its
gradient can be found in the 'Details' section of
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md). It
is optional for this function, but if it is passed to this function,
along with the vector of initial values, `par`, the optimizer will be
returned already initialized for this function. Otherwise,
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md)
must be called before optimization begins.

Additionally, optional convergence parameters may also be passed here,
for use with
[`check_mize_convergence()`](https://jlmelville.github.io/mize/dev/reference/check_mize_convergence.md).
They are optional here if you plan to call
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md)
later, or if you want to do your own convergence checking. Both
objective tolerances default to `NULL` here. With L-BFGS and
More-Thuente, the default `step_next_init` therefore tries 1 after a tie
unless you enable either tolerance here or in
[`mize_init()`](https://jlmelville.github.io/mize/dev/reference/mize_init.md).

## Examples

``` r
# Function to optimize and starting point
rosenbrock_fg <- list(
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

# Create an optimizer and initialize it for use with the Rosenbrock function
opt <- make_mize(method = "L-BFGS", par = rb0, fg = rosenbrock_fg)

# Create optimizer without initialization
opt <- make_mize(method = "L-BFGS")

# Need to call mize_init separately:
opt <- mize_init(opt, rb0, rosenbrock_fg)
```
