#' Numerical Optimization
#'
#' Numerical optimization including conjugate gradient,
#' Broyden-Fletcher-Goldfarb-Shanno (BFGS), and the limited memory BFGS.
#'
#' The function to be optimized should be passed as a list to the `fg`
#' parameter. Use the exact callback names below.
#'
#' * `fn`. The function to be optimized. Takes a vector of parameters and
#'   returns a scalar.
#' * `gr`. The gradient of the function. Takes a vector of parameters and
#'   returns a vector with the same length as the input parameter vector.
#' * `fg`. (Optional) function which calculates the function and gradient in the
#'   same routine. Takes a vector of parameters and returns a list containing
#'   the function result as `fn` and the gradient result as `gr`.
#' * `hs`. (Optional) Hessian or an approximation. Given `par`, return a
#'   finite symmetric numeric matrix with `length(par)` rows and columns.
#'   For a block diagonal Hessian with identical blocks, you can return
#'   one block. For `"NEWTON"`, a finite numeric vector of length
#'   `length(par)` supplies the diagonal instead. `"PHESS"` requires `hs`,
#'   as does `"NEWTON"` when no `hi` function is provided.
#' * `hi`. (Optional) inverse Hessian or an approximation. Given `par`, return
#'   a finite numeric vector of length `length(par)` for a diagonal
#'   approximation to the inverse Hessian, or a finite symmetric numeric
#'   matrix with that many rows and columns. Used by `"NEWTON"` when `hs` is not
#'   provided, by `"BFGS"` and `"SR1"` to initialize their inverse-Hessian
#'   approximation, and by `"L-BFGS"` as the initial inverse-Hessian
#'   approximation in its two-loop recursion. CG and TN look up this
#'   callback only with `preconditioner = "hi"`.
#' * `hvp`. (Optional) Hessian-vector product for `"TN"`. Given the current
#'   parameters `par` and a direction `v`, return the Hessian at `par` times
#'   `v` as a finite numeric vector of length `length(par)`. An inner solve
#'   can request several directions at the same point. When omitted, TN
#'   estimates each product from a gradient difference.
#'
#' Calls to `hs`, `hi` and `hvp` are reported as `nh`, `nhi` and `nhvp` in
#' results and progress. Calls to a function supplied as `preconditioner`
#' also contribute to `nhi`. These counts increase after validation and
#' fall outside the function and gradient budgets. Gradient differences
#' count toward `ng` and the corresponding budgets. Internal BFGS, SR1 and
#' L-BFGS updates do not contribute. NEWTON requests its supplied curvature on
#' each direction calculation; PHESS normally requests `hs` during
#' initialization and reuses it; BFGS and SR1 request a supplied `hi` during
#' initialization; and L-BFGS requests a supplied `hi` on each direction
#' calculation.
#'
#' The `fg` function is optional, but for some methods (e.g. line search
#' methods based on the Wolfe criteria), both the function and gradient values
#' are needed for the same parameter value. Calculating them in the same
#' function can save time if there is a lot of shared work.
#'
#' @section Optimization Methods:
#' Optimizer choices are case insensitive. For example, `cg_update = "HZ"`
#' and `cg_update = "hz"` select the same update.
#'
#' The `method` specifies the optimization method:
#'
#' * `"SD"` is steepest descent. The negative gradient can be combined
#'   with a Barzilai-Borwein step, adaptive gradient descent or momentum.
#' * `"BFGS"` is the Broyden-Fletcher-Goldfarb-Shanno quasi-Newton
#' method. This stores an approximation to the inverse of the Hessian of the
#' function being minimized, which requires storage proportional to the
#' square of the length of `par`, so is unsuitable for large problems.
#' * `"SR1"` is the Symmetric Rank 1 quasi-Newton method, incorporating
#' the safeguard given by Nocedal and Wright. Even with the safeguard, the SR1
#' method is not guaranteed to produce a descent direction. If this happens, the
#' BFGS update is used for that iteration instead. Note that I have not done any
#' research into the theoretical justification for combining BFGS with SR1 like
#' this, but empirically (comparing to BFGS results with the datasets in the
#' funconstrain package <https://github.com/jlmelville/funconstrain>), it
#' works competitively with BFGS, particularly with a loose line search.
#' * `"L-BFGS"` is the Limited memory Broyden-Fletcher-Goldfarb-Shanno
#' quasi-Newton method. This does not store the inverse Hessian approximation
#' directly and so can scale to larger-sized problems than `"BFGS"`. The
#' amount of memory used can be controlled with the `memory` parameter.
#' * `"CG"` is the conjugate gradient method. The `cg_update`
#' parameter allows for different methods for choosing the next direction:
#'   * `"FR"` The method of Fletcher and Reeves.
#'   * `"PR"` The method of Polak and Ribiere.
#'   * `"PR+"` The method of Polak and Ribiere with a restart to
#'     steepest descent if conjugacy is lost. The default.
#'   * `"CD"` Conjugate descent.
#'   * `"HS"` The method of Hestenes and Stiefel.
#'   * `"HS+"` Hestenes and Stiefel with a nonnegative coefficient.
#'   * `"LS"` The method of Liu and Storey.
#'   * `"DY"` The method of Dai and Yuan.
#'   * `"HZ"` The Hager-Zhang (2005) update with theta = 2.
#'   * `"HZ+"` The same update with the original CG_DESCENT lower bound.
#'   * `"HZ2013"` The full-space update of Hager and Zhang (2013),
#'     equations (2.8) and (2.10), with theta = 1 and eta = 0.4. The
#'     scale-invariant lower bound allows negative coefficients. This
#'     option requires unpreconditioned CG and uses no subspace iterations.
#'   * `"PRFR"` The modified PR-FR method of Gilbert and Nocedal
#'     (1992).
#'   The `"PR+"` and `"HZ+"` are likely to be most robust in practice.
#'   Other updates are available more for curiosity purposes.
#' * `"TN"` is the Truncated Newton method, which approximately solves
#' for the Newton step using Hessian-vector products. Supply `fg$hvp` to
#' avoid the extra gradient evaluations needed to estimate them. Each outer
#' step uses at most 40 iterations of linear conjugate gradient. Starting
#' from the previous direction can require one extra Hessian-vector product
#' before the inner iterations begin.
#' * `"NEWTON"` uses the Hessian or inverse Hessian supplied in `fg`.
#' For a sum of squared residuals with residual Jacobian `J`, returning
#' `2 * crossprod(J)` from `fg$hs` gives the Gauss-Newton approximation.
#' * `"PHESS"` factors the positive-definite Hessian returned by `fg$hs`
#' at the starting point and reuses that factorization for every step.
#' This experimental method may change without the same compatibility
#' guarantees as the other methods.
#' * `"NAG"` is the Nesterov Accelerated Gradient method. The exact
#' form of the momentum update in this method can be controlled with the
#' following parameters:
#'   * `nest_q`: NAG momentum parameter. Must take a value between 0
#'   (largest momentum) and 1 (zero momentum, giving steepest descent). Ignored
#'   if `nest_convex_approx` is `TRUE`.
#'   * `nest_convex_approx`: If `TRUE`, then use an approximation
#'   due to Sutskever for calculating the momentum parameter.
#'   * `nest_burn_in`: Delay before using non-zero momentum at the start
#'   of the run and after each momentum restart.
#'
#' * `"DBD"` is the Delta-Bar-Delta method of Jacobs.
#' * `"Momentum"` is steepest descent with momentum. See below for
#' momentum options.
#'
#' For more details on gradient-based optimization in general, and the BFGS,
#' L-BFGS and CG methods, see Nocedal and Wright.
#'
#' @section Line Search:
#' Use `line_search` to choose how far to move along the search direction.
#'
#' * `"Rasmussen"` carries out a line search using the strong Wolfe
#'   conditions as implemented by Carl Edward Rasmussen's minimize.m routines.
#' * `"More-Thuente"` carries out a line search using the strong Wolfe
#'   conditions and the method of More-Thuente. Can be abbreviated to
#'   `"MT"`.
#' * `"Schmidt"` carries out a line search using the strong Wolfe
#'   conditions as implemented in Mark Schmidt's minFunc routines.
#' * `"Hager-Zhang"` (or `"HZ"`) uses standard curvature and an
#'   approximate sufficient decrease condition by default.
#' * `"Backtracking"` uses the Armijo sufficient decrease condition. By
#'   default, cubic interpolation uses both the objective and gradient at
#'   trial points. Supply a `step_down` strictly between 0 and 1 to use objective-only
#'   trials with a fixed reduction factor. For example, `step_down = 0.5`
#'   halves the step after each rejection.
#'   With `nonmonotone_window > 1`, Armijo measures decrease from the
#'   largest objective among the most recent accepted points. The window
#'   starts with the initial point and advances with each accepted move,
#'   independently of convergence checks. A step can increase the objective.
#'   If no trial meets the Armijo condition, a fallback must still improve
#'   on the current point. After an uphill step or a tie, the quadratic
#'   initializer reuses the `step0` rule.
#' * `"AdGD"` takes the first step at the supplied positive numeric `step0`.
#'   Leave `step_next_init` unset. The next step length is half the ratio of
#'   the displacement norm to the norm of the gradient change. From the third
#'   step, the two previous lengths also limit growth. If the gradient is
#'   unchanged, AdGD uses the growth limit when finite and otherwise keeps
#'   the previous length. Only convergence checks and reporting need the
#'   objective.
#' * `"Bold Driver"` carries out a back tracking line search until a
#'   reduction in the function value is found. For this method, `step0` must be a positive finite
#'   numeric scalar or `NULL` (the default), which uses an initial step size of 1.
#' * `"Constant"` uses a constant line search, the value of which
#'   should be provided with `step0`. Note that this value will be
#'   multiplied by the magnitude of the direction vector used in the gradient
#'   descent method. For steepest descent, setting the
#'   `norm_direction` parameter to `TRUE` will scale the direction
#'   vector so it has unit length.
#'
#' If using one of the methods: `"BFGS"`, `"L-BFGS"`, `"CG"` or
#' `"NAG"`, one of the Wolfe line searches: `"Rasmussen"` or
#' `"More-Thuente"`, `"Schmidt"` or `"Hager-Zhang"` should be
#' used, otherwise very poor performance is likely to be encountered. The
#' following parameters can be used to control the line search:
#'
#'
#' * `c1`: The sufficient decrease condition. Normally left at its
#'    default value of 1e-4.
#' * `c2`: Curvature constant for Wolfe searches. Defaults to 0.9 for
#'   `"NEWTON"`, `"PHESS"`, `"BFGS"`, `"L-BFGS"` and `"TN"`, and to 0.1 for
#'   other methods, including `"SR1"`. It must satisfy `c1 < c2 < 1`.
#' * `step0` sets the first trial multiplier for the initial line search.
#'   A positive finite number is used as supplied. The named rules below
#'   give estimates before any `try_newton_step` adjustment. For gradient
#'   \eqn{g} and search direction \eqn{p}, the initial slope is
#'   \eqn{d = g^T p}{d = sum(g * p)}.
#'   * `"rasmussen"` uses \eqn{1 / (1 - d)}, as in Rasmussen's
#'     `minimize.m`. For steepest descent (\eqn{p = -g}), this becomes
#'     \eqn{1 / (1 + \Vert g \Vert_2^2)}{1 / (1 + sum(g^2))}.
#'   * `"scipy"` uses \eqn{-\Vert g \Vert_2 / d}{-sqrt(sum(g^2)) / d}.
#'     For \eqn{p = -g}, this becomes
#'     \eqn{1 / \Vert g \Vert_2}{1 / sqrt(sum(g^2))}.
#'   * `"schmidt"` uses \eqn{1 / \Vert g \Vert_1}{1 / sum(abs(g))},
#'     as in Schmidt's `minFunc.m`.
#'   * `"HZ"` uses the initial estimate in Hager and Zhang (2006), step I0.
#'
#'    These arguments can be abbreviated.
#' * `step_next_init` selects the first trial length for later searches.
#'   * `"slope ratio"`: Slope ratio method.
#'   * `"quadratic"`: Quadratic interpolation. The first search after a
#'     momentum restart reuses the `step0` rule.
#'   * `"previous"` reuses the multiplier `alpha` accepted on the preceding
#'     iteration, subject to `ls_max_alpha_mult`. It applies that multiplier
#'     to the new direction without an extra function evaluation. After a
#'     zero step or a momentum restart, it uses the `step0` rule again.
#'   * `"HZ"` uses the QuadStep estimate and fallback in Hager and
#'     Zhang (2006), steps I1 and I2.
#'   * A positive number such as `1` starts each search at that length.
#'   * `"BB1"` and `"BB2"` use the last displacement and change in gradient
#'     to estimate a step length. `"BB-alt"` alternates them, starting with
#'     BB1. A missing pair or insufficient positive curvature reuses the
#'     `step0` rule. Only a move based on a usable pair advances the
#'     alternation. Estimates are bounded below by `1e-15` and above by
#'     `1e15` before applying `ls_max_alpha_mult`. Use the full BB names.
#'
#'    BB requires backtracking. BB, windowed backtracking and AdGD all
#'    require `method = "SD"`, `norm_direction = FALSE` and no momentum.
#'    See `vignette("spectral", package = "mize")` for the formulas and
#'    a worked comparison.
#' * `try_newton_step`: Multiply a named first-step estimate or a subsequent
#'   quadratic estimate by 1.01 and cap it at 1. This defaults to `TRUE` for
#'   NEWTON, PHESS, BFGS, SR1, L-BFGS and TN, and to `FALSE` otherwise.
#' * `strong_curvature`: If `TRUE`, then the strong curvature
#'    condition will be used to check termination in Wolfe line search methods.
#'    If `FALSE`, then the standard curvature condition will be used. The
#'    default is `NULL` which lets the different Wolfe line searches choose
#'    whichever is their default behavior. This option is ignored if not using
#'    a Wolfe line search method.
#' * `approx_armijo`: If `TRUE`, then the approximate Armijo
#'    sufficient decrease condition (Hager and Zhang, 2005) will be used to
#'    check termination in Wolfe line search methods. If `FALSE`, then the
#'    exact Armijo condition will be used. The default is `NULL` which
#'    lets the different Wolfe line searches choose whichever is their default
#'    behavior. This option is ignored if not using a Wolfe line search method.
#'
#' For the Wolfe line searches, the methods of `"Rasmussen"`,
#' `"Schmidt"` and `"More-Thuente"` default to using the strong
#' curvature condition and the exact Armijo condition to terminate the line
#' search (i.e. Strong Wolfe conditions). The default step size initialization
#' methods use the Rasmussen method for the first iteration and quadratic
#' interpolation for subsequent iterations.
#'
#' With L-BFGS and More-Thuente, the default later estimate has one
#' exception when both `abs_tol` and `rel_tol` are `NULL`. If a positive
#' step leaves the objective exactly equal to its value at the start of
#' that search, the next search tries a multiplier of 1. The usual step
#' limits and acceptance tests still apply. A visible decrease restores
#' quadratic interpolation. Set `step_next_init = "quadratic"` explicitly
#' to use interpolation even after a tie.
#'
#' The `"Hager-Zhang"` Wolfe line search method defaults to the standard
#' curvature condition and the approximate Armijo condition (i.e. approximate
#' Wolfe conditions). The default step size initialization methods are those
#' used by Hager and Zhang (2006) in the description of CG_DESCENT.
#' See `vignette("methods", package = "mize")` for help choosing a line
#' search and an initial step estimate.
#'
#' With `method = "DBD"`, `line_search` is ignored because DBD controls both the search direction
#' and the step size. The following parameters control its coordinatewise step sizes:
#'
#'
#' * `step_up`: The amount by which to increase the step size in a
#'   direction where the current step size is deemed to be too short. This
#'   should be a positive scalar.
#' * `step_down`: Multiplier for a step size deemed too large. The
#'   default is 0.5. A value of 0 sets the step size to zero and 1 leaves
#'   it unchanged.
#' * `step_up_fun`: How to increase the step size: either the method of
#'   Jacobs (addition of `step_up`) or Janet and co-workers (multiplication
#'   by `step_up`). Note that the step size decrease `step_down` is always
#'   a multiplication.
#'
#' The `"bold driver"` line search also uses the `step_up` and
#' `step_down` parameters with similar meanings to their use with the
#' `"DBD"` method: the backtracking portion reduces the step size by a
#' factor of `step_down`. Once a satisfactory step size has been found, the
#' line search for the next iteration is initialized by multiplying the
#' previously found step size by `step_up`.
#'
#' @section Momentum:
#' Use `method = "Momentum"` for steepest descent with momentum, or supply
#' a `mom_schedule` to add momentum to another method that supports it.
#'
#' * `mom_type`: Choose `"classical"` (the default), `"nesterov"` or
#'   `"unified"`. Names are case insensitive and can be abbreviated.
#'   Write `s` for the gradient step including its step length, `mu` for
#'   the current momentum coefficient and `v_old` for the previous complete
#'   displacement. Classical momentum adds `s + mu * v_old` to `par`.
#'   Nesterov momentum uses the extrapolated point as `par`. It forms
#'   `y = par + s` and moves to `y + mu * (y - y_old)`, with `y_old`
#'   initially equal to the starting point.
#' * `mom_lambda`: Unified momentum adds
#'   `mom_lambda * mu * (s - s_old)` to the classical displacement.
#'   Both `v_old` and `s_old` start at zero and reset on restart. With
#'   `mom_linear_weight = TRUE`, each gradient step uses its own
#'   `(1 - mu) * s` throughout. The line search selects the gradient step
#'   before momentum is added. To vary the correction under the NAG schedule,
#'   use `method = "Momentum"` and `mom_schedule = "nsconvex"`.
#'   `method = "NAG"` always uses the full Nesterov correction.
#' * `mom_schedule`: How the momentum changes over the course of the
#'   optimization:
#'   * If a finite numerical scalar is provided, a constant momentum will be
#'     applied throughout. Values outside `[0, 1]` are clamped to that range.
#'   * `"nsconvex"`: Use the momentum schedule from the Nesterov
#'   Accelerated Gradient method suggested for non-strongly convex functions.
#'   Parameters which control the NAG momentum
#'   can also be used in combination with this option.
#'   * `"switch"`: Switch from one momentum value (specified via
#'   `mom_init`) to another (`mom_final`) at a
#'   a specified iteration (`mom_switch_iter`).
#'   * `"ramp"`: Linearly increase from one momentum value
#'   (`mom_init`) to another (`mom_final`).
#'   * If a function is provided, this will be invoked to provide a momentum
#'   value. It must take one argument (the current iteration number), may
#'   optionally take `max_iter` as a second argument, and must return a finite
#'   numeric scalar. Returned values are clamped to `[0, 1]`.
#'
#'   String arguments are case insensitive and can be abbreviated.
#'
#' The `restart` parameter provides a way to restart the momentum if the
#' optimization appears to be not be making progress, inspired by the method
#' of O'Donoghue and Candes (2013) and Su and co-workers (2014). There are three
#' strategies:
#'
#' * `"fn"`: A restart is applied if the function does not decrease
#'   on consecutive iterations.
#' * `"gr"`: A restart is applied if the direction of the
#'   optimization is not a descent direction.
#' * `"speed"`: A restart is applied if the update vector is not
#'   longer (as measured by Euclidean 2-norm) in consecutive iterations.
#'
#' The effect of the restart is to "forget" any previous momentum update vector,
#' and, for those momentum schemes that change with iteration number, to
#' reset the schedule. For any momentum type, `restart = "gr"` rejects
#' a proposed complete update whose inner product with the starting gradient
#' is zero or positive. The
#' `restart_wait` parameter controls how many iterations to wait after a
#' restart, before allowing another restart. Must be a positive integer. Default
#' is 10, as used by Su and co-workers (2014). Setting this too low could
#' cause premature convergence. These methods were developed specifically
#' for the NAG method, but can be employed with any momentum type and schedule.
#'
#' If `method` type `"momentum"` is specified with no other values,
#' the momentum scheme will default to a constant value of `0.9`.
#'
#' Classical Momentum (including `mom_lambda = 0`) with `mom_schedule = 0`
#' and NAG's built-in schedule with `nest_q = 1` and
#' `nest_convex_approx = FALSE` both reduce to steepest descent.
#' In these cases, status reporting follows `method = "SD"`, so
#' momentum-specific fields such as `mu` are omitted. Adaptive restart also has
#' no effect. Other momentum configurations retain momentum-specific reporting
#' even if their schedule evaluates to zero.
#'
#' @section Scaling:
#'
#' With `parscale = d` and `fnscale = s`, the solver works with
#' `z = par / d` and minimizes `fg$fn(d * z) / s`. Choose `d` so that
#' changing each parameter by its scale has a comparable effect on the
#' model. For a sum of losses, setting `s` to the number of terms gives
#' the solver the mean loss. This divides the entire objective, including
#' any penalty. Both scales default to one.
#'
#' Supply the starting point, callbacks and preconditioner in the original
#' units. `mize()` transforms derivatives and products internally. If a
#' Hessian callback supplies one block to repeat, the parameter scales must
#' repeat with the same block size. Extreme scales can cause overflow or
#' underflow during conversion.
#'
#' Returned parameters and objective values, including `progress$f` and the
#' objective in verbose output, use the original units. The solver uses its
#' own units for search directions, slopes and all tolerance checks,
#' including the value in `terminate$val` when a tolerance is met.
#'
#' * `grad_tol` and `ginf_tol` test norms of `d * fg$gr(par) / s`.
#'   The reported `g2n` and `ginfn` use this same convention. For a norm
#'   in the original units, evaluate `fg$gr(fit$par)` and take its norm.
#' * `step_tol` and `progress$step` use the Euclidean distance in `z`.
#' * To retain an absolute objective change threshold `A` in the original
#'   units, set `abs_tol = A / s`. Set `rel_tol` explicitly as it defaults
#'   to `abs_tol`. For a given sequence of points, dividing by `s` leaves
#'   both the relative change and the fraction of total progress unchanged.
#'   The optimizer may visit different points.
#'
#' @section Progress:
#'
#' If `store_progress = TRUE`, the returned `progress` data frame records the
#' information available at each stored iteration. Common columns are `f`,
#' `g2n`, `ginfn`, the realized outer `step`, the gradient-descent step length
#' `alpha`, and the momentum coefficient `mu`. The cumulative callback counts
#' `nf`, `ng`, `nh`, `nhi` and `nhvp` are always present. Each is zero until
#' the corresponding callback has been used. Other columns depend on the
#' method and the observations requested.
#'
#' `alpha` describes the selected gradient descent sub-step; `step` measures the
#' complete parameter update, including momentum. For Bold Driver, `alpha` is
#' zero when no gradient step was selected. See [mize_step_summary()] for the
#' diagnostic field definitions.
#'
#' With convergence checks enabled, iteration zero uses the objective and
#' gradient requested by the active tolerances. These calls count towards
#' the budgets, can establish the best point, and can stop the run before
#' its first step. The initial `step` is displayed as zero. The final row
#' describes `last_par`, including when it falls between logging intervals.
#' Logging and storing progress do not request additional evaluations.
#'
#' If an attempt stops before the search, `alpha` is zero and the search
#' fields are absent or missing for that attempt. Line searches may add
#' these diagnostic columns.
#'
#' * `alpha_init`: Initial step length used by the line search after
#'   initialization and safeguards.
#' * `slope_init`: Directional derivative at the start of the search.
#' * `ls_reason`: Why the line search stopped, such as `"wolfe"`, `"armijo"`,
#'   `"objective_decrease"`, `"budget_exhausted"`, or
#'   `"rounding_stagnation"`.
#' * `ls_outcome`: Kind of point ultimately selected: `"wolfe"`, `"armijo"`,
#'   `"objective_decrease"`, `"improving_fallback"`, or `"no_step"`. This is
#'   independent of `ls_reason`; for example, an exhausted search can still
#'   return an evaluated improving point.
#' * `ls_nf` and `ls_ng`: Function and gradient callbacks owned by that outer
#'   line search, excluding its cached starting point. An objective-only
#'   Hager-Zhang initializer probe is included in `ls_nf`.
#'
#' Newton's method (`method = "NEWTON"`) may add `direction_reason`, which records
#' how its direction was produced: `"hessian_solve"`, `"hessian_diagonal"`,
#' `"inverse_hessian_multiply"`, `"inverse_hessian_diagonal"`,
#' `"cholesky_fallback"`, or `"direction_check_fallback"`. The two fallback
#' values mean that steepest descent was used because Cholesky factorization
#' failed, or because the computed direction was non-finite or not a descent
#' direction, respectively.
#'
#' When a diagnostic column first appears after earlier progress rows, numeric
#' columns use `NA_real_` in those rows and categorical columns use
#' `NA_character_`. A method-specific column is absent if its owning stage never
#' produced it.
#'
#' @section Convergence:
#'
#' There are several ways for the optimization to terminate. The type of
#' termination is communicated by a two-item list `terminate` in the return
#' value, consisting of `what`, a short string describing what caused the
#' termination, and `val`, the value of the termination criterion that
#' caused termination.
#'
#' The `converged`, `status`, and `message` return values summarize
#' `terminate` without replacing it. `converged` is `TRUE` only for tolerance
#' based termination (`"abs_tol"`, `"rel_tol"`, `"grad_tol"`,
#' `"ginf_tol"`, or `"step_tol"`). The `status` value is `"converged"` for
#' those tolerance exits, `"budget_exhausted"` for `"max_iter"`, `"max_fn"`,
#' `"max_gr"`, or `"max_fg"`, `"failed"` for `"par_inf"`, `"fn_inf"`,
#' `"gr_inf"`, or `"line_search_failed"`, and `"terminated"` for any other
#' termination reason.
#'
#' Stopping describes the final transition, even if `par` comes from an
#' earlier iteration. A known non-finite objective or gradient at the point
#' being checked precludes convergence. When only gradient tolerances are
#' enabled and one is met, return the point that met it.
#'
#' Otherwise, compare objectives if available at the first observation.
#' A single-stage line search or an objective restart check
#' (`restart = "fn"`) can supply the starting objective and the first
#' iterate's objective even if the initial check used only the gradient.
#' In that case compare objectives from the start. If only gradients are
#' available initially, compare their infinity norms instead.
#' Compare only iterations with the selected measurement.
#' The most recent minimum wins a tie. If no usable measurement is available,
#' return the last point. Returned `f`, `g2n`, and `ginfn` refer to `par`.
#'
#' An objective stop requires a small absolute **or** relative change.
#' By default, the same change must also be small compared with the net
#' decrease since the start. Let `change = abs(fn_old - fn_new)` for two
#' successive checks and `decrease = fn_start - fn_new`. The extra condition
#' requires a positive decrease and `change / decrease < progress_tol`.
#' If the first step lowers the objective, it accounts for all progress so
#' far and cannot trigger an objective stop at the default tolerance.
#' A tie passes this condition only if the objective is below its
#' starting value.
#'
#' Only distinct checked iterations with objective values count. In
#' [mize()], the initial check supplies `fn_start`. Intervening steps between
#' sparse checks do not replace either reference. Set `progress_tol = NULL`
#' to use absolute or relative change alone. Gradient and step tolerances
#' can stop a run independently.
#'
#' The following controls and runtime conditions determine stopping:
#'
#'
#' * `max_iter`: Maximum number of iterations to calculate. Reaching
#'   this limit is indicated by `terminate$what` being `"max_iter"`.
#' * `max_fn`: Hard maximum number of function evaluations allowed.
#'   Indicated by `terminate$what` being `"max_fn"`.
#' * `max_gr`: Hard maximum number of gradient evaluations allowed.
#'   Indicated by `terminate$what` being `"max_gr"`.
#' * `max_fg`: Hard maximum combined number of function and gradient
#'   evaluations allowed. A trial requiring both costs two, even with a
#'   combined callback. If only one evaluation remains and the search
#'   needs both, `terminate$what` can be `"max_fg"` with `terminate$val`
#'   one below the limit.
#' * `abs_tol`: Tests `change < abs_tol`. An absolute stop reports
#'   `"abs_tol"` and `change`. This takes precedence if both tests pass.
#' * `rel_tol`: Tests
#'   `change / min(abs(fn_old), abs(fn_new)) < rel_tol`.
#'   If the denominator is zero, the relative change is zero when the function
#'   values are equal and `Inf` otherwise. A relative stop reports
#'   `"rel_tol"` and the relative change.
#' * `progress_tol`: Applies to both objective tests. It cannot stop a run
#'   on its own. It uses the objective values already available at each check.
#' * `grad_tol`: Absolute tolerance of the l2 (Euclidean) norm of
#'   the gradient. Indicated by `terminate$what` being `"grad_tol"`.
#'   Note that the gradient norm is not a very reliable stopping criterion
#'   (see Nocedal and co-workers 2002), but is quite commonly used, so this
#'   might be useful for comparison with results from other optimization
#'   software.
#' * `ginf_tol`: Absolute tolerance of the infinity norm (maximum
#'   absolute component) of the gradient. Indicated by `terminate$what`
#'   being `"ginf_tol"`.
#' * `step_tol`: Absolute tolerance of the step size, i.e. the
#'   Euclidean distance between values of `par` fell below the specified
#'   value. Indicated by `terminate$what` being `"step_tol"`.
#'   A restart or an unmeasured displacement cannot trigger this tolerance.
#' * A non-finite candidate parameter vector is indicated by
#'   `terminate$what` being `"par_inf"`. The update is rejected and `par` is
#'   rolled back before a later stage or callback can observe the candidate.
#'
#' Once `max_fn`, `max_gr`, or `max_fg` is the termination reason, no later
#' function or gradient callback is made, even if another callback-specific
#' limit still has capacity. If the final permitted callback instead establishes
#' convergence or a non-finite failure, that observed result takes precedence.
#' Normal final reporting may then evaluate the objective only if doing so
#' violates neither `max_fn` nor `max_fg`.
#'
#' If a line search selects `ls_outcome = "no_step"` and the complete optimizer
#' iteration also realizes a zero step, optimization terminates with
#' `terminate$what = "line_search_failed"`, the line-search reason in
#' `terminate$val`, `status = "failed"`, and `converged = FALSE`. A global
#' callback budget reached by that attempt takes precedence. A nonzero
#' transition from a later optimizer stage is not classified as a no-step
#' failure.
#'
#' By default, checks run every iteration. With `check_conv_every = k`,
#' check every k iterations and at the final iteration. A line search that
#' selects no step is assessed immediately. Set `check_conv_every = NULL`
#' to skip periodic checks and initial observations. Final reporting can
#' still evaluate the objective and requested gradient norms.
#'
#' Objective tolerances request a function value at each check. Gradient
#' tolerances request a gradient. Cached values are reused and new calls
#' count toward the hard budgets. Increasing the interval can save calls
#' for methods that would otherwise omit these evaluations, at the cost
#' of later detection. With both objective tolerances disabled, DBD uses
#' the gradient-only fallback for `step0 = "HZ"` at the origin unless the
#' objective is already available.
#'
#' Other ways for the optimization to terminate are if an iteration generates
#' a non-finite (i.e. `Inf`, `NaN`, or `NA`) candidate parameter vector,
#' gradient, or function value.
#' Some, but not all, line-searches will try to recover from the latter by
#' reducing the step size, but a non-finite gradient calculation during the
#' gradient descent portion of optimization is considered catastrophic by mize,
#' and it will give up. Termination under non-finite gradient or function
#' conditions will result in `terminate$what` being `"gr_inf"` or
#' `"fn_inf"` respectively; a non-finite candidate parameter vector results in
#' `"par_inf"` and rollback to the parameters at the start of the iteration.
#' Unlike the convergence criteria, the optimization will detect these error
#' conditions and terminate even if a convergence check would not be carried
#' out for this iteration.
#'
#' A method can visit points between checks without evaluating the
#' comparison criterion there. Those points cannot win the comparison.
#'
#' @param par Initial values for the function to be optimized over.
#' @param fg Function and gradient list. See 'Details'.
#' @param method Optimization method. See 'Details'.
#' @param norm_direction If `TRUE`, then the steepest descent direction
#' is normalized to unit length. Useful for adaptive step size methods where
#' the previous step size is used to initialize the next iteration.
#' @param scale_hess If `TRUE`, scale the initial inverse-Hessian approximation
#' using the heuristic described by Nocedal and Wright. BFGS and SR1 apply the
#' scaling before the first quasi-Newton update if it has positive curvature;
#' L-BFGS applies it at every iteration with stored curvature history. Ignored
#' otherwise.
#' @param memory Maximum number of curvature pairs to keep for L-BFGS or its
#'   use as a CG or TN preconditioner. Must be a positive integer. For
#'   `method = "L-BFGS"`, try `memory = 20` in place of the default 5 when
#'   evaluations are expensive or a tight gradient tolerance takes many
#'   iterations to reach. With many parameters and cheap gradients, the
#'   extra vector operations can make the fit slower.
#' @param cg_update Type of update to use for the `"CG"` method. For
#' details see the "CG" subsection of the "Optimization Methods" section.
#' Ignored if `method` is not `"CG"`.
#' @param preconditioner For CG and TN, `NULL` (the default) or `""` disables
#'   preconditioning. `"L-BFGS"` uses up to `memory` curvature pairs.
#'   `"hi"` looks up `fg$hi` in the current problem. Other methods ignore
#'   this argument.
#'
#'   You can also pass a function directly, for example
#'   `preconditioner = fg$hi`. CG and TN call the selected function with
#'   `par` once per direction, starting with the first. Return a vector of
#'   strictly positive inverse diagonal entries or a symmetric positive
#'   definite inverse approximation, with the dimensions described for
#'   `fg$hi`. Dense matrices require a Cholesky check at each direction.
#'
#'   A directly supplied function may also return a function of one vector
#'   `v`. It must apply a fixed linear, symmetric positive definite inverse
#'   approximation to `v` and return a finite numeric vector of the same
#'   length. CG can apply it to several vectors in one direction calculation.
#'   TN reuses it throughout the inner solve.
#' @param tn_init Type of initialization to use in inner loop of Truncated
#' Newton. Use `0` to use the zero vector (the usual TN initialization),
#' or `"previous"` to use the final result from the previous iteration,
#' as suggested by Martens (2010). Applies only if `method = "TN"`,
#' ignored otherwise.
#' @param tn_exit Stopping rule for the inner conjugate gradient iterations
#'   of `"TN"`. Both rules stop on nonpositive curvature or after 40
#'   inner iterations. The `"strong"` rule adds a check for a worsening
#'   directional derivative to the default `"curvature"` rule
#'   (Xie and Schlick, 1999).
#' @param nest_q NAG momentum parameter. Must take a value between 0 (largest
#' momentum) and 1 (zero momentum, giving steepest descent). Only applies using
#' the NAG method or a momentum method with Nesterov momentum schedule. Also
#' does nothing if `nest_convex_approx` is `TRUE`.
#' @param nest_convex_approx If `TRUE`, then use an approximation due to
#' Sutskever for calculating the momentum parameter in the NAG method. Only
#' applies using the NAG method or a momentum method with Nesterov momentum
#' schedule.
#' @param nest_burn_in Number of iterations to wait before using non-zero
#'   momentum with the `"nsconvex"` schedule. The wait starts again after
#'   each momentum restart.
#' @param step_up Value by which to increase the step size for the `"bold"`
#' step size method or the `"DBD"` method.
#' @param step_up_fun Operator to use when combining the current step size with
#' `step_up`. Can be one of `"*"` (to multiply the current step size
#' with `step_up`) or `"+"` (to add).
#' @param step_down Step size multiplier. Delta-Bar-Delta and Bold Driver
#'   accept `0 <= step_down <= 1` and default to 0.5. For Armijo
#'   backtracking, supply `0 < step_down < 1` for a fixed reduction factor.
#' @param dbd_weight Numeric weighting value used by the `"DBD"` method only,
#' and only if no momentum scheme is provided. Must be between 0 and 1,
#' inclusive.
#' @param line_search Line search or step rule. Use `"AdGD"` for adaptive
#'   gradient descent with unnormalized SD and no momentum. See the Line
#'   Search section of [mize()].
#' @param nonmonotone_window Positive integer giving the number of recent
#'   objective values in the Armijo reference, including the current value.
#'   The default of 1 requires decrease from the current point. Larger windows
#'   require `method = "SD"` with backtracking, no normalization and no momentum.
#' @param c1,c2 Line search constants. Wolfe and Armijo searches use `c1`
#'   for sufficient decrease, with `0 < c1 < 1`. Only Wolfe searches use
#'   `c2` for curvature, with `c1 < c2 < 1`.
#' @param step0 Starting step length or initializer. AdGD requires a positive
#'   finite number. See [mize()] for the available search initializers.
#' @param step_next_init Initial step for later Wolfe or backtracking searches.
#'   With the default L-BFGS and More-Thuente settings, disabling both
#'   objective tolerances makes the next search try 1 after a tie.
#'   See the 'Line Search' section of [mize()].
#'   `"previous"` reuses the last accepted step multiplier. When `c2` is
#'   close to 1, a Wolfe search can accept the same small multiplier on
#'   many successive iterations. Avoid `"previous"` with Armijo backtracking,
#'   which can shorten the proposed step but cannot lengthen it.
#'   Plain SD with backtracking also accepts `"BB1"`, `"BB2"` and `"BB-alt"`.
#' @param try_newton_step Adjust calculated initial steps toward a unit step.
#'   See the line search defaults in [mize()].
#' @param ls_max_fn Maximum number of function evaluations allowed during a
#' line search.
#' @param ls_max_gr Maximum number of gradient evaluations allowed during a
#' line search.
#' @param ls_max_fg Maximum number of function or gradient evaluations allowed
#' during a line search.
#' @param ls_max_alpha Maximum value of alpha allowed during line search. Only
#'   applies for `line_search = "more-thuente"`.
#' @param ls_max_alpha_mult Limit the next Wolfe or backtracking proposal to
#'   this multiple of the previous positive step. First-step estimates and
#'   fallbacks to `step0` are exempt.
#' @param ls_safe_cubic (Optional). If `TRUE`, check that cubic
#'   interpolation in the Wolfe line search does not produce too small a value,
#'   using method of Xie and Schlick (2002). Only applies for
#'   `line_search = "more-thuente"`.
#' @param strong_curvature (Optional). If `TRUE` use the strong
#' curvature condition in Wolfe line search. See the 'Line Search' section
#' for details.
#' @param approx_armijo (Optional). If `TRUE` use the approximate Armijo
#' condition in Wolfe line search. See the 'Line Search' section for details.
#' @param mom_type Momentum type. Choose `"classical"`, `"nesterov"` or
#'   `"unified"`. See the Momentum section.
#' @param mom_lambda Fixed unified momentum weight from 0 (classical) to 1
#'   (Nesterov). Supplying it selects `mom_type = "unified"` when `mom_type`
#'   is omitted. Explicitly selecting `"unified"` alone uses 0.5.
#' @param mom_schedule Momentum schedule. See 'Details'.
#' @param mom_init Numeric initial momentum value. Required for the
#' `"ramp"` and `"switch"` momentum schedules.
#' @param mom_final Numeric final momentum value. Required for the
#' `"ramp"` and `"switch"` momentum schedules.
#' @param mom_switch_iter For `mom_schedule` `"switch"` only, the
#' iteration when `mom_init` is changed to `mom_final`.
#' @param use_init_mom Use the scheduled coefficient on the first step and
#'   after a restart instead of forcing it to zero. The exact NAG schedule
#'   determines its own starting coefficient.
#' @param mom_linear_weight Multiply the gradient step by one minus the
#'   current momentum coefficient.
#' @param restart Momentum restart rule, one of `"none"`, `"fn"`, `"gr"`, or
#'   `"speed"`. Requires an active momentum schedule for a restart.
#' @param restart_wait Number of iterations to wait between restarts. Ignored
#' if `restart` is `NULL`.
#' @param max_iter Maximum number of outer iterations. Supply a finite
#'   non-negative integer (default 100). For a caller-controlled loop
#'   with no iteration limit, use [make_mize()] with `max_iter = Inf`.
#' @param max_fn Maximum number of function evaluations. See the 'Convergence'
#' section for details.
#' @param max_gr Maximum number of gradient evaluations. See the 'Convergence'
#' section for details.
#' @param max_fg Maximum combined number of function and gradient evaluations.
#' See the 'Convergence' section for details.
#' @param abs_tol Absolute tolerance for the change in objective value.
#'   Setting `abs_tol = NULL` also disables `rel_tol` unless you set it
#'   separately. With both disabled, the initial tolerance check skips
#'   the objective. A gradient check can still make the starting point
#'   eligible for selection. Without either observation, the starting
#'   point is excluded from the comparison. See the Convergence section.
#' @param rel_tol Relative tolerance for comparing two function evaluations.
#' See the 'Convergence' section for details.
#' @param progress_tol Upper bound on the last absolute objective change as
#'   a fraction of the net decrease since the first checked objective.
#'   Applies to both `abs_tol` and `rel_tol`. Use `NULL` to omit this
#'   requirement. See the 'Convergence' section of [mize()].
#' @param grad_tol Absolute tolerance for the length (l2-norm) of the gradient
#' vector. See the 'Convergence' section for details.
#' @param ginf_tol Absolute tolerance for the infinity norm (maximum absolute
#' component) of the gradient vector. See the 'Convergence' section for details.
#' @param step_tol Absolute tolerance for the size of the parameter update.
#' See the 'Convergence' section for details.
#' @param check_conv_every Positive integer indicating how often to check
#' convergence. Default is 1, i.e. every iteration. See the 'Convergence'
#' section for details.
#' @param log_every Interval for printing or storing progress. Ignored when
#' both `verbose` and `store_progress` are `FALSE`.
#' If not an integer multiple of `check_conv_every`, it will be set to
#' `check_conv_every`.
#' @param verbose If `TRUE`, log information about the progress of the
#' optimization to the console.
#' @param store_progress If `TRUE`, store available information about the
#' optimization in a data frame and include it in the return value. This option
#' does not independently request objective or gradient calculations. See the
#' 'Progress' section.
#' @param parscale Positive finite divisor for the parameters, either a
#' scalar or one value per parameter. A named vector of length greater
#' than one must match the names and order of `par`. See 'Scaling'.
#' @param fnscale Positive finite scalar divisor for the objective. See
#' 'Scaling' for the units used by the stopping tests and diagnostics.
#' @return A list with components:
#'
#' * `par`: Returned parameters selected by the rules in 'Convergence'.
#' * `nf`, `ng`: Total function and gradient evaluations, including
#'  observations for convergence and final reporting.
#' * `nh`: Total number of accepted Hessian callback evaluations. This is zero
#'  when no `fg$hs` callback was used.
#' * `nhi`: Total accepted calls to `fg$hi` or a directly supplied
#'  preconditioner. Applying a returned operator does not increase this count.
#' * `nhvp`: Total number of accepted `fg$hvp` evaluations. Products estimated
#'  by gradient differences contribute to `ng` and leave `nhvp` at zero.
#' * `f`: Value of the function at the returned value of `par`. This component
#'  is absent when the value is unavailable under the hard-budget behavior
#'  described in the 'Convergence' section.
#' * `best_par`: Explicit alias for `par`, provided so callers can use a
#'  best-versus-last naming convention.
#' * `best_f`: Value of the function at `best_par`. This is the same value as
#'  `f` and is absent under the same budget condition.
#' * `best_iter`: Iteration that supplied `par`. Zero is the starting point.
#' * `best_criterion`: `"fn"` for objective comparison, `"gr"` for a met
#'  gradient-only target or gradient infinity norm comparison, or
#'  `NA_character_` when no usable value was available.
#' * `last_par`: Parameters from the last optimizer state before any final
#'  best-result restoration. This is the same as `par` unless `mize()` returns
#'  an earlier best point.
#' * `last_f`: Value of the function at `last_par` when available. This
#'  component is absent if its value is unavailable under the hard-budget
#'  behavior described in the 'Convergence' section. If `last_par` differs from
#'  `par` and the function value was not already available, this is `NA_real_`.
#' * `g2n`: Optional: the length (Euclidean or l2-norm) of the
#'  gradient vector, evaluated at the returned value of `par`. Calculated
#'  only if `grad_tol` is non-null.
#' * `ginfn`: Optional: the infinity norm (maximum absolute component)
#'  of the gradient vector, evaluated at the returned value of `par`.
#'  Calculated only if `ginf_tol` is non-null.
#' * `iter`: The number of iterations the optimization was carried
#'  out for.
#' * `terminate`: List containing `what`, which identifies the termination
#'  condition, and `val`, which records its observed value or diagnostic detail.
#'  See the 'Convergence' section for more details.
#' * `converged`: Logical value indicating whether `terminate$what` is one of
#'  the tolerance-based convergence criteria.
#' * `status`: Short string classifying the termination reason. One of
#'  `"converged"`, `"budget_exhausted"`, `"failed"`, or `"terminated"`.
#' * `message`: Human-readable summary of the termination reason.
#' * `scaling`: When either scale differs from one, a list containing
#'  `parscale` expanded to one value per parameter, `fnscale` and a
#'  description of the reporting `units`.
#' * `progress`: Optional data frame containing optimization progress and
#'  method-specific diagnostics. Only present if `store_progress` is set to
#'  `TRUE`. See the 'Progress' section. Could get quite large if the
#'  optimization is long and progress is stored regularly.
#'
#' Run `vignette("convergence")` for a worked example of choosing between the
#' best and last result fields.
#' @references
#'
#' Gilbert, J. C., & Nocedal, J. (1992). Global convergence properties of conjugate gradient methods for optimization.
#' *SIAM Journal on optimization*, *2*(1), 21-42.
#'
#' Hager, W. W., & Zhang, H. (2005).
#' A new conjugate gradient method with guaranteed descent and an efficient line search.
#' *SIAM Journal on Optimization*, *16*(1), 170-192.
#' \doi{10.1137/030601880}
#'
#' Hager, W. W., & Zhang, H. (2006).
#' Algorithm 851: CG_DESCENT, a conjugate gradient method with guaranteed descent.
#' *ACM Transactions on Mathematical Software (TOMS)*, *32*(1), 113-137.
#' \doi{10.1145/1132973.1132979}
#'
#' Hager, W. W., & Zhang, H. (2013).
#' The limited memory conjugate gradient method.
#' *SIAM Journal on Optimization*, *23*(4), 2150-2168.
#' \doi{10.1137/120898097}
#'
#' Jacobs, R. A. (1988).
#' Increased rates of convergence through learning rate adaptation.
#' *Neural networks*, *1*(4), 295-307.
#'
#' Janet, J. A., Scoggins, S. M., Schultz, S. M., Snyder, W. E., White, M. W.,
#' & Sutton, J. C. (1998, May).
#' Shocking: An approach to stabilize backprop training with greedy adaptive
#' learning rates.
#' In *1998 IEEE International Joint Conference on Neural Networks Proceedings.*
#' (Vol. 3, pp. 2218-2223). IEEE.
#'
#' Martens, J. (2010, June).
#' Deep learning via Hessian-free optimization.
#' In *Proceedings of the International Conference on Machine Learning.*
#' (Vol. 27, pp. 735-742).
#'
#' More', J. J., & Thuente, D. J. (1994).
#' Line search algorithms with guaranteed sufficient decrease.
#' *ACM Transactions on Mathematical Software (TOMS)*, *20*(3), 286-307.
#'
#' Nocedal, J., Sartenaer, A., & Zhu, C. (2002).
#' On the behavior of the gradient norm in the steepest descent method.
#' *Computational Optimization and Applications*, *22*(1), 5-35.
#'
#' Nocedal, J., & Wright, S. (2006).
#' Numerical optimization.
#' Springer Science & Business Media.
#'
#' O'Donoghue, B., & Candes, E. (2013).
#' Adaptive restart for accelerated gradient schemes.
#' *Foundations of computational mathematics*, *15*(3), 715-732.
#'
#' Schmidt, M. (2005).
#' minFunc: unconstrained differentiable multivariate optimization in Matlab.
#' <https://www.cs.ubc.ca/~schmidtm/Software/minFunc.html>
#'
#' Su, W., Boyd, S., & Candes, E. (2014).
#' A differential equation for modeling Nesterov's accelerated gradient method: theory and insights.
#' In *Advances in Neural Information Processing Systems* (pp. 2510-2518).
#'
#' Sutskever, I. (2013).
#' *Training recurrent neural networks*
#' (Doctoral dissertation, University of Toronto).
#'
#' Sutskever, I., Martens, J., Dahl, G., & Hinton, G. (2013).
#' On the importance of initialization and momentum in deep learning.
#' In *Proceedings of the 30th international conference on machine learning (ICML-13)*
#' (pp. 1139-1147).
#'
#' Xie, D., & Schlick, T. (1999).
#' Remark on Algorithm 702 - The updated truncated Newton minimization package.
#' *ACM Transactions on Mathematical Software (TOMS)*, *25*(1), 108-122.
#'
#' Xie, D., & Schlick, T. (2002).
#' A more lenient stopping rule for line search algorithms.
#' *Optimization Methods and Software*, *17*(4), 683-700.
#' @examples
#' # Function to optimize and starting point defined after creating optimizer
#' rosenbrock_fg <- list(
#'   fn = function(x) {
#'     100 * (x[2] - x[1] * x[1])^2 + (1 - x[1])^2
#'   },
#'   gr = function(x) {
#'     c(
#'       -400 * x[1] * (x[2] - x[1] * x[1]) - 2 * (1 - x[1]),
#'       200 * (x[2] - x[1] * x[1])
#'     )
#'   }
#' )
#' rb0 <- c(-1.2, 1)
#'
#' # Minimize using L-BFGS
#' res <- mize(rb0, rosenbrock_fg, method = "L-BFGS")
#'
#' # Conjugate gradient with Fletcher-Reeves update, tight Wolfe line search
#' res <- mize(rb0, rosenbrock_fg, method = "CG", cg_update = "FR", c2 = 0.1)
#'
#' # Steepest descent with constant momentum = 0.9
#' res <- mize(rb0, rosenbrock_fg, method = "MOM", mom_schedule = 0.9)
#'
#' # Apply half the Nesterov correction with objective restart
#' res <- mize(
#'   rb0, rosenbrock_fg, method = "Momentum", mom_lambda = 0.5,
#'   line_search = "Hager-Zhang", restart = "fn", restart_wait = 1
#' )
#'
#' # Steepest descent with constant momentum in the Nesterov style as described
#' # in papers by Sutskever and Bengio
#' res <- mize(rb0, rosenbrock_fg,
#'   method = "MOM", mom_type = "nesterov",
#'   mom_schedule = 0.9
#' )
#'
#' # Nesterov momentum with adaptive restart comparing function values
#' res <- mize(rb0, rosenbrock_fg,
#'   method = "MOM", mom_type = "nesterov",
#'   mom_schedule = 0.9, restart = "fn"
#' )
#' @export
mize <- function(
  par,
  fg,
  method = "L-BFGS",
  norm_direction = FALSE,
  # L-BFGS
  memory = 5,
  scale_hess = TRUE,
  # CG
  cg_update = "PR+",
  # Preconditioning
  preconditioner = NULL,
  # TN
  tn_init = 0,
  tn_exit = "curvature",
  # NAG
  nest_q = 0, # 1 - SD,
  nest_convex_approx = FALSE,
  nest_burn_in = 0,
  # DBD
  step_up = 1.1,
  step_up_fun = "*",
  step_down = NULL,
  dbd_weight = 0.1,
  # Line Search configuration
  line_search = "More-Thuente",
  c1 = 1e-4,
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
  # Momentum
  mom_type = NULL,
  mom_schedule = NULL,
  mom_init = NULL,
  mom_final = NULL,
  mom_switch_iter = NULL,
  mom_linear_weight = FALSE,
  use_init_mom = FALSE,
  # Adaptive Restart
  restart = NULL,
  restart_wait = 10,
  # Termination criterion
  max_iter = 100,
  max_fn = Inf,
  max_gr = Inf,
  max_fg = Inf,
  abs_tol = sqrt(.Machine$double.eps),
  rel_tol = abs_tol,
  grad_tol = NULL,
  ginf_tol = NULL,
  step_tol = sqrt(.Machine$double.eps),
  check_conv_every = 1,
  log_every = check_conv_every,
  verbose = FALSE,
  store_progress = FALSE,
  nonmonotone_window = 1,
  mom_lambda = NULL,
  parscale = 1,
  fnscale = 1,
  progress_tol = sqrt(.Machine$double.eps)
) {
  problem <- scale_mize_problem(par, fg, parscale, fnscale, preconditioner)
  opt <- make_mize(
    method = method,
    nonmonotone_window = nonmonotone_window,
    norm_direction = norm_direction,
    scale_hess = scale_hess,
    memory = memory,
    cg_update = cg_update,
    preconditioner = problem$preconditioner,
    tn_init = tn_init,
    tn_exit = tn_exit,
    nest_q = nest_q,
    nest_convex_approx = nest_convex_approx,
    nest_burn_in = nest_burn_in,
    use_init_mom = use_init_mom,
    step_up = step_up,
    step_up_fun = step_up_fun,
    step_down = step_down,
    dbd_weight = dbd_weight,
    line_search = line_search,
    step0 = step0,
    c1 = c1,
    c2 = c2,
    step_next_init = step_next_init,
    try_newton_step = try_newton_step,
    ls_max_fn = ls_max_fn,
    ls_max_gr = ls_max_gr,
    ls_max_fg = ls_max_fg,
    ls_max_alpha_mult = ls_max_alpha_mult,
    ls_max_alpha = ls_max_alpha,
    ls_safe_cubic = ls_safe_cubic,
    strong_curvature = strong_curvature,
    approx_armijo = approx_armijo,
    mom_type = mom_type,
    mom_lambda = mom_lambda,
    mom_schedule = mom_schedule,
    mom_init = mom_init,
    mom_final = mom_final,
    mom_switch_iter = mom_switch_iter,
    mom_linear_weight = mom_linear_weight,
    restart = restart,
    restart_wait = restart_wait,
    progress_tol = progress_tol
  )

  res <- opt_loop(
    opt,
    problem$par,
    problem$fg,
    max_iter = max_iter,
    max_fn = max_fn,
    max_gr = max_gr,
    max_fg = max_fg,
    abs_tol = abs_tol,
    rel_tol = rel_tol,
    grad_tol = grad_tol,
    ginf_tol = ginf_tol,
    step_tol = step_tol,
    check_conv_every = check_conv_every,
    log_every = log_every,
    store_progress = store_progress,
    verbose = verbose,
    scaling = problem$scaling
  )

  fit <- Filter(
    Negate(is.null),
    res[c(
      "f",
      "g2n",
      "ginfn",
      "nf",
      "ng",
      "nh",
      "nhi",
      "nhvp",
      "par",
      "best_par",
      "best_f",
      "best_iter",
      "best_criterion",
      "last_par",
      "last_f",
      "iter",
      "converged",
      "status",
      "message",
      "terminate",
      "progress"
    )]
  )
  if (is.null(problem$scaling)) fit else restore_scaled_fit(fit, problem)
}
