mize_is_numeric_scalar <- function(value) {
  is.numeric(value) &&
    length(value) == 1 &&
    is.null(dim(value)) &&
    !is.na(value)
}

mize_validate_count <- function(
  value,
  argument,
  minimum = 0,
  allow_inf = FALSE
) {
  valid_inf <- allow_inf && mize_is_numeric_scalar(value) && value == Inf
  valid_integer <- mize_is_numeric_scalar(value) &&
    is.finite(value) &&
    value >= minimum &&
    value == floor(value)

  if (!valid_inf && !valid_integer) {
    if (allow_inf) {
      stop(
        argument,
        " must be a non-negative integer or Inf",
        call. = FALSE
      )
    }
    qualifier <- if (minimum == 0) "a finite non-negative" else "a positive"
    stop(argument, " must be ", qualifier, " integer", call. = FALSE)
  }

  invisible(value)
}

mize_validate_tolerance <- function(value, argument) {
  if (
    !is.null(value) &&
      (!mize_is_numeric_scalar(value) || !is.finite(value) || value < 0)
  ) {
    stop(
      argument,
      " must be NULL or a finite non-negative numeric scalar",
      call. = FALSE
    )
  }

  invisible(value)
}

mize_validate_convergence_controls <- function(convergence) {
  mize_validate_count(convergence$max_iter, "max_iter", allow_inf = TRUE)
  for (argument in c("max_fn", "max_gr", "max_fg")) {
    mize_validate_count(convergence[[argument]], argument, allow_inf = TRUE)
  }
  for (argument in c(
    "abs_tol",
    "rel_tol",
    "progress_tol",
    "grad_tol",
    "ginf_tol",
    "step_tol"
  )) {
    mize_validate_tolerance(convergence[[argument]], argument)
  }

  invisible(convergence)
}

# Keep match.arg's exact and unambiguous partial matches. Report the
# public argument even when the caller uses a different name internally.
mize_match_choice <- function(value, argument, choices, ignore_case = TRUE) {
  force(value)
  tryCatch(
    match.arg(if (ignore_case) tolower(value) else value, choices),
    error = function(e) {
      if (length(value) != 1L) {
        stop(argument, " must have length 1", call. = FALSE)
      }
      stop(
        argument,
        " is invalid or ambiguous. Choices include ",
        paste(sQuote(choices), collapse = ", "),
        ".",
        call. = FALSE
      )
    }
  )
}

mize_validate_range <- function(
  value,
  argument,
  left,
  right,
  left_open = FALSE,
  right_open = FALSE,
  left_name = NULL
) {
  valid <- mize_is_numeric_scalar(value) && is.finite(value)
  if (valid) {
    valid_left <- if (left_open) value > left else value >= left
    valid_right <- if (right_open) value < right else value <= right
    valid <- valid_left && valid_right
  }
  if (!valid) {
    stop(
      argument,
      " must be a finite numeric scalar satisfying ",
      if (is.null(left_name)) left else left_name,
      if (left_open) " < " else " <= ",
      argument,
      if (right_open) " < " else " <= ",
      right,
      if (!is.null(left_name)) paste0(" (", left_name, " = ", left, ")"),
      call. = FALSE
    )
  }

  invisible(value)
}

mize_validate_positive_numeric <- function(value, argument, allow_inf = FALSE) {
  valid <- mize_is_numeric_scalar(value) &&
    value > 0 &&
    (is.finite(value) || (allow_inf && value == Inf))
  if (!valid) {
    qualifier <- if (allow_inf) {
      "a positive numeric scalar"
    } else {
      "a positive finite numeric scalar"
    }
    stop(argument, " must be ", qualifier, call. = FALSE)
  }

  invisible(value)
}

mize_validate_finite_numeric <- function(value, argument) {
  if (!mize_is_numeric_scalar(value) || !is.finite(value)) {
    stop(argument, " must be a finite numeric scalar", call. = FALSE)
  }

  invisible(value)
}

mize_validate_flag <- function(value, argument) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(argument, " must be TRUE or FALSE", call. = FALSE)
  }

  invisible(value)
}

# Resolve the selection without calling user code or needing a problem.
preconditioner_config <- function(value = NULL) {
  if (is.function(value)) {
    return(list(type = "custom", build = value))
  }
  if (is.null(value)) {
    value <- ""
  }
  if (is.character(value) && length(value) == 1 && !is.na(value)) {
    type <- tolower(value)
    if (type == "") {
      return(list(type = "none"))
    }
    if (type %in% c("l-bfgs", "hi")) return(list(type = type))
  }
  stop(
    "preconditioner must be NULL, '', 'L-BFGS', 'hi' or a function",
    call. = FALSE
  )
}

mize_validate_initial_par <- function(par) {
  if (!is.numeric(par) || !is.null(dim(par)) || length(par) == 0) {
    stop("par must be a non-empty numeric vector", call. = FALSE)
  }
  if (any(!is.finite(par))) {
    stop("par must contain only finite values", call. = FALSE)
  }

  invisible(par)
}

#' Create an Optimizer
#'
#' Factory function for creating a (possibly uninitialized) optimizer.
#'
#' If the function to be optimized and starting point are not present at
#' creation time, then the optimizer should be initialized using
#' [mize_init()] before being used with [mize_step()].
#'
#' See the documentation to [mize()] for an explanation of all the
#' parameters.
#'
#' Details of the `fg` list containing the function to be optimized and its
#' gradient can be found in the 'Details' section of [mize()]. It is
#' optional for this function, but if it is passed to this function, along with
#' the vector of initial values, `par`, the optimizer will be returned
#' already initialized for this function. Otherwise, [mize_init()]
#' must be called before optimization begins.
#'
#' Additionally, optional convergence parameters may also be passed here, for
#' use with [check_mize_convergence()]. They are optional here if you
#' plan to call [mize_init()] later, or if you want to do your own
#' convergence checking. Both objective tolerances default to `NULL` here.
#' With L-BFGS and More-Thuente, the default `step_next_init` therefore
#' tries 1 after a tie unless you enable either tolerance here or
#' in [mize_init()].
#'
#' @param method Optimization method. See 'Details' of [mize()].
#' @param cg_update Type of update to use for the `"CG"` method. See
#'   "Optimization Methods" in [mize()]. `"HZ2013"` requires unpreconditioned CG.
#'   Ignored if `method` is not `"CG"`.
#' @param preconditioner For CG and TN, use `NULL` (the default) or `""`
#'   for no preconditioning, `"L-BFGS"` to use up to `memory` curvature
#'   pairs, `"hi"` to look up the current problem's `fg$hi`, or a function
#'   as described in [mize()]. A directly supplied function remains part of
#'   the optimizer across [mize_init()] calls. Other methods ignore this
#'   argument.
#' @inheritParams mize
#' @param nest_q NAG momentum parameter. Must take a value between 0 (largest
#'   momentum) and 1 (zero momentum, giving steepest descent). Ignored unless
#'   using the exact `"nsconvex"` schedule.
#' @param nest_convex_approx If `TRUE`, then use an approximation due to
#'   Sutskever for calculating the momentum parameter in the NAG method. Only
#'   applies with the `"nsconvex"` schedule.
#' @param strong_curvature (Optional). If `TRUE` use the strong
#'   curvature condition in Wolfe line search. See the 'Line Search' section of
#'   [mize()] for details.
#' @param approx_armijo (Optional). If `TRUE` use the approximate Armijo
#'   condition in Wolfe line search. See the 'Line Search' section of
#'   [mize()] for details.
#' @param mom_type Momentum type. Choose `"classical"`, `"nesterov"` or
#'   `"unified"`. See the Momentum section of [mize()].
#' @param mom_schedule Momentum schedule. See 'Details' of [mize()].
#' @param par (Optional) Initial values for the function to be optimized over.
#' @param fg (Optional). Function and gradient list. See 'Details' of
#'   [mize()].
#' @param max_iter Maximum number of outer iterations for
#'   [check_mize_convergence()]. Supply a non-negative integer (default
#'   100) or `Inf` to disable the iteration limit.
#' @param max_fn (Optional). Maximum number of function evaluations. See the
#'   'Convergence' section of [mize()] for details.
#' @param max_gr (Optional). Maximum number of gradient evaluations. See the
#'   'Convergence' section of [mize()] for details.
#' @param max_fg (Optional). Maximum number of function or gradient evaluations.
#'   See the 'Convergence' section of [mize()] for details.
#' @param abs_tol Absolute tolerance for a change in objective value.
#'   Disabled by default. When enabled, `progress_tol` also applies.
#' @param rel_tol Relative tolerance for a change in objective value.
#'   Defaults to `abs_tol`. When enabled, `progress_tol` also applies.
#' @param grad_tol (Optional). Absolute tolerance for the length (l2-norm) of
#'   the gradient vector. See the 'Convergence' section of [mize()]
#'   for details.
#' @param ginf_tol (Optional). Absolute tolerance for the infinity norm (maximum
#'   absolute component) of the gradient vector. See the 'Convergence' section
#'   of [mize()] for details.
#' @param step_tol (Optional). Absolute tolerance for the size of the parameter
#'   update. See the 'Convergence' section of [mize()] for details.
#' @export
#' @examples
#' # Function to optimize and starting point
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
#' # Create an optimizer and initialize it for use with the Rosenbrock function
#' opt <- make_mize(method = "L-BFGS", par = rb0, fg = rosenbrock_fg)
#'
#' # Create optimizer without initialization
#' opt <- make_mize(method = "L-BFGS")
#'
#' # Need to call mize_init separately:
#' opt <- mize_init(opt, rb0, rosenbrock_fg)
make_mize <- function(
  method = "L-BFGS",
  norm_direction = FALSE,
  # BFGS
  scale_hess = TRUE,
  memory = 5,
  # CG
  cg_update = "PR+",
  preconditioner = NULL,
  # TN
  tn_init = 0,
  tn_exit = "curvature",
  # NAG
  nest_q = 0,
  nest_convex_approx = FALSE,
  nest_burn_in = 0,
  # DBD
  step_up = 1.1,
  step_up_fun = c("*", "+"),
  step_down = NULL,
  dbd_weight = 0.1,
  # Line Search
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
) {
  method <- mize_match_choice(
    method,
    "method",
    c(
      "sd",
      "newton",
      "phess",
      "cg",
      "bfgs",
      "sr1",
      "l-bfgs",
      "nag",
      "momentum",
      "dbd",
      "tn"
    )
  )

  convergence <- list(
    max_iter = max_iter,
    max_fn = max_fn,
    max_gr = max_gr,
    max_fg = max_fg,
    abs_tol = abs_tol,
    rel_tol = rel_tol,
    progress_tol = progress_tol,
    grad_tol = grad_tol,
    ginf_tol = ginf_tol,
    step_tol = step_tol
  )
  mize_validate_convergence_controls(convergence)

  if (method %in% c("cg", "tn")) {
    preconditioner <- preconditioner_config(preconditioner)
  }
  direction <- resolve_direction(
    method = method,
    norm_direction = norm_direction,
    scale_hess = scale_hess,
    memory = memory,
    cg_update = cg_update,
    preconditioner = preconditioner,
    tn_init = tn_init,
    tn_exit = tn_exit
  )
  rule <- resolve_step_rule(
    method,
    line_search,
    step_next_init,
    nonmonotone_window,
    norm_direction,
    mom_schedule
  )
  step <- switch(
    rule,
    adgd = {
      mize_validate_positive_numeric(step0, "step0")
      adaptive_gradient_step(step0)
    },
    dbd = resolve_dbd(
      step0 = step0,
      step_up = step_up,
      step_up_fun = step_up_fun,
      step_down = step_down,
      dbd_weight = dbd_weight,
      mom_schedule = mom_schedule
    ),
    "bold driver" = {
      if (is.null(step0)) {
        step0 <- 1
      }
      mize_validate_positive_numeric(step0, "step0")
      mize_validate_positive_numeric(step_up, "step_up")
      step_down <- resolve_step_down(step_down)
      mize_validate_count(ls_max_fn, "ls_max_fn", allow_inf = TRUE)
      bold_driver(
        inc_mult = step_up,
        dec_mult = step_down,
        init_step_size = step0,
        max_fn = ls_max_fn
      )
    },
    constant = {
      if (!mize_is_numeric_scalar(step0) || !is.finite(step0)) {
        stop(
          "step0 must be a finite numeric scalar when line_search = 'constant'",
          call. = FALSE
        )
      }
      constant_step_size(value = step0)
    },
    resolve_line_search(
      rule = rule,
      method = method,
      c1 = c1,
      c2 = c2,
      step0 = step0,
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
      step_down = step_down,
      nonmonotone_window = nonmonotone_window
    )
  )

  opt <- make_opt(gradient_stage(direction = direction, step_size = step))
  opt <- configure_momentum(
    opt = opt,
    method = method,
    mom_type = mom_type,
    mom_lambda = mom_lambda,
    mom_schedule = mom_schedule,
    mom_init = mom_init,
    mom_final = mom_final,
    mom_switch_iter = mom_switch_iter,
    mom_linear_weight = mom_linear_weight,
    use_init_mom = use_init_mom,
    nest_q = nest_q,
    nest_convex_approx = nest_convex_approx,
    nest_burn_in = nest_burn_in,
    restart = restart,
    restart_wait = restart_wait
  )
  opt$convergence <- convergence
  # Only skip direction calculations that maintain no history of their own.
  # Plain CG records the direction in finish(), after the search.
  opt$allow_direction <- is_single_stage(opt) &&
    is.null(opt$restart_rule) &&
    is_wolfe_rule(rule) &&
    ((method == "cg" && preconditioner$type == "none") ||
      (method == "sd" && !norm_direction))

  # Initialize for specific dataset if par and fg are provided
  if (!is.null(par) && !is.null(fg)) {
    opt <- mize_init(opt, par, fg)
  }

  opt
}


resolve_direction <- function(
  method,
  norm_direction,
  scale_hess,
  memory,
  cg_update,
  preconditioner,
  tn_init,
  tn_exit
) {
  if (
    method == "l-bfgs" ||
      (method %in% c("cg", "tn") && preconditioner$type == "l-bfgs")
  ) {
    mize_validate_count(memory, "memory", minimum = 1)
  }

  if (method %in% c("bfgs", "l-bfgs", "sr1")) {
    mize_validate_flag(scale_hess, "scale_hess")
  }
  switch(
    method,
    sd = ,
    nag = ,
    momentum = ,
    dbd = {
      mize_validate_flag(norm_direction, "norm_direction")
      sd_direction(normalize = norm_direction)
    },
    newton = newton_direction(),
    phess = partial_hessian_direction(),
    cg = {
      updates <- list(
        fr = fr_update,
        cd = cd_update,
        dy = dy_update,
        hs = hs_update,
        "hs+" = hs_plus_update,
        pr = pr_update,
        "pr+" = pr_plus_update,
        ls = ls_update,
        hz = hz_update,
        "hz+" = hz_plus_update,
        hz2013 = hz2013_update,
        prfr = prfr_update
      )
      cg_update <- mize_match_choice(cg_update, "cg_update", names(updates))
      # The general 2013 bound needs the inverse of the supplied operator.
      if (cg_update == "hz2013" && preconditioner$type != "none") {
        stop("cg_update = 'HZ2013' requires unpreconditioned CG", call. = FALSE)
      }
      cg_direction(
        cg_update = updates[[cg_update]],
        preconditioner = preconditioner,
        memory = memory
      )
    },
    bfgs = bfgs_direction(scale_inverse = scale_hess),
    sr1 = sr1_direction(scale_inverse = scale_hess),
    "l-bfgs" = lbfgs_direction(memory = memory, scale_inverse = scale_hess),
    tn = {
      if (
        mize_is_numeric_scalar(tn_init) &&
          is.finite(tn_init) &&
          tn_init == 0
      ) {
        tn_init <- 0
      } else if (
        is.character(tn_init) &&
          length(tn_init) == 1 &&
          !is.na(tn_init) &&
          tolower(tn_init) %in% c("previous", "prev")
      ) {
        tn_init <- "previous"
      } else {
        stop(
          "tn_init must be numeric 0, 'previous', or 'prev' for method TN",
          call. = FALSE
        )
      }
      tn_exit <- mize_match_choice(tn_exit, "tn_exit", c("curvature", "strong"))

      tn_direction(
        init = tn_init,
        exit_criterion = tn_exit,
        preconditioner = preconditioner,
        memory = memory
      )
    },
    stop("Unknown method: '", method, "'")
  )
}

# Bold Driver and DBD both accept the endpoints. Armijo requires strict reduction.
resolve_step_down <- function(step_down) {
  if (is.null(step_down)) {
    return(0.5)
  }
  mize_validate_range(step_down, "step_down", 0, 1)
  step_down
}

resolve_dbd <- function(
  step0,
  step_up,
  step_up_fun,
  step_down,
  dbd_weight,
  mom_schedule
) {
  mize_validate_positive_numeric(step_up, "step_up")
  step_up_fun <- mize_match_choice(
    step_up_fun,
    "step_up_fun",
    c("*", "+"),
    ignore_case = FALSE
  )
  step_down <- resolve_step_down(step_down)
  mize_validate_range(dbd_weight, "dbd_weight", 0, 1)

  if (is.null(step0)) {
    eps_init <- "rasmussen"
  } else if (is.numeric(step0)) {
    mize_validate_positive_numeric(step0, "step0")
    eps_init <- step0
  } else if (
    is.character(step0) &&
      length(step0) == 1L &&
      !is.na(step0)
  ) {
    eps_init <- match_step0(step0)
  } else {
    stop(
      paste(
        "step0 must be a positive finite numeric scalar",
        "or documented initializer for method DBD"
      ),
      call. = FALSE
    )
  }
  delta_bar_delta(
    epsilon = eps_init,
    kappa = step_up,
    kappa_fun = if (step_up_fun == "*") `*` else `+`,
    phi = step_down,
    theta = dbd_weight,
    use_momentum = !is.null(mom_schedule)
  )
}

is_wolfe_rule <- function(rule) {
  rule %in% c("mt", "rasmussen", "schmidt", "hz")
}

resolve_line_search <- function(
  rule,
  method,
  c1,
  c2,
  step0,
  step_next_init,
  try_newton_step,
  ls_max_fn,
  ls_max_gr,
  ls_max_fg,
  ls_max_alpha_mult,
  ls_max_alpha,
  ls_safe_cubic,
  strong_curvature,
  approx_armijo,
  step_down,
  nonmonotone_window
) {
  wolfe <- is_wolfe_rule(rule)
  newton_like <- method %in% c("newton", "phess", "bfgs", "l-bfgs", "tn")
  if (is.null(try_newton_step)) {
    try_newton_step <- newton_like || method == "sr1"
  }
  if (is.numeric(step0)) {
    mize_validate_positive_numeric(step0, "step0")
  }
  mize_validate_range(c1, "c1", 0, 1, left_open = TRUE, right_open = TRUE)
  if (wolfe) {
    if (is.null(c2)) {
      c2 <- if (newton_like) 0.9 else 0.1
    }
    mize_validate_range(
      c2,
      "c2",
      c1,
      1,
      left_open = TRUE,
      right_open = TRUE,
      left_name = "c1"
    )
  }
  mize_validate_count(ls_max_fn, "ls_max_fn", allow_inf = TRUE)
  mize_validate_count(ls_max_gr, "ls_max_gr", allow_inf = TRUE)
  mize_validate_count(ls_max_fg, "ls_max_fg", allow_inf = TRUE)
  mize_validate_positive_numeric(
    ls_max_alpha_mult,
    "ls_max_alpha_mult",
    allow_inf = TRUE
  )
  if (is.numeric(step_next_init)) {
    mize_validate_positive_numeric(step_next_init, "step_next_init")
  }
  if (rule == "mt") {
    mize_validate_positive_numeric(
      ls_max_alpha,
      "ls_max_alpha",
      allow_inf = TRUE
    )
  }
  if (!wolfe && !is.null(step_down)) {
    mize_validate_range(
      step_down,
      "step_down",
      0,
      1,
      left_open = TRUE,
      right_open = TRUE
    )
  }

  # Hager-Zhang uses its own initializers and weak, approximate Wolfe conditions.
  hz <- rule == "hz"
  if (is.null(step0)) {
    step0 <- if (hz) "hz" else "rasmussen"
  }
  # An explicit initializer (including "quadratic") takes precedence.
  unit_on_tie <- method == "l-bfgs" && rule == "mt" && is.null(step_next_init)
  if (is.null(step_next_init)) {
    step_next_init <- if (hz) "hz" else "quad"
  }
  if (wolfe) {
    if (is.null(strong_curvature)) {
      strong_curvature <- !hz
    }
    if (is.null(approx_armijo)) {
      approx_armijo <- hz
    }
    mize_validate_flag(strong_curvature, "strong_curvature")
    mize_validate_flag(approx_armijo, "approx_armijo")
  }

  search <- switch(
    rule,
    mt = {
      mize_validate_flag(ls_safe_cubic, "ls_safe_cubic")
      make_wolfe_line_search(
        core = run_more_thuente_search,
        armijo_constant = c1,
        curvature_constant = c2,
        strong_curvature = strong_curvature,
        approximate_armijo = approx_armijo,
        method_policy = make_more_thuente_policy(
          alpha_max = ls_max_alpha,
          safeguard_cubic = ls_safe_cubic
        )
      )
    },
    backtracking = make_schmidt_armijo_search(c1, step_down),
    {
      make_search <- switch(
        rule,
        hz = make_hager_zhang_search,
        schmidt = make_schmidt_wolfe_search,
        rasmussen = make_rasmussen_wolfe_search
      )
      make_search(
        armijo_constant = c1,
        curvature_constant = c2,
        strong_curvature = strong_curvature,
        approximate_armijo = approx_armijo
      )
    }
  )
  line_search(
    search_line = search,
    name = switch(
      rule,
      mt = "more-thuente",
      hz = "hager-zhang",
      backtracking = "schmidt_armijo",
      rule
    ),
    initializer = step_next_init,
    unit_on_tie = unit_on_tie,
    initial_step_length = step0,
    try_newton_step = try_newton_step,
    local_function_evaluation_limit = ls_max_fn,
    local_gradient_evaluation_limit = ls_max_gr,
    local_combined_evaluation_limit = ls_max_fg,
    max_alpha_mult = ls_max_alpha_mult,
    trial_needs_gradient = wolfe || is.null(step_down),
    window = nonmonotone_window
  )
}

configure_momentum <- function(
  opt,
  method,
  mom_type,
  mom_lambda,
  mom_schedule,
  mom_init,
  mom_final,
  mom_switch_iter,
  mom_linear_weight,
  use_init_mom,
  nest_q,
  nest_convex_approx,
  nest_burn_in,
  restart,
  restart_wait
) {
  lambda <- resolve_momentum_lambda(method, mom_type, mom_lambda, mom_schedule)
  if (is.null(mom_schedule)) {
    if (method == "nag") {
      mom_schedule <- "nsconvex"
    }
    if (method == "momentum") mom_schedule <- 0.9
  }

  if (!is.null(mom_schedule)) {
    mize_validate_flag(use_init_mom, "use_init_mom")
    mize_validate_flag(mom_linear_weight, "mom_linear_weight")
    if (is.numeric(mom_schedule)) {
      mize_validate_finite_numeric(mom_schedule, "mom_schedule")
      # A statically zero schedule also disables adaptive restart.
      if (method == "momentum" && lambda == 0 && mom_schedule == 0) {
        return(opt)
      }
      mom_step <- make_momentum_step(
        mu_fn = make_constant(value = mom_schedule),
        use_init_mom = use_init_mom
      )
    } else if (is.function(mom_schedule)) {
      mom_step <- make_momentum_step(
        mu_fn = make_user_momentum_schedule(mom_schedule),
        use_init_mom = use_init_mom
      )
    } else {
      mom_schedule <- mize_match_choice(
        mom_schedule,
        "mom_schedule",
        c("ramp", "switch", "nsconvex")
      )
      if (mom_schedule == "switch") {
        mize_validate_count(mom_switch_iter, "mom_switch_iter")
      }
      if (mom_schedule %in% c("ramp", "switch")) {
        mize_validate_finite_numeric(mom_init, "mom_init")
        mize_validate_finite_numeric(mom_final, "mom_final")
      }
      if (mom_schedule == "nsconvex") {
        mize_validate_flag(nest_convex_approx, "nest_convex_approx")
        mize_validate_count(nest_burn_in, "nest_burn_in")
        if (!nest_convex_approx) {
          mize_validate_range(nest_q, "nest_q", 0, 1)
        }
        if (method == "nag" && !nest_convex_approx && nest_q == 1) {
          return(opt)
        }
      }

      mom_step <- switch(
        mom_schedule,
        ramp = make_momentum_step(
          make_ramp(
            init_value = mom_init,
            final_value = mom_final,
            wait = ifelse(use_init_mom, 0, 1)
          ),
          use_init_mom = use_init_mom
        ),
        "switch" = make_momentum_step(
          make_switch(
            init_value = mom_init,
            final_value = mom_final,
            switch_iter = mom_switch_iter
          ),
          use_init_mom = use_init_mom
        ),
        nsconvex = nesterov_step(
          burn_in = nest_burn_in,
          q = if (nest_convex_approx) 0 else nest_q,
          use_approx = nest_convex_approx,
          use_init_mu = use_init_mom
        )
      )
    }

    mom_direction <- if (lambda == 0) {
      momentum_direction()
    } else {
      nesterov_momentum_direction(lambda)
    }
    mom_stage <- momentum_stage(
      direction = mom_direction,
      step_size = mom_step
    )

    opt <- append_stage(opt, mom_stage)

    if (mom_linear_weight) {
      opt <- append_stage(opt, momentum_correction_stage())
    }
  }

  # Adaptive Restart
  if (!is.null(restart)) {
    restart <- mize_match_choice(
      restart,
      "restart",
      c("none", "fn", "gr", "speed")
    )
    if (restart != "none") {
      mize_validate_count(restart_wait, "restart_wait", minimum = 1)
      opt <- adaptive_restart(opt, restart, wait = restart_wait)
    }
  }

  opt
}

resolve_momentum_lambda <- function(
  method,
  mom_type,
  mom_lambda,
  mom_schedule
) {
  if (is.null(mom_type)) {
    mom_type <- if (is.null(mom_lambda)) "classical" else "unified"
  }
  type <- mize_match_choice(
    mom_type,
    "mom_type",
    c("classical", "nesterov", "unified")
  )
  if (type != "unified") {
    if (!is.null(mom_lambda)) {
      stop("mom_lambda requires unified momentum", call. = FALSE)
    }
    return(if (method == "nag" || type == "nesterov") 1 else 0)
  }
  if (method == "nag") {
    stop(
      "NAG uses Nesterov momentum. For unified momentum with its schedule, ",
      "use method = 'Momentum' and mom_schedule = 'nsconvex'",
      call. = FALSE
    )
  }
  if (method != "momentum" && is.null(mom_schedule)) {
    stop(
      "Unified momentum requires a mom_schedule or method = 'Momentum'",
      call. = FALSE
    )
  }
  if (is.null(mom_lambda)) {
    return(0.5)
  }
  mize_validate_range(mom_lambda, "mom_lambda", 0, 1)
  mom_lambda
}

resolve_step_rule <- function(
  method,
  line_search,
  step_next_init,
  window,
  norm_direction,
  mom_schedule
) {
  mize_validate_count(window, "nonmonotone_window", minimum = 1)
  if (window > .Machine$integer.max) {
    stop("nonmonotone_window exceeds the maximum integer", call. = FALSE)
  }
  # AdGD requires its full name so "a" continues to select Armijo.
  adgd <- is.character(line_search) &&
    identical(tolower(unname(line_search)), "adgd")
  spectral_search <- is_bb_rule(step_next_init) || window > 1
  if (adgd || spectral_search) {
    if (method != "sd" || norm_direction || !is.null(mom_schedule)) {
      stop(
        "AdGD, BB and windowed Armijo require unnormalized SD without momentum",
        call. = FALSE
      )
    }
  }
  if (method == "dbd") {
    return("dbd")
  }
  if (adgd) {
    if (!is.null(step_next_init)) {
      stop(
        "AdGD chooses its own steps after step0. Omit step_next_init.",
        call. = FALSE
      )
    }
    if (window > 1) {
      stop("nonmonotone_window > 1 requires backtracking", call. = FALSE)
    }
    return("adgd")
  }
  name <- mize_match_choice(
    line_search,
    "line_search",
    c(
      "more-thuente",
      "mt",
      "rasmussen",
      "bold driver",
      "backtracking",
      "constant",
      "schmidt",
      "minfunc",
      "armijo",
      "hager-zhang",
      "hz"
    )
  )
  search <- switch(
    name,
    "hager-zhang" = "hz",
    "more-thuente" = "mt",
    minfunc = "schmidt",
    armijo = "backtracking",
    name
  )
  if (spectral_search && search != "backtracking") {
    stop("BB and nonmonotone_window > 1 require backtracking", call. = FALSE)
  }
  search
}
