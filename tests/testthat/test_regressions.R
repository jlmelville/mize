literal_inverse_bfgs_update <- function(hm, sm, ym) {
  rho <- 1 / dot(ym, sm)
  im <- diag(1, nrow(hm))

  (im - rho * outer(sm, ym)) %*%
    hm %*%
    (im - rho * outer(ym, sm)) +
    rho * outer(sm, sm)
}

bfgs_update_cases <- function() {
  list(
    identity = list(
      hm = diag(2),
      sm = c(1, 0.5),
      ym = c(2, 1)
    ),
    non_diagonal = list(
      hm = matrix(c(2, 0.4, 0.4, 1.5), nrow = 2),
      sm = c(0.5, -1),
      ym = c(1, -2)
    ),
    three_dimensional = list(
      hm = matrix(
        c(
          3,
          0.2,
          -0.4,
          0.2,
          2,
          0.6,
          -0.4,
          0.6,
          1
        ),
        nrow = 3
      ),
      sm = c(0.75, -0.5, 1.25),
      ym = c(1.5, -0.25, 0.8)
    )
  )
}

test_that("Newton direction uses inverse Hessian functions", {
  quadratic_fg <- list(
    fn = function(x) x[1]^2 + 3 * x[2]^2,
    gr = function(x) c(2 * x[1], 6 * x[2])
  )
  inverse_hessians <- list(
    function(x) c(0.5, 1 / 6),
    function(x) diag(c(0.5, 1 / 6))
  )

  for (hi in inverse_hessians) {
    fg <- quadratic_fg
    fg$hi <- hi

    res <- mize(
      c(2, -3),
      fg,
      method = "NEWTON",
      line_search = "constant",
      step0 = 1,
      max_iter = 1,
      check_conv_every = NULL,
      abs_tol = NULL,
      rel_tol = NULL,
      grad_tol = NULL
    )

    expect_equal(as.numeric(res$par), c(0, 0), tolerance = 1e-12)
  }
})

test_that("make_mize validates public configuration values", {
  cases <- list(
    list(args = list(memory = 0), pattern = "memory"),
    list(
      args = list(method = "NAG", nest_q = -0.1),
      pattern = "nest_q"
    ),
    list(
      args = list(method = "NAG", nest_burn_in = -1),
      pattern = "nest_burn_in"
    ),
    list(args = list(method = "DBD", step_up = 0), pattern = "step_up"),
    list(
      args = list(method = "DBD", step_down = -0.1),
      pattern = "step_down"
    ),
    list(
      args = list(method = "DBD", dbd_weight = -0.1),
      pattern = "dbd_weight"
    ),
    list(args = list(c1 = -0.1), pattern = "c1"),
    list(
      args = list(c1 = 0.5, c2 = 0.4),
      pattern = "c2"
    ),
    list(
      args = list(ls_max_fn = -1),
      pattern = "ls_max_fn"
    ),
    list(
      args = list(ls_max_gr = -1),
      pattern = "ls_max_gr"
    ),
    list(
      args = list(ls_max_fg = -1),
      pattern = "ls_max_fg"
    ),
    list(
      args = list(ls_max_alpha_mult = 0),
      pattern = "ls_max_alpha_mult"
    ),
    list(
      args = list(ls_max_alpha = 0),
      pattern = "ls_max_alpha"
    ),
    list(
      args = list(method = "NAG", restart = "fn", restart_wait = 0),
      pattern = "restart_wait"
    ),
    list(
      args = list(step_next_init = 0),
      pattern = "step_next_init"
    )
  )

  for (case in cases) {
    expect_error(do.call(make_mize, case$args), case$pattern)
  }
})

test_that("BFGS update skips bad curvature pairs", {
  hm <- matrix(c(2, 0.25, 0.25, 1), nrow = 2)

  expect_identical(
    bfgs_update(hm, sm = c(1, 0), ym = c(-1, 0)),
    hm
  )
  expect_identical(
    bfgs_update(hm, sm = c(1, 0), ym = c(1e-12, 1)),
    hm
  )
})

test_that("BFGS update agrees with the literal inverse formula", {
  # Different operation order can move the final few bits. For these small,
  # well-scaled cases, 1e-13 is tight while allowing ordinary BLAS rounding.
  equivalence_tolerance <- 1e-13

  for (case_name in names(bfgs_update_cases())) {
    case <- bfgs_update_cases()[[case_name]]

    expected <- literal_inverse_bfgs_update(
      case$hm,
      case$sm,
      case$ym
    )
    actual <- bfgs_update(case$hm, case$sm, case$ym)

    expect_equal(
      actual,
      expected,
      tolerance = equivalence_tolerance,
      info = case_name
    )
  }
})

test_that("accepted BFGS updates remain numerically symmetric", {
  for (case_name in names(bfgs_update_cases())) {
    case <- bfgs_update_cases()[[case_name]]
    updated <- bfgs_update(case$hm, case$sm, case$ym)

    expect_equal(updated, t(updated), tolerance = 1e-14, info = case_name)
  }
})

test_that("a positive-definite BFGS update gives a descent direction", {
  hm <- matrix(c(2, 0.4, 0.4, 1.5), nrow = 2)
  updated <- bfgs_update(
    hm,
    sm = c(0.5, -1),
    ym = c(1, -2)
  )
  gm <- c(2, -1)
  direction <- as.vector(-updated %*% gm)

  expect_lt(dot(gm, direction), 0)
})

test_that("L-BFGS memory trimming keeps only the newest updates", {
  state <- list(
    memory = 1,
    sms = list(c(1, 0)),
    yms = list(c(2, 0)),
    rhos = list(0.5)
  )

  state <- lbfgs_memory_update(state, ym = c(0, 2), sm = c(0, 1))

  expect_length(state$sms, 1)
  expect_equal(state$sms[[1]], c(0, 1))
  expect_equal(state$yms[[1]], c(0, 2))
  expect_equal(state$rhos[[1]], 0.5)

  state <- list(
    memory = 2,
    sms = list(c(1, 0), c(0, 1)),
    yms = list(c(2, 0), c(0, 2)),
    rhos = list(0.5, 0.5)
  )

  state <- lbfgs_memory_update(state, ym = c(2, 2), sm = c(1, 1))

  expect_length(state$sms, 2)
  expect_equal(state$sms[[1]], c(0, 1))
  expect_equal(state$sms[[2]], c(1, 1))
  expect_equal(state$yms[[1]], c(0, 2))
  expect_equal(state$yms[[2]], c(2, 2))
  expect_equal(state$rhos[[1]], 0.5)
  expect_equal(state$rhos[[2]], 0.25)
})

test_that("L-BFGS memory update skips bad curvature pairs", {
  state <- list(
    memory = 2,
    sms = list(c(1, 0)),
    yms = list(c(2, 0)),
    rhos = list(0.5)
  )

  expect_equal(
    lbfgs_memory_update(state, ym = c(-1, 0), sm = c(1, 0)),
    state
  )
  expect_equal(
    lbfgs_memory_update(state, ym = c(1e-12, 1), sm = c(1, 0)),
    state
  )
})

test_that("L-BFGS preserves the reciprocal when dot products nearly cancel", {
  sm <- c(1, 1, 1)
  ym <- c(1e8, 1e-8, -1e8 + 10)
  state <- lbfgs_memory_update(lbfgs_history(1), ym, sm)

  expect_identical(state$sms, list(sm))
  expect_identical(state$yms, list(ym))
  expect_identical(state$rhos, list(1 / sum(ym * sm)))
})

test_that("L-BFGS retains the relative curvature cutoff across scales", {
  state <- lbfgs_memory_update(lbfgs_history(1), c(0, 2), c(0, 1))
  for (scale in c(1e-180, 1, 1e180)) {
    sm <- scale * c(1, 0)
    below <- scale * c(1e-8 * (1 - 1e-7), 1)
    above <- scale * c(1e-8 * (1 + 1e-7), 1)
    expect_identical(lbfgs_memory_update(state, below, sm), state)

    # A pair just above the cutoff must still displace the old pair.
    expected <- bfgs_pair(sm, above)
    updated <- lbfgs_memory_update(state, above, sm)
    expect_identical(updated$sms, list(expected$s))
    expect_identical(updated$yms, list(expected$y))
    expect_identical(updated$rhos, list(expected$rho))
  }
})

test_that("L-BFGS skips unusable pairs without disturbing its history", {
  state <- lbfgs_memory_update(lbfgs_history(1), c(0, 2), c(0, 1))
  for (ym in list(c(0, 0), c(Inf, 1), c(NA_real_, 1), c(1e-200, 0))) {
    expect_identical(lbfgs_memory_update(state, ym, c(1, 0)), state)
  }
})

test_that("L-BFGS supports memory of one through the public API", {
  res <- mize(
    rb0,
    rosen_no_hess,
    method = "L-BFGS",
    memory = 1,
    max_iter = 3,
    line_search = "mo",
    c1 = 5e-10,
    c2 = 1e-9,
    step0 = "scipy",
    step_next_init = "q",
    scale_hess = FALSE,
    grad_tol = 1e-5
  )

  expect_true(is.finite(res$f))
})

test_that("rejected first L-BFGS pairs use an empty-history fallback", {
  constant_gradient_fg <- list(
    fn = function(x) sum(x),
    gr = function(x) rep(1, length(x))
  )
  configurations <- list(
    list(method = "L-BFGS"),
    list(method = "CG", preconditioner = "L-BFGS"),
    list(method = "TN", preconditioner = "L-BFGS")
  )

  for (configuration in configurations) {
    res <- do.call(
      mize,
      c(
        list(
          par = c(1, -1),
          fg = constant_gradient_fg,
          line_search = "constant",
          step0 = 0.25,
          max_iter = 2,
          check_conv_every = NULL,
          abs_tol = NULL,
          rel_tol = NULL,
          grad_tol = NULL,
          ginf_tol = NULL,
          step_tol = NULL
        ),
        configuration
      )
    )

    expect_equal(res$par, c(0.5, -1.5), info = configuration$method)
    expect_true(all(is.finite(res$par)), info = configuration$method)
  }
})

test_that("empty L-BFGS history honors the user inverse Hessian", {
  constant_gradient_fg <- list(
    fn = function(x) sum(x),
    gr = function(x) rep(1, length(x)),
    hi = function(x) c(2, 0.5)
  )

  res <- mize(
    c(1, -1),
    constant_gradient_fg,
    method = "L-BFGS",
    line_search = "constant",
    step0 = 0.25,
    max_iter = 2,
    check_conv_every = NULL,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL,
    step_tol = NULL
  )

  expect_equal(res$par, c(0, -1.25))
})

test_that("SR1 falls back from a non-descent initial inverse Hessian", {
  quadratic_fg <- list(
    fn = function(x) sum(x^2) / 2,
    gr = function(x) x
  )
  inverse_hessians <- list(
    function(x) c(0, 0),
    function(x) matrix(0, nrow = 2, ncol = 2),
    function(x) c(-1, -1),
    function(x) -diag(2)
  )

  for (hi in inverse_hessians) {
    fg <- quadratic_fg
    fg$hi <- hi

    res <- mize(
      c(1, 2),
      fg,
      method = "SR1",
      line_search = "constant",
      step0 = 0.25,
      max_iter = 1,
      check_conv_every = NULL,
      abs_tol = NULL,
      rel_tol = NULL,
      grad_tol = NULL,
      ginf_tol = NULL,
      step_tol = NULL
    )

    expect_equal(res$par, c(0.75, 1.5))
    expect_true(all(is.finite(res$par)))
  }
})

test_that("SR1 uses the BFGS direction when its update gives a zero step", {
  # From (0, 0) the first step is (1, 0). The SR1 inverse becomes
  # diag(1, 0), which annihilates the new gradient (0, 1).
  fg <- list(
    fn = function(x) (x[1] + x[2])^2 / 2 + x[2]^2 / 2 - x[1],
    gr = function(x) c(x[1] + x[2] - 1, x[1] + 2 * x[2])
  )
  opt <- make_mize(
    "SR1",
    par = c(0, 0),
    fg = fg,
    scale_hess = FALSE,
    line_search = "constant",
    step0 = 1
  )
  first <- mize_step(opt, c(0, 0), fg)
  second <- mize_step(first$opt, first$par, fg)
  direction <- second$opt$stages$gradient_descent$direction
  expect_identical(direction$value, c(1, -1))
  expect_equal(direction$hm, matrix(c(2, -1, -1, 1), 2))
  expect_identical(second$par, c(2, -1))
})

test_that("SR1 does not scale its initial Hessian without curvature", {
  constant_gradient_fg <- list(
    fn = function(x) sum(x),
    gr = function(x) rep(1, length(x))
  )

  res <- mize(
    c(1, -1),
    constant_gradient_fg,
    method = "SR1",
    line_search = "constant",
    step0 = 0.25,
    scale_hess = TRUE,
    max_iter = 2,
    check_conv_every = NULL,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL,
    step_tol = NULL
  )

  expect_equal(res$par, c(0.5, -1.5))
  expect_true(all(is.finite(res$par)))
})

test_that("SR1 rejects invalid initial inverse Hessians informatively", {
  quadratic_fg <- list(
    fn = function(x) sum(x^2) / 2,
    gr = function(x) x
  )
  invalid_inverse_hessians <- list(
    function(x) "invalid",
    function(x) 1,
    function(x) matrix(1, nrow = 2, ncol = 3),
    function(x) c(1, Inf),
    function(x) matrix(c(1, 0, 0, NA_real_), nrow = 2),
    function(x) matrix(c(1, 0, 0.25, 1), nrow = 2)
  )

  for (hi in invalid_inverse_hessians) {
    fg <- quadratic_fg
    fg$hi <- hi

    expect_error(
      mize(
        c(1, 2),
        fg,
        method = "SR1",
        line_search = "constant",
        step0 = 0.25,
        max_iter = 1,
        check_conv_every = NULL,
        abs_tol = NULL,
        rel_tol = NULL,
        grad_tol = NULL,
        ginf_tol = NULL,
        step_tol = NULL
      ),
      "fg\\$hi\\(par\\) must return a finite"
    )
  }
})

test_that("store_progress records infinity gradient norm", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "SD",
    max_iter = 1,
    line_search = "const",
    step0 = 0.0001,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = 1e-5,
    store_progress = TRUE
  )

  expect_true("ginfn" %in% names(res$progress))
  expect_false("ginf" %in% names(res$progress))
  expect_true(all(is.finite(res$progress$ginfn)))
})

test_that("Delta-Bar-Delta numeric step0 initializes epsilon vector", {
  opt <- make_mize(method = "DBD", step0 = 0.25)
  opt <- mize_init(opt, rb0, rosenbrock_fg)

  expect_equal(
    opt$stages$gradient_descent$step_size$value,
    rep(0.25, length(rb0))
  )
})

test_that("function-valued momentum schedules may take iteration only", {
  seen <- c()
  schedule <- function(iter) {
    seen <<- c(seen, iter)
    0.5
  }

  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "MOM",
    line_search = "const",
    step0 = 0.001,
    mom_schedule = schedule,
    max_iter = 3,
    check_conv_every = 1,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    store_progress = TRUE
  )

  expect_equal(seen, c(2, 3))
  expect_equal(tail(res$progress$mu, 1), 0.5)
})

test_that("function-valued momentum schedules may still take max_iter", {
  res <- mize(
    rb0,
    rosenbrock_fg,
    method = "MOM",
    line_search = "const",
    step0 = 0.001,
    mom_schedule = function(iter, max_iter) iter / max_iter,
    use_init_mom = TRUE,
    max_iter = 2,
    check_conv_every = 1,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    store_progress = TRUE
  )

  expect_equal(tail(res$progress$mu, 1), 1)
})

test_that("CG supplies the current preconditioned gradient to compound updates", {
  # With P = diag(1, 4) the first direction is (-3, -6). After the
  # exact first step both formulas give beta = 1/4, including at small scale.
  fg <- list(
    fn = function(x) (x[1]^2 + 0.75 * x[2]^2) / 2,
    gr = function(x) c(x[1], 0.75 * x[2]),
    hi = function(x) c(1, 4)
  )
  for (update in c("HZ+", "PRFR")) {
    fit <- mize(
      c(3, 2),
      fg,
      method = "CG",
      cg_update = update,
      preconditioner = "hi",
      line_search = "constant",
      step0 = 0.5,
      fnscale = 2^60,
      max_iter = 2,
      abs_tol = NULL,
      step_tol = NULL
    )
    expect_equal(fit$last_par, c(3, -2) / 8, info = update)
  }
})

test_that("relative function convergence handles zero baselines", {
  fit <- function(step, offset) {
    mize(
      1,
      list(fn = function(x) x^2 / 2 - offset, gr = identity),
      method = "SD",
      line_search = "constant",
      step0 = step,
      abs_tol = NULL,
      rel_tol = 2,
      progress_tol = NULL,
      max_iter = 1
    )$terminate
  }

  # The step to -1 ties at zero. The steps to 0 have only one zero endpoint.
  expect_equal(fit(2, 0.5), list(what = "rel_tol", val = 0))
  expect_identical(fit(1, 0.5)$what, "max_iter")
  expect_identical(fit(1, 0)$what, "max_iter")
})

test_that("best gradient restore does not cache an infinite function value", {
  double_well <- list(
    fn = function(x) {
      (x[1]^2 - 1)^2
    },
    gr = function(x) {
      4 * x[1] * (x[1]^2 - 1)
    }
  )

  res <- mize(
    c(1.2),
    double_well,
    method = "SD",
    line_search = "constant",
    step0 = 0.3,
    max_iter = 3,
    check_conv_every = 1,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = 0
  )

  expect_true(is.finite(res$f))
  expect_equal(res$f, double_well$fn(res$par))
  expect_equal(res$par, 1.028033, tolerance = 1e-6)
})

test_that("mize restores the initial point after a worsening constant step", {
  quadratic_fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) 2 * x
  )

  res <- mize(
    c(1),
    quadratic_fg,
    method = "SD",
    line_search = "constant",
    step0 = 2,
    max_iter = 1,
    check_conv_every = 2,
    store_progress = TRUE,
    abs_tol = 0,
    rel_tol = NULL,
    grad_tol = NULL,
    step_tol = NULL
  )

  expect_equal(res$par, 1)
  expect_equal(res$f, 1)
  expect_equal(res$best_par, 1)
  expect_equal(res$best_f, 1)
  expect_equal(res$last_par, -3)
  expect_equal(res$last_f, 9)
})

test_that("stale current caches do not corrupt best-result tracking", {
  quadratic_fg <- list(
    fn = function(x) sum(x^2),
    gr = function(x) 2 * x
  )

  stale_opts <- list(
    function(opt) {
      opt$cache$fn_curr <- -100
      opt$cache$fn_curr_iter <- "invalid"
      opt
    },
    function(opt) {
      opt$cache$gr_curr <- 0
      opt$cache$gr_curr_iter <- "invalid"
      opt
    }
  )

  for (make_stale in stale_opts) {
    opt <- make_mize(
      method = "SD",
      line_search = "constant",
      step0 = 0.1,
      abs_tol = NULL,
      rel_tol = NULL,
      grad_tol = NULL,
      step_tol = NULL
    )
    opt <- mize_init(opt, c(1), quadratic_fg)
    opt <- make_stale(opt)

    res <- opt_loop(
      opt,
      c(1),
      quadratic_fg,
      max_iter = 1,
      check_conv_every = NULL,
      abs_tol = NULL,
      rel_tol = NULL,
      grad_tol = NULL,
      step_tol = NULL
    )

    expect_equal(res$par, 0.8)
    expect_equal(res$f, 0.64)
  }
})

test_that("mize_step_summary can request the new gradient and both norms", {
  quadratic_fg <- list(
    fn = function(x) {
      sum(x^2)
    },
    gr = function(x) {
      2 * x
    }
  )
  opt <- make_mize(
    method = "SD",
    line_search = "constant",
    step0 = 0.1,
    par = c(1, -2),
    fg = quadratic_fg,
    abs_tol = NULL,
    rel_tol = NULL,
    grad_tol = NULL,
    ginf_tol = NULL
  )
  step <- mize_step(opt, c(1, -2), quadratic_fg)

  default_summary <- mize_step_summary(step$opt, step$par, quadratic_fg)
  expect_null(default_summary$g2n)
  expect_null(default_summary$ginfn)
  expect_equal(default_summary$ng, step$ng)

  forced_summary <- mize_step_summary(
    step$opt,
    step$par,
    quadratic_fg,
    calc_gr = TRUE
  )
  grad <- quadratic_fg$gr(step$par)
  expect_equal(forced_summary[["g"]], grad)
  expect_equal(forced_summary$g2n, norm2(grad))
  expect_equal(forced_summary$ginfn, norm_inf(grad))
  expect_equal(forced_summary$ng, step$ng + 1)
})

test_that("verbose requires convergence checks to define logging cadence", {
  expect_error(
    mize(
      rb0,
      rosenbrock_fg,
      method = "SD",
      line_search = "constant",
      step0 = 0.0001,
      max_iter = 1,
      check_conv_every = NULL,
      verbose = TRUE
    ),
    "check_conv_every must be non-NULL if verbose is TRUE"
  )
})

test_that("BFGS and L-BFGS recover the same inverse curvature across scales", {
  fg <- list(fn = function(x) 50 * x^2, gr = function(x) 100 * x)
  for (method in c("BFGS", "L-BFGS")) {
    for (scale in c(TRUE, FALSE)) {
      for (x in c(1, 1e-10, 1e-85, 1e-150, 1e140)) {
        opt <- make_mize(
          method,
          par = x,
          fg = fg,
          line_search = "constant",
          step0 = 0.005,
          scale_hess = scale
        )
        first <- mize_step(opt, x, fg)
        second <- mize_step(first$opt, first$par, fg)
        # y = 100 s fixes the inverse secant uniquely, so p = -x.
        ratio <- (second$par - first$par) / (-0.005 * first$par)
        expect_equal(
          ratio,
          1,
          tolerance = 1e-11,
          info = paste(method, scale, x)
        )
      }
    }
  }
})
