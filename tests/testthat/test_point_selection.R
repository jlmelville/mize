point_quadratic <- list(fn = function(x) sum(x^2) / 2, gr = function(x) x)

test_that("stopping and progress use the final transition before restoration", {
  for (bad in c(FALSE, TRUE)) {
    fg <- point_quadratic
    if (bad) {
      fg$fn <- function(x) if (x < -0.35) NaN else x^2 / 2
    }
    for (check in 1:2) {
      result <- mize(
        1,
        fg,
        method = "Momentum",
        line_search = "constant",
        step0 = 0.5,
        mom_schedule = 0.9,
        max_iter = 3,
        check_conv_every = check,
        log_every = 2,
        store_progress = TRUE,
        grad_tol = 0
      )
      expect_equal(result$last_par, -0.73)
      expect_equal(result$last_f, fg$fn(-0.73))
      expect_equal(result$progress["3", "f"], result$last_f)
      expect_equal(result$progress["3", "step"], 0.53)
      expect_equal(result$progress["3", "g2n"], 0.73)
      expect_identical(result$terminate$what, if (bad) "fn_inf" else "max_iter")
      expect_equal(result$best_iter, 2)
      expect_identical(result$best_criterion, "fn")
      expect_equal(result$par, -0.2)
      expect_equal(result$f, 0.02)
      expect_equal(result$g2n, 0.2)
    }
  }
})

test_that("logging never controls the initial observations", {
  for (args in list(
    list(
      par = 0,
      fg = list(fn = function(x) (x - 1)^2 / 2, gr = function(x) x - 1),
      method = "DBD",
      step0 = "hz",
      max_iter = 1
    ),
    list(
      par = 1,
      fg = point_quadratic,
      method = "SD",
      line_search = "constant",
      step0 = 0.5,
      max_fn = 1
    ),
    list(par = 0.01, fg = point_quadratic, grad_tol = 0.1)
  )) {
    plain <- do.call(mize, args)
    for (store in c(FALSE, TRUE)) {
      for (verbose in c(FALSE, TRUE)) {
        logged <- suppressMessages(do.call(
          mize,
          c(
            args,
            list(
              verbose = verbose,
              store_progress = store
            )
          )
        ))
        logged$progress <- NULL
        expect_identical(logged, plain)
      }
    }
    if (is.null(args$max_iter)) expect_equal(plain$best_iter, 0)
  }
})

test_that("best selection uses observed values and prefers the latest tie", {
  run <- function(alpha, ...) {
    mize(
      1,
      point_quadratic,
      method = "SD",
      line_search = "constant",
      step0 = alpha,
      max_iter = 1,
      ...
    )
  }
  expect_equal(run(2)$best_iter, 1)
  expect_equal(run(3)$best_iter, 0)
  gr <- run(3, abs_tol = NULL, grad_tol = 0)
  expect_identical(gr$best_criterion, "gr")
  expect_equal(gr$best_iter, 0)
  expect_equal(gr$g2n, 1)
  expect_equal(gr$f, 0.5)
  # Ranking by gradient infinity norm does not request both diagnostics.
  for (tol in c("grad_tol", "ginf_tol")) {
    args <- list(alpha = 0.5, abs_tol = NULL, store_progress = TRUE)
    args[[tol]] <- 0
    selected <- do.call(run, args)
    norm <- if (tol == "grad_tol") "g2n" else "ginfn"
    other <- if (tol == "grad_tol") "ginfn" else "g2n"
    expect_equal(selected[[norm]], 0.5)
    expect_null(selected[[other]])
    expect_null(selected$progress[[other]])
  }
  limited <- run(0.5, max_fg = 2)
  expect_equal(limited$best_iter, 0)
  expect_true(is.na(limited$last_f))
  expect_true(is.na(run(0.5, max_fg = 0)$best_criterion))
})

test_that("missing prior parameters do not imply a stationary point", {
  fg <- point_quadratic
  expect_identical(mize(10, fg, max_iter = 0)$terminate$what, "max_iter")
  opt <- make_mize(
    "SD",
    par = 1,
    fg = fg,
    line_search = "constant",
    step0 = 0.1,
    step_tol = 1e-8
  )
  s <- mize_step(opt, 1, fg)
  info <- mize_step_summary(s$opt, s$par, fg)
  expect_null(info$step)
  expect_false(check_mize_convergence(info)$is_terminated)
})

test_that("a known invalid objective outranks a stationary gradient", {
  fg <- list(fn = function(x) if (x > 0) x^2 / 2 else Inf, gr = function(x) x)
  run <- mize(
    1,
    fg,
    method = "SD",
    line_search = "constant",
    step0 = 1,
    grad_tol = 0
  )
  expect_identical(run$terminate$what, "fn_inf")
  expect_equal(run$par, 1)
  gradient_only <- mize(
    1,
    fg,
    method = "SD",
    line_search = "constant",
    step0 = 1,
    grad_tol = 0,
    abs_tol = NULL,
    store_progress = TRUE
  )
  expect_identical(gradient_only$terminate$what, "fn_inf")
  expect_equal(gradient_only$progress["1", "f"], Inf)
  opt <- make_mize(
    "SD",
    line_search = "constant",
    step0 = 1,
    grad_tol = 0,
    abs_tol = 0,
    par = 1,
    fg = fg
  )
  s <- mize_step(opt, 1, fg)
  info <- mize_step_summary(s$opt, s$par, fg, 1)
  expect_identical(check_mize_convergence(info)$terminate$what, "fn_inf")
})

test_that("a search can supply the initial objective after the first check", {
  x <- c(1, 0.001)
  fg <- list(
    fn = function(z) (z[1]^2 + 100 * z[2]^2) / 2,
    gr = function(z) c(z[1], 100 * z[2])
  )
  # The exact line minimum more than halves f but increases ||g||_inf.
  for (search in c("MT", "Armijo", "bold", "constant")) {
    fit <- mize(
      x,
      fg,
      method = "SD",
      line_search = search,
      step0 = 0.505,
      abs_tol = NULL,
      step_tol = NULL,
      ginf_tol = 1e-6,
      max_iter = 1,
      max_fg = 4
    )
    expect_equal(fit$last_par, c(0.495, -0.0495))
    expect_equal(fit$nf, 2)
    expect_equal(fit$ng, 2)
    expect_null(fit$g2n)
    if (search == "constant") {
      expect_identical(fit$best_criterion, "gr")
      expect_identical(fit$par, x)
    } else {
      expect_identical(fit$best_criterion, "fn")
      expect_equal(fit$best_iter, 1)
      expect_identical(fit$par, fit$last_par)
      expect_lt(fit$f, fg$fn(x) / 2)
      expect_equal(fit$ginfn, 4.95)
    }
  }
})

test_that("a gradient stop distinguishes the stopping and returned iterates", {
  # Nonmonotone Armijo can step uphill to the second well.
  fg <- list(
    fn = function(x) x^2 * (x - 2)^2 + 0.1 * x^2 * (3 - x),
    gr = function(x) 4 * x * (x - 1) * (x - 2) + 0.3 * x * (2 - x)
  )
  run <- function(...) {
    mize(
      -0.5,
      fg,
      method = "SD",
      line_search = "armijo",
      nonmonotone_window = 2,
      step0 = -0.4 / fg$gr(-0.5),
      step_next_init = -2.1 / fg$gr(-0.1),
      ginf_tol = 1e-6,
      max_iter = 2,
      ...
    )
  }
  fit <- run(abs_tol = NULL, step_tol = NULL)
  expect_identical(fit$terminate$what, "ginf_tol")
  expect_identical(fit$best_criterion, "gr")
  expect_equal(fit$par, 2)
  expect_gt(fit$f, fg$fn(-0.1))
  expect_lte(fit$ginfn, 1e-6)
  expect_identical(fit$message, "Gradient infinity norm met ginf_tol.")

  # With change tests enabled the lower first well wins instead.
  expect_length(capture_mize_messages(restored <- run()), 0)
  note <- "Stopped at iteration 2 and returned iteration 1."
  expect_identical(restored$message, paste(fit$message, note))
  expect_equal(c(restored$iter, restored$best_iter), c(2, 1))
  expect_lt(restored$f, restored$last_f)
  expect_lte(restored$terminate$val, 1e-6)
  expect_gt(restored$ginfn, 1e-6)
  messages <- capture_mize_messages(logged <- run(verbose = TRUE))
  expect_identical(tail(messages, 1), note)
  expect_identical(logged, restored)
})

test_that("a smaller infinity norm cannot override a gradient-only 2-norm target", {
  fit <- mize(
    c(1, 3),
    list(fn = function(x) (3 * x[1]^2 + x[2]^2) / 2, gr = function(x) {
      c(3 * x[1], x[2])
    }),
    method = "SD",
    line_search = "constant",
    step0 = 0.75,
    abs_tol = NULL,
    step_tol = NULL,
    grad_tol = 4
  )
  expect_identical(fit$terminate$what, "grad_tol")
  expect_equal(fit$par, c(-1.25, 0.75))
  expect_lte(fit$g2n, 4)
})

test_that("sparse Armijo restores the best loss within the callback budget", {
  for (limit in c(5, Inf)) {
    fit <- mize(
      1,
      point_quadratic,
      method = "SD",
      line_search = "armijo",
      step0 = 0.75,
      step_next_init = 2.5,
      step_down = 0.5,
      nonmonotone_window = 3,
      max_iter = 3,
      max_fg = limit,
      abs_tol = NULL,
      step_tol = NULL,
      ginf_tol = 0,
      check_conv_every = 3
    )
    expect_identical(fit$best_criterion, "fn")
    expect_equal(fit$best_iter, 1)
    expect_equal(fit$par, 0.25)
    expect_equal(fit$f, point_quadratic$fn(fit$par))
    expect_lt(fit$f, fit$last_f)
    if (is.finite(limit)) {
      expect_equal(fit$nf + fit$ng, limit)
      expect_null(fit$ginfn)
      expect_identical(fit$terminate$what, "max_fg")
    } else {
      expect_equal(fit$ginfn, 0.25)
      expect_identical(fit$terminate$what, "max_iter")
    }
  }
})
