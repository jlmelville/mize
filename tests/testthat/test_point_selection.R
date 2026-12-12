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
