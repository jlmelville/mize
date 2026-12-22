cg_updates <- c(
  "FR",
  "CD",
  "DY",
  "HS",
  "HS+",
  "PR",
  "PR+",
  "LS",
  "HZ",
  "HZ+",
  "HZ2013",
  "PRFR"
)

test_that("CG keeps the conjugate direction when the loss is scaled down", {
  fg <- list(
    fn = function(x) (x[1]^2 + 3 * x[2]^2) / 2,
    gr = function(x) c(x[1], 3 * x[2])
  )
  # The exact first step gives orthogonal gradients (3, 3) and (1.5, -1.5).
  # Every update has beta = 1/4, even when the products are smaller than eps.
  for (update in cg_updates) {
    for (s in c(1, 2^30)) {
      fit <- mize(
        c(3, 1),
        fg,
        method = "CG",
        cg_update = update,
        fnscale = s,
        line_search = "constant",
        step0 = s / 2,
        max_iter = 2,
        abs_tol = NULL,
        step_tol = NULL
      )
      expect_equal(fit$last_par, c(3, -1) / 8, info = paste(update, s))
    }
  }
})

test_that("default CG reaches the same gradient target in original units", {
  fg <- rosenbrock_fg[c("fn", "gr")]
  for (s in c(1, 1e4, 1e6)) {
    fit <- mize(
      rb0,
      fg,
      method = "CG",
      fnscale = s,
      ginf_tol = 1e-6 / s,
      abs_tol = NULL,
      step_tol = NULL,
      max_iter = 100
    )
    expect_identical(fit$terminate$what, "ginf_tol", info = paste("fnscale", s))
    expect_lte(max(abs(fg$gr(fit$par))), 1e-6)
  }
})

test_that("CG restarts when the gradient difference gives a zero denominator", {
  fg <- list(fn = function(x) x, gr = function(x) 1)
  for (update in c("DY", "HS", "HS+", "HZ", "HZ+")) {
    fit <- mize(
      0,
      fg,
      method = "CG",
      cg_update = update,
      line_search = "constant",
      step0 = 1,
      max_iter = 2
    )
    expect_equal(fit$last_par, -2, info = update)
  }
})

test_that("CG restarts when recurrence arithmetic is unusable", {
  # Isolate coefficient, candidate-vector, and slope overflow before line search.
  cases <- list(
    list(g = 1e200, old = 1e200, p = -1),
    list(g = 1e200, old = 1, p = -1),
    list(g = 1e150, old = 1, p = -1e200),
    list(g = 1e100, old = 1, p = -1e100)
  )
  for (update in list(fr_update, prfr_update)) {
    for (case in cases) {
      direction <- cg_direction(cg_update = update)
      direction$pm_old <- case$p
      opt <- list(
        cache = list(gr_curr = case$g, gr_curr_iter = 2, gr_old = case$old)
      )
      result <- direction$calculate(opt, list(), direction, 0, list(), 2)
      expect_equal(result$sub_stage$value, -case$g)
    }
  }
})

test_that("CG arithmetic fallback is usable or fails explicitly downstream", {
  fg <- list(fn = function(x) sum(x), gr = function(x) rep(1e200, length(x)))
  for (update in cg_updates) {
    result <- mize(
      0,
      fg,
      method = "CG",
      cg_update = update,
      line_search = "const",
      step0 = 1e-200,
      max_iter = 3,
      abs_tol = NULL,
      rel_tol = NULL,
      step_tol = NULL
    )
    expect_equal(result$par, -3, info = update)
    expect_identical(result$terminate$what, "max_iter", info = update)
    result <- mize(0, fg, method = "CG", cg_update = update, max_iter = 3)
    expect_false(result$converged, info = update)
    expect_identical(result$terminate$what, "line_search_failed", info = update)
    expect_identical(
      result$terminate$val,
      "nonfinite_initial_point",
      info = update
    )
  }
})
