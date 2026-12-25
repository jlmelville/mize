expect_control_error <- function(
  pattern,
  ...,
  fg = list(fn = sum, gr = identity)
) {
  expect_error(make_mize(..., par = c(1, 2), fg = fg), pattern)
  expect_error(mize(c(1, 2), fg, ...), pattern)
}

test_that("invalid choices name the public control and show alternatives", {
  expect_control_error("^method .*l-bfgs", method = "LBFGS")
  expect_control_error("^method .*length 1", method = c("CG", "SD"))
  expect_control_error("^method .*sd.*sr1", method = "s")
  expect_control_error("^cg_update .*pr", method = "CG", cg_update = "p")
  expect_control_error(
    "^tn_exit .*curvature.*strong",
    method = "TN",
    tn_exit = "descent"
  )
  expect_control_error("^line_search .*armijo", line_search = "unknown")
  expect_control_error("^step0 .*scipy.*schmidt", step0 = "sc")
  expect_control_error("^step0 .*scipy.*schmidt", method = "DBD", step0 = "sc")
  expect_control_error("^step_next_init .*quadratic", step_next_init = "bad")
  expect_control_error(
    "^step_up_fun .*[*].*[+]",
    method = "DBD",
    step_up_fun = "-"
  )
  expect_control_error("^mom_type .*classical", mom_type = "bad")
  expect_control_error("^mom_schedule .*ramp", mom_schedule = "bad")
  expect_control_error("^restart .*speed", method = "NAG", restart = "bad")
})

test_that("partial choices and ignored controls keep their meaning", {
  fg <- list(fn = function(x) sum(x^2), gr = function(x) 2 * x)
  fit <- function(...) mize(1, fg, max_iter = 2, ...)
  expect_identical(
    fit(
      method = "l-B",
      line_search = "Mo",
      step0 = "sCi",
      step_next_init = "Q",
      cg_update = "bad",
      tn_exit = "bad",
      step_up_fun = "bad"
    ),
    fit(
      method = "L-BFGS",
      line_search = "More-Thuente",
      step0 = "scipy",
      step_next_init = "quadratic"
    )
  )
  expect_identical(
    fit(method = "DBD", line_search = "ignored", step0 = "RaS"),
    fit(method = "DBD", step0 = "rasmussen", step_up_fun = "*")
  )
})

test_that("HZ is case insensitive for CG, the search and both estimates", {
  fit <- function(cg_update, line_search, step0, step_next_init) {
    mize(
      rb0,
      rosenbrock_fg,
      method = "CG",
      cg_update = cg_update,
      line_search = line_search,
      step0 = step0,
      step_next_init = step_next_init,
      max_iter = 4,
      store_progress = TRUE
    )
  }
  expect_identical(
    fit("hz", "hZ", "Hz", "HZ"),
    fit("HZ", "Hager-Zhang", "hz", "hz")
  )
})

test_that("range errors distinguish strict and inclusive bounds", {
  expect_control_error("0 < c1 < 1", c1 = 0)
  expect_control_error("c1 < c2 < 1 .*c1 = 0[.]25", c1 = 0.25, c2 = 0.25)
  expect_control_error("c1 < c2 < 1", c2 = 1)
  expect_control_error("0 <= nest_q <= 1", method = "NAG", nest_q = 2)
  expect_control_error(
    "0 < step_down < 1",
    line_search = "armijo",
    step_down = 1
  )
  expect_control_error("0 <= step_down <= 1", method = "DBD", step_down = 2)
})

test_that("PHESS explains Cholesky failures and preserves callback errors", {
  fg <- list(fn = sum, gr = identity, hs = function(x) diag(c(1, -1)))
  expect_control_error(
    "PHESS.*positive.definite.*fg\\$hs",
    method = "PHESS",
    fg = fg
  )
  fg$hs <- function(x) stop("Hessian unavailable")
  expect_control_error("^Hessian unavailable", method = "PHESS", fg = fg)
})
