summary_witness <- function() {
  calls <- c(fn = 0, gr = 0, fg = 0)
  list(
    fg = list(
      fn = function(x) {
        calls["fn"] <<- calls["fn"] + 1
        sum(x^2) / 2
      },
      gr = function(x) {
        calls["gr"] <<- calls["gr"] + 1
        x
      },
      fg = function(x) {
        calls["fg"] <<- calls["fg"] + 1
        list(fn = sum(x^2) / 2, gr = x)
      }
    ),
    calls = function() unname(calls)
  )
}

test_that("joint summaries save calls and preserve scaled and unscaled NAG fits", {
  fit <- function(fg, scale) {
    mize(
      1,
      fg,
      method = "NAG",
      line_search = "constant",
      step0 = 0.001,
      grad_tol = 1e-20,
      abs_tol = 0,
      step_tol = NULL,
      max_iter = 100,
      parscale = scale,
      fnscale = scale^2,
      store_progress = TRUE
    )
  }
  for (scale in c(1, 4)) {
    single <- summary_witness()
    joint <- summary_witness()
    ref <- fit(single$fg[c("fn", "gr")], scale)
    res <- fit(joint$fg, scale)
    expect_equal(single$calls(), c(101, 101, 0))
    expect_equal(joint$calls(), c(0, 0, 101))
    expect_equal(c(res$nf, res$ng), c(101, 101))
    expect_identical(res$par, ref$par)
    expect_identical(res$progress, ref$progress)
    expect_equal(res$f, res$par^2 / 2)
  }
})

test_that("summaries request only missing observations and reuse both caches", {
  for (first in c("fn", "gr", "both")) {
    w <- summary_witness()
    opt <- make_mize("SD", par = 1, fg = w$fg)
    info <- mize_step_summary(
      opt,
      1,
      w$fg,
      calc_fn = first != "gr",
      calc_gr = first != "fn"
    )
    both <- mize_step_summary(info$opt, 1, w$fg, calc_fn = TRUE, calc_gr = TRUE)
    again <- mize_step_summary(
      both$opt,
      1,
      w$fg,
      calc_fn = TRUE,
      calc_gr = TRUE
    )
    expect_equal(w$calls(), if (first == "both") c(0, 0, 1) else c(1, 1, 0))
    expect_equal(c(again$f, again$g, again$nf, again$ng), c(0.5, 1, 1, 1))
  }
})

test_that("joint observations respect separate and combined budgets", {
  check <- function(...) {
    w <- summary_witness()
    opt <- make_mize("SD", par = 1, fg = w$fg, ...)
    info <- mize_step_summary(opt, 1, w$fg, calc_fn = TRUE, calc_gr = TRUE)
    list(calls = w$calls(), info = info)
  }
  expect_equal(check(max_fn = 0)$calls, c(0, 0, 0))
  expect_equal(check(max_gr = 0)$calls, c(0, 0, 0))
  one <- check(max_fg = 1)
  expect_equal(one$calls, c(1, 0, 0))
  expect_equal(one$info$f, 0.5)
  expect_null(one$info[["g"]])
  expect_identical(one$info$opt$terminate$what, "max_fg")
  two <- check(max_fn = 1, max_gr = 1, max_fg = 2, grad_tol = 1)
  expect_equal(two$calls, c(0, 0, 1))
  expect_identical(check_mize_convergence(two$info)$terminate$what, "grad_tol")
})

test_that("joint summaries validate the result before caching it", {
  fg <- summary_witness()$fg
  fg$fg <- function(x) list(fn = 1, gr = 1)
  opt <- make_mize("SD", par = 1:2, fg = fg)
  expect_error(
    mize_step_summary(opt, 1:2, fg, calc_fn = TRUE, calc_gr = TRUE),
    "numeric vector"
  )
})

test_that("a momentum-first step needs its gradient at the intermediate point", {
  w <- summary_witness()
  opt <- make_opt(make_stages(
    momentum_stage(
      direction = momentum_direction(),
      step_size = nesterov_convex_step()
    ),
    gradient_stage(direction = sd_direction(), step_size = constant_step_size())
  ))
  opt <- mize_init(opt, 1, w$fg)
  info <- mize_step_summary(opt, 1, w$fg, calc_fn = TRUE, calc_gr = TRUE)
  expect_equal(w$calls(), c(0, 0, 1))
  expect_equal(info$g, 1)
  expect_false(has_gr_curr(info$opt, 1))
})
