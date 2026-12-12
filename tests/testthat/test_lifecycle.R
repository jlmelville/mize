# These errors distinguish broken internal transitions from ordinary numerical
# stopping conditions. A wrong-size direction would silently recycle in R.
test_that("invalid step inputs fail before callbacks", {
  unexpected <- function(x) stop("unexpected callback")
  fg <- list(fn = unexpected, gr = unexpected)
  opt <- make_mize("SD", line_search = "constant", step0 = 1)
  expect_error(mize_step_summary(opt, 1, fg), "mize_init")
  opt <- mize_init(opt, c(1, 2), fg)
  expect_error(mize_step(opt, 1, fg), "length 2")
  expect_error(mize_step_summary(opt, 1, fg), "length 2")
  expect_error(
    mize_step_summary(opt, c(1, 2), fg, par_old = 0),
    "par_old.*length 2"
  )
  expect_error(check_mize_convergence(opt), "mize_step_summary")
  opt$is_terminated <- TRUE
  expect_error(mize_step(opt, c(1, 2), fg), "termination")
})

test_that("a malformed direction cannot reach the line search", {
  fg <- list(fn = function(x) stop("unexpected search"), gr = function(x) x)
  opt <- make_mize("SD", par = c(1, 2), fg = fg)
  opt$stages$gradient_descent$direction$calculate <-
    function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- 1
      list(opt = opt, sub_stage = sub_stage)
    }
  expect_error(
    mize_step(opt, c(1, 2), fg),
    "gradient_descent.*direction.*length 2"
  )
})

test_that("momentum restart retains the attempted Fletcher-Reeves direction", {
  # The restart resets momentum. CG's next recurrence still uses the direction
  # proposed at the veto. PR+ would mask the distinction with a zero beta.
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  opt <- make_mize(
    "CG",
    cg_update = "FR",
    par = 1,
    fg = fg,
    line_search = "constant",
    step0 = 0.9,
    mom_schedule = 0.9,
    restart = "fn",
    restart_wait = 1
  )
  first <- mize_step(opt, 1, fg)
  second <- mize_step(first$opt, first$par, fg)
  third <- mize_step(second$opt, second$par, fg)
  expect_false(second$opt$ok)
  expect_equal(c(first$par, second$par, third$par), c(0.1, 0.1, -0.089))
})

test_that("a proposal must be decided exactly once before completion", {
  fg <- list(gr = function(x) x)
  opt <- make_mize(
    "SD",
    line_search = "constant",
    step0 = 0.5,
    par = 2,
    fg = fg
  )
  trial <- propose_step(opt, 2, fg)
  expect_error(finish_step(trial, fg), "finish_step.*proposed")
  decided <- decide_step(trial, fg)
  expect_error(decide_step(decided, fg), "decide_step.*accepted")
  decided$state <- "typo"
  expect_error(finish_step(decided, fg), "finish_step.*typo")
})

test_that("an invalid component fails where it is introduced", {
  fg <- list(gr = function(x) x)
  opt <- make_mize("SD", line_search = "constant", step0 = 1)
  broken <- opt
  broken$stages$gradient_descent$direction$calculate <- NULL
  expect_error(
    mize_init(broken, 1, fg),
    "gradient_descent.*direction.*calculate"
  )

  opt$stages$gradient_descent$step_size$calculate <-
    function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- 1:2
      list(opt = opt, sub_stage = sub_stage)
    }
  x <- 1:4
  expect_error(
    mize_step(mize_init(opt, x, fg), x, fg),
    "step_size.*scalar.*length 4"
  )

  # A component must return its own state. Returning another view of the same
  # stage previously let the dispatcher silently lose one of the two writes.
  opt$stages$gradient_descent$direction$calculate <-
    function(opt, stage, sub_stage, par, fg, iter) {
      opt$stages$gradient_descent$direction$value <- par
      sub_stage$value <- -par
      list(opt = opt, sub_stage = sub_stage)
    }
  expect_error(mize_step(mize_init(opt, x, fg), x, fg), "direction.*stages")
})

# A direction can change mode across iterations without changing the driver.
# Its finish method sees the returned point and the entire proposed update.
test_that("only an accepted update advances a direction's private mode", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  direction <- make_direction(list(
    init = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$mode <- "start"
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      g <- get_gr_curr(opt, iter)
      sub_stage$value <- switch(
        sub_stage$mode,
        start = -g,
        slow = -g / 2,
        stop("unknown direction mode")
      )
      list(opt = opt, sub_stage = sub_stage)
    },
    finish = function(sub_stage, step, stage) {
      sub_stage$returned <- step$par
      sub_stage$proposed <- step$update
      if (step$state == "accepted") {
        sub_stage$mode <- "slow"
      }
      sub_stage
    }
  ))
  opt <- make_mize(
    "Momentum",
    line_search = "constant",
    step0 = 3,
    mom_schedule = 0.5,
    restart = "fn",
    restart_wait = 1
  )
  opt$stages$gradient_descent$direction <- direction
  first <- mize_step(mize_init(opt, 1, fg), 1, fg)
  trace <- first$opt$stages$gradient_descent$direction
  expect_identical(trace$mode, "start")
  expect_equal(trace$returned, 1)
  expect_equal(trace$proposed, -3)

  # The next proposal is accepted during the restart wait. Its mode survives
  # a checkpoint and changes the gradient contribution on the third attempt.
  second <- mize_step(first$opt, first$par, fg)
  expect_equal(second$par, -2)
  third <- mize_step(unserialize(serialize(second$opt, NULL)), second$par, fg)
  expect_equal(third$opt$stages$gradient_descent$result, 3)
  expect_equal(third$par, -0.5)
})

test_that("a stop during calculation prevents later stages and finish", {
  fg <- list(fn = function(x) stop("unexpected search"), gr = function(x) x)
  opt <- make_mize("SD", par = 1, fg = fg)
  opt$stages$gradient_descent$direction$calculate <-
    function(opt, stage, sub_stage, par, fg, iter) {
      opt <- set_mize_termination(opt, list(what = "method_stop", val = iter))
      list(opt = opt, sub_stage = sub_stage)
    }
  opt$stages$gradient_descent$direction$finish <- function(...) {
    stop("unexpected finish")
  }
  result <- mize_step(opt, 1, fg)
  expect_equal(result$par, 1)
  expect_equal(result$ng, 1)
  expect_equal(result$nf, 0)
  expect_identical(result$opt$terminate$what, "method_stop")
  expect_identical(mize_step(result$opt, 1, fg)$opt, result$opt)
})

test_that("eager stages see intermediate points and finish sees the whole update", {
  fixed_direction <- function(value) {
    make_direction(list(
      calculate = function(opt, stage, sub_stage, par, fg, iter) {
        sub_stage$start <- par
        sub_stage$value <- value
        list(opt = opt, sub_stage = sub_stage)
      },
      finish = function(sub_stage, step, stage) {
        sub_stage$total <- step$update
        sub_stage
      }
    ))
  }
  opt <- make_opt(make_stages(
    make_stage("first", fixed_direction(2), constant_step_size()),
    make_stage("second", fixed_direction(3), constant_step_size())
  ))
  for (eager in c(FALSE, TRUE)) {
    opt$eager_update <- eager
    s <- mize_step(mize_init(opt, 10, list()), 10, list())
    expect_equal(s$par, 15)
    expect_equal(s$opt$stages$first$direction$total, 5)
    expect_equal(s$opt$stages$second$direction$start, if (eager) 12 else 10)

    # Only eager mode can overflow before starting the second stage.
    x <- .Machine$double.xmax
    unsafe <- opt
    unsafe$stages$first$direction <- fixed_direction(x)
    s <- mize_step(mize_init(unsafe, x, list()), x, list())
    expect_equal(s$par, x)
    expect_identical(s$opt$terminate$what, "par_inf")
    expect_null(s$opt$stages$first$direction$total)
    expect_identical(is.null(s$opt$stages$second$direction$start), eager)
  }
})

test_that("a step rule can opt into history without a stateful direction", {
  fg <- list(gr = function(x) x)
  rule <- make_step_size(list(
    uses_history = TRUE,
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$previous <- opt$cache$gr_old
      sub_stage$displacement <- opt$cache$update_old
      sub_stage$value <- 0.25
      list(opt = opt, sub_stage = sub_stage)
    }
  ))
  opt <- make_opt(gradient_stage(sd_direction(), rule))
  first <- mize_step(mize_init(opt, 4, fg), 4, fg)
  second <- mize_step(first$opt, first$par, fg)
  step <- second$opt$stages$gradient_descent$step_size
  expect_equal(step$previous, 4)
  expect_equal(step$displacement, -1)
  expect_equal(second$ng, 2)
  expect_equal(second$nf, 0)
})

test_that("stage order and names are checked before initialization callbacks", {
  fg <- list(hi = function(x) stop("unexpected initialization callback"))
  gradient <- gradient_stage(bfgs_direction(), constant_step_size())
  bad <- make_opt(make_stages(gradient, gradient))
  expect_error(mize_init(bad, 1, fg), "uniquely named")
  bad <- make_opt(make_stages(gradient, momentum_correction_stage()))
  expect_error(mize_init(bad, 1, fg), "momentum_correction.*momentum")
})
