test_that("checkpoints exclude callbacks before and after a search", {
  callbacks <- function(n) {
    data <- numeric(n)
    list(fn = function(x) sum(x^2) / 2 + data[1], gr = function(x) x)
  }
  sizes <- function(n, search, inline) {
    fg <- callbacks(n)
    x <- c(1, 1)
    if (inline) {
      opt <- make_mize(
        "L-BFGS",
        par = x,
        fg = fg,
        line_search = search,
        step0 = 0.5
      )
    } else {
      opt <- make_mize("L-BFGS", line_search = search, step0 = 0.5)
      opt <- mize_init(opt, x, fg)
    }
    size <- function(x) length(serialize(x, NULL))
    before <- size(opt)
    s <- mize_step(opt, x, fg)
    saved <- serialize(s$opt, NULL)
    resumed <- mize_step(unserialize(saved), s$par, fg)
    direct <- mize_step(s$opt, s$par, fg)
    expect_equal(resumed$par, direct$par)
    expect_equal(resumed$opt$counts, direct$opt$counts)
    c(before, size(opt), length(saved), size(mize_init(s$opt, x, callbacks(1))))
  }
  for (search in c("constant", "mt", "backtracking")) {
    for (inline in c(TRUE, FALSE)) {
      small <- sizes(1, search, inline)
      large <- sizes(100001, search, inline)
      # Allow for byte compilation, but not the extra 800 kB of callback data.
      expect_lt(max(large - small), 100000)
    }
  }
})

test_that("initializing an optimizer repeatedly keeps checkpoints bounded", {
  fg <- list(fn = function(x) x^2 / 2, gr = function(x) x)
  opt <- make_mize("L-BFGS")
  sizes <- numeric(5)
  for (i in seq_along(sizes)) {
    opt <- mize_init(opt, 1, fg)
    sizes[i] <- length(serialize(opt, NULL))
  }
  # Allow for lazy compilation. Reinitializing must not keep a chain of
  # previous optimizer states reachable from the new checkpoint.
  expect_lt(sizes[5], 1.1 * sizes[3])
})
