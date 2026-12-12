# Spectral steps ----------------------------------------------------------

# One unnormalized gradient stage owns the two endpoints. The sum of
# stage updates used by momentum can differ from the realized displacement.
accepted_secant <- function(step) {
  if (step$state != "accepted" || all(step$par == step$par0)) {
    return(NULL)
  }
  list(s = step$par - step$par0, g = get_gr_curr(step$opt, step$opt$iter))
}

is_bb_rule <- function(rule) {
  is.character(rule) &&
    length(rule) == 1 &&
    tolower(rule) %in% c("bb1", "bb2", "bb-alt")
}

# Zero requests the configured first-step initializer. A rejected pair
# does not consume a turn in the alternating sequence.
bb_alpha <- function(history, gradient, rule) {
  if (is.null(history)) {
    return(0)
  }
  pair <- positive_curvature_pair(history$s, gradient - history$g)
  if (is.null(pair)) {
    return(0)
  }
  alpha <- if (rule == "bb1") {
    dot(pair$s) / pair$ys
  } else {
    pair$ys / dot(pair$y)
  }
  if (!is.finite(alpha) || alpha <= 0) {
    return(0)
  }
  min(1e15, max(1e-15, alpha))
}

# Only committed moves advance the history. Keep the previous M-1 bases,
# since the search always knows its own origin, even without a summary.
finish_backtracking <- function(sub_stage, step, stage) {
  if (step$state != "accepted") {
    return(sub_stage)
  }
  if (!is.null(sub_stage$bb_rule)) {
    sub_stage$secant <- accepted_secant(step)
    if (
      sub_stage$initializer == "bb-alt" &&
        isTRUE(sub_stage$used_pair) &&
        !is.null(sub_stage$secant)
    ) {
      sub_stage$bb_rule <- if (sub_stage$bb_rule == "bb1") "bb2" else "bb1"
    }
  }
  if (
    sub_stage$window > 1 &&
      any(step$par != step$par0) &&
      is.finite(sub_stage$previous_value)
  ) {
    past <- c(sub_stage$past, sub_stage$previous_value)
    if (length(past) == sub_stage$window) {
      past <- past[-1]
    }
    sub_stage$past <- past
  }
  sub_stage
}

# Adaptive gradient descent (Malitsky and Mishchenko, Algorithm 1).
# The first secant is unconstrained by growth. A flat gradient then
# supplies no scale either, so keep the first step in that case.
adaptive_gradient_step <- function(step0) {
  make_step_size(list(
    name = "adgd",
    first = step0,
    init = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- sub_stage$first
      sub_stage$previous <- NULL
      sub_stage$growth_limit <- Inf
      sub_stage$secant <- NULL
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      pair <- sub_stage$secant
      if (!is.null(pair)) {
        y <- get_gr_curr(opt, iter) - pair$g
        alpha <- min(sub_stage$growth_limit, 0.5 * norm2(pair$s) / norm2(y))
        if (is.finite(alpha) && alpha > 0) sub_stage$value <- alpha
      }
      list(opt = opt, sub_stage = sub_stage)
    },
    finish = function(sub_stage, step, stage) {
      sub_stage$secant <- accepted_secant(step)
      if (!is.null(sub_stage$secant)) {
        alpha <- sub_stage$value
        if (!is.null(sub_stage$previous)) {
          theta <- alpha / sub_stage$previous
          sub_stage$growth_limit <- sqrt(1 + theta) * alpha
        }
        sub_stage$previous <- alpha
      }
      sub_stage
    }
  ))
}
