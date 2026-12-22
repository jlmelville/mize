# Nesterov Accelerated Gradient ------------------------------------------------

# Store v - lambda * s from the last accepted step. Adding lambda * s from
# the current step gives the direction multiplied by mu. For weighted steps
# the correction stage supplies the current gradient coefficient instead.
nesterov_momentum_direction <- function(lambda = 1) {
  make_direction(list(
    name = if (lambda == 1) "nesterov" else "unified",
    lambda = lambda,
    init = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- rep(0, length(par))
      sub_stage$update <- rep(0, length(par))
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- sub_stage$update
      if (is.null(opt$stages$momentum_correction)) {
        s <- opt$stages$gradient_descent$result
        if (sub_stage$lambda != 1) {
          s <- sub_stage$lambda * s
        }
        sub_stage$value <- s + sub_stage$value
      }
      list(opt = opt, sub_stage = sub_stage)
    },
    finish = function(sub_stage, step, stage) {
      if (step$state == "accepted") {
        opt <- step$opt
        gradient_step <- opt$stages$gradient_descent$result
        if (!is.null(opt$stages$momentum_correction)) {
          gradient_step <- (1 - stage$step_size$value) * gradient_step
        }
        if (sub_stage$lambda != 1) {
          gradient_step <- sub_stage$lambda * gradient_step
        }
        sub_stage$update <- step$update - gradient_step
      }
      sub_stage
    }
  ))
}

# Encapsulates all ways to create a Nesterov schedule
# burn_in Lags the calculation by this number of iterations. By setting this
#   to 2, you get the same "pattern" of results as if you were using the
#   Sutskever Nesterov Momentum approach (i.e. applying a classical momentum
#   step before a steepest descent step)
# q = 0 gives the largest momentum. At q = 1 the momentum stays zero.
#   Ignored if use_approx is TRUE.
# use_approx Use the approximation to the momentum schedule given by
#   Sutskever and co-workers.
# use_init_mu If TRUE, then the momentum calculated on the first iteration uses
#   the calculated non-zero value, otherwise use zero. Because velocity is
#   normally zero initially, this rarely has an effect, unless linear weighting
#   of the momentum is being used. Ignored if use_approx is FALSE.
nesterov_step <- function(
  burn_in = 0,
  q = 0,
  use_approx = FALSE,
  use_init_mu = FALSE
) {
  if (!is_in_range(q, 0, 1)) {
    stop("q must be between 0 and 1")
  }
  if (burn_in < 0) {
    stop("burn_in must be non-negative")
  }

  if (use_approx) {
    nesterov_convex_approx_step(
      burn_in = burn_in,
      use_init_mu = use_init_mu
    )
  } else {
    nesterov_convex_step(q = q, burn_in = burn_in)
  }
}

# Approximate Nesterov Convex Momentum Function Factory
#
# Instead of using the exact momentum schedule specified for NAG, use the
# approximation given by Sutskever. NB: this produces much larger momentums
# than the exact result for the first few iterations.
#
# burn_in Lags the calculation by this number of iterations. By setting this
#  to 2, you get the same "pattern" of results as if you were using the
#  Sutskever Nesterov Momentum approach (i.e. applying a classical momentum
#  step before a steepest descent step).
# use_init_mu allows the schedule to start at iter == burn_in. Otherwise
#  it starts one iteration later. The momentum stage also forces the first
#  coefficient to zero when use_init_mu is FALSE.
make_nesterov_convex_approx <- function(burn_in = 0, use_init_mu = FALSE) {
  function(iter, max_iter) {
    # if we haven't waited long enough or we always use zero on the first
    # iteration, return 0
    if (iter < burn_in || (iter == burn_in && !use_init_mu)) {
      return(0)
    }

    1 - (3 / ((iter - burn_in) + 5))
  }
}

# Create a momentum step size sub stage using
# Sutskever's approximation to the NAG pseudo-momentum schedule.
# burn_in Lags the calculation by this number of iterations. By setting this
#  to 2, you get the same "pattern" of results as if you were using the
#  Sutskever Nesterov Momentum approach (i.e. applying a classical momentum
#  step before a steepest descent step).
# With no burn-in, use_init_mu = TRUE gives a first coefficient of 0.5.
# Set it to FALSE for a steepest descent step at the start and after a restart.
nesterov_convex_approx_step <- function(burn_in = 0, use_init_mu = FALSE) {
  make_momentum_step(
    mu_fn = make_nesterov_convex_approx(
      burn_in = burn_in,
      use_init_mu = use_init_mu
    ),
    min_momentum = 0,
    max_momentum = 1,
    use_init_mom = use_init_mu
  )
}

# Both exact schedules start their recurrence at 1. Count accepted steps
# since initialization or the most recent momentum restart, as for the
# approximate schedule. The first recurrence itself gives zero momentum.
nesterov_convex_step <- function(burn_in = 0, q = 0) {
  force(q)
  make_step_size(list(
    burn_in = burn_in,
    name = "nesterov_convex",
    init = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$t <- 1
      sub_stage$previous <- 1
      list(opt = opt, sub_stage = sub_stage)
    },
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      if (sub_stage$t < sub_stage$burn_in) {
        sub_stage$value <- 0
        sub_stage$current <- 1
      } else if (q == 0) {
        # Sutskever's appendix uses a = 1 / theta when q is zero.
        a_old <- sub_stage$previous
        a <- (1 + sqrt(4 * a_old * a_old + 1)) / 2
        sub_stage$value <- (a_old - 1) / a
        sub_stage$current <- a
      } else {
        # O'Donoghue and Candes, algorithm 1, steps 3 and 4.
        # https://arxiv.org/abs/1204.3982
        theta_old <- sub_stage$previous
        theta <- max(solve_theta(theta_old, q))
        sub_stage$value <- theta_old *
          (1 - theta_old) /
          (theta_old * theta_old + theta)
        sub_stage$current <- theta
      }
      list(opt = opt, sub_stage = sub_stage)
    },
    finish = function(sub_stage, step, stage) {
      if (step$state == "accepted") {
        sub_stage$previous <- sub_stage$current
        sub_stage$t <- sub_stage$t + 1
      }
      sub_stage
    }
  ))
}

# solves quadratic equation. Returns either two roots (even if coincident)
# or NULL if there's no solution
solve_quad <- function(a, b, c) {
  disc <- b * b - 4 * a * c
  res <- c()
  if (disc > 0) {
    root_pos <- (-b + sqrt(disc)) / (2 * a)
    root_neg <- (-b - sqrt(disc)) / (2 * a)
    res <- c(root_pos, root_neg)
  }
  res
}

# Step 3 of algorithm 1 in https://arxiv.org/abs/1204.3982
solve_theta <- function(theta_old, q = 0) {
  theta2 <- theta_old * theta_old
  solve_quad(1, theta2 - q, -theta2)
}
