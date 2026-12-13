# Various Gradient-based optimization routines: steepest descent, conjugate
# gradient, BFGS etc.

# Gradient Direction -----------------------------------------------------------

# Creates a direction sub stage
make_direction <- function(sub_stage) {
  make_sub_stage(sub_stage, "direction")
}

# The current gradient may already be available from a search or summary.
prepare_gradient <- function(opt, par, fg) {
  if (!has_gr_curr(opt, opt$iter)) {
    obs <- observe_point(opt, par, fg, "gr")
    if (is.null(obs$value)) {
      return(obs$opt)
    }
    opt <- set_gr_curr(obs$opt, obs$value, opt$iter)
  }
  if (any(!is.finite(opt$cache$gr_curr))) {
    opt <- set_mize_termination(opt, list(what = "gr_inf", val = Inf))
  }
  opt
}

# Steepest Descent
#
# normalize - If TRUE, then the returned direction vector is normalized to unit
# length. This can be useful for some adaptive line search methods, so that the
# total step length is purely determined by the line search value, rather than
# the product of the line search value and the magnitude of the direction.
sd_direction <- function(normalize = FALSE) {
  make_direction(list(
    calculate = function(opt, stage, sub_stage, par, fg, iter) {
      sub_stage$value <- -get_gr_curr(opt, iter)

      if (sub_stage$normalize) {
        sub_stage$value <- normalize(sub_stage$value)
      }

      list(opt = opt, sub_stage = sub_stage)
    },
    normalize = normalize
  ))
}

# CG and TN prepare one inverse approximation per direction. Only L-BFGS
# history persists. The local function applies P to a vector without negation.
prepare_preconditioner <- function(
  preconditioner,
  opt,
  sub_stage,
  gm,
  par,
  fg
) {
  apply <- NULL
  if (preconditioner == "l-bfgs" && !is.null(opt$cache$gr_old)) {
    history <- lbfgs_memory_update(
      sub_stage$preconditioner,
      gm - opt$cache$gr_old,
      opt$cache$update_old
    )
    sub_stage$preconditioner <- history
    apply <- function(v) lbfgs_solve(v, history, scale_inverse = TRUE)
  } else if (preconditioner == "hi") {
    curvature <- calc_hi(opt, par, fg)
    opt <- curvature$opt
    apply <- hi_preconditioner(curvature$value)
  }
  list(opt = opt, sub_stage = sub_stage, apply = apply)
}

# calc_hi checks shape, finiteness and symmetry for all consumers. Only
# preconditioning requires a positive definite approximation.
hi_preconditioner <- function(hi) {
  if (is.matrix(hi)) {
    tryCatch(
      chol(hi),
      error = function(e) {
        stop(
          "fg$hi(par) must be positive definite for preconditioning",
          call. = FALSE
        )
      }
    )
  } else {
    if (any(hi <= 0)) {
      stop(
        "fg$hi(par) must have strictly positive entries for preconditioning",
        call. = FALSE
      )
    }
    hi <- as.double(hi)
  }
  function(v) {
    result <- if (is.matrix(hi)) as.vector(hi %*% v) else hi * v
    product <- dot(v, result)
    if (!is.finite(product) || (product <= 0 && any(v != 0))) {
      stop(
        "fg$hi(par) produced an invalid preconditioned inner product",
        call. = FALSE
      )
    }
    result
  }
}
