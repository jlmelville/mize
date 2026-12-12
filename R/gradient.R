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
