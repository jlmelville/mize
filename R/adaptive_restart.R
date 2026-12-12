# Adaptive Restart --------------------------------------------------------

# Momentum can restart on insufficient objective decrease, a non-descent
# update, or a decrease in speed. Gradient restart uses the starting gradient.
# wait - number of iterations after a restart to wait before validating again.
adaptive_restart <- function(opt, validation_type, wait = 1) {
  if (!(validation_type %in% c("fn", "gr", "speed"))) {
    stop("Unknown restart rule: ", validation_type, call. = FALSE)
  }
  stage_names <- names(opt$stages)
  if (!("momentum" %in% stage_names)) {
    stop("Adaptive restart is only applicable to optimizers which use momentum")
  }
  if (!grad_is_first_stage(opt) && validation_type == "gr") {
    stop("Gradient restart requires a gradient-first optimizer")
  }
  opt$restart_wait <- wait
  opt$restart_rule <- validation_type
  opt
}

# True if we aren't currently waiting between restarts
can_restart <- function(opt, iter) {
  is.null(opt$restart_at) || iter - opt$restart_at > opt$restart_wait
}

# Compare the complete update with the previous point or displacement.
passes_restart_check <- function(opt, update) {
  iter <- opt$iter
  isTRUE(switch(
    opt$restart_rule,
    fn = opt$cache$fn_new < get_fn_curr(opt, iter),
    gr = dot(get_gr_curr(opt, iter), update) < 0,
    speed = sqnorm2(update) > sqnorm2(opt$cache$update_old),
    stop("Unknown restart rule: ", opt$restart_rule, call. = FALSE)
  ))
}
