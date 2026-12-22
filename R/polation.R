# Interpolation and extrapolation along a search direction.

# The discarded part of x - y (TwoDiff). The subtraction that recovers
# the part attributed to y can itself round.
difference_error <- function(x, y, difference) {
  recovered <- x - difference
  (x - (difference + recovered)) + (recovered - y)
}

# The discarded part of x * y (Dekker's split for binary64). The factors
# have already been scaled, so splitting them cannot overflow.
product_error <- function(x, y, product) {
  split <- 2^27 + 1
  big <- split * x
  x_high <- big - (big - x)
  big <- split * y
  y_high <- big - (big - y)
  x_low <- x - x_high
  y_low <- y - y_high
  ((x_high * y_high - product + x_low * y_high) + x_high * y_low) +
    x_low * y_low
}

# Work in t = (alpha - first_alpha) / width. The tangent at each endpoint
# predicts a change of width * slope over the interval. The errors of these
# predictions determine the curvature. On nearly linear data the rounding
# of the products and differences can dominate those errors.
line_model <- function(first_point, second_point, slopes) {
  width <- second_point$alpha - first_point$alpha
  first <- first_point$value
  second <- second_point$value
  if (!all(is.finite(c(width, first, second, slopes))) || width == 0) {
    return(NULL)
  }
  if (is.infinite(second - first)) {
    first <- first / 2
    second <- second / 2
    slopes <- slopes / 2
  }
  change <- second - first
  width_error <- difference_error(second_point$alpha, first_point$alpha, width)
  change_error <- difference_error(second, first, change)

  # Scale by powers of two before multiplying. Leave enough room to
  # divide the value change by the width unit even on a steep interval.
  units <- binary_scale(max(abs(width), abs(change) / 2^1022))
  h <- width / units
  scale <- binary_scale(max(abs(slopes), abs(change / units)))
  slopes <- slopes / scale
  # Combine opposing scales before division to avoid subnormal intermediates.
  value_scale <- units * scale
  if (is.finite(value_scale) && value_scale > 0) {
    change <- change / value_scale
    change_error <- change_error / value_scale
  } else {
    change <- change / units / scale
    change_error <- change_error / units / scale
  }
  tangent <- h * slopes
  gap <- change - tangent
  correction <- change_error - (width_error / units) * slopes
  low <- difference_error(change, tangent, gap) +
    (correction - product_error(h, slopes, tangent))

  # For an almost quadratic model the two gaps nearly cancel. Combine
  # their low parts separately for the cubic term and midpoint derivative.
  gap_sum <- sum(gap)
  low_sum <- sum(low)
  list(
    width = width,
    tangent = tangent,
    gap = gap + low,
    total = gap_sum + low_sum,
    middle = (change + gap_sum / 4) + (change_error + low_sum / 4)
  )
}

binary_scale <- function(x) {
  if (x == 0) {
    return(1)
  }
  2^min(1023, floor(log2(x)))
}

# Fit the unique cubic matching both values and slopes. The derivative
# with respect to t is a*t^2 + 2*b*t + u. Its minimum branch is the root
# with positive curvature, even for a reversed interval.
cubic_minimum <- function(first_point, second_point) {
  model <- line_model(
    first_point,
    second_point,
    c(first_point$slope, second_point$slope)
  )
  if (is.null(model)) {
    return(list(alpha = NA_real_, fraction = NA_real_))
  }
  # With d = change in value, the tangent errors are d - u and d - v.
  # Integrating the derivative over [0, 1] gives d = (u + v)/2 - a/6.
  a <- -3 * model$total
  u <- model$tangent[1L]
  v <- model$tangent[2L]

  # Measure from the nearer endpoint. At t = 1/2 the derivative is
  # (u + v)/2 - a/4 and the curvature is v - u. If curvature is negative
  # there, only the side where it increases can contain a minimum.
  midpoint_b <- (v - u) / 2
  from_second <- if (midpoint_b >= 0) {
    model$middle < 0
  } else {
    a > 0
  }
  if (from_second) {
    # In the reversed coordinate the derivative is -p'(1 - t).
    b <- -2 * model$gap[2L] - model$gap[1L]
    a <- -a
    u <- -v
  } else {
    b <- 2 * model$gap[1L] + model$gap[2L]
  }
  # The discriminant is translation invariant. If the two terms subtract,
  # use the midpoint when its smaller curvature reduces cancellation.
  discriminant <- if (a * u > 0 && abs(midpoint_b) < abs(b)) {
    midpoint_b^2 + 3 * model$total * model$middle
  } else {
    b^2 - a * u
  }
  fraction <- minimum_fraction(a, b, u, discriminant)
  if (from_second) {
    alpha <- second_point$alpha - model$width * fraction
    fraction <- 1 - fraction
  } else {
    alpha <- first_point$alpha + model$width * fraction
  }
  # Case 3 of More-Thuente needs the direction even if adding the step
  # rounds back to the starting endpoint.
  list(alpha = if (is.finite(alpha)) alpha else NA_real_, fraction = fraction)
}

minimum_fraction <- function(a, b, u, discriminant) {
  if (!is.finite(discriminant) || discriminant <= 0) {
    # A repeated root is a stationary inflection.
    return(NA_real_)
  }
  # Rationalize when the numerator would cancel. This also handles a
  # convex quadratic model. A concave quadratic has no minimum.
  if (b >= 0) {
    -u / (b + sqrt(discriminant))
  } else if (a != 0) {
    (sqrt(discriminant) - b) / a
  } else {
    NA_real_
  }
}

propose_cubic_alpha <- function(first_point, second_point) {
  cubic_minimum(first_point, second_point)$alpha
}

# With one slope the single tangent error is the quadratic coefficient.
propose_quadratic_alpha <- function(first_point, second_point) {
  model <- line_model(first_point, second_point, first_point$slope)
  if (is.null(model)) {
    return(NA_real_)
  }
  first_point$alpha - model$width * (0.5 * model$tangent / model$gap)
}

# Evaluate multiplier * numerator / denominator. Usually the ratio is
# well scaled. If it overflows or underflows, change the order instead.
scaled_ratio <- function(multiplier, numerator, denominator) {
  ratio <- numerator / denominator
  if (
    numerator == 0 ||
      denominator == 0 ||
      (is.finite(ratio) && abs(ratio) >= .Machine$double.xmin)
  ) {
    return(multiplier * ratio)
  }
  product <- multiplier * numerator
  if (is.finite(product) && abs(product) >= .Machine$double.xmin) {
    return(product / denominator)
  }
  (multiplier / denominator) * numerator
}

# Measure from the endpoint with smaller slope magnitude. Even if the
# difference of two finite slopes overflows, their ratio is usable.
propose_slope_secant_alpha <- function(first_point, second_point) {
  if (abs(first_point$slope) > abs(second_point$slope)) {
    near <- second_point
    far <- first_point
  } else {
    near <- first_point
    far <- second_point
  }
  slope <- near$slope
  difference <- slope - far$slope
  if (is.infinite(difference)) {
    slope <- slope / 2
    difference <- slope - far$slope / 2
  }
  alpha <- near$alpha + scaled_ratio(far$alpha - near$alpha, slope, difference)
  if (is.finite(alpha)) alpha else NA_real_
}
