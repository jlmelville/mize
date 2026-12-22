# Square of the Euclidean norm of a vector
sqnorm2 <- function(v) {
  dot(v)
}

# l1 norm of a vector
norm1 <- function(v) {
  sum(abs(v))
}

# l2 (Euclidean) norm of a vector
norm2 <- function(v) {
  scale <- max(abs(v), 0)
  if (!is.finite(scale) || scale == 0) {
    return(scale)
  }
  scale * sqrt(sum((v / scale)^2))
}

# Infinity norm of a vector
norm_inf <- function(v) {
  max(abs(v))
}

# normalize a vector to length 1
normalize <- function(v) {
  l <- norm2(v)
  if (l < .Machine$double.eps) {
    v
  } else {
    v / l
  }
}

# dot product of a and b
dot <- function(a, b = a) {
  sum(a * b)
}

clamp <- function(x, min_val = .Machine$double.eps, max_val = NULL) {
  x[x < min_val] <- min_val
  if (!is.null(max_val)) {
    x[x > max_val] <- max_val
  }
  x
}

sclamp <- function(x, min, max) {
  base::min(base::max(x, min), max)
}

is_in_range <- function(x, left, right) {
  left <= x && x <= right
}

# Checks if nullable x is finite
is_finite_numeric <- function(x) {
  is.numeric(x) && is.finite(x)
}

is_finite_vector <- function(x, n) {
  is.numeric(x) && is.null(dim(x)) && length(x) == n && all(is.finite(x))
}
