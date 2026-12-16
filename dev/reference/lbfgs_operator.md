# Apply an L-BFGS Inverse Hessian Approximation

Build a function from curvature pairs you have collected. It applies the
same scaled two-loop recursion as L-BFGS in
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
without forming a dense inverse Hessian. Choose the history by passing
only the columns you want to keep. Rebuild the function when the history
changes.

## Usage

``` r
lbfgs_operator(S, Y)
```

## Arguments

- S:

  Nonempty numeric matrix of parameter changes, one step per column,
  oldest first.

- Y:

  Numeric matrix of the same dimensions as `S`. Each column is the
  gradient after the corresponding step minus the gradient before it.

## Value

A function `H(v)` that multiplies a finite numeric vector of length
`nrow(S)` by the inverse Hessian approximation. Use `-H(g)` as a search
direction for gradient `g`, or pass `preconditioner = function(par) H`
to
[`make_mize()`](https://jlmelville.github.io/mize/dev/reference/make_mize.md)
for a fixed preconditioner.

## Details

For the newest pair `s`, `y`, the initial inverse is the identity scaled
by `sum(s * y) / sum(y * y)`. Each pair must pass the package's L-BFGS
curvature check. A non-finite pair or one with insufficient positive
curvature raises an error identifying the column.

## See also

[`mize_step()`](https://jlmelville.github.io/mize/dev/reference/mize_step.md)
to supply a direction for one step.

## Examples

``` r
fg <- list(
  fn = function(x) (x[1]^2 + 4 * x[2]^2) / 2,
  gr = function(x) c(x[1], 4 * x[2])
)
x <- c(2, 1)
opt <- make_mize("SD", par = x, fg = fg)
start <- mize_step_summary(opt, x, fg, calc_gr = TRUE)
first <- mize_step(start$opt, x, fg)
S <- cbind(first$par - x)
Y <- cbind(first$g - start$g)
H <- lbfgs_operator(S, Y)
H(Y[, 1]) # The newest gradient change maps to the corresponding step.
#> [1] -0.5882353 -1.1764706
second <- mize_step(first$opt, first$par, fg, direction = -H(first$g))
second$par
#> [1] 4.440892e-16 0.000000e+00
```
