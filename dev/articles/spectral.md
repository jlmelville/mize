# Spectral steps

How much trouble can we get into minimizing a quadratic in two
variables? With steepest descent we have to multiply the whole gradient
by one number. What if each variable would like a different one?

``` r

fg <- list(
  fn = function(x) (x[1]^2 + 5 * x[2]^2) / 2,
  gr = function(x) c(x[1], 5 * x[2])
)
x0 <- c(1, 1)
```

A step of length \alpha takes us from x to x-\alpha g, where g is the
gradient at x. Here that multiplies the first coordinate by 1-\alpha and
the second by 1-5\alpha. So \alpha = 1 gets the first coordinate exactly
right. Unfortunately we’ve also multiplied the second by -4. A step of
1/5 would have taken care of that one.

We can solve this problem in two steps, in either order. The Hessian is
diagonal and its two eigenvalues, 1 and 5, make up its *spectrum*. The
step lengths we want are their reciprocals. Can we estimate those
lengths from just a couple of gradients?

## Two estimates from one step

Let’s start with a fairly timid step of 0.1. Call the change in position
s and the change in gradient y.

``` r

x1 <- x0 - 0.1 * fg$gr(x0)
s <- x1 - x0
y <- fg$gr(x1) - fg$gr(x0)
cbind(s, y)
#>         s    y
#> [1,] -0.1 -0.1
#> [2,] -0.5 -2.5
```

If we had only moved along the second axis we’d have y = 5s. The
multiplier of 5 is the curvature along that axis, and its reciprocal is
just the step length we wanted. Having inconsiderately moved along both
axes, we now have to decide how to fit a single number to those two
rows.

[Barzilai and
Borwein](https://pages.cs.wisc.edu/~swright/726/handouts/barzilai-borwein.pdf)
give us two ways to do this. Fit y \approx b s by least squares, then
take 1/b. Or fit s \approx \alpha y directly. In mize these are called
BB1 and BB2 respectively.

``` r

bb1 <- sum(s * s) / sum(s * y)
bb2 <- sum(s * y) / sum(y * y)
c(BB1 = bb1, BB2 = bb2)
#>       BB1       BB2 
#> 0.2063492 0.2012780
```

Both are close to 1/5, which seems reasonable given how much of the
change in gradient came from that second coordinate. For positive
curvature, s^T y \> 0, the ratio BB2/BB1 is the squared cosine of the
angle between s and y. So BB2 is the shorter estimate, with a tie when
the two vectors point in the same direction.

## What did the line search do to our estimates?

Use `step_next_init = "BB1"` or `"BB2"` to try either estimate. We’ll
alternate between them with `"BB-alt"`. The first search uses `step0`,
the second starts with BB1 and the third recalculates BB2 using the move
we just made. If the curvature is negative or too small relative to the
lengths of s and y, mize goes back to the `step0` rule and saves that
turn for the next usable pair.

Use `method = "SD"` with backtracking and leave normalization and
momentum off. Both would change what it means to multiply the gradient
by our estimate. We’ll stop when the largest absolute component of the
gradient is at most `1e-6`. Setting `abs_tol = NULL` turns off both of
the default objective-change tests.

``` r

spectral <- function(window) {
  mize(
    x0,
    fg,
    method = "SD",
    line_search = "Backtracking",
    step0 = 0.1,
    step_next_init = "BB-alt",
    step_down = 0.5,
    nonmonotone_window = window,
    store_progress = TRUE,
    abs_tol = NULL,
    ginf_tol = 1e-6
  )
}
ordinary <- spectral(1)
trials <- function(fit) {
  p <- fit$progress
  signif(p[-1, c("alpha_init", "alpha", "ls_nf", "f")], 4)
}
trials(ordinary)
#>   alpha_init  alpha ls_nf         f
#> 1     0.1000 0.1000     1 1.030e+00
#> 2     0.2063 0.2063     1 2.557e-01
#> 3     0.2041 0.2041     1 1.616e-01
#> 4     0.9535 0.9535     1 3.534e-04
#> 5     0.9998 0.9998     1 6.085e-05
#> 6     0.8289 0.2072     3 7.932e-08
#> 7     0.2000 0.2000     1 3.868e-12
#> 8     0.2000 0.2000     1 2.475e-12
#> 9     1.0000 1.0000     1 1.163e-32
```

There they are. After the initial 0.1, the next two estimates
(`alpha_init`) are close to 0.2, followed by two close to 1. At
iteration 6, backtracking halves the proposed length twice before
accepting it (`alpha`). That costs three function evaluations (`ls_nf`).
With `step_down = 0.5` each trial needs only the objective.

What was so bad about that sixth step? Let’s allow the objective to go
up and find out.

``` r

windowed <- spectral(10)
trials(windowed)
#>   alpha_init  alpha ls_nf         f
#> 1     0.1000 0.1000     1 1.030e+00
#> 2     0.2063 0.2063     1 2.557e-01
#> 3     0.2041 0.2041     1 1.616e-01
#> 4     0.9535 0.9535     1 3.534e-04
#> 5     0.9998 0.9998     1 6.085e-05
#> 6     0.8289 0.8289     1 6.016e-04
#> 7     0.2000 0.2000     1 1.802e-13
```

The objective went up by a factor of about ten. A funny way to go about
minimizing something. But look at what happens to each coordinate. With
\alpha around 0.83, we keep only 17% of the first coordinate and more
than triple the magnitude of the second. The very next step, with \alpha
almost exactly 1/5, wipes out nearly all of that second coordinate. We
get to keep the progress we made on the first one.

Compare the two runs at iteration 7. The windowed search has a lower
objective and has saved two function evaluations getting there.

The [Grippo, Lampariello and Lucidi](https://doi.org/10.1137/0723046)
nonmonotone line search measures sufficient decrease from the largest of
the last `nonmonotone_window` objective values, including the current
one. Call that value R. For steepest descent, the Armijo test with
sufficient decrease constant c_1 becomes

f(x-\alpha g) \le R - c_1 \alpha \lVert g \rVert^2.

A window of 1 gives ordinary Armijo. With a window of 10, even the
starting value is still in the running at iteration 6. Only accepted
moves advance the window. Neither a rejected trial nor changing how
often you check for convergence affects which points go into it.

## What if evaluating the objective is expensive?

[Malitsky and
Mishchenko](https://proceedings.mlr.press/v119/malitsky20a.html) suggest
a way of dispensing with the line search altogether. Their adaptive
gradient descent (AdGD) uses the same two vectors. Its local step
estimate is

\frac{\lVert s \rVert}{2 \lVert y \rVert}.

Multiply BB1 and BB2 together and the s^T y terms cancel. So for
positive curvature, this is half their geometric mean. Computing it from
the norms also works when s^T y is negative.

After two steps of lengths a and then b, AdGD limits the next length to
b\sqrt{1+b/a}. There’s no such limit on the second step. If the gradient
hasn’t changed, mize uses the growth limit when it’s finite and
otherwise keeps the previous length. Pick `step0` with some care as the
very first step is taken without any of these checks.

``` r

adaptive <- mize(
  x0,
  fg,
  method = "SD",
  line_search = "AdGD",
  step0 = 0.1,
  abs_tol = NULL,
  ginf_tol = 1e-6
)
lbfgs <- mize(x0, fg, method = "L-BFGS", abs_tol = NULL, ginf_tol = 1e-6)
cost <- function(fit) {
  c(steps = fit$iter, fn = fit$nf, gr = fit$ng)
}
rbind(
  Armijo = cost(ordinary),
  Window = cost(windowed),
  AdGD = cost(adaptive),
  LBFGS = cost(lbfgs)
)
#>        steps fn gr
#> Armijo     9 12 10
#> Window     7  8  8
#> AdGD      33  1 34
#> LBFGS      8  9  9
```

AdGD needed just one function evaluation, to report the result. We’ve
paid for that saving with quite a few more gradients. If you get the
objective practically for free while calculating the gradient, this is a
poor bargain. And if you leave the default objective tolerances on, mize
will ask for a function value at every check anyway.

There’s a bit of BB hiding in the default optimizer too. L-BFGS uses BB2
from its most recent usable pair to scale the initial inverse Hessian
approximation. It can then use several pairs to change the direction as
well.

If you’d like to stick with steepest descent, try the alternating rule
with backtracking and compare windows of 1 and 10 on your own problem.
Check both callback counts and the gradient at `last_par`. After an
uphill step the [returned
point](https://jlmelville.github.io/mize/dev/articles/convergence.html#best-and-last-results)
can be an earlier one.
