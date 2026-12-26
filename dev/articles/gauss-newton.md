# Gauss-Newton for nonlinear least squares

All sixteen observations in our first example are positive. If we took
the full step suggested by Gauss-Newton at the usual starting point, all
sixteen fitted values would be negative. Fortunately,
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) only
takes about a tenth of the step.

You can try Gauss-Newton with `method = "NEWTON"`. If you’re already
calculating the derivatives of the residuals to get the gradient of the
sum of squares, you’ve done most of the work.

## Meyer’s problem

Let’s fit the curve

y(t) = a \exp\left(\frac{b}{t+c}\right)

to the data from problem 10 of [Moré, Garbow and
Hillstrom](https://doi.org/10.1145/355934.355936). We’ll use their
starting values for a, b and c, in that order.

``` r

library(mize)

t <- seq(50, 125, by = 5)
y <- c(
  34780,
  28610,
  23650,
  19630,
  16370,
  13720,
  11540,
  9744,
  8261,
  7030,
  6005,
  5147,
  4427,
  3820,
  3307,
  2872
)
start <- c(0.02, 4000, 250)

residual <- function(p) {
  p[1] * exp(p[2] / (t + p[3])) - y
}
```

Here a residual is the fitted value minus the observation. We want to
minimize the sum of the squares of these residuals. What happens to
residual i if we increase a slightly? Its derivative with respect to a
is just the exponential part of the curve. For b we get the fitted value
divided by t_i + c. Multiply that last derivative by -b/(t_i + c) and we
have the derivative with respect to c as well.

Putting these three columns together gives us the *Jacobian* J. There’s
one row per observation and one column per parameter.

``` r

jacobian <- function(p) {
  d <- t + p[3]
  da <- exp(p[2] / d)
  db <- p[1] * da / d
  dc <- -p[2] * db / d
  cbind(a = da, b = db, c = dc)
}
head(jacobian(start), 3)
#>             a        b         c
#> [1,] 617437.6 41.16251 -548.8334
#> [2,] 496209.8 32.53835 -426.7324
#> [3,] 401605.6 25.91004 -334.3231
```

## What goes in `hs`?

Write r for the vector of residuals. Differentiating f = \sum_i r_i^2
gives us the gradient 2J^\mathsf{T}r. Differentiate again and we get two
terms, depending on whether we differentiate r or J.

\nabla^2 f = 2J^\mathsf{T}J + 2\sum_i r_i \nabla^2 r_i

The second term involves the second derivatives of every residual.
Gauss-Newton leaves it out. If we can fit the data exactly, all the r_i
are zero at the solution and we haven’t lost anything there. Even when
the fit isn’t perfect, it’s tempting to see what we can get away with
for the price of one more call to
[`crossprod()`](https://rdrr.io/r/base/crossprod.html).

``` r

fg <- list(
  fn = function(p) sum(residual(p)^2),
  gr = function(p) {
    r <- residual(p)
    J <- jacobian(p)
    drop(2 * crossprod(J, r))
  },
  hs = function(p) {
    2 * crossprod(jacobian(p))
  }
)
check <- check_mize_gradient(fg, start)
check$max_rel_error
#> [1] 5.726669e-10
```

[`drop()`](https://rdrr.io/r/base/drop.html) turns the single column
returned by `crossprod(J, r)` into the vector
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md)
expects for the gradient. The gradient check compares `gr` with
numerical derivatives of `fn`. It doesn’t check `hs`.

If you prefer to minimize *half* the sum of squares, leave out the
factor of two in both `gr` and `hs`. For the mean squared error, divide
each of the three results in the example above by the number of
observations.

``` r

gn <- mize(
  start,
  fg,
  method = "NEWTON",
  store_progress = TRUE
)
print(gn$par, digits = 5)
#> [1] 5.6096e-03 6.1813e+03 3.4522e+02
fg$fn(gn$par)
#> [1] 87.94586
```

That’s the value of about 87.95 reported by Moré and colleagues. How
much difference did supplying the extra information make?

``` r

lb <- mize(start, fg)
lb20 <- mize(start, fg, memory = 20)

result <- function(fit) {
  c(
    RSS = round(fg$fn(fit$par), 3),
    nf = fit$nf,
    ng = fit$ng,
    nh = fit$nh
  )
}
rbind(
  "L-BFGS" = result(lb),
  "L-BFGS (20)" = result(lb20),
  "Gauss-Newton" = result(gn)
)
#>                     RSS nf ng nh
#> L-BFGS       112123.438 55 55  0
#> L-BFGS (20)  112123.435 54 54  0
#> Gauss-Newton     87.946 24 24  9
lb$terminate$what
#> [1] "rel_tol"
```

L-BFGS ignores `hs`, so we can pass exactly the same `fg` to all three
fits. Giving it room to remember twenty pairs of vectors instead of five
made very little difference here. Both fits stopped with a residual sum
of squares of about 112,000. In fact, the default fit satisfied the
relative change tolerance.

![Residuals against t. The dashed L-BFGS curve falls from 145 to about
minus 100 and then rises to 118. The solid Gauss-Newton curve stays
within six units of
zero.](gauss-newton_files/figure-html/residuals-1.png)

The default L-BFGS fit overshoots the first observation, falls below the
next seven and overshoots the last eight. With Gauss-Newton every
residual is less than six in absolute value.

Gauss-Newton used fewer function and gradient evaluations (`nf` and
`ng`). It also made 9 calls to `hs`. Every one of those calls involves
calculating the Jacobian again, and
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) has
to factor the resulting matrix. With three parameters the matrix is only
three by three.

## Why leave out the second derivatives?

Suppose we move the parameters by s. If we only keep the linear part of
the change in each residual, the new residuals are approximately r + Js.
We can now find the best s by ordinary linear least squares. The normal
equations are

J^\mathsf{T}J s = -J^\mathsf{T}r.

Multiply both sides by two and this is exactly the system `"NEWTON"`
solves with our `hs` and `gr`. Let’s try it ourselves for the first
step. We can use [`qr.solve()`](https://rdrr.io/r/base/qr.html) on the
rectangular Jacobian directly.

``` r

J <- jacobian(start)
r <- residual(start)
s <- qr.solve(J, -r)
print(start + s, digits = 5)
#>           a           b           c 
#>   -0.012806 7347.863571  423.324828
```

There’s the problem. The new value of a would be negative. No matter
what the other two parameters do, multiplying an exponential by a
negative number is going to give us a negative fitted value.

How well did we think we were going to do?

``` r

signif(
  c(
    start = sum(r^2),
    predicted = sum((r + J %*% s)^2),
    actual = fg$fn(start + s)
  ),
  4
)
#>     start predicted    actual 
#> 1.694e+09 5.451e+02 3.957e+10
```

We were expecting to reduce the sum of squares from about 1.7 billion to
545. Instead we’d have increased it to nearly 40 billion.

The line search evaluates the original sum of squares at points p +
\alpha s. We can see how much of each step it took by looking at
`alpha`. The first row of `progress` is the starting point, so we’ll
leave that out.

``` r

steps <- gn$progress[-1, ]
round(steps$alpha, 3)
#> [1] 0.107 0.222 0.278 0.529 1.000 1.000
#> [7] 1.000 1.000 1.000
steps$f[1]
#> [1] 1388671866
table(steps$direction_reason)
#> 
#> hessian_solve 
#>             9
```

On the first iteration the multiplier is about 0.107. That’s enough to
bring the sum of squares down to about 1.4 billion. By the fifth
iteration we’re taking the full step. `"hessian_solve"` tells us that
[`mize()`](https://jlmelville.github.io/mize/dev/reference/mize.md) used
the matrix we supplied to get the direction. We’d see the same label if
we supplied the exact Hessian.

## A better starting point?

Seeing as L-BFGS got the sum of squares down from over a billion to
112,000, we could save Gauss-Newton some work by starting it there.

``` r

retry <- mize(
  lb$par,
  fg,
  method = "NEWTON",
  store_progress = TRUE
)
result(retry)
#>     RSS      nf      ng      nh 
#> 84269.3   107.0   107.0   100.0
retry$terminate$what
#> [1] "max_iter"
round(retry$progress$alpha[2:6], 4)
#> [1] 0.0062 0.0120 0.0058 0.0068 0.0057
```

So much for saving work. From the original starting point we needed 9
iterations. From the L-BFGS fit we’ve used 100 and still have a long way
to go. The first few multipliers are tiny. What would the first full
step have done this time?

``` r

p <- lb$par
s2 <- qr.solve(jacobian(p), -residual(p))
fg$fn(p + s2)
#> [1] 419290794393
```

Over 400 billion! If you have a choice of starting values it’s worth
trying more than one, even if the choice looks fairly obvious from the
initial sum of squares.

There’s also a numerical disadvantage to forming `crossprod(J)`. If two
columns of J are nearly proportional, it’s already difficult to
distinguish the effects of the two parameters. Forming J^\mathsf{T}J
squares the condition number in the 2-norm. If the Cholesky
factorization fails, `"NEWTON"` falls back to steepest descent and
you’ll see `"cholesky_fallback"` in `direction_reason`. Check the
Jacobian and the [parameter
scales](https://jlmelville.github.io/mize/dev/articles/troubleshooting.md)
if this keeps happening.

For more on the relationship between Gauss-Newton, Newton’s method and
linear least squares, see Chapter 10 of [Nocedal and
Wright](https://doi.org/10.1007/978-0-387-40065-5).

## A better fit and a worse forecast

How much will a chick weigh tomorrow? R’s `ChickWeight` data set
contains weights in grams at two-day intervals up to day 20, with one
more weighing on day 21. Let’s fit a logistic growth curve to the first
eleven weights of chick 38 and save the last one to see how we did.

w(t) = \frac{A}{1 + \exp(-(t - m)/s)}

According to this model the chick’s weight approaches A kg. On day m
it’s halfway there. The larger s is, the longer it takes to get from,
say, a quarter to three quarters of the way there. Our three parameters
are A, m and \log s, in that order. Taking logs lets us keep s positive.

``` r

chick <- function(id) {
  subset(ChickWeight, Chick == id)
}

growth <- function(p, day) {
  z <- (day - p[2]) * exp(-p[3])
  p[1] * plogis(z)
}
```

### Diagonal damping

What if we can make a large change to A and compensate for it almost
exactly by changing m? Gauss-Newton can suggest a very long step that
way. The line search can shorten it, but that shortens the step in
*every* parameter. Let’s try increasing each diagonal entry of the
matrix returned by `hs` by a small fraction, say 0.1%.

Why should that help? Each diagonal entry of J^\mathsf{T}J is the sum of
squares of one column of J. Increasing it makes a large step in the
corresponding parameter more expensive in the linear least squares
problem, even when the effects of two such steps cancel out. This is
called *diagonal damping*. It can change the direction of the step. The
line search still uses the original objective and gradient.

We’ll work in kilograms and minimize the mean squared error.

In R, `dlogis(z)` gives us the derivative of `plogis(z)`. Multiply it by
A and the derivative of z with respect to m or \log s to get the second
or third column of the Jacobian.

``` r

fit_chick <- function(id, damping = 0) {
  d <- subset(chick(id), Time <= 20)
  kg <- d$weight / 1000
  n <- nrow(d)
  r <- function(p) growth(p, d$Time) - kg
  J <- function(p) {
    rate <- exp(-p[3])
    z <- (d$Time - p[2]) * rate
    b <- p[1] * dlogis(z)
    cbind(plogis(z), -b * rate, -b * z)
  }
  fg <- list(
    fn = function(p) mean(r(p)^2),
    gr = function(p) {
      drop(2 * crossprod(J(p), r(p)) / n)
    },
    hs = function(p) {
      B <- 2 * crossprod(J(p)) / n
      diag(B) <- (1 + damping) * diag(B)
      B
    }
  )
  start <- c(1.2 * max(kg), 10, log(5))
  mize(start, fg, method = "NEWTON")
}
```

We’ll start both fits with a final weight 20% above the largest weight
we’ve seen so far, m = 10 days and s = 5 days. The damping fraction is
fixed for the whole run. There’s nothing particularly special about
0.001.

``` r

plain38 <- fit_chick(38)
damped38 <- fit_chick(38, damping = 0.001)
plain38$terminate$what
#> [1] "max_iter"
damped38$terminate$what
#> [1] "max_iter"
```

Both runs used up all 100 iterations. Let’s see what we got for our
trouble. We’ll convert the root mean squared error (RMSE) and the
weights on days 20 and 21 back to grams. We’ll leave A in kg.

``` r

weigh <- function(fit) {
  w <- 1000 * growth(fit$par, 20:21)
  estimates <- c(
    RMSE = 1000 * sqrt(fit$f),
    day20 = w[1],
    day21 = w[2],
    A = fit$par[1]
  )
  round(estimates, 2)
}
rbind(
  Plain = weigh(plain38),
  Damped = weigh(damped38)
)
#>        RMSE  day20  day21     A
#> Plain  6.85 264.94 290.08 15.03
#> Damped 3.10 279.06 306.39 10.43
```

Damping more than halved the RMSE. But a ten-kilogram chicken? And
without damping we’re up to fifteen.

The fitted midpoints are around day 64 without damping and day 57 with
it. We’ve only seen the first 20 days. When t is this far below m, the
exponential in the denominator is much larger than one, so

w(t) \approx A e^{(t-m)/s} = (A e^{-m/s}) e^{t/s}.

Now we can see how to increase A and get away with it. Double A and add
s \log 2 to m and we get exactly the same exponential curve. That’s why
the first two columns of the Jacobian are nearly proportional. We can
fit this part of the growth curve quite well and still know very little
about the eventual weight.

### What happened on day 21?

``` r

tail(chick(38), 2)
#>     weight Time Chick Diet
#> 435    280   20    38    3
#> 436    290   21    38    3
```

The undamped forecast was only 0.08 g out! How did we manage that? On
day 20 the fitted weight was about 15 g too low. The curve then gained
25 g in a day when the chick gained only 10 g. The two errors almost
exactly cancelled. With damping we got day 20 about right, but the curve
still gained another 27 g. That left us more than 16 g too high on day
21.

Chick 29 weighed just one gram less on day 20. Let’s try the same thing
again.

``` r

plain29 <- fit_chick(29)
damped29 <- fit_chick(29, damping = 0.001)
rbind(
  Plain = weigh(plain29),
  Damped = weigh(damped29)
)
#>        RMSE  day20  day21     A
#> Plain  6.50 264.06 289.76 15.90
#> Damped 2.68 277.69 305.48 10.28
tail(chick(29), 2)
#>     weight Time Chick Diet
#> 327    279   20    29    2
#> 328    309   21    29    2
```

![Both chicks weigh about 280 g on day 20. The plain curves reach about
290 g on day 21 and the damped curves about 306 g. Chick 38 weighs 290 g
and chick 29 weighs 309
g.](gauss-newton_files/figure-html/growth-forecasts-1.png)

The dots show the last three weights used in each fit. The open diamond
is the weight we kept back for the forecast.

This time the chick gained 30 g and the damped forecast was within 4 g
of the observed weight. Damping reduced the RMSE for both chicks. We
picked these two because they give opposite answers to the forecasting
question. To find out how well the curves predict tomorrow’s weight,
we’d have to repeat the exercise with more chicks, keeping the last
weight out of each fit.
