# Preconditioning CG and truncated Newton

Suppose we’re at (3,1) and we’d like to minimize

f(x) = \tfrac12(x_1^2 + 9x_2^2).

Both coordinates have to get to zero. Which one would you change more?

The first derivatives give us the gradient g. Differentiating each of
those entries with respect to both coordinates gives us the two rows of
the Hessian H.

g(x) = \begin{pmatrix} x_1 \\ 9x_2 \end{pmatrix}, \qquad H(x) =
\begin{pmatrix} 1 & 0 \\ 0 & 9 \end{pmatrix}.

At our starting point the gradient is (3,9)^T. So if we head off in the
direction of steepest descent we’ll change the second coordinate three
times as much as the first. That’s exactly backwards.

The diagonal of H tells us why the second component of the gradient is
so large. The function curves nine times as sharply in that direction.
Let’s divide each component of the gradient by the corresponding
curvature. In matrix form we’re multiplying by P = H^{-1},

P g = \begin{pmatrix}1 & 0 \\ 0 & 1/9\end{pmatrix} \begin{pmatrix}3 \\
9\end{pmatrix} = \begin{pmatrix}3 \\ 1\end{pmatrix}.

The matrix P is our *preconditioner*. Subtract the scaled gradient from
our starting point and we’re at the minimum.

![Elliptical contours of a quadratic in two coordinates. From (3, 1) the
unscaled gradient step goes almost vertically down. The preconditioned
step goes left and down to the centre at (0,
0).](preconditioning_files/figure-html/first-directions-1.png)

Both arrows show the best step along the chosen direction. Even a
perfect line search along the negative gradient leaves us a fair way
from home.

## Supplying a preconditioner

Here’s how to give the conjugate gradient method (CG) in `mize` the
multipliers 1 and 1/9. We’ll ask the line search to try a step of one
first.

``` r

library(mize)

fg <- list(
  fn = function(x) (x[1]^2 + 9 * x[2]^2) / 2,
  gr = function(x) c(x[1], 9 * x[2]),
  hi = function(x) c(1, 1 / 9)
)
fit <- mize(
  c(3, 1),
  fg,
  method = "CG",
  preconditioner = fg$hi,
  step0 = 1,
  ginf_tol = 1e-6
)
fit[c("par", "iter")]
#> $par
#> [1] 0 0
#> 
#> $iter
#> [1] 1
```

In practice we’d like a cheap approximation to H^{-1}. CG and truncated
Newton (`method = "TN"`) call your `preconditioner` function with the
current parameters once per search direction. It can return a vector of
positive multipliers as above, a symmetric positive definite matrix P,
or a function that multiplies any vector v by that matrix.

Passing `preconditioner = fg$hi` keeps that particular function. If
`fg$hi` returns a vector or matrix, you can also use
`preconditioner = "hi"` to look it up in the current problem. That’s
handy when you [reuse an
optimizer](https://jlmelville.github.io/mize/dev/articles/stateful.html#checkpoint-and-resume).
If your callback returns a function, pass the callback directly.

The default, `preconditioner = NULL`, leaves preconditioning off even
when `fg` contains `hi`. If you don’t have an approximation handy, try
`preconditioner = "L-BFGS"` to build one from previous steps.

### What do CG and TN do with it?

CG starts off in the direction -Pg. On iteration k it can also use a
multiple of the previous direction,

d_k = -P_k g_k + \beta_k d\_{k-1}.

The `cg_update` argument determines how CG calculates \beta_k.

TN has a different use for P. Suppose we take a step d. Locally, the
Hessian tells us how much the gradient will change,

g(x+d) \approx g(x) + H(x)d.

We’d like the new gradient to be zero. TN uses an inner loop of linear
CG to solve Hd = -g approximately. For any guess at d, the *residual*

r = g + Hd

tells us how far we are from satisfying the equation. TN *truncates* the
solve when the residual is small enough or the curvature along the
search direction is zero or negative.

If we could invert H, adding -H^{-1}r to our guess would cancel the
residual. TN uses -Pr to guide the correction. Starting from d=0 gives
r=g, so the first direction is -Pg too.

Each pass through the inner loop needs a [Hessian-vector
product](https://jlmelville.github.io/mize/dev/articles/methods.html#hessian-vector-products-for-truncated-newton)
Hv to update the residual. A preconditioner can change how many passes
we need and how many Newton steps we take. We’ll count products over the
whole fit.

## Logistic regression

How much work can we save by dividing each component of the gradient by
the corresponding diagonal entry of H? Let’s try it on a logistic
regression with predictors on very different scales.

We’re predicting an outcome Y that’s either zero or one. Our matrix X
has one row for each of n observations. Multiplying row i by the vector
of coefficients b gives us a score \eta_i. Logistic regression turns
that score into a probability p_i of observing a one,

\eta_i = \sum_j X\_{ij} b_j, \qquad p_i =
\frac{e^{\eta_i}}{1+e^{\eta_i}}.

In R that’s `plogis(eta)`. If we observed a zero, the probability of
what we saw is 1-p_i, or conveniently `plogis(-eta)`. We can write the
probability of the observed outcome y_i in one expression. When y_i=0
the numerator is one.

\Pr(Y_i=y_i) = \frac{e^{y_i\eta_i}}{1+e^{\eta_i}}.

We’d like to choose b to make the observed outcomes as likely as
possible. For independent observations we multiply their probabilities
together. Taking logs turns the product into a sum. Changing the sign
gives us a loss to minimize. For one observation this is

\ell_i = \log(1+e^{\eta_i}) - y_i\eta_i.

We’ll minimize the average loss with a ridge penalty to discourage large
coefficients,

f(b) = \frac{1}{n}\sum_i \ell_i + \frac{\lambda}{2}\sum_j b_j^2.

We’ll simulate 2,000 observations with 48 predictors on much the same
scale (`Z`). Then we’ll multiply the columns by factors ranging from 1
to 30 (`X`).

``` r

set.seed(1729)
n <- 2000
d <- 48
Z <- matrix(rnorm(n * d), n)
prob <- plogis(drop(Z %*% rnorm(d)) / sqrt(d))
y <- rbinom(n, 1, prob)
X <- sweep(Z, 2, exp(seq(0, log(30), length.out = d)), "*")
```

### Getting the gradient

What happens to the loss if we change just one coefficient, say b_j?
Let’s take it in two stages. First, how does the loss for observation i
change with its score?

\frac{d\ell_i}{d\eta_i} = \frac{e^{\eta_i}}{1+e^{\eta_i}} - y_i =
p_i-y_i.

Second, how much does the score change? The only term in \eta_i that
involves b_j is X\_{ij}b_j, so the rate of change is X\_{ij}.
Multiplying the two rates of change gives us

\frac{\partial\ell_i}{\partial b_j} =
\frac{d\ell_i}{d\eta_i}\frac{\partial\eta_i}{\partial b_j} = (p_i-y_i)
X\_{ij}.

The only term in the penalty involving b_j is \lambda b_j^2/2. Add its
derivative, \lambda b_j, to the average of the derivatives above and we
have component j of the gradient,

g_j = \frac{1}{n}\sum_i X\_{ij}(p_i-y_i) + \lambda b_j.

That sum is the dot product of column j of X with the vector of
prediction errors. `crossprod(X, p - y)` does all the columns at once,

g = X^T(p-y)/n + \lambda b.

### Getting the diagonal

Now differentiate g_j with respect to b_j once more. Inside the sum only
p_i depends on b_j. Differentiating the probability with respect to the
score gives

\frac{dp_i}{d\eta_i} = \frac{e^{\eta_i}}{(1+e^{\eta_i})^2} = p_i(1-p_i).

As before, the score changes at a rate of X\_{ij}. So

\frac{\partial p_i}{\partial b_j} = p_i(1-p_i) X\_{ij}.

There’s already one X\_{ij} in the sum for g_j, so we end up with its
square. The derivative of \lambda b_j supplies the last term.

H\_{jj} = \frac{1}{n} \sum_i X\_{ij}^2 p_i(1-p_i) + \lambda.

There’s our scaling problem. At b=0 every probability is 1/2, so
multiplying a column by 30 multiplies the sum by 900. For our
preconditioner we’ll use P\_{jj}=1/H\_{jj}.

### Multiplying by the full Hessian

TN also needs the effect of the off-diagonal entries. Differentiating
g_j with respect to a different coefficient b_k puts X\_{ij}X\_{ik} in
the sum instead of X\_{ij}^2, and the penalty contributes only on the
diagonal. If W is diagonal with entries p_i(1-p_i)/n, we have

H = X^T W X + \lambda I.

Our `hi` function will return the reciprocals of the diagonal entries.
For TN we’ll also supply `hvp` to calculate Hv without forming H. Start
with Xv and scale each entry by the same weights we used in `hi`.

Hv = X^T\bigl(W(Xv)\bigr) + \lambda v.

``` r

logistic <- function(X, y, lambda = 0.01) {
  n <- nrow(X)
  X2 <- X^2
  logistic_weights <- function(b) {
    p <- plogis(drop(X %*% b))
    p * (1 - p) / n
  }
  list(
    fn = function(b) {
      eta <- drop(X %*% b)
      log_prob <- plogis(ifelse(y == 1, eta, -eta), log.p = TRUE)
      -mean(log_prob) + lambda * sum(b^2) / 2
    },
    gr = function(b) {
      p <- plogis(drop(X %*% b))
      drop(crossprod(X, p - y)) / n + lambda * b
    },
    hi = function(b) {
      diagonal <- drop(crossprod(X2, logistic_weights(b))) + lambda
      1 / diagonal
    },
    hvp = function(b, v) {
      w <- logistic_weights(b)
      drop(crossprod(X, w * drop(X %*% v))) + lambda * v
    }
  )
}
```

### How much work did we save?

We’ll start all the coefficients at zero and stop when the largest
absolute component of the gradient is at most 10^{-6}. The little
function below runs `mize` once for each choice of preconditioner.

``` r

compare <- function(method, start, fg, choices) {
  lapply(choices, function(pc) {
    mize(
      start,
      fg,
      method = method,
      preconditioner = pc,
      ginf_tol = 1e-6,
      abs_tol = NULL,
      step_tol = NULL,
      max_iter = 300
    )
  })
}

choices <- list(None = NULL, "L-BFGS" = "L-BFGS", Diagonal = "hi")
fg <- logistic(X, y)
cg <- compare("CG", numeric(d), fg, choices)
tn <- compare("TN", numeric(d), fg, choices)
```

For CG we’ll count iterations (`iter`) and gradient evaluations (`ng`).
For TN we’ll count calls to `fg$hvp` (`nhvp`). Without `fg$hvp`, TN
estimates Hv from gradient differences. The extra evaluations count
towards `ng` and `nhvp` stays at zero.

| Preconditioner | CG iter | CG ng | TN nhvp |
|:---------------|--------:|------:|--------:|
| None           |     200 |   358 |     140 |
| L-BFGS         |     177 |   318 |     148 |
| Diagonal       |       8 |    18 |      12 |

All six fits reach the same objective value to six decimal places
(0.574677). The diagonal cuts the number of gradient evaluations from
358 to 18. For TN, the 6 calls to `hi` (`tn$Diagonal$nhi`) save us 128
Hessian-vector products.

What if we’d left the columns alone?

``` r

original <- logistic(Z, y)
cg0 <- compare("CG", numeric(d), original, choices)
tn0 <- compare("TN", numeric(d), original, choices)
```

| Preconditioner | CG iter | CG ng | TN nhvp |
|:---------------|--------:|------:|--------:|
| None           |       7 |    16 |       7 |
| L-BFGS         |       7 |    16 |       7 |
| Diagonal       |       7 |    16 |       7 |

Now CG takes 7 iterations and TN uses 7 products whichever option we
choose. Calculating the diagonal is extra work for no saving.

Why bother with preconditioning if we can just rescale the columns?
Dividing a column by 30 requires multiplying its coefficient by 30 to
give the same predictions. We’ve just multiplied that coefficient’s
contribution to the ridge penalty by 900. Preconditioning lets us keep
the penalty we chose in the original units.

## Non-diagonal preconditioners

A diagonal preconditioner can scale v_1 and v_2 independently. What if
we’d like the first entry of Pv to depend on both of them? We can return
a matrix P from our callback. Or, if we know a quick way of calculating
Pv, we can return a function of v instead. Let’s try both on the same
problem.

### Extended Rosenbrock

We’ll minimize the sum of 200 copies of the Rosenbrock function. Each
copy has its own pair of variables (a,b) and a minimum at (1,1).

\begin{aligned} f(x) &= \sum\_{k=1}^{200} F(x\_{2k-1},x\_{2k}), \\
F(a,b) &= (1-a)^2 + 100(b-a^2)^2. \end{aligned}

We only need to work out the derivatives for one pair. Write q=b-a^2.
The derivative of 100q^2 is 200q times the derivative of q, which is -2a
for a and 1 for b. So the two entries of the gradient are

g\_{\rm pair} = \begin{pmatrix} 2(a-1) - 400a q \\ 200q \end{pmatrix}.

Differentiate the first entry with respect to a and we get 2 - 400q +
800a^2. Differentiating it with respect to b gives -400a. Doing the same
for the second entry gives us the second row of the Hessian for this
pair,

H\_{\rm pair} = \begin{pmatrix} 2+1200a^2-400b & -400a \\ -400a & 200
\end{pmatrix}.

Different pairs have no variables in common. So the entire Hessian is
made up of 200 of these two-by-two blocks down the diagonal, with zeros
everywhere else. Here’s the corner of the Hessian for the first three
pairs, with each pair at (a,b)=(1/2,1/4).

![Heatmap of six rows and columns of the Hessian. Each pair has a block
with 202 and 200 on the diagonal and two entries of -200 off the
diagonal. All entries between pairs are
zero.](preconditioning_files/figure-html/block-heatmap-1.png)

### What does the diagonal leave out?

Keeping just the diagonal throws away both orange entries in each block.
At -200 each, they’re about as large in magnitude as the two we’ve kept.

What difference does that make? Suppose we change a by u and b by v. For
a small step s=(u,v)^T we can approximate the change in the function by
a linear term and a quadratic term,

F(a+u,b+v) - F(a,b) \approx g\_{\rm pair}^T s + Q(s).

The Hessian supplies the quadratic term. Using one block from the
heatmap gives us

\begin{aligned} Q(s) &= \tfrac12 s^T H\_{\rm pair}s \\ &=
\tfrac12(202u^2 - 400uv + 200v^2) \\ &= 101u^2 - 200uv + 100v^2.
\end{aligned}

Keeping just the diagonal drops the -200uv term. Let’s compare Q(s) for
two steps of the same length.

| Step s | Full block | Diagonal only |
|:-------|-----------:|--------------:|
| (t,t)  |        t^2 |        201t^2 |
| (t,-t) |     401t^2 |        201t^2 |

When we increase both variables together, the -200uv term almost cancels
the other two. When we increase one and decrease the other, it adds to
them. The diagonal gives us the same answer either way.

Both contours below show just the quadratic term at (1/2,1/4). Fixing
Q(s)=1 lets us compare the curvature in different directions.

![Contours of equal quadratic cost at a = 0.5 and b = 0.25. The full
block gives a long narrow ellipse along the line where a and b change by
the same amount. Keeping the diagonal gives a small, almost circular
contour around
zero.](preconditioning_files/figure-html/block-contours-1.png)

From the table, Q(s)=1 for the full block when t=1 in the first row and
t=1/\sqrt{401} in the second. That’s why the blue contour extends about
20 times as far in the (1,1) direction as in the (1,-1) direction. The
diagonal gives us the almost circular dashed contour.

### Multiplying by the Hessian

For TN, `hvp(x, v)` must return H(x)v. We can do the multiplication a
pair at a time. Call the top row of a block (h,k). Its contribution to
the product is

\begin{pmatrix} h & k \\ k & 200\end{pmatrix} \begin{pmatrix}v_1 \\
v_2\end{pmatrix} = \begin{pmatrix}h v_1 + k v_2 \\ k v_1 +
200v_2\end{pmatrix}.

The odd positions `i` hold the first member of each pair and the even
positions `j` the second. `c(rbind(...))` interleaves the two sets of
results. We’ll vary the starting values a little so the pairs don’t all
do exactly the same thing.

``` r

x0 <- rep(c(-1.2, 1), 200)
x0 <- x0 + 0.15 * sin(seq_along(x0))
i <- seq(1, length(x0), 2)
j <- i + 1

rosen <- list(
  fn = function(x) sum((1 - x[i])^2 + 100 * (x[j] - x[i]^2)^2),
  gr = function(x) {
    q <- x[j] - x[i]^2
    c(rbind(2 * (x[i] - 1) - 400 * x[i] * q, 200 * q))
  },
  hvp = function(x, v) {
    h <- 2 + 1200 * x[i]^2 - 400 * x[j]
    k <- -400 * x[i]
    c(rbind(h * v[i] + k * v[j], k * v[i] + 200 * v[j]))
  }
)
```

### Choosing an inverse approximation

Why not just invert each Hessian block? Take one pair at (0,0.01). The
gradient is (-2,2)^T and the Hessian is diagonal with entries -2 and
200. Using their reciprocals gives us the direction d=-Pg=(-1,-0.01)^T.
The slope in that direction is g^T d=2-0.02=1.98. We’d be heading
uphill!

That’s why we want P to be positive definite. Whenever g is nonzero, g^T
P g is positive, so the slope is negative,

g^T(-Pg) = -g^T P g \< 0.

How can we keep the off-diagonal entries and still get a downhill
direction? For any fixed a, the term 100(b-a^2)^2 is smallest at b=a^2.
Evaluating the Hessian block there gives us

B = \begin{pmatrix} 2+800a^2 & -400a \\ -400a & 200 \end{pmatrix}.

For the diagonal preconditioner we’ll take the reciprocals of the two
diagonal entries of B.

``` r

rosen$hi <- function(x) 1 / c(rbind(2 + 800 * x[i]^2, 200))
```

For the full block we’ll need the determinant,

\begin{aligned} \det B &= 200(2+800a^2) - (-400a)^2 \\ &= 400.
\end{aligned}

Swapping the diagonal entries, changing the signs of the off-diagonal
entries and dividing by 400 gives

P\_{\rm pair} = B^{-1} = \begin{pmatrix} 1/2 & a \\ a & 2a^2 + 1/200
\end{pmatrix}.

We can check positive definiteness directly. For any nonzero v,

v^T P\_{\rm pair}v = \tfrac12(v_1+2av_2)^2 + v_2^2/200 \> 0.

### Returning a matrix or a function

Here’s the matrix version. Each row of `cbind(i, j)` picks out the top
right entry of one block.

``` r

dense <- function(x) {
  a <- x[i]
  P <- matrix(0, length(x), length(x))
  P[cbind(i, i)] <- 1 / 2
  P[cbind(j, j)] <- 2 * a^2 + 1 / 200
  P[cbind(i, j)] <- P[cbind(j, i)] <- a
  P
}
```

With 200 pairs of variables, `dense(x)` returns a 400 \times 400 matrix.
The 200 two-by-two blocks account for just 200 \times 4 = 800 of its
160,000 entries. The other 159,200 are always zero.

We can calculate Pv without storing all those zeros. As we did for
`hvp`, we’ll multiply by each block directly. Here `blocks(x)` prepares
the entries that depend on x. The function it returns uses those same
entries for every v in the inner solve. Let’s count how often TN calls
it.

``` r

applications <- 0
blocks <- function(x) {
  a <- x[i]
  d <- 2 * a^2 + 1 / 200
  function(v) {
    applications <<- applications + 1
    c(rbind(v[i] / 2 + a * v[j], a * v[i] + d * v[j]))
  }
}

choices$Dense <- dense
choices$Blocks <- blocks
results <- compare("TN", x0, rosen, choices)
```

| Preconditioner | Iterations | Products | nhi |
|:---------------|-----------:|---------:|----:|
| None           |         62 |      125 |   0 |
| L-BFGS         |         41 |      129 |   0 |
| Diagonal       |         85 |      343 |  85 |
| Dense          |         30 |       75 |  30 |
| Blocks         |         30 |       75 |  30 |

All five runs reach the minimum. Keeping only the diagonal makes TN use
more Hessian-vector products than leaving preconditioning off. Both ways
of keeping the pairs together cut the number of products.

TN called `blocks(x)` 30 times and applied the functions it got back to
75 vectors. Only the outer calls count towards `nhi`. The products in
the table (`nhvp`) are calls to `rosen$hvp`.

## How much did each iteration cost?

The dense matrix and the function give us the same Pv. Does it matter
which one we give to `mize`?

``` r

elapsed_ms <- function(pc) {
  time <- system.time(
    compare("TN", x0, rosen, list(pc)),
    gcFirst = FALSE
  )
  1000 * time[["elapsed"]]
}
timed <- choices[c("None", "Dense", "Blocks")]
sapply(timed, function(pc) median(replicate(9, elapsed_ms(pc))))
```

Here are the median times from nine fits per choice, all from the same
starting point. Dividing the time for a fit by the number of outer
iterations gives the average cost of an iteration.

| Preconditioner | Iterations | ms/iter | Total ms |
|:---------------|-----------:|--------:|---------:|
| None           |         62 |    0.29 |       18 |
| Dense          |         30 |    3.17 |       95 |
| Blocks         |         30 |    0.33 |       10 |

Both versions saved us 32 iterations. With `dense`, each iteration took
about eleven times as long. For each direction we built the full matrix
and `mize` checked that it was positive definite with a Cholesky
factorization.

With `blocks` we still took just 30 iterations and avoided building and
factoring that matrix. The whole fit took 10 ms, down from 18 ms without
preconditioning.
