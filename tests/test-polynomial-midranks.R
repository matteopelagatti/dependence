library(dependence)

# Even-sized tie groups have fractional mid-ranks. The order-one statistic
# must be exactly n times Spearman's squared mid-rank correlation.
x <- c(1, 1, 2, 3, 3, 4, 5, 5, 6, 7, 7, 8)
y <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8)
r <- indeptest(x, y, p = 1, q = 1, ties = "average",
               test = c("Pillai", "Bartlett"))
stopifnot(isTRUE(all.equal(r$P_stat, length(x) * cor(rank(x), rank(y))^2)))

# Independent canonical-correlation reference at the application order.
set.seed(52)
x <- sample(1:12, 135, replace = TRUE)
y <- sample(1:10, 135, replace = TRUE)
for (orders in list(c(3, 3), c(2, 3))) {
  p <- orders[1]; q <- orders[2]; n <- length(x)
  X <- outer(rank(x)/(n+1), seq_len(p), `^`)
  Y <- outer(rank(y)/(n+1), seq_len(q), `^`)
  l2 <- cancor(X, Y)$cor^2
  r <- indeptest(x, y, p = p, q = q, ties = "average",
                 test = c("Pillai", "Bartlett"))
  stopifnot(isTRUE(all.equal(r$P_stat, n*sum(l2), tolerance = 1e-9)),
            isTRUE(all.equal(r$B_stat, -(n-(p+q+3)/2)*sum(log1p(-l2)),
                             tolerance = 1e-9)))
  ix <- sample.int(n)
  s <- indeptest(x[ix], y[ix], p = p, q = q, ties = "average",
                 test = c("Pillai", "Bartlett"))
  stopifnot(isTRUE(all.equal(r$B_stat, s$B_stat, tolerance = 1e-9)))
}

# With a binary factor and degree one, the statistic is n times the
# fraction of mid-rank variance explained by the group indicator.
f <- factor(rep(c("a", "b"), length.out = length(y)))
r <- indeptest(f, y, p = 1, q = 1, basis_fct = "dummy",
               basis_num = "poly", ties = "average")
stopifnot(isTRUE(all.equal(r$P_stat,
                          length(y)*cor(as.numeric(f), rank(y))^2)))
