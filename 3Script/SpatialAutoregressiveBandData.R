###############################################################
# STEP 1: GENERATE A NORMAL-SAR SAMPLE WITH AN ADDITIVE OUTLIER
###############################################################

n <- 100
I <- diag(n)

W <- matrix(0, n, n)
for (i in 1:n) {
  for (j in 1:n) {
    W[i, j] <- max(1-abs(i-j)/5, 0)
  }
}
diag(W) <- 0
W <- W/rowSums(W)

# rcbp <- brewer.pal(n = 9, name = 'Greys')
# image(1:n, 1:n, t(W),                     # LET X DENOTE ROWS AND Y DENOTE COLUMNS
#       col = rcbp, ylim = rev(range(1:n)), # LET TOP LEFT BE THE ORIGIN
#       main = 'BANDED SPATIAL WEIGHTS MATRIX', xlab = 'INDEX', ylab = 'INDEX')

p <- 4
.mu <- rep(0, p)
.Sigma <- diag(p)
for (i in 1:(p-1)) {
  .Sigma[i, i+1] <- .5 # RHS OF THE DIAGONAL
  .Sigma[i+1, i] <- .5 # LHS OF THE DIAGONAL
}
X <- rmvnorm(n = n, mean = .mu, sigma = .Sigma)

rho1 <- .4
beta <- c(1, 2, 3, 4)
sigma2 <- 1
A1 <- I-rho1*W
y <- rmvnorm(n = 1, mean = solve(A1, X%*%beta), sigma = sigma2*solve(t(A1)%*%A1))
y <- t(y)

# delta <- 0
y[50] <- y[50]+delta*sqrt(sigma2)