#####################
# STEP 1: IMPORT DATA
#####################

if (requireNamespace("sf", quietly = TRUE)) {
  columbus <- sf::st_read(system.file("shapes/columbus.gpkg", package="spData")[1])
  plot(sf::st_geometry(columbus))
}

# .csv <- '2TidyInput/ColumbusContiguityMatrix.csv'
# .csv <- '2TidyInput/ColumbusGraphMatrix.csv'
# .csv <- '2TidyInput/ColumbusDistanceMatrix.csv'
W <- read.csv(.csv)
W <- data.matrix(W)

y <- columbus$CRIME
X <- cbind(1, columbus$INC, columbus$HOVAL)
n <- nrow(X)
p <- ncol(X)
I <- diag(n)

#################################################
# STEP 2: GENERATE MCMC INITIAL- AND REDUCED-RUNS
#################################################

reject.f <- function (alpha, last, new) {
  if (alpha<=runif(1)) {
    output <- c(last, 0)
  } else {
    output <- c(new, 1)
  }
  return(output)
}

rho1.kernel.f <- function (rho1, beta, sigma2, zeta, y) {
  Z <- diag(sqrt(zeta))
  A1 <- I-rho1*W
  
  output <- (d0-1)*log(rho1+1)+(D0-1)*log(1-rho1)+log(det(A1))-
    t(solve(Z, A1%*%y-X%*%beta))%*%solve(Z, A1%*%y-X%*%beta)/(2*sigma2)
  return(output)
}

rho1.rwmh.f <- function (rho1, beta, sigma2, zeta, ss1, y) {
  # PERFORM RWMH IN THE RHO1 SPACE (V2)
  
  rho1.last <- rho1
  tau1.last <- log((rho1.last+1)/(1-rho1.last))
  tau1.new <- rnorm(1, tau1.last, ss1)
  rho1.new <- (exp(tau1.new)-1)/(1+exp(tau1.new))
  
  alpha <- rho1.kernel.f(rho1.new, beta, sigma2, zeta, y)-rho1.kernel.f(rho1.last, beta, sigma2, zeta, y)+
    log(abs(1-rho1.new^2))-log(abs(1-rho1.last^2))
  alpha <- min(exp(alpha), 1)
  
  output <- reject.f(alpha, rho1.last, rho1.new)
  return(output)
}

beta.sigma2.gibbs.f <- function (rho1, beta, sigma2, zeta, y) {
  Z <- diag(sqrt(zeta))
  A1 <- I-rho1*W
  B1 <- solve(t(solve(Z, X))%*%solve(Z, X)+solve(B0))
  b1 <- B1%*%(t(solve(Z, X))%*%solve(Z, A1%*%y)+solve(B0, b0))
  c1 <- n/2+c0
  C1 <- (t(solve(Z, A1%*%y))%*%solve(Z, A1%*%y)+t(b0)%*%solve(B0, b0)-t(b1)%*%solve(B1, b1))/2+C0
  
  sigma2.new <- 1/rgamma(1, c1, C1)
  beta.new <- rmvnorm(n = 1, mean = b1, sigma = sigma2.new*B1)
  
  output <- c(beta.new, sigma2.new)
  return(output)
}

zeta.gibbs.f <- function (rho1, beta, sigma2, zeta, y) {
  A1 <- I-rho1*W
  
  output <- 1/rgamma(n, rep((v0+1)/2, n), (A1%*%y-X%*%beta)^2/(2*sigma2)+(v0-2)/2)
  return(output)
}

# GENERATE THE MCMC INITIAL-RUN ---

b0 <- rep(0, p)
B0 <- 1e8*diag(p)
c0 <- .01
C0 <- .01
d0 <- 1.01
D0 <- 1.01
v0 <- 8
ss1 <- .2

burn <- 2000
save <- 20000
count <- 0

theta.initial <- matrix(0, burn+save, n+p+2)
theta.initial[1, ] <- c(.45, 45, -1.5, -.1, 9^2, 1/rgamma(n, v0/2, (v0-2)/2))+runif(n+p+2, 0, .1)

for (i in 2:(burn+save)) {
  rho1.rwmh <- rho1.rwmh.f(theta.initial[i-1, 1],
                           theta.initial[i-1, 2:(p+1)], theta.initial[i-1, p+2],
                           theta.initial[i-1, (p+3):(n+p+2)], ss1, y)
  theta.initial[i, 1] <- rho1.rwmh[1]
  count <- count+rho1.rwmh[2]
  
  theta.initial[i, 2:(p+2)] <- beta.sigma2.gibbs.f(theta.initial[i, 1],
                                                   theta.initial[i-1, 2:(p+1)], theta.initial[i-1, p+2],
                                                   theta.initial[i-1, (p+3):(n+p+2)], y)
  
  theta.initial[i, (p+3):(n+p+2)] <- zeta.gibbs.f(theta.initial[i, 1],
                                                  theta.initial[i, 2:(p+1)], theta.initial[i, p+2],
                                                  theta.initial[i-1, (p+3):(n+p+2)], y)
}

theta.initial <- theta.initial[-(1:burn), ]
# theta.initial.mcmc <- mcmc(data = theta.initial[, 1:(p+2)])
# summary(theta.initial.mcmc)
# plot(theta.initial.mcmc[, 1])
# plot(theta.initial.mcmc[, p+2])

pm <- map_estimate(x = theta.initial)
pm <- pm$MAP_Estimate

# GENERATE THE FIRST MCMC REDUCED-RUN ---

rho1.reduce <- matrix(0, burn+save, n+p+1)
rho1.reduce[1, ] <- c(45, -1.5, -.1, 9^2, 1/rgamma(n, v0/2, (v0-2)/2))+runif(n+p+1, 0, .1)

for (i in 2:(burn+save)) {
  rho1.reduce[i, 1:(p+1)] <- beta.sigma2.gibbs.f(pm[1],
                                                 rho1.reduce[i-1, 1:p], rho1.reduce[i-1, p+1],
                                                 rho1.reduce[i-1, (p+2):(n+p+1)], y)
  
  rho1.reduce[i, (p+2):(n+p+1)] <- zeta.gibbs.f(pm[1],
                                                rho1.reduce[i, 1:p], rho1.reduce[i, p+1],
                                                rho1.reduce[i-1, (p+2):(n+p+1)], y)
}

rho1.reduce <- rho1.reduce[-(1:burn), ]
# rho1.reduce.mcmc <- mcmc(data = rho1.reduce[, 1:(p+1)])
# summary(rho1.reduce.mcmc)
# plot(rho1.reduce.mcmc[, p+1])

# GENERATE THE SECOND MCMC REDUCED-RUN ---

theta.reduce <- matrix(0, burn+save, n)
theta.reduce[1, ] <- 1/rgamma(n, v0/2, (v0-2)/2)

for (i in 2:(burn+save)) {
  theta.reduce[i, ] <- zeta.gibbs.f(pm[1],
                                    pm[2:(p+1)], pm[p+2],
                                    theta.reduce[i-1, ], y)
}

theta.reduce <- theta.reduce[-(1:burn), ]

######################################
# STEP 3: COMPUTE LOO WEIGHTS FOR PSIS
######################################

sar.pl.f <- function (rho1, beta, sigma2, zeta, y) {
  # COMPUTE POINT-WISE LOG-LIKELIHOODS FOR THE AUGMENTED T-SAR (V2)
  
  Z <- diag(sqrt(zeta))
  A1 <- I-rho1*W
  mean <- solve(A1, X%*%beta)
  Precision <- t(solve(Z, A1))%*%solve(Z, A1)/sigma2
  
  numerator <- Precision%*%(y-mean)
  denominator <- diag(Precision)
  
  output <- dnorm(y, y-numerator/denominator, sqrt(1/denominator), log = T)
  return(output)
}

# USING DRAWS FROM THE INITIAL-RUN ---

G <- matrix(0, save, n)
for (i in 1:save) {
  pl <- sar.pl.f(theta.initial[i, 1],
                 theta.initial[i, 2:(p+1)], theta.initial[i, p+2],
                 theta.initial[i, (p+3):(n+p+2)], y)
  G[i, ] <- -pl
}

G.psis <- psis(log_ratios = G)
G <- exp(G.psis$log_weights)

g <- colMeans(G.psis$log_weights)
# write.csv(g, 'ColumbusContiguitySpatialAutoregressiveTGradient.csv', row.names = F)
# write.csv(g, 'ColumbusGraphSpatialAutoregressiveTGradient.csv', row.names = F)
# write.csv(g, 'ColumbusDistanceSpatialAutoregressiveTGradient.csv', row.names = F)

# USING DRAWS FROM THE FIRST REDUCED-RUN ---

GG <- matrix(0, save, n)
for (i in 1:save) {
  pl <- sar.pl.f(pm[1],
                 rho1.reduce[i, 1:p], rho1.reduce[i, p+1],
                 rho1.reduce[i, (p+2):(n+p+1)], y)
  GG[i, ] <- -pl
}

GG.psis <- psis(log_ratios = GG)
GG <- exp(GG.psis$log_weights)

# USING DRAWS FROM THE SECOND REDUCED-RUN ---

GGG <- matrix(0, save, n)
for (i in 1:save) {
  pl <- sar.pl.f(pm[1],
                 pm[2:(p+1)], pm[p+2],
                 theta.reduce[i, ], y)
  GGG[i, ] <- -pl
}

GGG.psis <- psis(log_ratios = GGG)
GGG <- exp(GGG.psis$log_weights)

############################################################################
# STEP 4: ESTIMATE LOG-MARGINAL LIKELIHOODS FOR FULL-DATA AND LOO POSTERIORS
############################################################################

prior.f <- function (rho1, beta, sigma2) {
  rho1.ordinate <- dbeta((rho1+1)/2, d0, D0, log = T)+log(1/2)
  
  beta.sigma2.ordinate <- dmvnorm(x = t(beta), mean = b0, sigma = sigma2*B0, log = T)+
    dgamma(1/sigma2, c0, C0, log = T)+log(1/sigma2^2)
  
  output <- rho1.ordinate+beta.sigma2.ordinate
  return(output)
}

sar.f <- function (rho1, beta, sigma2, y) {
  A1 <- I-rho1*W
  
  output <- dmvt(x = t(y), delta = solve(A1, X%*%beta), sigma = (v0-2)/v0*sigma2*solve(t(A1)%*%A1),
                 df = v0, log = T, type = 'shifted')
  return(output)
}

sar.loo.f <- function (rho1, beta, sigma2, y, j) {
  # COMPUTE LOO LOG-LIKELIHOODS FOR T-SAR W/O DATA AUGMENTATION (V1)
  
  A1 <- I-rho1*W
  D <-I[-j, ]
  
  output <- dmvt(x = t(D%*%y), delta = D%*%solve(A1, X%*%beta),
                 sigma = (v0-2)/v0*sigma2*D%*%solve(t(A1)%*%A1)%*%t(D), df = v0, log = T, type = 'shifted')
  return(output)
}

# ESTIMATE THE FULL-DATA LOG-MARGINAL LIKELIHOOD ---

rho1 <- pm[1]
beta <- pm[2:(p+1)]
sigma2 <- pm[p+2]

rho1.kde <- density(theta.initial[, 1])
rho1.ordinate <- log(approx(rho1.kde$x, rho1.kde$y, rho1)$y)

beta.sigma2.ordinate <- c()
for (i in 1:save) {
  zeta <- rho1.reduce[i, (p+2):(n+p+1)]
  Z <- diag(sqrt(zeta))
  A1 <- I-rho1*W
  B1 <- solve(t(solve(Z, X))%*%solve(Z, X)+solve(B0))
  b1 <- B1%*%(t(solve(Z, X))%*%solve(Z, A1%*%y)+solve(B0, b0))
  c1 <- n/2+c0
  C1 <- (t(solve(Z, A1%*%y))%*%solve(Z, A1%*%y)+t(b0)%*%solve(B0, b0)-t(b1)%*%solve(B1, b1))/2+C0
  
  beta.sigma2.ordinate[i] <- dmvnorm(x = t(beta), mean = b1, sigma = sigma2*B1, log = T)+
    dgamma(1/sigma2, c1, C1, log = T)+log(1/sigma2^2)
}

ml <- prior.f(rho1, beta, sigma2)+
  sar.f(rho1, beta, sigma2, y)-
  rho1.ordinate-mean(beta.sigma2.ordinate)

# ESTIMATE LOO LOG-MARGINAL LIKELIHOODS ---

beta.sigma2.ordinate.loo <- beta.sigma2.ordinate*GG/rowSums(GG)

ml.loo <- c()
for (j in 1:n) {
  rho1.kde.loo <- density(theta.initial[, 1], weights = G[, j]/sum(G[, j]))
  rho1.ordinate.loo <- log(approx(rho1.kde.loo$x, rho1.kde.loo$y, rho1)$y)
  
  ml.loo[j] <- prior.f(rho1, beta, sigma2)+
    sar.loo.f(rho1, beta, sigma2, y, j)-
    rho1.ordinate.loo-mean(beta.sigma2.ordinate.loo[, j])
}

evidence <- c(ml.loo, ml)
# write.csv(evidence, 'ColumbusContiguitySpatialAutoregressiveTEvidence.csv', row.names = F)
# write.csv(evidence, 'ColumbusGraphSpatialAutoregressiveTEvidence.csv', row.names = F)
# write.csv(evidence, 'ColumbusDistanceSpatialAutoregressiveTEvidence.csv', row.names = F)