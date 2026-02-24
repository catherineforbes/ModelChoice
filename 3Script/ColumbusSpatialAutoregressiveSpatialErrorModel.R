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

rho1.kernel.f <- function (rho1, rho2, beta, sigma2, y) {
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  
  output <- (d0-1)*log(rho1+1)+(D0-1)*log(1-rho1)+log(det(A1))-
    t(A2%*%(A1%*%y-X%*%beta))%*%(A2%*%(A1%*%y-X%*%beta))/(2*sigma2)
  return(output)
}

rho1.rwmh.f <- function (rho1, rho2, beta, sigma2, ss1, y) {
  # PERFORM RWMH IN THE RHO1 SPACE (V2)
  
  rho1.last <- rho1
  tau1.last <- log((rho1.last+1)/(1-rho1.last))
  tau1.new <- rnorm(1, tau1.last, ss1)
  rho1.new <- (exp(tau1.new)-1)/(1+exp(tau1.new))
  
  alpha <- rho1.kernel.f(rho1.new, rho2, beta, sigma2, y)-rho1.kernel.f(rho1.last, rho2, beta, sigma2, y)+
    log(abs(1-rho1.new^2))-log(abs(1-rho1.last^2))
  alpha <- min(exp(alpha), 1)
  
  output <- reject.f(alpha, rho1.last, rho1.new)
  return(output)
}

rho2.kernel.f <- function (rho1, rho2, beta, sigma2, y) {
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  
  output <- (d0-1)*log(rho2+1)+(D0-1)*log(1-rho2)+log(det(A2))-
    t(A2%*%(A1%*%y-X%*%beta))%*%(A2%*%(A1%*%y-X%*%beta))/(2*sigma2)
  return(output)
}

rho2.rwmh.f <- function (rho1, rho2, beta, sigma2, ss2, y) {
  # PERFORM RWMH IN THE RHO2 SPACE (V2)
  
  rho2.last <- rho2
  tau2.last <- log((rho2.last+1)/(1-rho2.last))
  tau2.new <- rnorm(1, tau2.last, ss2)
  rho2.new <- (exp(tau2.new)-1)/(1+exp(tau2.new))
  
  alpha <- rho2.kernel.f(rho1, rho2.new, beta, sigma2, y)-rho2.kernel.f(rho1, rho2.last, beta, sigma2, y)+
    log(abs(1-rho2.new^2))-log(abs(1-rho2.last^2))
  alpha <- min(exp(alpha), 1)
  
  output <- reject.f(alpha, rho2.last, rho2.new)
  return(output)
}

beta.sigma2.gibbs.f <- function (rho1, rho2, beta, sigma2, y) {
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  B1 <- solve(t(A2%*%X)%*%A2%*%X+solve(B0))
  b1 <- B1%*%(t(A2%*%X)%*%A2%*%A1%*%y+solve(B0, b0))
  c1 <- n/2+c0
  C1 <- (t(A2%*%A1%*%y)%*%A2%*%A1%*%y+t(b0)%*%solve(B0, b0)-t(b1)%*%solve(B1, b1))/2+C0
  
  sigma2.new <- 1/rgamma(1, c1, C1)
  beta.new <- rmvnorm(n = 1, mean = b1, sigma = sigma2.new*B1)
  
  output <- c(beta.new, sigma2.new)
  return(output)
}

# GENERATE THE MCMC INITIAL-RUN ---

b0 <- rep(0, p)
B0 <- 1e8*diag(p)
c0 <- .01
C0 <- .01
d0 <- 1.01
D0 <- 1.01
ss1 <- .25
ss2 <- .5

burn <- 2000
save <- 20000
count <- rep(0, 2)

theta.initial <- matrix(0, burn+save, p+3)
theta.initial[1, ] <- c(.2, .3, 50, -1, -.3, 10^2)+runif(p+3, 0, .1)

for (i in 2:(burn+save)) {
  rho1.rwmh <- rho1.rwmh.f(theta.initial[i-1, 1],
                           theta.initial[i-1, 2],
                           theta.initial[i-1, 3:(p+2)], theta.initial[i-1, p+3], ss1, y)
  theta.initial[i, 1] <- rho1.rwmh[1]
  count[1] <- count[1]+rho1.rwmh[2]
  
  rho2.rwmh <- rho2.rwmh.f(theta.initial[i, 1],
                           theta.initial[i-1, 2],
                           theta.initial[i-1, 3:(p+2)], theta.initial[i-1, p+3], ss2, y)
  theta.initial[i, 2] <- rho2.rwmh[1]
  count[2] <- count[2]+rho2.rwmh[2]
  
  theta.initial[i, 3:(p+3)] <- beta.sigma2.gibbs.f(theta.initial[i, 1],
                                                   theta.initial[i, 2],
                                                   theta.initial[i-1, 3:(p+2)], theta.initial[i-1, p+3], y)
}

theta.initial <- theta.initial[-(1:burn), ]
# theta.initial.mcmc <- mcmc(data = theta.initial)
# summary(theta.initial.mcmc)
# plot(theta.initial.mcmc[, 1])
# plot(theta.initial.mcmc[, 2])
# plot(theta.initial.mcmc[, p+3])

pm <- map_estimate(x = theta.initial)
pm <- pm$MAP_Estimate

# GENERATE THE FIRST MCMC REDUCED-RUN ---

count <- 0

rho1.reduce <- matrix(0, burn+save, p+2)
rho1.reduce[1, ] <- c(.3, 50, -1, -.3, 10^2)+runif(p+2, 0, .1)

for (i in 2:(burn+save)) {
  rho2.rwmh <- rho2.rwmh.f(pm[1],
                           rho1.reduce[i-1, 1],
                           rho1.reduce[i-1, 2:(p+1)], rho1.reduce[i-1, p+2], ss2, y)
  rho1.reduce[i, 1] <- rho2.rwmh[1]
  count <- count+rho2.rwmh[2]
  
  rho1.reduce[i, 2:(p+2)] <- beta.sigma2.gibbs.f(pm[1],
                                                 rho1.reduce[i, 1],
                                                 rho1.reduce[i-1, 2:(p+1)], rho1.reduce[i-1, p+2], y)
}

rho1.reduce <- rho1.reduce[-(1:burn), ]
# rho1.reduce.mcmc <- mcmc(data = rho1.reduce)
# summary(rho1.reduce.mcmc)
# plot(rho1.reduce.mcmc[, 1])
# plot(rho1.reduce.mcmc[, p+2])

# GENERATE THE SECOND MCMC REDUCED-RUN ---

rho.reduce <- matrix(0, burn+save, p+1)
rho.reduce[1, ] <- c(50, -1, -.3, 10^2)+runif(p+1, 0, .1)

for (i in 2:(burn+save)) {
  rho.reduce[i, ] <- beta.sigma2.gibbs.f(pm[1],
                                         pm[2],
                                         rho.reduce[i-1, 1:p], rho.reduce[i-1, p+1], y)
}

rho.reduce <- rho.reduce[-(1:burn), ]
# rho.reduce.mcmc <- mcmc(data = rho.reduce)
# summary(rho.reduce.mcmc)
# plot(rho.reduce.mcmc[, p+1])

######################################
# STEP 3: COMPUTE LOO WEIGHTS FOR PSIS
######################################

sarse.pl.f <- function (rho1, rho2, beta, sigma2, y) {
  # COMPUTE POINT-WISE LOG-LIKELIHOODS FOR NORMAL-SARSE (V2)
  
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  mean <- solve(A1, X%*%beta)
  Precision <- t(A2%*%A1)%*%A2%*%A1/sigma2
  
  numerator <- Precision%*%(y-mean)
  denominator <- diag(Precision)
  
  output <- dnorm(y, y-numerator/denominator, sqrt(1/denominator), log = T)
  return(output)
}

# USING DRAWS FROM THE INITIAL-RUN ---

G <- matrix(0, save, n)
for (i in 1:save) {
  pl <- sarse.pl.f(theta.initial[i, 1],
                   theta.initial[i, 2],
                   theta.initial[i, 3:(p+2)], theta.initial[i, p+3], y)
  G[i, ] <- -pl
}

G.psis <- psis(log_ratios = G)
G <- exp(G.psis$log_weights)

g <- colMeans(G.psis$log_weights)
# write.csv(g, 'ColumbusContiguitySpatialAutoregressiveSpatialErrorGradient.csv', row.names = F)
# write.csv(g, 'ColumbusGraphSpatialAutoregressiveSpatialErrorGradient.csv', row.names = F)
# write.csv(g, 'ColumbusDistanceSpatialAutoregressiveSpatialErrorGradient.csv', row.names = F)

# USING DRAWS FROM THE FIRST REDUCED-RUN ---

GG <- matrix(0, save, n)
for (i in 1:save) {
  pl <- sarse.pl.f(pm[1],
                   rho1.reduce[i, 1],
                   rho1.reduce[i, 2:(p+1)], rho1.reduce[i, p+2], y)
  GG[i, ] <- -pl
}

GG.psis <- psis(log_ratios = GG)
GG <- exp(GG.psis$log_weights)

# USING DRAWS FROM THE SECOND REDUCED-RUN ---

GGG <- matrix(0, save, n)
for (i in 1:save) {
  pl <- sarse.pl.f(pm[1],
                   pm[2],
                   rho.reduce[i, 1:p], rho.reduce[i, p+1], y)
  GGG[i, ] <- -pl
}

GGG.psis <- psis(log_ratios = GGG)
GGG <- exp(GGG.psis$log_weights)

############################################################################
# STEP 4: ESTIMATE LOG-MARGINAL LIKELIHOODS FOR FULL-DATA AND LOO POSTERIORS
############################################################################

prior.f <- function (rho1, rho2, beta, sigma2) {
  beta.sigma2.ordinate <- dmvnorm(x = t(beta), mean = b0, sigma = sigma2*B0, log = T)+
    dgamma(1/sigma2, c0, C0, log = T)+log(1/sigma2^2)
  
  rho1.ordinate <- dbeta((rho1+1)/2, d0, D0, log = T)+log(1/2)
  rho2.ordinate <- dbeta((rho2+1)/2, d0, D0, log = T)+log(1/2)
  
  output <- rho1.ordinate+rho2.ordinate+beta.sigma2.ordinate
  return(output)
}

sarse.f <- function (rho1, rho2, beta, sigma2, y) {
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  
  output <- dmvnorm(x = t(y), mean = solve(A1, X%*%beta), sigma = sigma2*solve(t(A2%*%A1)%*%A2%*%A1),
                    log = T)
  return(output)
}

posterior.f <- function (rho1, rho2, beta, sigma2, y) {
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  B1 <- solve(t(A2%*%X)%*%A2%*%X+solve(B0))
  b1 <- B1%*%(t(A2%*%X)%*%A2%*%A1%*%y+solve(B0, b0))
  c1 <- n/2+c0
  C1 <- (t(A2%*%A1%*%y)%*%A2%*%A1%*%y+t(b0)%*%solve(B0, b0)-t(b1)%*%solve(B1, b1))/2+C0
  
  beta.sigma2.ordinate <- dmvnorm(x = t(beta), mean = b1, sigma = sigma2*B1, log = T)+
    dgamma(1/sigma2, c1, C1, log = T)+log(1/sigma2^2)
  
  rho1.kde <- density(theta.initial[, 1])
  rho1.ordinate <- log(approx(rho1.kde$x, rho1.kde$y, rho1)$y)
  
  rho2.kde <- density(rho1.reduce[, 1])
  rho2.ordinate <- log(approx(rho2.kde$x, rho2.kde$y, rho2)$y)
  
  output <- rho1.ordinate+rho2.ordinate+beta.sigma2.ordinate
  return(output)
}

sarse.loo.f <- function (rho1, rho2, beta, sigma2, y, j) {
  # COMPUTE LOO LOG-LIKELIHOODS FOR NORMAL-SARSE (V1)
  
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  D <- I[-j, ]
  
  output <- dmvnorm(x = t(D%*%y), mean = D%*%solve(A1, X%*%beta),
                    sigma = sigma2*D%*%solve(t(A2%*%A1)%*%A2%*%A1)%*%t(D), log = T)
  return(output)
}

posterior.loo.f <- function (rho1, rho2, beta, sigma2, y, j) {
  A1 <- I-rho1*W
  A2 <- I-rho2*W
  D <- I[-j, ]
  S <- D%*%solve(t(A2%*%A1)%*%A2%*%A1, t(D))
  B1 <- solve(t(D%*%solve(A1, X))%*%solve(S)%*%D%*%solve(A1, X)+solve(B0))
  b1 <- B1%*%(t(D%*%solve(A1, X))%*%solve(S)%*%D%*%y+solve(B0, b0))
  c1 <- (n-1)/2+c0
  C1 <- (t(D%*%y)%*%solve(S, D%*%y)+t(b0)%*%solve(B0, b0)-t(b1)%*%solve(B1, b1))/2+C0
  
  beta.sigma2.ordinate <- dmvnorm(x = t(beta), mean = b1, sigma = sigma2*B1, log = T)+
    dgamma(1/sigma2, c1, C1, log = T)+log(1/sigma2^2)
  
  rho1.kde <- density(theta.initial[, 1], weights = G[, j]/sum(G[, j]))
  rho1.ordinate <- log(approx(rho1.kde$x, rho1.kde$y, rho1)$y)
  
  rho2.kde <- density(rho1.reduce[, 1], weights = GG[, j]/sum(GG[, j]))
  rho2.ordinate <- log(approx(rho2.kde$x, rho2.kde$y, rho2)$y)
  
  output <- rho1.ordinate+rho2.ordinate+beta.sigma2.ordinate
  return(output)
}

# ESTIMATE THE FULL-DATA LOG-MARGINAL LIKELIHOOD ---

rho1 <- pm[1]
rho2 <- pm[2]
beta <- pm[3:(p+2)]
sigma2 <- pm[p+3]

ml <- prior.f(rho1, rho2, beta, sigma2)+
  sarse.f(rho1, rho2, beta, sigma2, y)-
  posterior.f(rho1, rho2, beta, sigma2, y)

# ESTIMATE LOO LOG-MARGINAL LIKELIHOODS ---

ml.loo <- c()
for (j in 1:n) {
  ml.loo[j] <- prior.f(rho1, rho2, beta, sigma2)+
    sarse.loo.f(rho1, rho2, beta, sigma2, y, j)-
    posterior.loo.f(rho1, rho2, beta, sigma2, y, j)
}

evidence <- c(ml.loo, ml)
# write.csv(evidence, 'ColumbusContiguitySpatialAutoregressiveSpatialErrorEvidence.csv', row.names = F)
# write.csv(evidence, 'ColumbusGraphSpatialAutoregressiveSpatialErrorEvidence.csv', row.names = F)
# write.csv(evidence, 'ColumbusDistanceSpatialAutoregressiveSpatialErrorEvidence.csv', row.names = F)