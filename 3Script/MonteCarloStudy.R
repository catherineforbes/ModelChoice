############################################################################################################
# COMPUTER CODE FOR PROJ. 2: ASSESSING CASE INFLUENCE ON MARGINAL LIKELIHOODS FOR SPATIAL ECONOMETRIC MODELS
############################################################################################################

library(RColorBrewer)
library(mvtnorm)
library(coda)
library(bayestestR)
library(loo)

seed <- 123
set.seed(seed)

##########################################################################################
# GENERATE K*L SETS OF DATA FROM ONE OF THE TRUE DGPS AND FIT ONE OF THE REGRESSION MODELS
##########################################################################################

K <- 100
L <- 5

data <- paste0('SpatialAutoregressive', 'Data')
model <- paste0('SpatialAutoregressive', 'Model')

influence.list <- list()
tpb <- txtProgressBar(0, K, style = 3)

for (l in 1:L) {
  # CONDITIONAL ON THE CONTAMINATED DATA
  
  delta <- c(0, 2, 4, 6, 8)[l]
  for (k in 1:K) {
    # OBTAIN A LIST OF MODEL EVIDENCE, CASE INFLUENCE AND LOCAL INFLUENCE
    
    .r <- paste0('3Script/', data, '.r')
    source(.r)
    .r2 <- paste0('3Script/', model, '.r')
    source(.r2)
    
    influence.list[[k]] <- list('ModelEvidence' = ml, 'CaseInfluence' = ml.loo, 'LocalInfluence' = g)
    setTxtProgressBar(tpb, k)
  }
  .rda <- paste0('4RawOutput/', data, model, delta, '.rda')
  save(influence.list, file = .rda)
}

close(tpb)

























# START A NEW SESSION...........................................................

########################################################
# SUMMARISE MONTE CARLO RESULTS FOR A SINGLE REPLICATION
########################################################

g0 <- read.csv('SpatialAutoregressiveGradient.csv')$x
g1 <- read.csv('SpatialAutoregressiveSpatialErrorGradient.csv')$x
g01 <- 2*(g1-g0)

boxplot(g01)
outlier <- boxplot.stats(g01)$out
index <- which(g01%in%outlier)
text(1, outlier, labels = index, pos = 4)

##################################################
# SUMMARISE MONTE CARLO RESULTS FOR K REPLICATIONS
##################################################

load('4RawOutput/SpatialAutoregressiveNormalDataSpatialAutoregressiveNormalModel0.rda')
m0.list <- influence.list

load('4RawOutput/SpatialAutoregressiveNormalDataSpatialAutoregressiveSpatialErrorModel0.rda')
m1.list <- influence.list

# USING THE PROPOSED SLOPE-BASED DIAGNOSTIC (PROJ. 2) ---

K <- 100

tp <- 0
fp <- c()
for (k in 1:K) {
  k.local <- 2*(m1.list[[k]]$`Local influence`-m0.list[[k]]$`Local influence`)
  
  outlier <- boxplot.stats(k.local, coef = 2.5)$out
  index <- which(k.local%in%outlier)
  
  if (50%in%index) {
    tp <- tp+1
  } else {
    tp <- tp+0
  }
  fp[k] <- length(outlier)
}
median(fp)

# USING LOO MARGINAL LIKELIHOODS (YOUNG & PETTIT 2006) ---

tp <- 0
fp <- c()
for (k in 1:K) {
  bf <- m0.list[[k]]$`Model evidence`-m1.list[[k]]$`Model evidence`
  bf.loo <- m0.list[[k]]$`Case influence`-m1.list[[k]]$`Case influence`
  k.loo <- 2*(bf-bf.loo)
  
  if (abs(k.loo[50])>2) {
    tp <- tp+1
  } else {
    tp <- tp+0
  }
  fp[k] <- sum(abs(k.loo)>2)
}
median(fp)

# USING FULL-DATA MARGINAL LIKELIHOODS (KASS & RAFTERY 1995) ---

count <- 0
for (k in 1:K) {
  bf <- 2*(m0.list[[k]]$'Model evidence'-m1.list[[k]]$'Model evidence')
  
  if (bf>2) {
    count <- count+1
  } else {
    count <- count+0
  }
}

