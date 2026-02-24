###################################
# COMPUTER CODE FOR PROJ. 2 (CONT.)
###################################

library(RColorBrewer)
library(mvtnorm)
library(coda)
library(bayestestR)
library(loo)

seed <- 123
set.seed(seed)

#########################
# IMPORT COLUMBUS DATASET
#########################

library(spData)

# SF DATA ---

if (requireNamespace("sf", quietly = TRUE)) {
  columbus <- sf::st_read(system.file("shapes/columbus.gpkg", package="spData")[1])
  plot(sf::st_geometry(columbus))
}
class(columbus)

# NB DATA ---

if (requireNamespace("spdep", quietly = TRUE)) {
  library(spdep)
  col.gal.nb <- read.gal(system.file("weights/columbus.gal", package="spData")[1])
}
class(col.gal.nb)

# vignette('nb', package = 'spdep')

# PLOT DATA ---

par(mfrow = c(1, 2))

plot(columbus$INC, columbus$CRIME,
     xlab = 'HOUSEHOLD INCOME', ylab = 'CRIME')
text(columbus$INC[-c(20, 40)], columbus$CRIME[-c(20, 40)],
     label = c(1:49)[-c(20, 40)], pos = 4)
text(columbus$INC[20], columbus$CRIME[20],
     label = 20, pos = 2)
text(columbus$INC[40], columbus$CRIME[40],
     label = 40, pos = 3)

plot(columbus$HOVAL, columbus$CRIME,
     xlab = 'HOUSING VALUE', ylab = 'CRIME')
text(columbus$HOVAL[-10], columbus$CRIME[-10],
     label = c(1:49)[-10], pos = 4)
text(columbus$HOVAL[10], columbus$CRIME[10],
     label = 10, pos = 2)

dev.off()

#######################################
# DEFINE AND CREATE TYPES OF NEIGHBOURS
#######################################

library(sp)

# CONVERT SF DATA TO SP DATA ---

columbus.pl <- as(columbus, 'Spatial')
class(columbus.pl)

sc <- coordinates(obj = columbus.pl) # SPATIAL COORDINATES
rn <- row.names(columbus)            # ROW NAMES

# CREATE CONTIGUITY NEIGHBOURS ---

columbus.nb <- poly2nb(pl = columbus.pl)
columbus.nb2 <- poly2nb(pl = columbus.pl, queen = F)

# CREATE GRAPH-BASED NEIGHBOURS ---

columbus.nb4 <- tri2nb(coords = sc, row.names = rn)
columbus.nb6 <- graph2nb(gob = gabrielneigh(coords = sc), row.names = rn)

# CREATE DISTANCE-BASED NEIGHBOURS ---

columbus.nb8 <- knn2nb(knearneigh(x = sc), row.names = rn)
columbus.nb9 <- knn2nb(knearneigh(x = sc, k = 2), row.names = rn)

# PLOT NEIGHBOURS ---

plot(columbus.pl, border = 'grey')
plot(columbus.nb, sc, add = T)
text(sc, pos = 4, col = 'blue')
title(main = 'CONTIGUITY NEIGHBOURS')

###################################
# GENERATE SPATIAL WEIGHTS MATRICES
###################################

W <- nb2mat(neighbours = columbus.nb)
W4 <- nb2mat(neighbours = columbus.nb4)
W8 <- nb2mat(neighbours = columbus.nb8)

# EXPORT SPATIAL WEIGHTS MATRICES ---

# .csv <- '2TidyInput/ColumbusContiguityMatrix.csv'
# .csv4 <- '2TidyInput/ColumbusGraphMatrix.csv'
# .csv8 <- '2TidyInput/ColumbusDistanceMatrix.csv'
# write.csv(W, .csv, row.names = F)
# write.csv(W4, .csv4, row.names = F)
# write.csv(W8, .csv8, row.names = F)

# PLOT SPATIAL WEIGHTS MATRICES ---

WW <- W
n <- ncol(WW)

rcbp <- brewer.pal(n = 9, name = 'Greys')
image(1:n, 1:n, t(WW),                    # LET X DENOTE ROWS AND Y DENOTE COLUMNS
      col = rcbp, ylim = rev(range(1:n)), # LET TOP LEFT BE THE ORIGIN
      main = 'CONTIGUITY SPATIAL WEIGHTS MATRIX', xlab = 'COLUMN INDEX', ylab = 'ROW INDEX')






























# START A NEW SESSION...........................................................

#############################
# SUMMARISE EMPIRICAL RESULTS
#############################

# USING THE PROPOSED SLOPE-BASED DIAGNOSTIC (PROJ. 2) ---

g.distance <- 2*(read.csv('4RawOutput/ColumbusDistanceSpatialAutoregressiveTGradient.csv')$x-
                   read.csv('4RawOutput/ColumbusDistanceSpatialAutoregressiveGradient.csv')$x)
g.contiguity <- 2*(read.csv('4RawOutput/ColumbusContiguitySpatialAutoregressiveTGradient.csv')$x-
                     read.csv('4RawOutput/ColumbusContiguitySpatialAutoregressiveGradient.csv')$x)
g.graph <- 2*(read.csv('4RawOutput/ColumbusGraphSpatialAutoregressiveTGradient.csv')$x-
                read.csv('4RawOutput/ColumbusGraphSpatialAutoregressiveGradient.csv')$x)

k.list <- list(DISTANCE = g.distance, CONTIGUITY = g.contiguity, GRAPH = g.graph)
boxplot(k.list, range = 3, main = 'LOCAL INFLUENCE ON MARGINAL LIKELIHOODS')

outlier <- boxplot.stats(k.list$DISTANCE, coef = 3)$out
index <- which(k.list$DISTANCE%in%outlier)
text(1, outlier, labels = index, pos = 4)

outlier <- boxplot.stats(k.list$CONTIGUITY, coef = 3)$out
index <- which(k.list$CONTIGUITY%in%outlier)
text(2, outlier, labels = index, pos = 4)

outlier <- boxplot.stats(k.list$GRAPH, coef = 3)$out
index <- which(k.list$GRAPH%in%outlier)
text(3, outlier, labels = index, pos = 4)

# BELOW IS A WORK IN PROGRESS...................................................

# USING LOO MARGINAL LIKELIHOODS (YOUNG & PETTIT 2006) ---

m0 <- read.csv('4RawOutput/ColumbusQueenEvidence.csv')
m0 <- m0$x
m1 <- read.csv('4RawOutput/ColumbusNearestEvidence.csv')
m1 <- m1$x

n <- length(m0)-1

# Using an index plot we assess whether deleting an observation changes our beliefs on model choice

bf <- 2*(m0[n+1]-m1[n+1])
bf.loo <- c()
for (j in 1:n){
  bf.loo[j] <- 2*(m0[j]-m1[j])
}

plot(bf.loo,
     main = 'Changes in posterior belief on model choice',
     ylab = 'Case deleted Bayes factor')
text(bf.loo,
     pos = 4)
abline(h = bf)
segments(1:n, bf.loo, 1:n, bf,
         col = 'grey')
legend('bottomleft',
       legend = c('Full data Bayes factor', 'Young and Pettit diagnostic'),
       col = c('black', 'grey'),
       lty = 1,
       cex = .9)