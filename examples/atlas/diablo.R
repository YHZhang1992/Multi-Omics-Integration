# Fit supervised multi-block sparse PLS-DA and predict held-out labels.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/diablo.R
# Requires: mixOmics.

set.seed(1729)
out <- "atlas_diablo"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages(library(mixOmics))
n <- 120
y <- factor(rep(c("A","B"), n/2))
latent <- ifelse(y=="A",-1,1) + rnorm(n, sd=.45)
block <- function(prefix, p) {
  m <- matrix(rnorm(n*p),n,p,dimnames=list(paste0("S",1:n),paste0(prefix,1:p)))
  m[,1:5] <- m[,1:5] + latent
  m
}
X <- list(RNA=block("r",36), protein=block("p",22))
train <- 1:90
part <- function(i) lapply(X, function(x) x[i,,drop=FALSE])
save_table(data.frame(id=rownames(X$RNA),y,split=ifelse(1:n %in% train,"train","test"),X),"inputs")
# Fixed choices for demonstration. No held-out data enter scaling or feature selection.
design <- matrix(c(0,.3,.3,0),2,dimnames=list(names(X),names(X)))
fit <- block.splsda(X=part(train),Y=y[train],ncomp=2,
                    keepX=list(RNA=c(5,5),protein=c(5,5)),design=design)
pred <- predict(fit, newdata=part(-train), dist="centroids.dist")
calls <- pred$WeightedVote$centroids.dist[,2]
stopifnot(length(calls)==30,all(calls %in% levels(y)))
save_table(data.frame(observed=y[-train],prediction=calls),"held_out")
for (b in names(X)) {
  w <- fit$loadings[[b]]
  save_table(data.frame(feature=rownames(w), w), paste0("loadings_",b))
}
print(table(observed=y[-train],predicted=calls))

