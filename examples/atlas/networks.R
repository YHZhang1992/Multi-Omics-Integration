# Detect weighted modules, consensus structure and between-group preservation.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/networks.R
# Requires: WGCNA.

set.seed(1729)
out <- "atlas_networks"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors=FALSE)
# Two matching feature spaces plus a second group with one disrupted module.
n <- 84
z <- matrix(rnorm(n*3),n,3)
simulate <- function(disrupt=FALSE) {
  x <- z[,rep(1:3,each=40)] + matrix(rnorm(n*120,sd=.32),n)
  if (disrupt) x[,81:120] <- matrix(rnorm(n*40),n)
  colnames(x) <- sprintf("F%03d",1:120)
  x
}
rna <- simulate()
protein <- simulate()
z <- matrix(rnorm(n*3),n,3)
other <- simulate(TRUE)
sets <- list(RNA=list(data=rna), protein=list(data=protein))
for (nm in names(sets)) save_table(sets[[nm]]$data, nm)
save_table(other,"comparison_group")

ref <- blockwiseModules(rna, power=5, networkType="signed", TOMType="signed",
                        minModuleSize=15, mergeCutHeight=.15, verbose=0)
shared <- blockwiseConsensusModules(sets, power=5, networkType="signed",
    TOMType="signed", minModuleSize=15, mergeCutHeight=.15,
    networkCalibration="none", verbose=0)
save_table(data.frame(feature=colnames(rna), reference=ref$colors,
                      consensus=shared$colors),"modules")
stopifnot(length(unique(shared$colors))>=2)
# Small permutation count keeps the demo quick. Do not interpret as a stable estimate.
pres <- modulePreservation(list(reference=list(data=rna),test=list(data=other)),
    list(reference=ref$colors), referenceNetworks=1, nPermutations=20,
    networkType="signed",randomSeed=1729,verbose=0)
zs <- pres$preservation$Z[[1]][[2]]
obs <- pres$preservation$observed[[1]][[2]]
result <- data.frame(module=rownames(zs),size=zs$moduleSize,
                     Zsummary=zs$Zsummary.pres,medianRank=obs$medianRank.pres)
stopifnot(nrow(result)>=2)
save_table(result,"preservation")
print(result)

