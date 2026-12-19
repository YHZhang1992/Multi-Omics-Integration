# Test GWAS and molecular QTL signals and compare shared versus distinct signals.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/genetic_evidence.R
# Requires: coloc.

set.seed(1729)
out <- "atlas_genetic_evidence"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages(library(coloc))
# One small simulated genome, three independent cohorts, one causal site per trait.
snp <- sprintf("v%03d", 1:160)
freq <- runif(length(snp), .15, .45)
study <- function(trait, causal) {
  n <- 600
  X <- sapply(freq, function(f) rbinom(n, 2, f))
  colnames(X) <- snp
  age <- rnorm(n)
  y <- .62 * X[, causal] + .3 * age + rnorm(n)
  save_table(data.frame(age, y, X), paste0("input_", trait))
  fits <- t(apply(X, 2, function(g) coef(summary(lm(y ~ g + age)))["g", ]))
  z <- data.frame(snp, beta=fits[, 1], se=fits[, 2], p=fits[, 4])
  z$q <- p.adjust(z$p, "BH")
  save_table(z, trait)
  stopifnot(which.min(z$p) == causal)
  list(beta=unname(z$beta), varbeta=unname(z$se)^2, snp=snp,
       position=seq_along(snp), type="quant", sdY=sd(y), N=n)
}
trait <- study("GWAS", 42)
rna <- study("eQTL", 42)
protein <- study("pQTL", 85)
# H4 supports a shared signal. H3 supports two distinct signals.
compare <- function(a, b) coloc.abf(a, b)$summary
pp <- rbind(GWAS_eQTL=compare(trait,rna), GWAS_pQTL=compare(trait,protein),
            eQTL_pQTL=compare(rna,protein))
stopifnot(pp[1,"PP.H4.abf"] > .9, pp[2,"PP.H3.abf"] > .9)
save_table(data.frame(pair=rownames(pp),pp), "posteriors")
print(round(pp,4))

