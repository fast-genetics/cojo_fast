#!/usr/bin/env Rscript
# Independent check of the pieces of a COJO run, in R, from the formulas of Yang et al. 2012
# as GCTA implements them, with dense linear algebra and R's own pchisq. Nothing here is
# shared with GCTA's or cojo_fast's code.
#
#   Rscript check_pieces.R <dir> <job tag> <panel prefix> <plink2>
#
# <dir>/<tag>.ma and <dir>/<tag>.<tool>.{jma,cma,ldr}.cojo are the input and the output of
# one --cojo-slct run kept by run_jobs.py --keep. The genotypes of the variants in the
# input are exported with plink2, counting the effect allele of the summary statistics
# (--export-allele: without it plink2 counts its own choice of allele and signs flip).
#
# Checked, each against the numbers in GCTA's files (which carry 6 significant digits):
#   1. frequency of the effect allele in the panel            (column freq_geno)
#   2. the adjusted sample size n                             (column n)
#   3. LD between the selected SNPs                           (.ldr.cojo)
#   4. joint effects, standard errors and p-values            (bJ, bJ_se, pJ)
#   5. conditional effects, standard errors and p-values of the SNPs not selected, given
#      the selected ones                                      (bC, bC_se, pC)
#   6. the stopping rule: no SNP that passes the collinearity test has pC below the threshold
# Prints one line: tag, number of selected SNPs, and the largest relative difference of each
# piece.
a <- commandArgs(trailingOnly = TRUE)
dir <- a[1]; tag <- a[2]; panel <- a[3]; plink2 <- a[4]
tool <- if (length(a) > 4) a[5] else "stock"
p_cut <- if (length(a) > 5) as.numeric(a[6]) else 5e-8
collinear <- 0.9

f <- function(ext) file.path(dir, paste0(tag, ".", tool, ".", ext))
ma <- read.table(file.path(dir, paste0(tag, ".ma")), header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                 colClasses = c("character", "character", "character", "numeric", "numeric", "numeric", "numeric", "numeric"),
                 comment.char = "", quote = "")
names(ma) <- c("SNP", "A1", "A2", "freq", "b", "se", "p", "N")
jma <- read.table(f("jma.cojo"), header = TRUE, sep = "\t", stringsAsFactors = FALSE, comment.char = "", quote = "")
cma <- read.table(f("cma.cojo"), header = TRUE, sep = "\t", stringsAsFactors = FALSE, comment.char = "", quote = "", na.strings = "NA")

# phenotypic variance: median over every usable row of the summary statistics
ok <- !is.na(ma$b) & !is.na(ma$se) & !is.na(ma$p) & !is.na(ma$N)
h <- 2 * ma$freq * (1 - ma$freq)
vp <- median((h * ma$N * ma$se^2 + h * ma$b^2 * ma$N / (ma$N - 1))[ok])

# genotypes of the variants GCTA used (those in its two output files), effect allele counted
used <- c(jma$SNP, cma$SNP)
tmp <- tempfile("check_pieces_")
writeLines(used, paste0(tmp, ".snps"))
first <- ma[!duplicated(ma$SNP) & ma$SNP %in% used, ]
write.table(first[, c("SNP", "A1")], paste0(tmp, ".alleles"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
rc <- system2(plink2, c("--bfile", panel, "--extract", paste0(tmp, ".snps"), "--export", "A", "--export-allele", paste0(tmp, ".alleles"),
                        "--out", tmp, "--threads", "1", "--memory", "2000"), stdout = FALSE, stderr = FALSE)
stopifnot(rc == 0)
raw <- read.table(paste0(tmp, ".raw"), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, comment.char = "")
x <- as.matrix(raw[, -(1:6)])
colnames(x) <- sub("_[^_]*$", "", colnames(x))          # plink2 appends _<allele>
x <- x[, used, drop = FALSE]
n <- nrow(x)
mu <- colMeans(x, na.rm = TRUE)
xc <- sweep(x, 2, mu)
xc[is.na(xc)] <- 0                                       # a missing genotype counts as the mean
msx_b <- colSums(xc^2) / n

s <- first[match(used, first$SNP), ]
msx <- 2 * s$freq * (1 - s$freq)
nd <- (vp - msx * s$b^2) / (msx * s$se^2) + 1
names(msx) <- names(nd) <- used
rel <- function(got, want) {
    k <- is.finite(got) & is.finite(want)
    if (!any(k)) return(0)
    max(abs(got[k] - want[k]) / pmax(abs(want[k]), 1e-300))
}

sel <- jma$SNP
rest <- cma$SNP
d1 <- rel(c(jma$freq_geno, cma$freq_geno), unname(mu[used] / 2))
d2 <- rel(c(jma$n, cma$n), unname(nd[used]))

# B and B_N of the selected SNPs (all inside one window in these runs)
k <- length(sel)
b_mat <- crossprod(xc[, sel, drop = FALSE]) / n
scale <- sqrt(outer(msx[sel], msx[sel]) / outer(msx_b[sel], msx_b[sel]))
bn <- b_mat * outer(nd[sel], nd[sel], pmin) * scale
dn <- msx[sel] * nd[sel]
diag(bn) <- dn
bn_i <- solve(bn)
b_sel <- s$b[match(sel, s$SNP)]
bj <- as.vector(bn_i %*% (dn * b_sel))
bj_se <- sqrt(diag(bn_i) * vp)
pj <- pchisq((bj / bj_se)^2, 1, lower.tail = FALSE)
# p-values: relative difference where they are representable (GCTA prints 0 below 1e-308)
relp <- function(got, want) rel(got[want > 1e-290], want[want > 1e-290])
d4 <- c(rel(jma$bJ, bj), rel(jma$bJ_se, bj_se), relp(jma$pJ, pj))

# LD between the selected SNPs
r <- b_mat / sqrt(outer(msx_b[sel], msx_b[sel]))
ld_file <- as.matrix(read.table(f("ldr.cojo"), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE, comment.char = "", quote = "")[, seq_len(k), drop = FALSE])
d3 <- max(abs(ld_file - r))

# conditional analysis of the other SNPs given the selected ones
z <- crossprod(xc[, sel, drop = FALSE], xc[, rest, drop = FALSE]) / n            # k x m
zn <- z * outer(nd[sel], nd[rest], pmin) * sqrt(outer(msx[sel], msx[rest]) / outer(msx_b[sel], msx_b[rest]))
b2 <- msx[rest] * nd[rest]
b_rest <- s$b[match(rest, s$SNP)]
bc <- b_rest - as.vector(crossprod(zn, bn_i %*% (dn * b_sel))) / b2
bc_se <- sqrt(vp / b2)
r2 <- colSums(z * (solve(b_mat) %*% z)) / msx_b[rest]                           # variance explained by the selected SNPs
pass <- r2 < collinear
pc <- pchisq((bc / bc_se)^2, 1, lower.tail = FALSE)
have <- !is.na(cma$pC)
# near the collinearity threshold the 6-digit files cannot tell which side a SNP is on
clear <- abs(r2 - collinear) > 1e-4
d5 <- c(rel(cma$bC[have & pass & clear], bc[have & pass & clear]), rel(cma$bC_se[have & pass & clear], bc_se[have & pass & clear]),
        relp(cma$pC[have & pass & clear], pc[have & pass & clear]))
flag_mismatch <- sum((have != pass)[clear])
# stopping rule (rows of the file are GCTA's own; a shifted file would show up in d5)
d6 <- sum(pass & clear & pc < p_cut * (1 - 1e-4))

cat(sprintf("%s\tselected=%d\trest=%d\tfreq_geno=%.2e\tn=%.2e\tld=%.2e\tbJ=%.2e\tbJ_se=%.2e\tpJ=%.2e\tbC=%.2e\tbC_se=%.2e\tpC=%.2e\tcollinear_flag_mismatch=%d\tbelow_threshold_left=%d\n",
            tag, k, length(rest), d1, d2, d3, d4[1], d4[2], d4[3], d5[1], d5[2], d5[3], flag_mismatch, d6))
