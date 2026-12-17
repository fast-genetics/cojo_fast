# Tables of the benchmarks, as Markdown.
# Usage: Rscript summarise_bench.R <results directory with bench/*.tsv> > tables.md
# Reads the files written by validation/benchmark.py and bench/batch_timings.tsv. Times are CPU
# seconds (user plus system). For each job and tool, take the minima of CPU time, wall time
# and peak memory separately over successful runs. "Same file" compares the MD5 of the
# .jma.cojo of GCTA and of cojo_fast --exact.
res <- file.path(commandArgs(trailingOnly = TRUE)[1], "bench")
f <- function(x, d = 3) { x <- as.numeric(x); trimws(ifelse(is.na(x), "-", ifelse(abs(x) >= 100 | x == round(x), formatC(round(x), format = "d", big.mark = ","), formatC(signif(x, d), format = "fg", digits = d)))) }
md <- function(d) { cat("|", paste(names(d), collapse = " | "), "|\n|", paste(rep("---", ncol(d)), collapse = " | "), "|\n"); for (i in seq_len(nrow(d))) cat("|", paste(unlist(d[i, ]), collapse = " | "), "|\n"); cat("\n") }
read_part <- function(part) {
    p <- file.path(res, paste0(part, ".tsv")); if (!file.exists(p)) return(NULL)
    d <- read.delim(p, quote = "", stringsAsFactors = FALSE)
    for (k in c("wall_s", "user_s", "sys_s", "max_rss_mb", "n_selected", "ma_matched", "ma_rows")) d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
    d$cpu_s <- d$user_s + d$sys_s
    one <- function(tool) { k <- d[d$tool == tool, ]; ok <- k[k$exit == "0", ]
        if (!nrow(k)) return(NULL)
        b <- if (nrow(ok)) aggregate(cbind(cpu_s, wall_s, max_rss_mb) ~ job_id, ok, min) else data.frame(job_id = character(), cpu_s = numeric(), wall_s = numeric(), max_rss_mb = numeric())
        m <- k[!duplicated(k$job_id), c("job_id", "exit", "n_selected", "ma_rows", "ma_matched", "jma_md5")]
        b <- merge(m, b, all.x = TRUE); names(b)[-1] <- paste0(names(b)[-1], ".", tool); b }
    w <- Reduce(function(x, y) merge(x, y, all = TRUE), Filter(Negate(is.null), lapply(c("stock", "cojo_fast", "cojo_fast_default"), one)))
    v <- strsplit(w$job_id, "|", fixed = TRUE); w$panel <- vapply(v, `[`, "", 3); w$what <- vapply(v, `[`, "", 4); w$size <- vapply(v, `[`, "", 5)
    w[order(match(w$job_id, unique(d$job_id))), ]
}
table_of <- function(w) data.frame(run = paste(w$what, w$size), panel = w$panel, `variants in the panel` = f(w$ma_matched.stock, 6), `SNPs selected` = f(w$n_selected.cojo_fast),
    `GCTA CPU s` = ifelse(w$exit.stock == "0", f(w$cpu_s.stock), ifelse(w$exit.stock == "timeout", "time limit", paste("exit", w$exit.stock))), `cojo_fast CPU s` = f(w$cpu_s.cojo_fast),
    ratio = f(w$cpu_s.stock / w$cpu_s.cojo_fast), `GCTA wall s` = f(w$wall_s.stock), `cojo_fast wall s` = f(w$wall_s.cojo_fast), `GCTA GB` = f(w$max_rss_mb.stock / 1024), `cojo_fast GB` = f(w$max_rss_mb.cojo_fast / 1024),
    `same file` = ifelse(w$exit.stock != "0", "-", ifelse(w$jma_md5.stock == w$jma_md5.cojo_fast, "yes", "NO")),
    `default mode selects the same` = ifelse(w$jma_md5.cojo_fast == w$jma_md5.cojo_fast_default, "yes", "no"), check.names = FALSE)
parts <- list(window = "Variants per run: three loci in growing windows", signals = "Number of selected SNPs (`--cojo-top-SNPs N`)", panel = "People in the reference panel",
              hard = "Hard cases by name", chrom = "Whole chromosomes (`--cojo-slct`)")
all <- list()
for (p in names(parts)) { w <- read_part(p); if (is.null(w)) next; all[[p]] <- w; cat("##", parts[[p]], "\n\n"); md(table_of(w)) }
r <- read_part("regions")
if (!is.null(r)) { all$regions <- r; both <- r[!is.na(r$cpu_s.stock) & !is.na(r$cpu_s.cojo_fast), ]; q <- both$cpu_s.stock / both$cpu_s.cojo_fast
    cat("## 300 loci of four GWAS, one run each\n\n")
    cat(sprintf("* Loci run by both: %d. CPU time: GCTA %s s in total, cojo_fast %s s, %s times less. Per locus the ratio is %s at the least, %s in the median and %s at the most.\n",
                nrow(both), f(sum(both$cpu_s.stock), 6), f(sum(both$cpu_s.cojo_fast), 6), f(sum(both$cpu_s.stock) / sum(both$cpu_s.cojo_fast)), f(min(q)), f(median(q)), f(max(q))))
    cat(sprintf("* Wall time: GCTA %s s, cojo_fast %s s.\n", f(sum(both$wall_s.stock), 6), f(sum(both$wall_s.cojo_fast), 6)))
    cat(sprintf("* Variants per locus that are in the panel: %s to %s, median %s. SNPs selected: 0 to %s.\n", f(min(both$ma_matched.stock), 6), f(max(both$ma_matched.stock), 6), f(median(both$ma_matched.stock), 6), f(max(both$n_selected.cojo_fast, na.rm = TRUE))))
    cat(sprintf("* Peak memory, median: GCTA %s GB, cojo_fast %s GB.\n", f(median(both$max_rss_mb.stock) / 1024), f(median(both$max_rss_mb.cojo_fast) / 1024)))
    cat(sprintf("* Same `.jma.cojo` from GCTA and cojo_fast --exact: %d of %d. The default mode selects other SNPs in %d.\n\n", sum(both$jma_md5.stock == both$jma_md5.cojo_fast), nrow(both), sum(both$jma_md5.cojo_fast != both$jma_md5.cojo_fast_default)))
    bt <- file.path(res, "batch_timings.tsv")
    if (file.exists(bt)) { b <- read.delim(bt, header = FALSE, col.names = c("n", "mode", "wall_s", "user_s", "sys_s", "kb")); b$cpu_s <- b$user_s + b$sys_s; b <- aggregate(cbind(cpu_s, wall_s, kb) ~ n + mode, b, min); r$k <- as.numeric(r$size)
        cat("## The same loci in one call of `cojo_fast batch`, one thread\n\n")
        e <- b[b$mode == "exact", ]; e <- e[order(e$n), ]
        md(data.frame(loci = e$n, `GCTA, one run per locus, CPU s` = f(vapply(e$n, function(n) sum(r$cpu_s.stock[r$k <= n], na.rm = TRUE), 0), 5), `cojo_fast, one run per locus, CPU s` = f(vapply(e$n, function(n) sum(r$cpu_s.cojo_fast[r$k <= n], na.rm = TRUE), 0), 4),
                      `cojo_fast batch CPU s` = f(e$cpu_s, 4), `cojo_fast batch wall s` = f(e$wall_s, 4), `batch peak GB` = f(e$kb / 1e6), check.names = FALSE)) } }
w <- do.call(rbind, lapply(all, function(x) x[, c("job_id", "exit.stock", "cpu_s.stock", "cpu_s.cojo_fast", "wall_s.stock", "wall_s.cojo_fast", "jma_md5.stock", "jma_md5.cojo_fast")]))
if (!is.null(w)) { both <- w[!is.na(w$cpu_s.stock) & !is.na(w$cpu_s.cojo_fast), ]
    cat("## Totals\n\n")
    cat(sprintf("* Runs finished by both programs: %d. CPU time: GCTA %s s, cojo_fast %s s, %s times less. Wall time: %s s and %s s.\n", nrow(both), f(sum(both$cpu_s.stock), 6), f(sum(both$cpu_s.cojo_fast), 6), f(sum(both$cpu_s.stock) / sum(both$cpu_s.cojo_fast)), f(sum(both$wall_s.stock), 6), f(sum(both$wall_s.cojo_fast), 6)))
    cat(sprintf("* Same `.jma.cojo` in exact mode: %d of %d.\n", sum(both$jma_md5.stock == both$jma_md5.cojo_fast), nrow(both)))
    nf <- w[w$exit.stock != "0", ]; cat(sprintf("* Runs GCTA did not finish: %d%s.\n\n", nrow(nf), if (nrow(nf)) paste0(" (", paste(nf$job_id, collapse = ", "), ")") else "")) }

# use over the course of the runs: the samples of benchmark.py --usage (usage_<part>.tsv or .tsv.gz)
use <- do.call(rbind, lapply(c(names(parts), "regions", "batch"), function(p) {
    f1 <- file.path(res, paste0("usage_", p, ".tsv")); if (!file.exists(f1)) f1 <- paste0(f1, ".gz"); if (!file.exists(f1)) return(NULL)
    d <- read.delim(f1, quote = "", stringsAsFactors = FALSE); d$part <- p; d }))
if (!is.null(use)) {
    for (k in c("seconds", "cpu_s", "rss_mb")) use[[k]] <- suppressWarnings(as.numeric(use[[k]]))
    end <- use[use$sample == "end", ]; mid <- use[use$sample != "end", ]
    name <- c(stock = "GCTA", cojo_fast = "cojo_fast --exact", cojo_fast_default = "cojo_fast", cojo_fast_batch = "cojo_fast batch")
    rows <- lapply(names(name), function(t) { e <- end[end$tool == t, ]; m <- mid[mid$tool == t, ]; if (!nrow(e)) return(NULL)
        data.frame(program = name[[t]], runs = f(nrow(e), 6), `wall time, hours` = sprintf("%.3f", sum(e$seconds) / 3600), `CPU time, hours` = sprintf("%.3f", sum(e$cpu_s, na.rm = TRUE) / 3600),
                   `cores in use (CPU / wall)` = sprintf("%.2f", sum(e$cpu_s, na.rm = TRUE) / sum(e$seconds)), `memory in use, mean over the run time, GB` = if (nrow(m)) sprintf("%.2f", mean(m$rss_mb) / 1024) else "-",
                   `largest peak, GB` = sprintf("%.2f", max(e$rss_mb, na.rm = TRUE) / 1024), samples = f(nrow(m), 6), check.names = FALSE) })
    cat("## Use of the machine over the course of the runs\n\n")
    cat("Every run of this page, repeats included, was sampled every half second while it ran: seconds since the start, CPU seconds used so far, memory in use and threads (`docs/results/bench/usage_*.tsv.gz`, one row per sample, and a last row per run with the totals of `/usr/bin/time`). The table adds them up per program. Run time, cores in use and memory are what a carbon calculator such as Green Algorithms asks for. A run shorter than half a second has no sample, only its totals, so the mean memory of cojo_fast rests on its longer runs.\n\n")
    md(do.call(rbind, rows)) }
