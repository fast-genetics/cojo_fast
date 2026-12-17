# Charts of the benchmarks, as hand-written SVG in a light and a dark version (docs/img/).
# Usage: Rscript plot_bench.R <results directory with bench/*.tsv> <output directory>
# Reads the files written by validation/benchmark.py (one per part: window, signals, panel,
# regions) and bench/batch_timings.tsv. Times are CPU seconds (user plus system). For each
# job and tool, take the minima of CPU time and peak memory separately over successful runs.
a <- commandArgs(trailingOnly = TRUE)
res <- file.path(a[1], "bench"); out <- a[2]
read_part <- function(part) {
    f <- file.path(res, paste0(part, ".tsv")); if (!file.exists(f)) return(NULL)
    d <- read.delim(f, quote = "", stringsAsFactors = FALSE); d <- d[d$exit == "0", ]
    for (k in c("wall_s", "user_s", "sys_s", "max_rss_mb", "n_selected", "ma_matched")) d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
    d$cpu_s <- d$user_s + d$sys_s
    b <- aggregate(cbind(cpu_s, max_rss_mb) ~ job_id + tool, d, min)
    m <- d[!duplicated(paste(d$job_id, d$tool)), c("job_id", "tool", "n_selected", "ma_matched", "jma_md5")]
    b <- merge(b, m); v <- strsplit(b$job_id, "|", fixed = TRUE)
    b$what <- vapply(v, `[`, "", 4); b$size <- vapply(v, `[`, "", 5); b
}
theme <- list(light = list(bg = "#ffffff", text = "#1f2328", sub = "#59636e", grid = "#e7e7e4", stock = "#898781", fast = "#2a78d6", fast4 = "#7fb2ee"),
              dark  = list(bg = "#0d1117", text = "#f0f6fc", sub = "#9198a1", grid = "#30363d", stock = "#898781", fast = "#3987e5", fast4 = "#1f4f8f"))
fmt <- function(v) formatC(v, format = "fg", digits = 3, big.mark = ",", flag = "")

# Line chart with both axes on a log scale. series: list of list(name, colour key, x, y).
line_chart <- function(name, title, subtitle, series, xlab, unit, alt) {
    series <- lapply(series, function(s) { o <- order(s$x); k <- is.finite(s$y[o]) & s$y[o] > 0; s$x <- s$x[o][k]; s$y <- s$y[o][k]; s })
    series <- series[vapply(series, function(s) length(s$x) > 0, TRUE)]
    xs <- unlist(lapply(series, `[[`, "x")); ys <- unlist(lapply(series, `[[`, "y"))
    W <- 760; H <- 380; x0 <- 62; x1 <- 740; y0 <- 324; y1 <- 84
    lx <- range(log10(xs)); ly <- c(floor(min(log10(ys))), ceiling(max(log10(ys))))
    if (diff(lx) == 0) lx <- lx + c(-0.5, 0.5)
    px <- function(x) x0 + (log10(x) - lx[1]) / diff(lx) * (x1 - x0)
    py <- function(y) y0 - (log10(y) - ly[1]) / diff(ly) * (y0 - y1)
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt)
        s <- c(s, sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg),
               sprintf('<text x="0" y="22" font-size="17" font-weight="600" fill="%s">%s</text>', t$text, title),
               sprintf('<text x="0" y="44" font-size="13" fill="%s">%s</text>', t$sub, subtitle))
        lxpos <- 0
        for (q in series) {
            s <- c(s, sprintf('<rect x="%.0f" y="58" width="12" height="12" rx="2" fill="%s"/><text x="%.0f" y="69" font-size="13" fill="%s">%s</text>', lxpos, t[[q$col]], lxpos + 18, t$text, q$name))
            lxpos <- lxpos + 34 + 7.2 * nchar(q$name)
        }
        for (e in seq(ly[1], ly[2])) {
            y <- py(10^e)
            s <- c(s, sprintf('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1"/><text x="%d" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', x0, y, x1 + 10, y, t$grid, x0 - 8, y + 4, t$sub, fmt(10^e), unit))
        }
        for (x in sort(unique(series[[1]]$x))) s <- c(s, sprintf('<text x="%.1f" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', px(x), y0 + 20, t$sub, fmt(x)))
        s <- c(s, sprintf('<text x="%d" y="%d" font-size="12" fill="%s" text-anchor="middle">%s</text>', (x0 + x1) %/% 2, y0 + 42, t$sub, xlab))
        for (q in series) {
            s <- c(s, sprintf('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>', t[[q$col]], paste(sprintf("%.1f,%.1f", px(q$x), py(q$y)), collapse = " ")),
                   sprintf('<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>', px(q$x), py(q$y), t[[q$col]]))
        }
        # the last value of each line, written above its point; labels that would collide are moved apart
        ex <- vapply(series, function(q) px(q$x[length(q$x)]), 0); ev <- vapply(series, function(q) q$y[length(q$y)], 0)
        ey <- py(ev) - 9; o <- order(ey)
        if (length(ev) > 2) ey[which.min(ev)] <- py(min(ev)) + 18      # the lowest of three lines is labelled below its point
        for (i in seq_along(o)[-1]) if (ey[o[i]] - ey[o[i - 1]] < 14 && abs(ex[o[i]] - ex[o[i - 1]]) < 60) ey[o[i]] <- py(ev[o[i]]) + 18
        s <- c(s, sprintf('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="end">%s %s</text>', ex, ey, t$text, fmt(ev), unit))
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
ser <- function(name, col, d) c(list(name = name, col = col), d)
one <- function(b, tool, x, y) { k <- b[b$tool == tool, ]; list(x = k[[x]], y = k[[y]]) }
two <- function(b, x, y, f = identity) list(ser("GCTA 1.95.4", "stock", { s <- one(b, "stock", x, y); s$y <- f(s$y); s }), ser("cojo_fast", "fast", { s <- one(b, "cojo_fast", x, y); s$y <- f(s$y); s }))

w <- read_part("window")
if (!is.null(w)) { w <- w[w$what == "ldl_sort1", ]
    line_chart("bench_window_time", "Time of one run as the region grows", "CPU seconds, --cojo-slct; LDL cholesterol GWAS at SORT1, 1000 Genomes panel of 633 Europeans",
               two(w, "ma_matched", "cpu_s"), "variants of the region that are in the panel", "s", "Time of one run by number of variants, GCTA against cojo_fast")
    line_chart("bench_window_memory", "Memory of one run as the region grows", "Peak memory in GB; the same runs",
               two(w, "ma_matched", "max_rss_mb", function(v) v / 1024), "variants of the region that are in the panel", "GB", "Peak memory of one run by number of variants, GCTA against cojo_fast") }
s <- read_part("signals")
if (!is.null(s)) line_chart("bench_signals_time", "Time of one run as the number of selected SNPs grows", "CPU seconds, --cojo-top-SNPs N; LDL cholesterol GWAS, 2 Mb around SORT1",
                            two(s, "n_selected", "cpu_s"), "SNPs selected", "s", "Time of one run by number of selected SNPs, GCTA against cojo_fast")
p <- read_part("panel")
if (!is.null(p)) { p$people <- as.numeric(p$size)
    line_chart("bench_panel_time", "Time of one run as the reference panel grows", "CPU seconds, --cojo-slct on one 1 Mb locus of chromosome 22; 1000 Genomes, the two largest panels are copies",
               two(p, "people", "cpu_s"), "people in the panel", "s", "Time of one run by panel size, GCTA against cojo_fast")
    line_chart("bench_panel_memory", "Memory of one run as the reference panel grows", "Peak memory in GB; the same runs",
               two(p, "people", "max_rss_mb", function(v) v / 1024), "people in the panel", "GB", "Peak memory of one run by panel size, GCTA against cojo_fast") }

# number of loci: one GCTA run per locus, one cojo_fast run per locus, and one cojo_fast batch call
r <- read_part("regions"); bt <- file.path(res, "batch_timings.tsv")
if (!is.null(r)) { r$k <- as.numeric(r$size); ns <- c(1, 10, 30, 100, 300); ns <- ns[ns <= max(r$k)]
    cum <- function(tool) { k <- r[r$tool == tool, ]; k <- k[order(k$k), ]; list(x = ns, y = vapply(ns, function(n) sum(k$cpu_s[k$k <= n]), 0)) }
    series <- list(ser("GCTA 1.95.4, one run per locus", "stock", cum("stock")), ser("cojo_fast, one run per locus", "fast", cum("cojo_fast")))
    if (file.exists(bt)) { b <- read.delim(bt, header = FALSE, col.names = c("n", "mode", "wall_s", "user_s", "sys_s", "kb")); b$cpu_s <- b$user_s + b$sys_s; b <- b[b$mode == "exact", ]; b <- aggregate(cpu_s ~ n, b, min)
        series <- c(series, list(ser("cojo_fast batch, one call", "fast4", list(x = b$n, y = b$cpu_s)))) }
    line_chart("bench_regions_time", "Time as the number of loci grows", "CPU seconds, one thread; loci of four GWAS (500 kb to 4 Mb), 1000 Genomes panel of 633 Europeans",
               series, "loci", "s", "Total time by number of loci: GCTA, cojo_fast run by run, and cojo_fast batch") }
bar_chart <- function(name, rows, alt) {
    W <- 760; H <- 250; x0 <- 0; x1 <- 560
    for (mode in names(theme)) {
        t <- theme[[mode]]
        s <- c(sprintf('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" aria-label="%s" font-family="-apple-system,BlinkMacSystemFont,\'Segoe UI\',\'Noto Sans\',Helvetica,Arial,sans-serif">', W, H, W, H, alt),
               sprintf('<rect width="%d" height="%d" fill="%s"/>', W, H, t$bg))
        for (i in seq_along(rows)) { r <- rows[[i]]; y <- 8 + (i - 1) * 80; w <- max(3, (x1 - x0) * r$fast / r$stock)
            s <- c(s, sprintf('<text x="0" y="%d" font-size="14" font-weight="600" fill="%s">%s</text><text x="%d" y="%d" font-size="12" fill="%s" text-anchor="end">%s</text>', y + 12, t$text, r$name, W, y + 12, t$sub, r$what),
                   sprintf('<rect x="%d" y="%d" width="%d" height="18" rx="3" fill="%s"/><text x="%d" y="%d" font-size="12" fill="%s">%s %s</text>', x0, y + 20, x1 - x0, t$stock, x1 + 8, y + 33, t$sub, r$stock_label, fmt_big(r$stock, r$unit)),
                   sprintf('<rect x="%d" y="%d" width="%.1f" height="18" rx="3" fill="%s"/><text x="%.1f" y="%d" font-size="12" fill="%s">cojo_fast %s</text><text x="%d" y="%d" font-size="14" font-weight="600" fill="%s" text-anchor="end">%s× less</text>',
                           x0, y + 42, w, t$fast, x0 + w + 8, y + 55, t$text, fmt_big(r$fast, r$unit), W, y + 55, t$fast, formatC(r$stock / r$fast, format = "fg", digits = 2))) }
        writeLines(paste(c(s, "</svg>"), collapse = ""), file.path(out, sprintf("%s-%s.svg", name, mode)))
    }
}
fmt_big <- function(v, unit) if (v >= 7200) sprintf("%.1f h", v / 3600) else if (v >= 120) sprintf("%.0f min", v / 60) else sprintf("%.0f s", v)
# the chart at the top of the README
rows <- list()
if (!is.null(r)) { both <- intersect(r$job_id[r$tool == "stock"], r$job_id[r$tool == "cojo_fast"]); tot <- function(tool) sum(r$cpu_s[r$tool == tool & r$job_id %in% both])
    rows <- c(rows, list(list(name = "One run per locus", what = sprintf("%d GWAS loci, the same command for both, CPU time", length(both)), stock = tot("stock"), fast = tot("cojo_fast"), stock_label = "GCTA 1.95.4", unit = "s")))
    if (file.exists(bt)) { b <- read.delim(bt, header = FALSE, col.names = c("n", "mode", "wall_s", "user_s", "sys_s", "kb")); b$cpu_s <- b$user_s + b$sys_s; b <- b[b$mode == "exact" & b$n == length(both), ]
        if (nrow(b)) rows <- c(rows, list(list(name = "All loci in one batch call", what = sprintf("the same %d loci; GCTA one run per locus, cojo_fast batch on one thread", length(both)), stock = tot("stock"), fast = min(b$cpu_s), stock_label = "GCTA 1.95.4", unit = "s"))) } }
h <- read_part("hard")
if (!is.null(h)) { both <- intersect(h$job_id[h$tool == "stock"], h$job_id[h$tool == "cojo_fast"])
    if (length(both)) rows <- c(rows, list(list(name = "Hard cases", what = sprintf("%d runs: the MHC, APOE, LPA, APOA5 on two panels, CPU time", length(both)), stock = sum(h$cpu_s[h$tool == "stock" & h$job_id %in% both]), fast = sum(h$cpu_s[h$tool == "cojo_fast" & h$job_id %in% both]), stock_label = "GCTA 1.95.4", unit = "s"))) }
if (length(rows)) { bar_chart("speedup", rows, "Run time of GCTA against cojo_fast: one run per locus, one batch call, and the hard cases")
    for (x in rows) cat(sprintf("speedup chart: %s: %.0f / %.1f s = %.1f times\n", x$name, x$stock, x$fast, x$stock / x$fast)) }
