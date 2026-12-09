# Write the task lists for the unfinished reps at the given
# lengths. One line per Slurm array task; each line lists the units it runs in
# order as scenario:length:rep. Short lengths are packed several reps per task
# (an L100 survey takes ~4 min) so each task runs a few hours; L >= 3000 is one
# rep per task. Slowest first: longest alignments, +T before +H before +R.
#   <prefix>_small.txt  L100-1000, 5 CPUs per task (kpower's serial stages
#                       leave 10 cores 33-45% idle at these lengths)
#   <prefix>_short.txt  L3000, 10 CPUs, one rep per task
#   (both < 12 h, so they can use the normal + short partitions)
#   <prefix>_long.txt   L6000 / L9000, 10 CPUs, one rep per task
#
#   Rscript jobs.R <prefix> <lengths, comma-separated>
# A unit is done when results/<scenario>_L<length>/rep_NN.tar.gz exists.

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "config.R"))

args    <- commandArgs(TRUE)
prefix  <- args[1]
lengths <- as.integer(strsplit(args[2], ",")[[1]])
stopifnot(length(args) == 2, all(lengths %in% LENGTHS_ALL))

# Reps per task, from the L100-3000 runtimes on 10 cores (median / max per
# rep: L100 0.06 / 0.11 h, L300 0.12 / 0.18 h, L1000 0.69 / 1.44 h,
# L3000 3.3 / 6.7 h). On 5 cores expect up to ~2x per rep: L100 30 x
# ~0.1 h, L300 20 x ~0.2 h, L1000 3 x ~1.2 h (max ~3 x 2.9 h): all < 12 h.
PER_TASK <- c(`100` = 30L, `300` = 20L, `1000` = 3L, `3000` = 1L, `6000` = 1L, `9000` = 1L)
CLASS_OF <- function(L) if (L <= 1000) "small" else if (L <= 3000) "short" else "long"

u <- expand.grid(rep = REPS, scen = SCENARIOS, L = sort(lengths, decreasing = TRUE),
                 stringsAsFactors = FALSE)
u$fam <- match(substr(u$scen, 1, 1), c("T", "H", "R"))
u <- u[order(-u$L, u$fam, u$scen, u$rep), ]
u$done <- file.exists(file.path(OUT_BASE, sprintf("%s_L%d", u$scen, u$L),
                                sprintf("rep_%02d.tar.gz", u$rep)))
todo <- u[!u$done, ]

lines <- character(0); cls <- character(0)
for (L in unique(todo$L)) {
  x <- todo[todo$L == L, ]
  ids <- sprintf("%s:%d:%d", x$scen, x$L, x$rep)
  chunks <- split(ids, ceiling(seq_along(ids) / PER_TASK[[as.character(L)]]))
  lines   <- c(lines, vapply(chunks, paste, "", collapse = " "))
  cls     <- c(cls, rep(CLASS_OF(L), length(chunks)))
}
for (k in c("small", "short", "long")) writeLines(lines[cls == k], paste0(prefix, "_", k, ".txt"))
message(sprintf("%d units to run (%d already done) -> tasks: %d small (5 CPU), %d short (10 CPU), %d long (10 CPU)",
                nrow(todo), sum(u$done), sum(cls == "small"), sum(cls == "short"), sum(cls == "long")))
