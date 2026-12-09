# kpower simulation tests -- Step 16: correlation table
#
# One row per simulated alignment (scenario x rep), BIC throughout. Pearson
# cor() on:
#   outcomes  correct_family, correct_K, correct (family AND K)   0/1
#             power        kpower power for the BIC-selected model (14)
#             rf_norm      RF(ML tree, true tree) / RF_MAX       (11)
#   design    log10_length log10 sequence length
#             sep          1 = separated classes, 0 = close
#             true_K       simulated K (2 or 3)
#             fam_R/H/T    1 = simulated under that family
# Correlations with a 0/1 variable are point-biserial; between two 0/1
# variables they are phi coefficients. The three family indicators sum to 1,
# so they are negatively correlated with each other by construction.
#
# Input : results/correct_by_ic.csv (03), results/max_power.csv (14),
#         results/rf_dist.csv (11)
# Output: results/correlation_table.csv

SCRIPT_DIR <- tryCatch(
  dirname(normalizePath(sys.frame(1)$ofile, mustWork = FALSE)),
  error = function(e) getwd()
)
OUT_BASE <- local({
  o <- Sys.getenv("KPOWER_RESULTS_DIR", "results")
  if (startsWith(o, "/")) o else file.path(SCRIPT_DIR, o)
})
RF_MAX   <- 2 * (20 - 3)                   # 20-taxon test_tree.nwk

cbi <- read.csv(file.path(OUT_BASE, "correct_by_ic.csv"), stringsAsFactors = FALSE)
cbi <- cbi[cbi$ic == "BIC", ]
mp  <- read.csv(file.path(OUT_BASE, "max_power.csv"),  stringsAsFactors = FALSE)
rf  <- read.csv(file.path(OUT_BASE, "rf_dist.csv"),    stringsAsFactors = FALSE)

d <- merge(cbi, mp[c("scenario", "rep", "power")], by = c("scenario", "rep"))
d <- merge(d,   rf[c("scenario", "rep", "rf")],    by = c("scenario", "rep"))

x <- data.frame(
  correct_family = as.integer(d$correct_family),
  correct_K      = as.integer(d$correct_K),
  correct        = as.integer(d$correct_family & d$correct_K),
  power          = d$power,
  rf_norm        = d$rf / RF_MAX,
  log10_length   = log10(d$seq_length),
  sep            = as.integer(d$tag == "sep"),
  true_K         = d$true_K,
  fam_R          = as.integer(d$true_type == "+R"),
  fam_H          = as.integer(d$true_type == "+H"),
  fam_T          = as.integer(d$true_type == "+T")
)

r <- cor(x)
write.csv(round(r, 3), file.path(OUT_BASE, "correlation_table.csv"))
message(sprintf("%d simulations; results/correlation_table.csv", nrow(x)))
print(round(r, 2))
