# Step 3: the power kpower reported for each simulated alignment, and the BIC
# support for the selected K
#
# One row per simulated alignment (scenario x length x rep). kpower_survey()
# selects a family (the cross-family BIC winner on the alignment) and, within
# it, K_best. Its reported power is power_all$BIC$power of that family: the
# fraction of the B = 100 bootstrap replicates, simulated from that family at
# K_best, whose refit recovers K_best under BIC. This is within-family power,
# not summary.csv's power_BIC (pooled across families; see 01).
#
# data/simulation/max_power.csv
#   chosen_type, K_best  the family and K kpower selected
#   power                its reported power
#   max_power            TRUE when power = 1 (all replicates recover K_best)
#
# data/simulation/power_vs_evidence.csv  (the same reps, plus BIC support)
#   dBIC           BIC(K_best - 1) - BIC(K_best): support for the last class
#                  added. When K_best = 1 there is no smaller model, so it is
#                  BIC(2) - BIC(1) instead (see `comparison`).
#   runnerup_K, dBIC_runnerup
#                  the second-best K in the selected family and
#                  BIC(runner-up) - BIC(K_best). Used on the x-axis of 06.
#
# Neither says whether K_best is the TRUE model; 01 records that.
#
# Input : <SIM_RESULTS>/<scenario>/rep_NN/survey_result.rds
# Output: data/simulation/max_power.csv, data/simulation/power_vs_evidence.csv

source(file.path(local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}), "00_paths.R"))
need_sim_results()

TOL <- 1e-9
rds_files <- Sys.glob(file.path(SIM_RESULTS, "[RHT]_K*", "rep_*", "survey_result.rds"))

label <- function(f) {
  scn <- basename(dirname(dirname(f)))
  list(scenario   = scn,
       rep        = as.integer(sub("rep_", "", basename(dirname(f)))),
       true_type  = paste0("+", substr(scn, 1, 1)),
       true_K     = as.integer(sub("^[RHT]_K([0-9]+)_.*", "\\1", scn)),
       tag        = sub("^[RHT]_K[0-9]+_([a-z]+)_L.*", "\\1", scn),
       seq_length = as.integer(sub(".*_L([0-9]+)$", "\\1", scn)))
}

power_row <- function(r, id) {
  fam <- r$best$mix_type
  pa  <- r$families[[fam]]$power_all$BIC
  if (is.null(pa) || is.null(pa$power) || is.na(pa$power)) return(NULL)
  data.frame(id, chosen_type = fam, K_best = pa$K_best, power = pa$power,
             max_power = pa$power >= 1 - TOL)
}

evidence_row <- function(r, id) {
  fam <- r$best$mix_type
  fr  <- r$families[[fam]]
  pa  <- fr$power_all$BIC
  emp <- fr$empirical[!is.na(fr$empirical$BIC), ]
  if (is.null(pa) || nrow(emp) < 2) return(NULL)
  kb   <- pa$K_best
  kref <- if (kb > 1) kb - 1 else 2
  dbic <- emp$BIC[emp$K == kref] - emp$BIC[emp$K == kb]
  if (length(dbic) != 1) return(NULL)
  others <- emp[emp$K != kb, ]
  ru     <- others[which.min(others$BIC), ]
  data.frame(id[c("scenario", "rep", "true_type", "true_K", "seq_length")],
             chosen_type = fam, K_best = pa$K_best, power = pa$power,
             comparison = if (kb > 1) "K_best vs K_best - 1" else "K_best = 1 vs K = 2",
             dBIC = dbic, runnerup_K = ru$K,
             dBIC_runnerup = ru$BIC - emp$BIC[emp$K == kb])
}

message("Reading ", length(rds_files), " survey_result.rds files ...")
both <- lapply(rds_files, function(f) {
  r <- readRDS(f); id <- label(f)
  list(power = power_row(r, id), evidence = evidence_row(r, id))
})
pw <- do.call(rbind, lapply(both, `[[`, "power"))
ev <- do.call(rbind, lapply(both, `[[`, "evidence"))
write.csv(pw, file.path(SIM_DATA, "max_power.csv"), row.names = FALSE)
write.csv(ev, file.path(SIM_DATA, "power_vs_evidence.csv"), row.names = FALSE)
message(sprintf("Wrote data/simulation/max_power.csv (%d of %d reps usable) and power_vs_evidence.csv (%d).",
                nrow(pw), length(rds_files), nrow(ev)))
