# Luminex vs MSD classification performance.
#
# Writes results/platform_deltas.csv (Q1-Q6, paired intervals) and
# results/serostatus_deltas.csv (S1-S5, single timepoints).
#
#   Rscript R/run_analysis.R          full run, 2000 bootstrap draws
#   Rscript R/run_analysis.R 200      fewer draws, for a quick check

root <- if (file.exists(file.path("data", "intervals.csv"))) "." else ".."
source(file.path(root, "R", "cv.R"))

args <- commandArgs(trailingOnly = TRUE)
B <- if (length(args)) as.integer(args[1]) else 2000L

dir.create(file.path(root, "results"), showWarnings = FALSE)

intervals <- read.csv(file.path(root, "data", "intervals.csv"), stringsAsFactors = FALSE)
serostatus <- read.csv(file.path(root, "data", "serostatus.csv"), stringsAsFactors = FALSE)

BINARY_MODELS <- c("glmnet", "rf", "svm")
MULTI_MODELS <- c("rf", "nb", "mlr")

score_binary <- function(oof, rows) binary_metrics(oof$y[rows], oof$p[rows])
score_multi <- function(oof, rows, lv) multi_metrics(oof$y[rows], as.matrix(oof[rows, lv]))

# Both platforms are scored on the same rows: those complete on MSD *and*
# Luminex, with the outcome observed. Otherwise the comparison would be
# confounded by which platform happened to have more usable samples.
prepare <- function(d, y) {
  Xm <- design(d, grep("^msd_", names(d), value = TRUE))
  Xl <- design(d, grep("^lx_", names(d), value = TRUE))
  keep <- intersect(complete_rows(Xm), complete_rows(Xl))
  keep <- keep[!is.na(y[keep])]
  list(msd = Xm[keep, , drop = FALSE], lx = Xl[keep, , drop = FALSE],
       y = y[keep], subject = d$subject[keep], infection = d$infection[keep])
}

run_binary <- function(d, y, label, balance_flavi_pos = FALSE) {
  p <- prepare(d, y)
  message(label, ": n = ", length(p$y), ", subjects = ", length(unique(p$subject)),
          ", positives = ", sum(p$y))
  inf <- if (balance_flavi_pos) p$infection else NULL
  a <- cv_binary(p$msd, p$y, p$subject, BINARY_MODELS, inf)
  b <- cv_binary(p$lx, p$y, p$subject, BINARY_MODELS, inf)
  do.call(rbind, lapply(BINARY_MODELS, function(m) {
    out <- boot_delta(a[a$model == m, ], b[b$model == m, ], score_binary, B)
    cbind(task = label, model = m, out)
  }))
}

run_multi <- function(d, y, label, loo = FALSE) {
  p <- prepare(d, y)
  message(label, ": n = ", length(p$y), ", subjects = ", length(unique(p$subject)),
          ", classes = ", paste(names(table(p$y)), table(p$y), sep = "=", collapse = " "))
  cv <- if (loo) cv_multi_loo else cv_multi
  a <- cv(p$msd, p$y, p$subject, MULTI_MODELS)
  b <- cv(p$lx, p$y, p$subject, MULTI_MODELS)
  lv <- intersect(sort(unique(as.character(p$y))), names(a))
  do.call(rbind, lapply(MULTI_MODELS, function(m) {
    out <- boot_delta(a[a$model == m, ], b[b$model == m, ],
                      function(oof, rows) score_multi(oof, rows, lv), B)
    cbind(task = label, model = m, out)
  }))
}

# --- Q1-Q6 -------------------------------------------------------------------

routine <- intervals[intervals$interval_type == "routine", ]
flavi_pos <- routine[routine$flavi %in% TRUE, ]
serotyped <- intervals[!is.na(intervals$serotype), ]

platform <- rbind(
  run_binary(routine, routine$denv, "Q1 DENV vs neg"),
  run_binary(routine, routine$zikv, "Q2 ZIKV vs neg"),
  run_binary(routine, routine$flavi, "Q3 flavivirus vs neg", balance_flavi_pos = TRUE),
  run_binary(flavi_pos, flavi_pos$denv_v_zikv, "Q4 DENV vs ZIKV"),
  run_multi(routine, routine$multiclass, "Q5 none/DENV/ZIKV"),
  run_multi(serotyped, serotyped$serotype, "Q6 DENV serotype", loo = TRUE)
)
write.csv(platform, file.path(root, "results", "platform_deltas.csv"), row.names = FALSE)

# --- S1-S5 -------------------------------------------------------------------

s <- serostatus
denv_pos <- s$serostatus %in% c("DENV", "DENV_ZIKV")
zikv_pos <- s$serostatus %in% c("ZIKV", "DENV_ZIKV")

sero <- rbind(
  run_binary(s, ifelse(s$serostatus == "none", FALSE, TRUE), "S1 flavivirus vs neg"),
  run_binary(s[denv_pos | s$serostatus == "none", ],
             denv_pos[denv_pos | s$serostatus == "none"], "S2 DENV vs neg"),
  run_binary(s[zikv_pos | s$serostatus == "none", ],
             zikv_pos[zikv_pos | s$serostatus == "none"], "S3 ZIKV vs neg"),
  run_binary(s[s$serostatus %in% c("DENV", "ZIKV"), ],
             s$serostatus[s$serostatus %in% c("DENV", "ZIKV")] == "DENV", "S4 DENV vs ZIKV"),
  run_multi(s, s$serostatus, "S5 four-class serostatus")
)
write.csv(sero, file.path(root, "results", "serostatus_deltas.csv"), row.names = FALSE)

message("\nDelta = Luminex - MSD (95% subject-clustered bootstrap CI); Brier is a loss, so negative favours Luminex.")
print(platform, row.names = FALSE, digits = 3)
print(sero, row.names = FALSE, digits = 3)

# Compact Q1-Q6 AUC summary (mean and min-max range across models)
auc_q <- platform[platform$metric == "auc", ]
summary_q <- do.call(rbind, lapply(unique(auc_q$task), function(tk) {
  sub <- auc_q[auc_q$task == tk, ]
  data.frame(
    task = tk,
    msd_auc = sprintf("%.2f (%.2f-%.2f)", mean(sub$msd), min(sub$msd), max(sub$msd)),
    luminex_auc = sprintf("%.2f (%.2f-%.2f)", mean(sub$luminex), min(sub$luminex), max(sub$luminex)),
    stringsAsFactors = FALSE
  )
}))
message("\nQ1-Q6 AUC summary (mean and range across models):")
print(summary_q, row.names = FALSE)
