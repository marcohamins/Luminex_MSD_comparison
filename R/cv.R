# Cross-validation, metrics and the subject-clustered bootstrap.

N_FOLDS <- 5L
N_REPEATS <- 10L
CV_SEED <- 1L
BOOT_SEED <- 20260818L
RF_TREES_BINARY <- 300L
RF_TREES_MULTI <- 400L

# --- design matrix -----------------------------------------------------------

# Signals are modelled on the log10 scale. Non-positive values cannot be logged
# and are treated as missing; rows missing any antigen are dropped, so every
# model in a comparison sees exactly the same rows.
design <- function(d, cols) {
  X <- as.matrix(d[, cols, drop = FALSE])
  X[X <= 0] <- NA_real_
  log10(X)
}

complete_rows <- function(X) which(stats::complete.cases(X))

# --- resampling --------------------------------------------------------------

# Folds are assigned to subjects, not rows, so repeat samples from one person
# never straddle a train/test split.
folds_by_subject <- function(subject, k = N_FOLDS, seed = CV_SEED) {
  u <- unique(subject)
  set.seed(seed)
  u <- sample(u)
  f <- ((seq_along(u) - 1L) %% k) + 1L
  names(f) <- as.character(u)
  unname(f[as.character(subject)])
}

# Downsample the majority class(es) of a training fold to the minority count.
balance <- function(idx, y, seed) {
  set.seed(seed)
  g <- split(idx, y[idx])
  if (length(g) < 2L) return(idx)
  n <- min(lengths(g))
  sort(unlist(lapply(g, function(w) sample(w, min(length(w), n))), use.names = FALSE))
}

# Q3 only. "Flavivirus positive" pools DENV and ZIKV infections, and the two are
# not equally common; without this the classifier can score well by recognising
# whichever dominates. Equalises them within the positive class before the
# positive/negative balancing runs.
balance_flavi <- function(idx, y, infection, seed) {
  set.seed(seed)
  pos <- idx[y[idx] %in% TRUE]
  neg <- idx[!(y[idx] %in% TRUE)]
  denv <- pos[grepl("DENV", infection[pos])]
  zikv <- pos[grepl("ZIKV", infection[pos])]
  if (!length(denv) || !length(zikv)) return(idx)
  n <- min(length(denv), length(zikv))
  sort(unique(c(neg, sample(denv, n), sample(zikv, n))))
}

# --- metrics -----------------------------------------------------------------

auc <- function(y, p) {
  y <- as.integer(as.factor(y)) - 1L
  if (length(unique(y)) < 2L) return(NA_real_)
  tryCatch(
    as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE))),
    error = function(e) NA_real_
  )
}

auprc <- function(y, p) {
  y <- as.integer(as.factor(y)) - 1L
  ok <- !is.na(y) & !is.na(p)
  y <- y[ok]; p <- p[ok]
  if (length(unique(y)) < 2L) return(NA_real_)
  tryCatch(
    PRROC::pr.curve(scores.class0 = p[y == 1], scores.class1 = p[y == 0])$auc.integral,
    error = function(e) NA_real_
  )
}

# Class-weighted: each outcome class contributes equally, so calibration on a
# small class is not swamped by prevalence. Same convention for strat_brier().
brier <- function(y, p) {
  y <- as.numeric(y)
  mean(tapply((p - y)^2, y, mean, na.rm = TRUE), na.rm = TRUE)
}

macro_auc <- function(y, P) {
  mean(vapply(colnames(P), function(cl) auc(y == cl, P[, cl]), numeric(1)), na.rm = TRUE)
}

macro_auprc <- function(y, P) {
  mean(vapply(colnames(P), function(cl) auprc(y == cl, P[, cl]), numeric(1)), na.rm = TRUE)
}

strat_brier <- function(y, P) {
  Y <- outer(as.character(y), colnames(P), "==") * 1
  mean(tapply(rowSums((P - Y)^2), y, mean, na.rm = TRUE), na.rm = TRUE)
}

binary_metrics <- function(y, p) c(auc = auc(y, p), auprc = auprc(y, p), brier = brier(y, p))
multi_metrics <- function(y, P) c(auc = macro_auc(y, P), auprc = macro_auprc(y, P), brier = strat_brier(y, P))

# --- models ------------------------------------------------------------------

fit_binary <- function(X, y, Xnew, model) {
  d <- data.frame(X, y = factor(y, levels = c(FALSE, TRUE)))
  switch(model,
    glmnet = {
      f <- glmnet::cv.glmnet(X, as.integer(y), family = "binomial", alpha = 0.5,
                             nfolds = min(5L, nrow(X)))
      as.numeric(predict(f, newx = Xnew, s = "lambda.min", type = "response"))
    },
    rf = {
      f <- randomForest::randomForest(y ~ ., d, ntree = RF_TREES_BINARY)
      as.numeric(predict(f, data.frame(Xnew), type = "prob")[, "TRUE"])
    },
    svm = {
      f <- e1071::svm(y ~ ., d, kernel = "radial", cost = 1, probability = TRUE)
      pr <- predict(f, data.frame(Xnew), probability = TRUE)
      as.numeric(attr(pr, "probabilities")[, "TRUE"])
    }
  )
}

# lambda = "fixed" fits the full path once and takes a deterministic point on
# it. Only Q6 leave-one-subject-out uses it: nesting cv.glmnet inside a ~30-row
# training set with three serotype classes fails frequently.
fit_multi <- function(X, y, Xnew, model, lv = NULL, lambda = c("cv", "fixed")) {
  lambda <- match.arg(lambda)
  yf <- droplevels(factor(y))
  tr_lv <- levels(yf)
  if (is.null(lv)) lv <- tr_lv
  d <- data.frame(X, y = yf)
  P <- switch(model,
    rf = predict(randomForest::randomForest(y ~ ., d, ntree = RF_TREES_MULTI),
                 data.frame(Xnew), type = "prob"),
    nb = predict(e1071::naiveBayes(y ~ ., d), data.frame(Xnew), type = "raw"),
    mlr = {
      if (lambda == "cv") {
        f <- glmnet::cv.glmnet(X, yf, family = "multinomial", alpha = 0.5,
                               nfolds = min(5L, nrow(X)))
        s <- "lambda.min"
      } else {
        f <- glmnet::glmnet(X, yf, family = "multinomial", alpha = 0.5)
        s <- f$lambda[max(1L, floor(length(f$lambda) * 0.3))]
      }
      pa <- predict(f, newx = Xnew, s = s, type = "response")
      matrix(pa[, , 1], nrow = nrow(Xnew), dimnames = list(NULL, tr_lv))
    }
  )
  # Pad any class absent from the training fold with probability 0.
  miss <- setdiff(lv, colnames(P))
  if (length(miss)) {
    P <- cbind(P, matrix(0, nrow(P), length(miss), dimnames = list(NULL, miss)))
  }
  P[, lv, drop = FALSE]
}

# --- cross-validation --------------------------------------------------------

# Returns one out-of-fold prediction per row per model, averaged over repeats.
cv_binary <- function(X, y, subject, models, infection = NULL) {
  acc <- vector("list", 0)
  for (r in seq_len(N_REPEATS)) {
    fold <- folds_by_subject(subject, seed = CV_SEED + 10007L * (r - 1L))
    for (f in sort(unique(fold))) {
      te <- which(fold == f)
      tr <- which(fold != f)
      seed <- CV_SEED + f + r * 17L
      if (!is.null(infection)) tr <- balance_flavi(tr, y, infection, seed + 991L)
      tr <- balance(tr, y, seed)
      for (m in models) {
        p <- tryCatch(fit_binary(X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], m),
                      error = function(e) rep(NA_real_, length(te)))
        acc[[length(acc) + 1L]] <- data.frame(row = te, model = m, p = p)
      }
    }
  }
  oof <- do.call(rbind, acc)
  out <- aggregate(list(p = oof$p), list(row = oof$row, model = oof$model), mean, na.rm = TRUE)
  out$y <- y[out$row]
  out$subject <- subject[out$row]
  out[order(out$model, out$row), ]
}

cv_multi <- function(X, y, subject, models) {
  lv <- levels(droplevels(factor(y)))
  acc <- vector("list", 0)
  for (r in seq_len(N_REPEATS)) {
    fold <- folds_by_subject(subject, seed = CV_SEED + 10007L * (r - 1L))
    for (f in sort(unique(fold))) {
      te <- which(fold == f)
      tr <- balance(which(fold != f), y, CV_SEED + f + r * 17L)
      for (m in models) {
        P <- tryCatch(fit_multi(X[tr, , drop = FALSE], y[tr], X[te, , drop = FALSE], m, lv = lv),
                      error = function(e) NULL)
        if (is.null(P)) next
        acc[[length(acc) + 1L]] <- data.frame(row = te, model = m, P[, lv, drop = FALSE],
                                              check.names = FALSE)
      }
    }
  }
  oof <- do.call(rbind, acc)
  out <- aggregate(oof[lv], list(row = oof$row, model = oof$model), mean, na.rm = TRUE)
  out$y <- y[out$row]
  out$subject <- subject[out$row]
  out[order(out$model, out$row), ]
}

# Q6 only. Each repeat downsamples every serotype to the smallest class, then
# runs leave-one-subject-out (excluding all intervals from the held-out subject).
cv_multi_loo <- function(X, y, subject, models, seed = CV_SEED) {
  yf <- droplevels(factor(y))
  lv <- levels(yf)
  n_min <- min(table(yf))
  acc <- vector("list", 0)
  for (r in seq_len(N_REPEATS)) {
    set.seed(seed + r * 100003L)
    keep <- sort(unlist(lapply(lv, function(cl) sample(which(yf == cl), n_min))))
    for (m in models) {
      P <- matrix(NA_real_, length(keep), length(lv), dimnames = list(NULL, lv))
      for (i in seq_along(keep)) {
        tr <- keep[subject[keep] != subject[keep[i]]]
        if (nlevels(droplevels(yf[tr])) < 2L) next
        p1 <- tryCatch(
          fit_multi(X[tr, , drop = FALSE], yf[tr], X[keep[i], , drop = FALSE], m,
                    lv = lv, lambda = "fixed"),
          error = function(e) NULL
        )
        if (!is.null(p1)) P[i, colnames(p1)] <- as.numeric(p1)
      }
      acc[[length(acc) + 1L]] <- data.frame(row = keep, model = m, P, check.names = FALSE)
    }
  }
  oof <- do.call(rbind, acc)
  out <- aggregate(oof[lv], list(row = oof$row, model = oof$model), mean, na.rm = TRUE)
  out$y <- as.character(yf)[out$row]
  out$subject <- subject[out$row]
  out[order(out$model, out$row), ]
}

# --- bootstrap ---------------------------------------------------------------

# Subject-clustered paired bootstrap: resamples whole subjects, keeping all
# intervals from a subject together. Returns observed MSD and Luminex metrics
# alongside the paired difference (Luminex - MSD) and its 95% bootstrap CI.
boot_delta <- function(oof_msd, oof_lx, score, B = 2000L, seed = BOOT_SEED) {
  stopifnot(identical(oof_msd$row, oof_lx$row))
  all_rows <- seq_len(nrow(oof_msd))
  obs_msd <- score(oof_msd, all_rows)
  obs_lx <- score(oof_lx, all_rows)
  obs_delta <- obs_lx - obs_msd

  by_sub <- split(all_rows, oof_msd$subject)
  subs <- names(by_sub)
  set.seed(seed)
  d <- matrix(NA_real_, B, 3, dimnames = list(NULL, c("auc", "auprc", "brier")))
  for (i in seq_len(B)) {
    rows <- unlist(by_sub[sample(subs, length(subs), replace = TRUE)], use.names = FALSE)
    d[i, ] <- score(oof_lx, rows) - score(oof_msd, rows)
  }
  data.frame(
    metric = colnames(d),
    msd = unname(obs_msd[colnames(d)]),
    luminex = unname(obs_lx[colnames(d)]),
    delta = unname(obs_delta[colnames(d)]),
    lo = apply(d, 2, quantile, 0.025, na.rm = TRUE),
    hi = apply(d, 2, quantile, 0.975, na.rm = TRUE),
    row.names = NULL
  )
}
