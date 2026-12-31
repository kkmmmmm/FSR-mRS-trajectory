#-----------------------------------------------------------------------------------
#  12_gcomputation.R  -  Comparison of the cohorts after standardization to the same patient characteristics (g-computation)
#
#  (1) Common follow-up times (5 and 10 years): G2 - G1 and G3 - G1, unadjusted and standardized to the characteristics of G2 or G3.
#      In each pair of imputed datasets, a logistic model for the outcome (alive; alive and independent) is fitted to G1 and Gc together:
#        logit P(Y = 1 | C, L, E) = a0 + a1 C + b'L + g'(C L) + h E     (C = 1 for Gc; L = baseline characteristics and t-PA; E = thrombectomy)
#      The coefficients of L are cohort specific. That of thrombectomy is common to both cohorts because only 2 patients in G1 received it.
#      The standardized G1 proportion is the mean predicted probability with C = 0 among the patients in Gc.
#      Variance: influence function (outcome in Gc + coefficients of the model); pooled using Rubin's rules (Barnard-Rubin df).
#      Checks: without thrombectomy; with the discharge mRS score added.
#  (2) 15-year outcomes of G1 standardized to G3: models fitted in G1 only (L, including t-PA; thrombectomy cannot be included),
#      logistic for proportions and fractional logistic for time/15. Range = MAR and delta = -1.0 to +1.0.
#  Thrombectomy not recorded in G1 (40 patients) is treated as not received. Uses the existing imputed datasets.
#  Input : work/cohorts.rds, imputations_*.rds      Output: work/gcomputation.rds
#-----------------------------------------------------------------------------------
suppressPackageStartupMessages(library(parallel))
cohorts <- readRDS(file.path(WORK_DIR, "cohorts.rds"))$cohorts
GNAME <- c("15" = "G1", "10" = "G2", "5" = "G3")
GC <- setNames(lapply(names(cohorts), function(k) {
  coh <- cohorts[[k]]; r <- readRDS(file.path(WORK_DIR, sprintf("imputations_%s.rds", k))); d <- coh$data
  cov <- imputed_cov(r$mice); nr <- function(x) { x <- as.numeric(as.character(x)); x[is.na(x)] <- 0; x }
  X <- lapply(cov, function(cv) { for (v in setdiff(names(TREATMENTS), names(cv))) cv[[v]] <- nr(d[[v]])
    x <- build_X(cv[, c(COVARIATES, names(TREATMENTS))]); x[, colnames(x) != "mrs_dc"] })
  list(years = coh$tp$year, dc = d$mrs_dc, X = X, Y = if (coh$H == 15) r$imps[mnar_key(sort(c(0, DELTAS_MNAR)))] else r$imps[mnar_key(0)])
}), GNAME[as.character(sapply(cohorts, `[[`, "H"))])
GC_GROUPS <- list("All patients" = 0:5, "Discharge mRS 0-2" = 0:2, "Discharge mRS 3-5" = 3:5)
GC_OUT <- c("Alive" = 5, "mRS 0-2" = 2); MAR_KEY <- mnar_key(0)
GC_PAIRS <- list("G2 - G1, 5 y" = list("G2", 5), "G3 - G1, 5 y" = list("G3", 5), "G2 - G1, 10 y" = list("G2", 10))

gc_pair <- function(cc, tt, g, o, b, evt = TRUE, dc = FALSE) {
  A <- GC$G1; B <- GC[[cc]]; s1 <- A$dc %in% GC_GROUPS[[g]]; s2 <- B$dc %in% GC_GROUPS[[g]]
  y1 <- as.numeric(A$Y[[MAR_KEY]][[b]][s1, match(tt, A$years)] <= GC_OUT[[o]]); y2 <- as.numeric(B$Y[[MAR_KEY]][[b]][s2, match(tt, B$years)] <= GC_OUT[[o]])
  add <- function(X, m) if (!dc) X else { D <- sapply(GC_GROUPS[[g]][-1], function(j) as.numeric(m == j)); colnames(D) <- paste0("dc", GC_GROUPS[[g]][-1]); cbind(X, D) }
  X1 <- add(A$X[[b]][s1, ], A$dc[s1]); X2 <- add(B$X[[b]][s2, ], B$dc[s2]); L <- setdiff(colnames(X1), "evt"); n1 <- length(y1); n2 <- length(y2)
  des <- function(X, C) { M <- cbind(1, C, X[, L], C * X[, L]); if (evt) cbind(M, X[, "evt"]) else M }
  D <- rbind(des(X1, 0), des(X2, 1)); y <- c(y1, y2); f <- suppressWarnings(glm.fit(D, y, family = binomial()))
  ok <- !is.na(f$coefficients); D <- D[, ok]; mu <- f$fitted.values; V <- solve(crossprod(D * sqrt(mu * (1 - mu))))
  T1 <- des(X2, 0)[, ok]; p1 <- plogis(drop(T1 %*% f$coefficients[ok])); q <- mean(y2) - mean(p1)
  IF <- c(rep(0, n1), (y2 - p1 - q) / n2) - drop((D * (y - mu)) %*% (V %*% colMeans(p1 * (1 - p1) * T1)))
  c(q = q, u = sum(IF^2), cq = mean(y2) - mean(y1), cu = mean(y1) * (1 - mean(y1)) / n1 + mean(y2) * (1 - mean(y2)) / n2,
    g1 = mean(y1), std = mean(p1), gc = mean(y2), n1 = n1, n2 = n2, conv = f$converged)
}
gc_recent <- function(g, key, b) {                    # G1 outcomes predicted for the patients in G3
  A <- GC$G1; B <- GC$G3; s1 <- A$dc %in% GC_GROUPS[[g]]; s2 <- B$dc %in% GC_GROUPS[[g]]; Y <- A$Y[[key]][[b]][s1, ]; m <- A$dc[s1]
  L <- setdiff(colnames(A$X[[b]]), "evt"); X1 <- cbind(1, A$X[[b]][s1, L]); X3 <- cbind(1, B$X[[b]][s2, L]); dt <- diff(c(0, A$years)); w <- (c(dt, 0) + c(0, dt)) / 2
  pr <- function(y) { f <- suppressWarnings(glm.fit(X1, y, family = quasibinomial())); ok <- !is.na(f$coefficients); mean(plogis(drop(X3[, ok] %*% f$coefficients[ok]))) }
  yr <- function(cut) 15 * pr(as.vector((cbind(m, Y) <= cut) %*% w) / 15)
  a <- yr(5); i <- yr(2); c(p15_alive = 100 * pr(as.numeric(Y[, ncol(Y)] <= 5)), p15_indep = 100 * pr(as.numeric(Y[, ncol(Y)] <= 2)), alive = a, indep = i, dep = a - i)
}
JB <- expand.grid(pair = names(GC_PAIRS), group = names(GC_GROUPS), outcome = names(GC_OUT), model = c("main", "no thrombectomy", "discharge mRS added"), stringsAsFactors = FALSE)
JR <- expand.grid(group = names(GC_GROUPS), key = names(GC$G1$Y), stringsAsFactors = FALSE); MG <- length(GC$G1$X)
cl <- makeCluster(N_CORES); clusterExport(cl, c("GC", "GC_GROUPS", "GC_OUT", "GC_PAIRS", "MAR_KEY", "gc_pair", "gc_recent", "JB", "JR", "MG"), envir = environment())
rb <- parLapplyLB(cl, seq_len(nrow(JB)), function(i) { p <- GC_PAIRS[[JB$pair[i]]]
  sapply(seq_len(MG), function(b) gc_pair(p[[1]], p[[2]], JB$group[i], JB$outcome[i], b, evt = JB$model[i] != "no thrombectomy", dc = JB$model[i] == "discharge mRS added")) })
rr <- parLapplyLB(cl, seq_len(nrow(JR)), function(i) rowMeans(sapply(seq_len(MG), function(b) gc_recent(JR$group[i], JR$key[i], b))))
stopCluster(cl)
gc_pool <- function(Q, U, n) { m <- length(Q); Tt <- mean(U) + (1 + 1 / m) * var(Q); df <- max(br_df((1 + 1 / m) * var(Q) / Tt, m, n - 1), 1)   # complete-data df = n - 2
  mean(Q) + c(0, -1, 1) * qt(0.975, df) * sqrt(Tt) }
gdiff <- cbind(JB, do.call(rbind, lapply(rb, function(r) { n <- r["n1", 1] + r["n2", 1]; u <- 100 * gc_pool(r["cq", ], r["cu", ], n); a <- 100 * gc_pool(r["q", ], r["u", ], n)
  data.frame(n1 = r["n1", 1], n2 = r["n2", 1], G1 = 100 * mean(r["g1", ]), G1_std = 100 * mean(r["std", ]), Gc = 100 * mean(r["gc", ]),
             crude = u[1], crude_lcl = u[2], crude_ucl = u[3], adj = a[1], adj_lcl = a[2], adj_ucl = a[3], nonconv = sum(r["conv", ] == 0)) })))
rm_ <- do.call(rbind, rr); grecent <- do.call(rbind, lapply(names(GC_GROUPS), function(g) { z <- rm_[JR$group == g, ]; k <- JR$key[JR$group == g]
  data.frame(group = g, value = colnames(rm_), est = z[k == MAR_KEY, ], range_min = apply(z, 2, min), range_max = apply(z, 2, max), row.names = NULL) }))
saveRDS(list(diff = gdiff, recent = grecent), file.path(WORK_DIR, "gcomputation.rds"))
message(sprintf("  g-computation: %d of %d outcome models did not converge", sum(gdiff$nonconv), nrow(gdiff) * MG)); rm(GC); invisible(gc())
