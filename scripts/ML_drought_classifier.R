# ============================================================
# Arabidopsis drought RNA-seq reanalysis
# Machine-learning classifier (course practice)
#
# Question:
#   Can drought vs watered be predicted from root gene expression,
#   and how much of an apparently perfect result survives an
#   honest evaluation on 11 samples?
#
# Label:  condition (drought = positive class, n = 6; watered, n = 5)
# Nuisance factor: genotype (WT n = 6, BRL3 n = 5)
#
# Leakage rules used throughout:
#   Steps that do NOT use the labels are done once on all 11 samples:
#     - low-count filter (total reads >= 10, as in the DESeq2 scripts)
#     - DESeq2 VST with design ~ 1 and blind = TRUE
#     - top-500-variance gene choice for PCA
#   Every step that uses the labels is repeated inside each
#   cross-validation fold, on the training samples only:
#     - top-k gene selection by Welch t statistic (k = 50, fixed in advance)
#     - model fitting
#     - hyperparameter tuning (glmnet lambda, PLS-DA components) by an
#       inner leave-one-out CV on the training samples
#   Permutation tests rerun this whole pipeline for every relabelling.
#
# Input:
#   counts/all_11samples_raw_counts.tsv
#   scripts/sample_metadata.tsv
#   results/FULL_WT_drought_DESeq2_all_results.tsv
#   results/FULL_BRL3_drought_DESeq2_all_results.tsv
#   results/FULL_interaction_DESeq2_all_results.tsv
#
# Output (all new files, prefix ML_):
#   results/ML_PCA.png, results/ML_PCA_PC_association.tsv
#   results/ML_lasso_inner_CV_curve.png
#   results/ML_LOOCV_predictions.tsv
#   results/ML_model_summary.tsv          (metrics + permutation p-values)
#   results/ML_ROC.png
#   results/ML_leakage_demo.tsv, results/ML_leakage_demo.png
#   results/ML_PLSDA_R2_Q2.tsv, results/ML_PLSDA_R2_Q2.png
#   results/ML_permutation_null.tsv, results/ML_permutation_pvalues.tsv
#   results/ML_permutation_null.png, results/ML_permutation_agreement.png
#   results/ML_cross_genotype_predictions.tsv
#   results/ML_cross_genotype_metrics.tsv
#   results/ML_lasso_selection_frequency.tsv
#   results/ML_lasso_selection_frequency.png
#   results/ML_lasso_BRL3_only_genes.tsv
#   results/ML_genotype_classifier.tsv
#   results/ML_filter_sensitivity.tsv
#   results/ML_sessionInfo.txt
#
# Runtime: about 15 minutes, mostly the exact permutation test.
# Run from the project root (the folder with the .Rproj file).
# ============================================================


# ------------------------------------------------------------
# 1. Load packages and settings
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(glmnet)
  library(mixOmics)
  library(pROC)
  library(randomForest)
})

out_dir   <- "results"
seed      <- 2026
k_genes   <- 50          # genes kept by the in-fold t-test filter
brl3_id   <- "AT3G13380" # the overexpressed gene

write_tsv <- function(df, file) {
  write.table(df, file.path(out_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE)
}


# ------------------------------------------------------------
# 2. Load data, check sample order, label-free preprocessing
# ------------------------------------------------------------

counts_11 <- read.delim("counts/all_11samples_raw_counts.tsv",
                        row.names = 1, check.names = FALSE)
metadata_all <- read.delim("scripts/sample_metadata.tsv")

metadata_11 <- metadata_all[match(colnames(counts_11), metadata_all$sample_id), ]
rownames(metadata_11) <- metadata_11$sample_id
stopifnot(all(colnames(counts_11) == rownames(metadata_11)))

# drought is the second level, so models predict P(drought)
metadata_11$condition <- factor(metadata_11$condition, levels = c("watered", "drought"))
metadata_11$genotype  <- factor(metadata_11$genotype,  levels = c("WT", "BRL3"))
print(table(metadata_11$genotype, metadata_11$condition))

# Label-free steps, done once on all 11 samples:
# low-count filter as in the DESeq2 scripts, then VST with design ~ 1
# and blind = TRUE so the transformation never sees the labels.
make_vst <- function(keep_rows) {
  dds <- DESeqDataSetFromMatrix(round(as.matrix(counts_11[keep_rows, ])),
                                colData = metadata_11, design = ~ 1)
  t(assay(vst(dds, blind = TRUE)))    # samples x genes
}

keep  <- rowSums(counts_11) >= 10
X_all <- make_vst(keep)
y     <- metadata_11$condition
is_wt <- metadata_11$genotype == "WT"
cat("Genes after filtering:", ncol(X_all), "\n")


# ------------------------------------------------------------
# 3. Unsupervised baseline: PCA on the 500 most variable genes
# ------------------------------------------------------------

gene_var <- apply(X_all, 2, var)
top500   <- names(sort(gene_var, decreasing = TRUE))[1:500]
pca      <- prcomp(X_all[, top500], center = TRUE, scale. = FALSE)
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

pca_df <- data.frame(pca$x[, 1:4],
                     metadata_11[, c("sample_id", "genotype", "condition")])

# Descriptive only: share of each PC's variance explained by each factor
pc_assoc <- data.frame(
  PC = paste0("PC", 1:4),
  variance_explained_pct = var_expl[1:4],
  R2_condition = sapply(1:4, function(i)
    summary(lm(pca_df[[paste0("PC", i)]] ~ pca_df$condition))$r.squared),
  R2_genotype  = sapply(1:4, function(i)
    summary(lm(pca_df[[paste0("PC", i)]] ~ pca_df$genotype))$r.squared))
pc_assoc[, 3:4] <- round(pc_assoc[, 3:4], 3)
print(pc_assoc)
write_tsv(pc_assoc, "ML_PCA_PC_association.tsv")

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = condition, shape = genotype)) +
  geom_point(size = 4) +
  geom_text(aes(label = sub("_Rep", " R", sample_id)), size = 2.5,
            vjust = -1.2, show.legend = FALSE) +
  scale_colour_manual(values = c(watered = "steelblue", drought = "darkorange")) +
  labs(title = "PCA of VST data (top 500 variable genes)",
       x = paste0("PC1 (", var_expl[1], "%)"),
       y = paste0("PC2 (", var_expl[2], "%)")) +
  theme_bw()
ggsave(file.path(out_dir, "ML_PCA.png"), p_pca, width = 7, height = 5, dpi = 200)


# ------------------------------------------------------------
# 4. Helper functions
# ------------------------------------------------------------
# All functions treat the SECOND factor level as the positive class
# (drought for condition, BRL3 for genotype).

# Vectorised Welch t statistic for every gene
row_t <- function(X, y) {
  g1 <- y == levels(y)[2]; g0 <- !g1
  n1 <- sum(g1); n0 <- sum(g0)
  m1 <- colMeans(X[g1, , drop = FALSE]); m0 <- colMeans(X[g0, , drop = FALSE])
  v1 <- (colSums(X[g1, , drop = FALSE]^2) - n1 * m1^2) / (n1 - 1)
  v0 <- (colSums(X[g0, , drop = FALSE]^2) - n0 * m0^2) / (n0 - 1)
  t  <- (m1 - m0) / sqrt(v1 / n1 + v0 / n0)
  t[!is.finite(t)] <- 0          # zero-variance genes do not compete
  t
}

# Top-k genes by |t|. Must only ever receive TRAINING samples.
select_top_k <- function(X_train, y_train, k = k_genes) {
  t <- row_t(X_train, y_train)
  names(sort(abs(t), decreasing = TRUE))[1:k]
}

# Confusion matrix, accuracy, sensitivity, specificity and AUC
calc_metrics <- function(truth, prob, threshold = 0.5) {
  lv   <- levels(truth)
  pred <- factor(ifelse(prob >= threshold, lv[2], lv[1]), levels = lv)
  cm   <- table(truth = truth, predicted = pred)
  TP <- cm[lv[2], lv[2]]; TN <- cm[lv[1], lv[1]]
  FN <- cm[lv[2], lv[1]]; FP <- cm[lv[1], lv[2]]
  roc_obj <- pROC::roc(truth, prob, levels = lv, direction = "<", quiet = TRUE)
  list(confusion = cm,
       metrics = c(accuracy    = (TP + TN) / sum(cm),
                   sensitivity = TP / (TP + FN),
                   specificity = TN / (TN + FP),
                   AUC         = as.numeric(pROC::auc(roc_obj))))
}

acc <- function(prob, y) mean((prob >= 0.5) == (y == levels(y)[2]))

# --- glmnet: one outer fold = select genes, inner LOOCV for lambda, predict
# lambda.min rather than lambda.1se: with 10 training samples lambda.1se
# often shrinks every coefficient to zero.
fit_glmnet_fold <- function(X_train, y_train, X_test, alpha, k = k_genes) {
  genes <- select_top_k(X_train, y_train, k)
  Xtr <- X_train[, genes, drop = FALSE]
  Xte <- X_test[,  genes, drop = FALSE]
  cvfit <- cv.glmnet(Xtr, y_train, family = "binomial", alpha = alpha,
                     nfolds = nrow(Xtr), grouped = FALSE,
                     type.measure = "deviance")
  lam  <- cvfit$lambda.min
  prob <- as.numeric(predict(cvfit, newx = Xte, s = lam, type = "response"))
  beta <- coef(cvfit, s = lam)[-1, 1]
  list(prob = prob, lambda = lam, nonzero = names(beta)[beta != 0])
}

run_loocv_glmnet <- function(X, y, alpha, k = k_genes) {
  n <- nrow(X)
  prob <- setNames(numeric(n), rownames(X)); lambda <- prob
  nonzero <- vector("list", n); names(nonzero) <- rownames(X)
  for (i in seq_len(n)) {
    res <- fit_glmnet_fold(X[-i, , drop = FALSE], y[-i], X[i, , drop = FALSE], alpha, k)
    prob[i] <- res$prob; lambda[i] <- res$lambda; nonzero[[i]] <- res$nonzero
  }
  list(prob = prob, lambda = lambda, nonzero = nonzero)
}

# --- PLS-DA: score = predicted value of the positive-class dummy
pls_score <- function(Xtr, ytr, Xte, ncomp) {
  fit <- plsda(Xtr, ytr, ncomp = ncomp)
  predict(fit, Xte)$predict[, levels(ytr)[2], ncomp]
}

# Inner LOOCV on the training samples; choose ncomp with the lowest PRESS
choose_ncomp <- function(Xtr, ytr, max_comp = 3) {
  n <- nrow(Xtr)
  press <- sapply(1:max_comp, function(nc) {
    sc <- sapply(seq_len(n), function(j)
      pls_score(Xtr[-j, , drop = FALSE], ytr[-j], Xtr[j, , drop = FALSE], nc))
    sum(((ytr == levels(ytr)[2]) - sc)^2)
  })
  which.min(press)
}

run_loocv_plsda <- function(X, y, k = k_genes, max_comp = 3) {
  n <- nrow(X); score <- setNames(numeric(n), rownames(X)); nc <- integer(n)
  for (i in seq_len(n)) {
    genes <- select_top_k(X[-i, , drop = FALSE], y[-i], k)
    Xtr <- X[-i, genes, drop = FALSE]; Xte <- X[i, genes, drop = FALSE]
    nc[i]    <- choose_ncomp(Xtr, y[-i], max_comp)
    score[i] <- pls_score(Xtr, y[-i], Xte, nc[i])
  }
  list(score = score, ncomp = nc)
}

# --- Random forest: default mtry, no inner tuning
run_loocv_rf <- function(X, y, k = k_genes, ntree = 1000) {
  n <- nrow(X); prob <- setNames(numeric(n), rownames(X))
  for (i in seq_len(n)) {
    genes <- select_top_k(X[-i, , drop = FALSE], y[-i], k)
    rf <- randomForest(x = X[-i, genes, drop = FALSE], y = y[-i], ntree = ntree)
    prob[i] <- predict(rf, X[i, genes, drop = FALSE], type = "prob")[, levels(y)[2]]
  }
  prob
}

models <- c("Lasso", "ElasticNet", "PLSDA", "RandomForest")


# ------------------------------------------------------------
# 5. Supervised models, nested leave-one-out CV (n = 11)
# ------------------------------------------------------------

set.seed(seed)
res_l1 <- suppressWarnings(run_loocv_glmnet(X_all, y, alpha = 1))     # L1 (lasso)
res_en <- suppressWarnings(run_loocv_glmnet(X_all, y, alpha = 0.5))   # elastic net

# Diagnostic: inner CV curve of outer fold 1. With perfectly separable
# training data the deviance keeps falling, so lambda.min sits at the
# end of the lambda path.
g1  <- select_top_k(X_all[-1, ], y[-1])
cv1 <- suppressWarnings(cv.glmnet(X_all[-1, g1], y[-1], family = "binomial",
                                  alpha = 1, nfolds = 10, grouped = FALSE,
                                  type.measure = "deviance"))
cat("Fold 1 lambda.min:", signif(cv1$lambda.min, 3),
    " smallest lambda in path:", signif(min(cv1$lambda), 3), "\n")
png(file.path(out_dir, "ML_lasso_inner_CV_curve.png"), width = 7, height = 5,
    units = "in", res = 200)
plot(cv1)
title("Lasso inner LOOCV, outer fold 1", line = 2.5)
dev.off()

res_pls <- run_loocv_plsda(X_all, y)

set.seed(seed)
prob_rf <- run_loocv_rf(X_all, y)

loocv_scores <- list(Lasso = res_l1$prob, ElasticNet = res_en$prob,
                     PLSDA = res_pls$score, RandomForest = prob_rf)
loocv_metrics <- t(sapply(loocv_scores, function(p) calc_metrics(y, p)$metrics))
print(round(loocv_metrics, 3))

write_tsv(data.frame(sample       = rownames(X_all),
                     genotype     = metadata_11$genotype,
                     truth        = y,
                     Lasso        = round(res_l1$prob, 4),
                     ElasticNet   = round(res_en$prob, 4),
                     PLSDA_score  = round(res_pls$score, 4),
                     RandomForest = round(prob_rf, 4),
                     Lasso_lambda = signif(res_l1$lambda, 3),
                     Lasso_n_genes      = lengths(res_l1$nonzero),
                     ElasticNet_n_genes = lengths(res_en$nonzero),
                     PLSDA_ncomp  = res_pls$ncomp),
          "ML_LOOCV_predictions.tsv")

# ROC curves (with 11 samples each curve has very few steps)
roc_cols <- c(Lasso = "darkorange", ElasticNet = "steelblue",
              PLSDA = "forestgreen", RandomForest = "purple")
png(file.path(out_dir, "ML_ROC.png"), width = 6, height = 6, units = "in", res = 200)
for (m in models) {
  r <- roc(y, loocv_scores[[m]], levels = levels(y), direction = "<", quiet = TRUE)
  plot(r, col = roc_cols[m], lwd = 2, lty = match(m, models), add = m != models[1],
       main = "LOOCV ROC curves (n = 11)")
}
legend("bottomright", paste0(models, " (AUC = ", round(loocv_metrics[, "AUC"], 2), ")"),
       col = roc_cols, lty = 1:4, lwd = 2, bty = "n", cex = 0.8)
dev.off()


# ------------------------------------------------------------
# 6. Circular-analysis demonstration: leaky vs correct gene selection
# ------------------------------------------------------------
# leaky = TRUE selects the top-k genes on ALL 11 samples before the CV
# loop (wrong); leaky = FALSE selects them inside every fold (correct).

run_loocv_glmnet2 <- function(X, y, alpha = 1, k = k_genes, leaky = FALSE) {
  n <- nrow(X); prob <- numeric(n)
  genes_global <- if (leaky) select_top_k(X, y, k) else NULL   # WRONG on purpose
  for (i in seq_len(n)) {
    genes <- if (leaky) genes_global else select_top_k(X[-i, , drop = FALSE], y[-i], k)
    cvfit <- cv.glmnet(X[-i, genes, drop = FALSE], y[-i], family = "binomial",
                       alpha = alpha, nfolds = n - 1, grouped = FALSE)
    prob[i] <- predict(cvfit, newx = X[i, genes, drop = FALSE],
                       s = "lambda.min", type = "response")
  }
  prob
}

suppressWarnings({
  real_correct <- acc(run_loocv_glmnet2(X_all, y, leaky = FALSE), y)
  real_leaky   <- acc(run_loocv_glmnet2(X_all, y, leaky = TRUE),  y)
})

# 50 random shuffles of the labels: no real signal left
set.seed(seed)
n_shuffle <- 50
null_leak <- t(replicate(n_shuffle, suppressWarnings({
  y_perm <- sample(y)
  c(correct = acc(run_loocv_glmnet2(X_all, y_perm, leaky = FALSE), y_perm),
    leaky   = acc(run_loocv_glmnet2(X_all, y_perm, leaky = TRUE),  y_perm))
})))
leak_summary <- data.frame(
  labels = c("real", "shuffled_mean", "shuffled_median"),
  correct_accuracy = round(c(real_correct, mean(null_leak[, "correct"]),
                             median(null_leak[, "correct"])), 3),
  leaky_accuracy   = round(c(real_leaky, mean(null_leak[, "leaky"]),
                             median(null_leak[, "leaky"])), 3))
print(leak_summary)
write_tsv(rbind(leak_summary,
                data.frame(labels = paste0("shuffle_", seq_len(n_shuffle)),
                           correct_accuracy = round(null_leak[, "correct"], 3),
                           leaky_accuracy   = round(null_leak[, "leaky"], 3))),
          "ML_leakage_demo.tsv")

png(file.path(out_dir, "ML_leakage_demo.png"), width = 6, height = 5, units = "in", res = 200)
boxplot(null_leak, ylab = "LOOCV accuracy (lasso)", ylim = c(0, 1),
        names = c("Correct: genes chosen\ninside each fold",
                  "Leaky: genes chosen\non all 11 samples"),
        main = "Shuffled labels (no real signal), 50 shuffles")
abline(h = 6/11, lty = 2, col = "grey40")
dev.off()


# ------------------------------------------------------------
# 7. PLS-DA overfitting gap: R2 (training fit) vs Q2 (LOOCV)
# ------------------------------------------------------------
# Components 4-5 are shown only to make the trend visible; the model
# itself is restricted to 1-3 components.

r2q2_table <- function(X, y, k = k_genes, comps = 1:5) {
  Ynum  <- as.numeric(y == levels(y)[2])
  TSS   <- sum((Ynum - mean(Ynum))^2)
  g_all <- select_top_k(X, y, k)            # training fit on all samples (R2 only)
  out <- t(sapply(comps, function(nc) {
    fit_sc <- pls_score(X[, g_all], y, X[, g_all], nc)
    loo_sc <- sapply(seq_len(nrow(X)), function(i) {
      g <- select_top_k(X[-i, ], y[-i], k)
      pls_score(X[-i, g], y[-i], X[i, g, drop = FALSE], nc)
    })
    c(ncomp = nc,
      R2 = 1 - sum((Ynum - fit_sc)^2) / TSS,
      Q2 = 1 - sum((Ynum - loo_sc)^2) / TSS)
  }))
  out <- as.data.frame(out); out$gap <- out$R2 - out$Q2
  out
}

rq_real <- r2q2_table(X_all, y)
set.seed(seed); y_shuf <- sample(y)
rq_shuf <- r2q2_table(X_all, y_shuf)
rq_out  <- rbind(cbind(labels = "real", round(rq_real, 3)),
                 cbind(labels = "shuffled", round(rq_shuf, 3)))
print(rq_out)
write_tsv(rq_out, "ML_PLSDA_R2_Q2.tsv")

png(file.path(out_dir, "ML_PLSDA_R2_Q2.png"), width = 9, height = 4.5, units = "in", res = 200)
par(mfrow = c(1, 2))
for (tab in list(list(rq_real, "Real labels"), list(rq_shuf, "Shuffled labels"))) {
  d <- tab[[1]]
  matplot(d$ncomp, d[, c("R2", "Q2")], type = "b", pch = c(16, 17), lty = 1:2,
          col = c("darkorange", "steelblue"), ylim = c(min(-1, d$Q2), 1),
          xlab = "PLS components", ylab = "R2 / Q2", main = tab[[2]])
  abline(h = 0, col = "grey60"); abline(v = 3.5, lty = 3, col = "grey60")
  if (tab[[2]] == "Real labels")
    legend("bottomright", c("R2 (training fit)", "Q2 (LOOCV)"),
           col = c("darkorange", "steelblue"), pch = c(16, 17), lty = 1:2,
           bty = "n", cex = 0.8)
}
dev.off()


# ------------------------------------------------------------
# 8. Exact permutation test of the whole nested-CV pipeline
# ------------------------------------------------------------
# Every distinct relabelling is enumerated (no random sampling):
#   stratified:   labels permuted within genotype, C(6,3) x C(5,3) = 200
#   unrestricted: any 6 of 11 samples labelled drought, C(11,6) = 462
# The real labelling is removed, so p = (r + 1) / (N + 1), where r is
# the number of relabellings scoring at least as well as the real one.

new_label <- function(drought_idx) {
  yp <- factor(rep("watered", 11), levels = levels(y))
  yp[drought_idx] <- "drought"; yp
}
drop_real <- function(lst) lst[!sapply(lst, function(yp) all(yp == y))]

wt_idx  <- which(is_wt); brl_idx <- which(!is_wt)
perm_strat <- list()
for (a in combn(wt_idx, 3, simplify = FALSE))
  for (b in combn(brl_idx, 3, simplify = FALSE))
    perm_strat[[length(perm_strat) + 1]] <- new_label(c(a, b))
perm_all   <- lapply(combn(11, 6, simplify = FALSE), new_label)
perm_strat <- drop_real(perm_strat)
perm_all   <- drop_real(perm_all)
stopifnot(length(perm_strat) == 199, length(perm_all) == 461)

perm_stats <- function(yp) {
  suppressWarnings({
    probs <- list(Lasso        = run_loocv_glmnet(X_all, yp, alpha = 1)$prob,
                  ElasticNet   = run_loocv_glmnet(X_all, yp, alpha = 0.5)$prob,
                  PLSDA        = run_loocv_plsda(X_all, yp)$score,
                  RandomForest = run_loocv_rf(X_all, yp))
  })
  m <- sapply(probs, function(p) calc_metrics(yp, p)$metrics[c("accuracy", "AUC")])
  setNames(as.vector(m), paste(rep(colnames(m), each = 2), rownames(m), sep = "_"))
}

run_perms <- function(perm_list, label) {
  t(sapply(seq_along(perm_list), function(j) {
    if (j %% 50 == 0) message(label, ": ", j, " / ", length(perm_list))
    perm_stats(perm_list[[j]])
  }))
}

set.seed(seed)
real_stats <- perm_stats(y)
t0 <- Sys.time()
null_strat <- run_perms(perm_strat, "stratified")
null_all   <- run_perms(perm_all,   "unrestricted")
print(Sys.time() - t0)

perm_p <- function(null, real) {
  r <- sapply(names(real), function(s) sum(null[, s] >= real[s] - 1e-9))
  data.frame(statistic = names(real), real = real[names(real)], r = r,
             N = nrow(null), p = (r + 1) / (nrow(null) + 1))
}
p_strat <- perm_p(null_strat, real_stats)
p_all   <- perm_p(null_all,   real_stats)
perm_out <- rbind(cbind(scheme = "stratified",   p_strat),
                  cbind(scheme = "unrestricted", p_all))
perm_out$p <- round(perm_out$p, 4)
print(perm_out)
write_tsv(perm_out, "ML_permutation_pvalues.tsv")

# Agreement of each relabelling with the real labels and with genotype
geno_label <- new_label(wt_idx)          # "drought" = WT, for comparison only
agree <- function(lst, ref) sapply(lst, function(yp) sum(yp == ref))
null_df <- rbind(
  data.frame(scheme = "stratified", perm_id = seq_along(perm_strat),
             agree_condition = agree(perm_strat, y),
             agree_genotype  = agree(perm_strat, geno_label), round(null_strat, 4)),
  data.frame(scheme = "unrestricted", perm_id = seq_along(perm_all),
             agree_condition = agree(perm_all, y),
             agree_genotype  = agree(perm_all, geno_label), round(null_all, 4)))
write_tsv(null_df, "ML_permutation_null.tsv")

# Null distributions: number of correct LOOCV predictions out of 11
png(file.path(out_dir, "ML_permutation_null.png"), width = 12, height = 6,
    units = "in", res = 200)
par(mfrow = c(2, 4), mar = c(4.5, 4.5, 3, 1))
for (sch in c("stratified", "unrestricted")) {
  nul <- if (sch == "stratified") null_strat else null_all
  pt  <- if (sch == "stratified") p_strat else p_all
  for (m in models) {
    s   <- paste0(m, "_accuracy")
    tab <- table(factor(round(nul[, s] * 11), levels = 0:11))
    b <- barplot(tab, col = "grey80", border = NA, ylim = c(0, max(tab) * 1.35),
                 main = paste0(m, ", ", sch, " (N = ", nrow(nul), ")"),
                 xlab = "LOOCV correct (out of 11)", ylab = "Permutations")
    abline(v = b[round(real_stats[s] * 11) + 1], col = "red", lwd = 2)
    text(b[12], max(tab) * 1.25, paste0("real = ", round(real_stats[s] * 11), "/11, p = ",
                                        signif(pt$p[pt$statistic == s], 2)),
         pos = 2, col = "red", cex = 0.85)
  }
}
dev.off()

# Where the right tail of the null comes from
png(file.path(out_dir, "ML_permutation_agreement.png"), width = 10, height = 4.5,
    units = "in", res = 200)
par(mfrow = c(1, 2))
boxplot(null_strat[, "Lasso_accuracy"] ~ agree(perm_strat, y), col = "grey85",
        xlab = "Shuffled labels equal to the real condition labels (of 11)",
        ylab = "Lasso LOOCV accuracy", main = "Stratified null vs agreement with condition")
abline(h = 6/11, lty = 2, col = "grey40")
boxplot(null_all[, "ElasticNet_accuracy"] ~ agree(perm_all, geno_label), col = "grey85",
        xlab = "Shuffled labels equal to the genotype split (of 11)",
        ylab = "Elastic-net LOOCV accuracy", main = "Unrestricted null vs agreement with genotype")
abline(h = 6/11, lty = 2, col = "grey40")
dev.off()

# Model summary table: LOOCV metrics + permutation p-values
p_lookup <- function(pt, m, s) pt$p[pt$statistic == paste0(m, "_", s)]
model_summary <- data.frame(
  model = models,
  round(loocv_metrics, 3),
  perm_p_accuracy_stratified   = round(sapply(models, p_lookup, pt = p_strat, s = "accuracy"), 4),
  perm_p_AUC_stratified        = round(sapply(models, p_lookup, pt = p_strat, s = "AUC"), 4),
  perm_p_accuracy_unrestricted = round(sapply(models, p_lookup, pt = p_all,   s = "accuracy"), 4),
  perm_p_AUC_unrestricted      = round(sapply(models, p_lookup, pt = p_all,   s = "AUC"), 4))
print(model_summary)
write_tsv(model_summary, "ML_model_summary.tsv")


# ------------------------------------------------------------
# 9. Cross-genotype generalisation: train on one genotype, test on the other
# ------------------------------------------------------------
# Inner LOOCV needs at least 2 samples per class after leaving one out.
# BRL3 has only 2 watered samples, so for BRL3 -> WT the hyperparameters
# are fixed in advance from the 11-sample nested CV, which always chose
# the end of the lambda path and mostly chose 1 PLS component.

fit_predict <- function(model, Xtr, ytr, Xte, k = k_genes) {
  genes <- select_top_k(Xtr, ytr, k)
  Xtr <- Xtr[, genes, drop = FALSE]; Xte <- Xte[, genes, drop = FALSE]
  inner_ok <- min(table(ytr)) >= 3
  glm_pred <- function(alpha) {
    if (inner_ok) {
      cv <- cv.glmnet(Xtr, ytr, family = "binomial", alpha = alpha,
                      nfolds = nrow(Xtr), grouped = FALSE)
      as.numeric(predict(cv, Xte, s = "lambda.min", type = "response"))
    } else {
      fit <- glmnet(Xtr, ytr, family = "binomial", alpha = alpha)
      as.numeric(predict(fit, Xte, s = min(fit$lambda), type = "response"))
    }
  }
  switch(model,
    Lasso        = glm_pred(1),
    ElasticNet   = glm_pred(0.5),
    PLSDA        = pls_score(Xtr, ytr, Xte, if (inner_ok) choose_ncomp(Xtr, ytr, 2) else 1),
    RandomForest = predict(randomForest(Xtr, ytr, ntree = 1000), Xte,
                           type = "prob")[, levels(ytr)[2]])
}

set.seed(seed)
cross_pred <- list(); cross_met <- list()
for (d in c("WT -> BRL3", "BRL3 -> WT")) {
  tr <- if (d == "WT -> BRL3") is_wt else !is_wt
  pred <- sapply(models, function(m)
    suppressWarnings(fit_predict(m, X_all[tr, ], y[tr], X_all[!tr, , drop = FALSE])))
  cross_pred[[d]] <- data.frame(direction = d, sample = rownames(X_all)[!tr],
                                truth = y[!tr], round(pred, 4))
  met <- t(apply(pred, 2, function(p) calc_metrics(y[!tr], p)$metrics))
  cross_met[[d]] <- data.frame(direction = d, model = models, round(met, 3))
}
cross_met <- do.call(rbind, cross_met)
print(do.call(rbind, cross_pred)); print(cross_met)
write_tsv(do.call(rbind, cross_pred), "ML_cross_genotype_predictions.tsv")
write_tsv(cross_met, "ML_cross_genotype_metrics.tsv")


# ------------------------------------------------------------
# 10. Lasso gene-selection stability and comparison with DESeq2
# ------------------------------------------------------------
# quote = "": gene descriptions contain apostrophes (e.g. 5'-3'), which
# would otherwise swallow thousands of rows.

read_res <- function(f) read.delim(file.path(out_dir, f), quote = "")
wt_res  <- read_res("FULL_WT_drought_DESeq2_all_results.tsv")
brl_res <- read_res("FULL_BRL3_drought_DESeq2_all_results.tsv")
int_res <- read_res("FULL_interaction_DESeq2_all_results.tsv")
stopifnot(nrow(wt_res) == ncol(X_all), nrow(brl_res) == ncol(X_all),
          nrow(int_res) == ncol(X_all))

is_deg <- function(d, g, lfc = 1) {
  i <- match(g, d$TAIR)
  (d$padj[i] < 0.05 & abs(d$log2FoldChange[i]) >= lfc) %in% TRUE
}
background_both <- mean(is_deg(wt_res, colnames(X_all)) & is_deg(brl_res, colnames(X_all)))
cat("Background share of genes that are drought DEGs in both genotypes:",
    round(background_both, 3), "\n")

gene_info <- function(g) data.frame(
  gene        = g,
  symbol      = wt_res$SYMBOL[match(g, wt_res$TAIR)],
  WT_log2FC   = round(wt_res$log2FoldChange[match(g, wt_res$TAIR)], 2),
  BRL3_log2FC = round(brl_res$log2FoldChange[match(g, brl_res$TAIR)], 2),
  DEG_WT      = is_deg(wt_res, g),
  DEG_BRL3    = is_deg(brl_res, g),
  interaction_padj_lt_0.05 = (int_res$padj[match(g, int_res$TAIR)] < 0.05) %in% TRUE,
  reads_WT    = rowSums(counts_11[g, is_wt, drop = FALSE]),
  reads_BRL3  = rowSums(counts_11[g, !is_wt, drop = FALSE]))

freq <- sort(table(unlist(res_l1$nonzero)), decreasing = TRUE)
stab <- cbind(n_folds_selected = as.integer(freq), gene_info(names(freq)))
stab <- stab[, c("gene", "n_folds_selected", setdiff(names(stab), c("gene", "n_folds_selected")))]
cat("Distinct genes selected:", nrow(stab), " total selections:",
    sum(stab$n_folds_selected), "\n")
print(stab)

short_name <- function(g, s) ifelse(is.na(s), g, sub(";.*", "", s))
both <- stab$DEG_WT & stab$DEG_BRL3
png(file.path(out_dir, "ML_lasso_selection_frequency.png"), width = 9, height = 5.5,
    units = "in", res = 200)
par(mar = c(7, 4.5, 3, 1))
barplot(stab$n_folds_selected, names.arg = short_name(stab$gene, stab$symbol),
        las = 2, cex.names = 0.7, ylim = c(0, 11), col = ifelse(both, "darkorange", "grey70"),
        ylab = "LOOCV folds selected (of 11)", main = "Lasso gene-selection frequency")
legend("topright", c("Drought DEG in both genotypes (DESeq2)", "Other"),
       fill = c("darkorange", "grey70"), bty = "n", cex = 0.85)
dev.off()

# Why lasso failed BRL3 -> WT: the genes chosen from the 5 BRL3 samples
tr     <- !is_wt
gb     <- select_top_k(X_all[tr, ], y[tr])
fit_b  <- suppressWarnings(glmnet(X_all[tr, gb], y[tr], family = "binomial", alpha = 1))
beta_b <- coef(fit_b, s = min(fit_b$lambda))[-1, 1]
gsel   <- names(beta_b)[beta_b != 0]
brl3_only <- cbind(coef = round(beta_b[gsel], 3), gene_info(gsel))
brl3_only <- brl3_only[order(-abs(brl3_only$coef)), c("gene", "coef",
                       setdiff(names(brl3_only), c("gene", "coef")))]
print(brl3_only)


# ------------------------------------------------------------
# 11. Side check: classify genotype, with and without BRL3 itself
# ------------------------------------------------------------

yg <- metadata_11$genotype                 # WT, BRL3 (BRL3 = positive class)
tg <- row_t(X_all, yg)
cat("BRL3 t statistic:", round(tg[brl3_id], 1), " rank:", rank(-abs(tg))[brl3_id], "\n")

set.seed(seed)
X_noBRL3      <- X_all[, colnames(X_all) != brl3_id]
res_g_with    <- suppressWarnings(run_loocv_glmnet(X_all,    yg, alpha = 1))
res_g_without <- suppressWarnings(run_loocv_glmnet(X_noBRL3, yg, alpha = 1))

top_genes <- function(res, n = 5) {
  f <- head(sort(table(unlist(res$nonzero)), decreasing = TRUE), n)
  paste0(names(f), " (", as.integer(f), ")", collapse = ", ")
}
geno_out <- data.frame(
  features = c("all genes", "without AT3G13380 (BRL3)"),
  rbind(round(calc_metrics(yg, res_g_with$prob)$metrics, 3),
        round(calc_metrics(yg, res_g_without$prob)$metrics, 3)),
  BRL3_selected_folds = c(sum(sapply(res_g_with$nonzero, function(g) brl3_id %in% g)), NA),
  top_lasso_genes_folds = c(top_genes(res_g_with), top_genes(res_g_without)))
print(geno_out)
print(gene_info(c(brl3_id, "AT2G01430", "AT5G61980", "AT2G06475")))
write_tsv(geno_out, "ML_genotype_classifier.tsv")


# ------------------------------------------------------------
# 12. Sensitivity analysis: stricter label-free low-count filter
# ------------------------------------------------------------
# >= 10 reads in at least 3 samples. Fixed before looking at the
# results and reported next to, not instead of, the main filter.

keep_strict <- rowSums(counts_11 >= 10) >= 3
X_strict    <- make_vst(keep_strict)
cat("Genes: lenient", sum(keep), " strict", sum(keep_strict), "\n")

cross_probs <- function(X, train_wt) {
  tr <- if (train_wt) is_wt else !is_wt
  suppressWarnings(fit_predict("Lasso", X[tr, ], y[tr], X[!tr, , drop = FALSE]))
}
set.seed(seed)
sens_rows <- list()
for (d in c(TRUE, FALSE)) {
  te <- if (d) !is_wt else is_wt
  pl <- cross_probs(X_all, d); ps <- cross_probs(X_strict, d)
  dn <- if (d) "WT -> BRL3" else "BRL3 -> WT"
  sens_rows[[paste(dn, "lenient")]] <- c(analysis = paste("Lasso cross-genotype", dn),
    filter = "total >= 10", round(calc_metrics(y[te], pl)$metrics, 3))
  sens_rows[[paste(dn, "strict")]]  <- c(analysis = paste("Lasso cross-genotype", dn),
    filter = ">= 10 reads in >= 3 samples", round(calc_metrics(y[te], ps)$metrics, 3))
}
sens_df <- as.data.frame(do.call(rbind, sens_rows))

res_l1_s <- suppressWarnings(run_loocv_glmnet(X_strict, y, alpha = 1))
freq_s   <- sort(table(unlist(res_l1_s$nonzero)), decreasing = TRUE)
res_g_s  <- suppressWarnings(run_loocv_glmnet(X_strict[, colnames(X_strict) != brl3_id],
                                              yg, alpha = 1))
sens_df$distinct_lasso_genes <- NA; sens_df$top_lasso_genes_folds <- NA
sens_df <- rbind(sens_df,
  data.frame(analysis = "Lasso LOOCV, condition", filter = "total >= 10",
             t(round(loocv_metrics["Lasso", ], 3)), distinct_lasso_genes = length(freq),
             top_lasso_genes_folds = top_genes(res_l1, 6), check.names = FALSE),
  data.frame(analysis = "Lasso LOOCV, condition", filter = ">= 10 reads in >= 3 samples",
             t(round(calc_metrics(y, res_l1_s$prob)$metrics, 3)),
             distinct_lasso_genes = length(freq_s),
             top_lasso_genes_folds = top_genes(res_l1_s, 6), check.names = FALSE),
  data.frame(analysis = "Lasso LOOCV, genotype without BRL3",
             filter = ">= 10 reads in >= 3 samples",
             t(round(calc_metrics(yg, res_g_s$prob)$metrics, 3)),
             distinct_lasso_genes = length(table(unlist(res_g_s$nonzero))),
             top_lasso_genes_folds = top_genes(res_g_s), check.names = FALSE))
print(sens_df)
write_tsv(sens_df, "ML_filter_sensitivity.tsv")

# Lasso selection table: add the strict-filter selection count
stab$n_folds_selected_strict_filter <- as.integer(freq_s[stab$gene])
stab$n_folds_selected_strict_filter[is.na(stab$n_folds_selected_strict_filter)] <- 0
write_tsv(stab, "ML_lasso_selection_frequency.tsv")
brl3_only$kept_by_strict_filter <- brl3_only$gene %in% colnames(X_strict)
write_tsv(brl3_only, "ML_lasso_BRL3_only_genes.tsv")


# ------------------------------------------------------------
# 13. Session information
# ------------------------------------------------------------

writeLines(capture.output(sessionInfo()), file.path(out_dir, "ML_sessionInfo.txt"))
cat("Done.\n")
