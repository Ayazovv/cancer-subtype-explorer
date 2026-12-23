# Trains three models: tissue (normal/cancer, breast/lung), breast subtype and
# lung subtype. Gene choice and scaling use training patients only.
suppressPackageStartupMessages({library(glmnet); library(ranger); library(dplyr)})
d <- readRDS("cache/tcga.rds"); s <- d$samples; x_all <- d$logcpm
metabric_genes <- readLines("cache/metabric_genes.txt")
N_GENES <- 1000

tasks <- list(
  tissue = list(rows = rep(TRUE, nrow(s)), y = s$tissue, genes = rownames(x_all)),
  # Only genes that METABRIC also measured, so the same model can be tested there
  breast = list(rows = s$organ == "Breast" & !is.na(s$subtype), y = s$subtype,
                genes = intersect(rownames(x_all), metabric_genes)),
  lung   = list(rows = s$organ == "Lung" & !is.na(s$subtype), y = s$subtype, genes = rownames(x_all))
)

balanced_accuracy <- function(truth, pred) mean(tapply(pred == truth, truth, mean))

train_task <- function(name) {
  task <- tasks[[name]]
  tr <- which(task$rows & s$split == "train"); te <- which(task$rows & s$split == "test")
  x <- t(x_all[task$genes, tr])
  expressed <- colMeans(x > 1) >= 0.2
  v <- apply(x[, expressed], 2, var)
  genes <- names(sort(v, decreasing = TRUE))[seq_len(min(N_GENES, length(v)))]
  center <- colMeans(x[, genes]); scale <- apply(x[, genes], 2, sd)
  z  <- scale(x[, genes], center, scale)
  zt <- scale(t(x_all[genes, te]), center, scale)
  y <- task$y[tr]; truth <- task$y[te]

  set.seed(42)
  # Cross-validation folds are also by patient
  pid <- s$patient_id[tr]; fold <- sample(rep(1:5, length.out = n_distinct(pid)))[match(pid, unique(pid))]
  cv <- cv.glmnet(z, y, family = "multinomial", alpha = 0.5, foldid = fold, type.measure = "deviance")
  co <- sapply(coef(cv, s = "lambda.1se"), function(m) as.matrix(m)[, 1])
  prob <- predict(cv, zt, s = "lambda.1se", type = "response")[, , 1]
  pred <- colnames(prob)[max.col(prob)]
  rf <- ranger(x = z, y = factor(y), num.trees = 1000, seed = 42, num.threads = 2)
  rf_pred <- as.character(predict(rf, zt, num.threads = 2)$predictions)

  list(name = name, genes = genes, center = center, scale = scale, coef = co,
       test = tibble(sample_id = s$sample_id[te], truth, pred, confidence = apply(prob, 1, max)),
       prob = prob,
       metrics = tibble(task = name, model = c("Elastic net", "Random forest"),
                        n_train = length(tr), n_test = length(te),
                        accuracy = c(mean(pred == truth), mean(rf_pred == truth)),
                        balanced_accuracy = c(balanced_accuracy(truth, pred), balanced_accuracy(truth, rf_pred)),
                        genes_used = c(sum(rowSums(co[-1, ] != 0) > 0), length(genes))))
}
models <- parallel::mclapply(names(tasks), train_task, mc.cores = 3)
stopifnot(!any(vapply(models, inherits, logical(1), "try-error")))
names(models) <- names(tasks)
saveRDS(models, "cache/models.rds")
metrics <- bind_rows(lapply(models, `[[`, "metrics"))
write.csv(metrics, "results/tcga_test_metrics.csv", row.names = FALSE); print(metrics, width = 120)
for (m in models) print(table(Predicted = m$test$pred, Truth = m$test$truth))
