# Writes the small file the app needs. It contains only test patients'
# expression values, so visitors only ever see samples the model never trained on.
suppressPackageStartupMessages({library(dplyr); library(survival)})
d <- readRDS("cache/tcga.rds"); models <- readRDS("cache/models.rds"); metabric <- readRDS("cache/metabric.rds")
s <- d$samples

softmax <- function(eta) { p <- exp(eta - apply(eta, 1, max)); p / rowSums(p) }
app_models <- lapply(models, function(m) {
  used <- m$genes[rowSums(m$coef[-1, ] != 0) > 0]
  list(genes = used, center = m$center[used], scale = m$scale[used], coef = m$coef[c(1, match(used, m$genes) + 1), ])
})
zscores <- function(m, ids) scale(t(d$logcpm[m$genes, ids, drop = FALSE]), m$center, m$scale)
predict_app <- function(m, ids) softmax(cbind(1, zscores(m, ids)) %*% m$coef)

# The reduced models must give exactly the same probabilities as the full ones
for (k in names(models)) {
  p <- predict_app(app_models[[k]], models[[k]]$test$sample_id)
  stopifnot(max(abs(p - models[[k]]$prob)) < 1e-8)
}

# Map: first two principal components of the model's genes, fitted on training samples
maps <- lapply(names(models), function(k) {
  m <- app_models[[k]]
  rows <- switch(k, tissue = rep(TRUE, nrow(s)), breast = s$organ == "Breast" & !is.na(s$subtype),
                 lung = s$organ == "Lung" & !is.na(s$subtype))
  z <- zscores(m, s$sample_id[rows]); pc <- prcomp(z[s$split[rows] == "train", ], center = TRUE)
  xy <- predict(pc, z)[, 1:2]
  # center and axes place an uploaded sample on the same map
  list(center = pc$center, axes = pc$rotation[, 1:2], points =
  tibble(sample_id = s$sample_id[rows], x = round(xy[, 1], 2), y = round(xy[, 2], 2),
         class = if (k == "tissue") s$tissue[rows] else s$subtype[rows]))
}); names(maps) <- names(models)

# "Is this sample like anything the model knows?" 50 patterns describe the training
# samples; the part of a new sample they cannot explain is its unfamiliarity. The limit
# is the 99th percentile for training patients left out by cross-validation.
fit_familiar <- function(ids, n_genes = 500, k = 50) {
  x <- d$logcpm[, ids]; x <- x[rowMeans(x > 1) >= 0.2, ]
  g <- names(sort(apply(x, 1, var), decreasing = TRUE))[seq_len(n_genes)]
  center <- rowMeans(x[g, ])
  axes <- svd(x[g, ] - center, nu = k, nv = 0)$u; rownames(axes) <- g
  list(center = center, axes = axes)
}
source("app/upload.R")
score <- function(fam, ids) vapply(ids, function(i) unfamiliar(d$logcpm[, i], fam), 1)
familiar_with_limit <- function(ids) {
  p <- s$patient_id[match(ids, s$sample_id)]
  set.seed(42); fold <- sample(rep(1:4, length.out = n_distinct(p)))[match(p, unique(p))]
  cv <- unlist(parallel::mclapply(1:4, function(k) score(fit_familiar(ids[fold != k]), ids[fold == k]), mc.cores = 4))
  c(fit_familiar(ids), limit = unname(quantile(cv, 0.99)))
}
ids <- function(...) s$sample_id[...]
familiar <- familiar_with_limit(ids(s$split == "train"))
flagged <- function(fam, i) mean(score(fam, i) > fam$limit)
# The honest test: hide one organ completely, then see whether it is flagged
hide <- function(o) { f <- familiar_with_limit(ids(s$split == "train" & s$organ != o)); flagged(f, ids(s$split == "test" & s$organ == o)) }
check <- data.frame(test = c("Held-out samples flagged by mistake", "Lung samples flagged when lung was hidden", "Breast samples flagged when breast was hidden"),
                    share = c(flagged(familiar, ids(s$split == "test")), hide("Lung"), hide("Breast")))
write.csv(check, "results/unfamiliar_check.csv", row.names = FALSE); print(check)

# Example file: raw counts of one held-out patient, chosen as a typical luminal B tumor
tc <- readRDS("cache/test_counts.rds")
typical <- models$breast$test %>% filter(truth == "Luminal B", pred == truth, sample_id %in% colnames(tc$counts)) %>%
  arrange(abs(confidence - median(confidence)), sample_id) %>% slice(1)
write.csv(data.frame(gene = tc$genes$name, count = tc$counts[, typical$sample_id]),
          "app/www/example_sample.csv", row.names = FALSE, quote = FALSE)

curves <- function(df) {
  f <- survfit(Surv(time, event) ~ pred, df)
  pred <- rep(sub("pred=", "", names(f$strata)), f$strata)
  list(steps = tibble(pred, time = f$time, surv = f$surv, at_risk = f$n.risk),
       n = count(df, pred), p = survdiff(Surv(time, event) ~ pred, df)$pvalue)
}
lung_test <- s %>% filter(tissue == "Lung cancer", split == "test", !is.na(time), time > 0)
lung_prob <- predict_app(app_models$lung, lung_test$sample_id)
lung_test <- mutate(lung_test, time = time / 365.25, pred = colnames(lung_prob)[max.col(lung_prob)])
survival <- list(breast = curves(filter(metabric, time > 0)), lung = curves(lung_test))

samples <- s %>% filter(split == "test", tissue %in% c("Normal breast", "Normal lung") | !is.na(subtype)) %>%
  select(sample_id, organ, tissue, subtype, sex, age, stage)
genes <- unique(unlist(lapply(app_models, `[[`, "genes")))

shared <- filter(metabric, truth != "Claudin-low")
results <- list(
  tcga = lapply(models, function(m) list(table = table(m$test$pred, m$test$truth), n = nrow(m$test),
                                         accuracy = mean(m$test$pred == m$test$truth))),
  metabric = list(table = table(shared$pred, shared$truth), n = nrow(shared), accuracy = mean(shared$pred == shared$truth),
                  baseline = mean(shared$truth == "Luminal A")),
  n_train = sum(s$split == "train")
)
saveRDS(list(samples = samples, expr = round(d$logcpm[genes, samples$sample_id], 4), models = app_models, maps = maps,
             survival = survival, results = results,
             genes = as.data.frame(tc$genes), familiar = familiar, example_truth = "breast cancer, luminal B"), "app/data/app_data.rds", compress = "xz")
cat("app_data.rds:", round(file.size("app/data/app_data.rds") / 1e6, 2), "MB;", nrow(samples), "samples\n")
cat("survival p: breast", survival$breast$p, "lung", survival$lung$p, "\n"); print(survival$lung$n)
