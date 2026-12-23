# Applies the breast subtype model, unchanged, to METABRIC: 1,980 patients from
# another study measured with another technology (microarray instead of RNA-seq).
suppressPackageStartupMessages({library(readr); library(dplyr); library(survival)})
BRCA_DIR <- Sys.getenv("BRCA_DIR", "../brca")
m <- readRDS("cache/models.rds")$breast

clin <- read_tsv(file.path(BRCA_DIR, "METABRIC_metadata.tsv"), show_col_types = FALSE)
expr <- suppressWarnings(read_tsv(file.path(BRCA_DIR, "METABRIC.tsv.gz"), show_col_types = FALSE))
# Drop the last row if the file was cut off in the middle of it
if (is.na(expr[[ncol(expr)]][nrow(expr)])) expr <- expr[-nrow(expr), ]
expr <- expr %>% filter(HGNC_Symbol %in% m$genes) %>% distinct(HGNC_Symbol, .keep_all = TRUE)
x <- t(as.matrix(select(expr, starts_with("MB-")))); colnames(x) <- expr$HGNC_Symbol
cat("Model genes found in METABRIC:", length(intersect(m$genes, colnames(x))), "of", length(m$genes), "\n")

# The two technologies use different scales, so each gene is standardized within
# METABRIC. The model itself is not refitted. Missing genes count as average.
z <- matrix(0, nrow(x), length(m$genes), dimnames = list(rownames(x), m$genes))
z[, colnames(x)] <- scale(x); z[is.na(z)] <- 0
eta  <- cbind(1, z) %*% m$coef
prob <- exp(eta - apply(eta, 1, max)); prob <- prob / rowSums(prob)

labels <- c(Basal = "Basal-like", Her2 = "HER2-enriched", LumA = "Luminal A", LumB = "Luminal B",
            Normal = "Normal-like", "claudin-low" = "Claudin-low")
res <- tibble(patient_id = rownames(z), pred = colnames(prob)[max.col(prob)], confidence = apply(prob, 1, max)) %>%
  inner_join(transmute(clin, patient_id = Sample_ID, truth = unname(labels[CLAUDIN_SUBTYPE]),
                       age = AGE_AT_DIAGNOSIS, time = OS_MONTHS / 12,
                       event = as.integer(grepl("DECEASED", OS_STATUS))), by = "patient_id") %>%
  filter(!is.na(truth))
saveRDS(res, "cache/metabric.rds")

print(table(Predicted = res$pred, METABRIC = res$truth))
# Claudin-low does not exist in the TCGA labels, so the model cannot predict it
shared <- filter(res, truth != "Claudin-low")
ok <- shared$pred == shared$truth
summary <- tibble(n = nrow(shared), accuracy = mean(ok), balanced_accuracy = mean(tapply(ok, shared$truth, mean)),
                  always_luminal_a = mean(shared$truth == "Luminal A"),
                  accuracy_confident = mean(ok[shared$confidence >= 0.6]), share_confident = mean(shared$confidence >= 0.6))
print(summary, width = 150); print(round(tapply(ok, shared$truth, mean), 3))
write.csv(summary, "results/metabric_metrics.csv", row.names = FALSE)

surv <- filter(res, time > 0)
print(survdiff(Surv(time, event) ~ pred, surv))
print(summary(coxph(Surv(time, event) ~ pred + age, mutate(surv, pred = relevel(factor(pred), "Luminal A"))))$conf.int)
