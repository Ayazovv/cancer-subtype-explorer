# Runs the 30 outside samples through the app's own upload code, exactly as a visitor would
source("app/upload.R"); D <- readRDS("app/data/app_data.rds")
for (e in parse("app/app.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in%
  c("run_model", "predict_expr", "predict_upload")) eval(e)
s <- read.csv("cache/external/samples.csv")
out <- do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
  m <- read_counts(file.path("cache/external", s$file[i]), D$genes); stopifnot(ncol(m) == 1)
  x <- fill_missing(to_logcpm(m[, 1]), D$models, D$familiar); r <- predict_upload(m[, 1])
  data.frame(truth = s$truth[i], study = s$project[i], patient = s$patient[i], diagnosis = s$diagnosis[i], answer = r$tissue$best,
             confidence = round(r$tissue$p[[1]], 3), subtype = if (is.null(r$subtype)) NA else r$subtype$best,
             warned = r$strange, unfamiliarity = round(unfamiliar(x, D$familiar), 3), million_reads = round(sum(m) / 1e6, 1))
}))
known <- out$truth %in% c("Lung cancer", "Normal lung", "Breast cancer")
write.csv(out, "results/external_samples.csv", row.names = FALSE)
write.csv(data.frame(known, right = out$answer == out$truth, warned = out$warned), "app/data/external.csv", row.names = FALSE)   # shown in the app
print(out[, -4], row.names = FALSE); cat("limit", D$familiar$limit, "\n")
cat(sprintf("Known tissues: %d of %d right, %d of %d warned\nOther cancers: %d of %d warned\n", sum(out$answer[known] == out$truth[known]), sum(known),
            sum(out$warned[known]), sum(known), sum(out$warned[!known]), sum(!known)))
