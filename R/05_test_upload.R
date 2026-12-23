# Tests for "Try your own file": held-out patients are written out as files, read back,
# and must get the same answer as in the app. Broken files must be refused with a clear message.
source("app/upload.R")
D <- readRDS("app/data/app_data.rds"); tc <- readRDS("cache/test_counts.rds")
models <- readRDS("cache/models.rds"); ref <- D$genes
src <- parse("app/app.R")      # take the prediction functions from the app itself
for (e in src) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in%
  c("run_model", "predict_expr", "predict_upload")) eval(e)
dir <- tempfile(); dir.create(dir); n_ok <- 0
ok <- function(what, cond) { if (!isTRUE(cond)) stop("FAILED: ", what); n_ok <<- n_ok + 1; cat("ok  ", what, "\n") }
put <- function(df, name, sep = ",", header = TRUE, ...) { f <- file.path(dir, name); write.table(df, f, sep = sep, row.names = FALSE, col.names = header, quote = FALSE, ...); f }

# 1. Every held-out sample: from raw counts to the same probabilities as in training
for (k in names(models)) {
  m <- models[[k]]
  worst <- max(vapply(m$test$sample_id, function(i) {
    x <- fill_missing(to_logcpm(tc$counts[, i]), D$models, D$familiar)
    max(abs(run_model(D$models[[k]], x)$p[colnames(m$prob)] - m$prob[i, ]))
  }, 1))
  ok(sprintf("%s: %d held-out samples match (largest difference %.1e)", k, nrow(m$test), worst), worst < 1e-8)
}

# 2. The same patient in every supported file format
id <- models$breast$test$sample_id[1]; v <- tc$counts[, id]; ens <- ref$ensembl
truth <- predict_upload(v)$subtype$p
same <- function(f, col = 1) { m <- read_counts(f, ref); max(abs(predict_upload(m[, col])$subtype$p[names(truth)] - truth)) }
base <- data.frame(gene = ref$name, count = v)
junk <- data.frame(gene = c("ENSG00000243485.5", "FAKE1"), count = c(5e6, 7e6))     # genes outside the reference
ok("CSV, gene names", same(put(base, "a.csv")) < 1e-9)
ok("CSV, semicolons", same(put(base, "a2.csv", ";")) < 1e-9)
ok("CSV, quoted", { f <- file.path(dir, "q.csv"); write.csv(base, f, row.names = FALSE); same(f) < 1e-9 })
ok("tab-separated, no header", same(put(base, "b.txt", "\t", header = FALSE)) < 1e-9)
ok("Ensembl IDs with versions, shuffled, extra genes", same(put(rbind(transform(base, gene = paste0(ens, ".7")), junk)[sample(nrow(base) + 2), ], "c.tsv", "\t")) < 1e-9)
ok("gzip", { f <- file.path(dir, "d.csv.gz"); con <- gzfile(f, "w"); write.csv(base, con, row.names = FALSE); close(con); same(f) < 1e-9 })
ok("Windows line ends and byte-order mark", { f <- file.path(dir, "e.csv"); con <- file(f, "wb"); writeBin(c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw(paste0(paste(c("gene,count", paste(base$gene, base$count, sep = ",")), collapse = "\r\n"), "\r\n"))), con); close(con); same(f) < 1e-9 })
ok("two samples, second one read correctly", { f <- put(data.frame(gene = ref$name, A = tc$counts[, 5], B = v), "f.csv"); same(f, "B") < 1e-9 })
gdc <- data.frame(gene_id = paste0(ens, ".3"), gene_name = ref$name, gene_type = "protein_coding", unstranded = v, stranded_first = v %/% 2, stranded_second = v %/% 2, tpm_unstranded = 1.5, fpkm_unstranded = 0.5)
ok("GDC file", { f <- file.path(dir, "g.tsv"); writeLines(c("# gene-model: GENCODE v36", paste(names(gdc), collapse = "\t"), "N_unmapped\t\t\t100\t100\t100\t\t", do.call(paste, c(gdc, sep = "\t"))), f); same(f) < 1e-9 })
fc <- data.frame(Geneid = ens, Chr = "chr1;chr1;chr1;chr1;chr1;chr1;chr1;chr1", Start = "1;2", End = "3;4", Strand = "+;+", Length = 1200, sample.bam = v)
ok("featureCounts file", { f <- file.path(dir, "h.txt"); writeLines(c("# Program:featureCounts v2", paste(names(fc), collapse = "\t"), do.call(paste, c(fc, sep = "\t"))), f); same(f) < 1e-9 })
star <- rbind(data.frame(a = c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"), b = 1e6, c = 1e6, d = 1e6), data.frame(a = ens, b = v, c = v %/% 2, d = v %/% 2))
ok("STAR file", { f <- put(star, "i.tab", "\t", header = FALSE); ncol(read_counts(f, ref)) == 1 && same(f) < 1e-9 })
ok("5% of genes missing still gives the same answer", { set.seed(1); f <- put(base[-sample(nrow(base), 998), ], "j.csv"); names(predict_upload(read_counts(f, ref)[, 1])$subtype$p)[1] == names(truth)[1] })

# 3. Files that must be refused, each with its own message
refused <- function(what, f, words) { msg <- tryCatch({ m <- read_counts(f, ref); predict_upload(m[, 1]); "ACCEPTED" }, error = function(e) if (is.null(conditionCall(e))) conditionMessage(e) else paste("CRASH", conditionMessage(e))); if (!grepl(words, msg)) cat("   got:", msg, "\n"); ok(paste("refused:", what), grepl(words, msg)) }
raw_file <- function(name, bytes) { f <- file.path(dir, name); writeBin(bytes, f); f }
tpm <- v / sum(v) * 1e6
refused("empty file", raw_file("k1", raw(0)), "empty")
refused("Excel file", raw_file("k2.xlsx", c(charToRaw("PK"), as.raw(3:60))), "Excel")
refused("picture", raw_file("k3.png", as.raw(c(0x89, 0x50, 0x4E, 0x47, 0, 0, 0, 13, 1:50))), "not a text file")
refused("plain prose", raw_file("k4.txt", charToRaw("hello there\nthis is my report\nthanks")), "columns")
refused("header only", raw_file("k5.csv", charToRaw("gene,count\n")), "no table")
refused("unknown genes", put(data.frame(g = paste0("X", 1:20000), n = 1:20000), "k6.csv"), "recognize")
refused("mouse gene names", put(transform(base, gene = paste0(substr(gene, 1, 1), tolower(substring(gene, 2)))), "k7.csv"), "recognize")
refused("only the genes the model reads", put(base[base$gene %in% unlist(lapply(D$models, `[[`, "genes")), ], "k8.csv"), "recognize|full table")
refused("half of the genes", put(base[1:10000, ], "k9.csv"), "full table")
refused("TPM", put(data.frame(g = ref$name, n = tpm), "l1.csv"), "normalized")
refused("log values", put(data.frame(g = ref$name, n = log2(tpm + 1)), "l2.csv"), "normalized")
refused("z-scores", put(data.frame(g = ref$name, n = as.numeric(scale(tpm))), "l3.csv"), "below zero")
refused("missing values", put(transform(base, count = replace(count, 7, NA)), "l4.csv"), "missing or are not")
refused("too few reads", put(transform(base, count = count %/% 1000), "l5.csv"), "1 million")
refused("all zeros", put(transform(base, count = 0), "l6.csv"), "1 million")
refused("uneven rows", raw_file("l7.csv", charToRaw(paste(c("gene,count", "TP53,5", "EGFR,5,6,7"), collapse = "\n"))), "same number")
refused("no count column", put(data.frame(a = ref$name, b = "x"), "l8.csv"), "no column")
refused("tiny file that unpacks to 100 MB", { f <- file.path(dir, "l9.gz"); con <- gzfile(f, "wb"); for (i in 1:10) writeBin(raw(1e7), con); close(con); f }, "too large")
unlink(dir, recursive = TRUE)
cat(n_ok, "checks passed\n")
