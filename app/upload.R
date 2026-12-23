# Reads a visitor's gene count file and prepares it exactly like the training data.
# Every problem the visitor can fix is reported with stop(), in plain words.
MAX_UNPACKED <- 80e6      # bytes, so a small compressed file cannot fill the memory
MIN_GENES    <- 0.90      # share of the protein-coding genes, and of each model's genes, that must be present
MIN_COUNTS   <- 1e6       # fewer counted reads than this is too little to judge

fail <- function(...) stop(paste0(...), call. = FALSE)

read_table_file <- function(path) {
  con <- gzfile(path, "rb"); on.exit(close(con))      # also reads files that are not compressed
  bytes <- readBin(con, "raw", MAX_UNPACKED + 1)
  if (length(bytes) > MAX_UNPACKED) fail("This file is too large. Upload one sample, or a table with fewer samples.")
  if (length(bytes) < 10) fail("This file is empty.")
  if (identical(bytes[1:2], charToRaw("PK"))) fail("This looks like an Excel or zip file. Save the table as CSV and upload that.")
  if (any(bytes == as.raw(0))) fail("This is not a text file. Save the table as CSV or tab-separated text.")
  lines <- strsplit(iconv(rawToChar(bytes), "UTF-8", "UTF-8", sub = ""), "\r\n|\n|\r")[[1]]
  lines[1] <- sub("^\ufeff", "", lines[1])
  lines <- lines[nzchar(trimws(lines)) & !startsWith(lines, "#")]
  if (length(lines) < 2) fail("This file has no table in it.")
  if (length(lines) > 200000) fail("This file has too many rows. It should have one row per gene.")
  seps <- c("\t", ",", ";")
  n <- vapply(seps, function(s) lengths(regmatches(lines[2], gregexpr(s, lines[2], fixed = TRUE))), 1L)
  if (max(n) == 0) fail("I could not find columns in this file. Separate gene names and counts with a comma or a tab.")
  sep <- seps[which(n > 0)[1]]      # tab first: featureCounts puts many semicolons inside a cell
  if (n[seps == sep] > 2000) fail("This table has too many columns. Upload up to 50 samples at a time.")
  first <- gsub('^"|"$', "", strsplit(lines[1], sep, fixed = TRUE)[[1]])
  header <- anyNA(suppressWarnings(as.numeric(first[-1]))) || length(first) < 2
  tab <- tryCatch(
    read.table(text = lines, sep = sep, header = header, quote = "\"", comment.char = "", check.names = FALSE,
               stringsAsFactors = FALSE, fill = FALSE, row.names = NULL, colClasses = "character"),
    error = function(e) fail("The rows of this file do not all have the same number of columns."))
  if (!header) names(tab) <- c("gene", if (ncol(tab) > 2) paste("Column", 2:ncol(tab)) else "Sample")
  tab
}

# Returns a matrix of raw counts: genes in the file (rows) x samples (columns)
read_counts <- function(path, ref) {
  tab <- read_table_file(path)
  plain <- function(v) sub("\\.[0-9]+(_PAR_Y)?$", "\\1", trimws(v))      # ENSG00000141510.18 -> ENSG00000141510
  # The gene column is the one that recognizes the most genes, by Ensembl ID or by name
  text <- which(vapply(tab, function(v) mean(is.na(suppressWarnings(as.numeric(v)))) > 0.5, TRUE))
  hits <- vapply(text, function(i) c(sum(ref$ensembl %in% c(tab[[i]], plain(tab[[i]]))), sum(ref$name %in% trimws(tab[[i]]))), c(1, 1))
  if (!length(text) || max(hits) < 0.05 * nrow(ref))
    fail("I could not recognize the genes. Use one row per gene, with human gene names (TP53) or Ensembl IDs (ENSG00000141510).")
  at <- which(hits == max(hits), arr.ind = TRUE)[1, ]
  id <- trimws(tab[[text[at[2]]]])
  row <- if (at[1] == 1) { r <- match(id, ref$ensembl); ifelse(is.na(r), match(plain(id), ref$ensembl), r) } else match(id, ref$name)

  # GDC and featureCounts files carry extra columns that are not samples
  if ("unstranded" %in% names(tab)) samples <- which(names(tab) == "unstranded")
  else if ("N_unmapped" %in% id) samples <- 2L       # STAR: column 2 is the count, 3 and 4 repeat it by strand
  else samples <- setdiff(which(!tolower(names(tab)) %in% c("chr", "start", "end", "strand", "length", "gene_length", "entrezid", "entrez_id")), text)
  keep <- !is.na(row)
  if (!length(samples)) fail("I found the genes but no column of counts. Each sample needs a column with one number per gene.")
  if (length(samples) > 50) fail("This table has more than 50 samples. Upload up to 50 at a time.")
  m <- suppressWarnings(vapply(samples, function(i) as.numeric(tab[[i]][keep]), numeric(sum(keep))))
  if (any(!is.finite(m))) fail("Some counts are missing or are not numbers.")
  names(samples) <- names(tab)[samples]
  if (any(m < 0)) fail("Some values are below zero, so these are not raw counts. Upload the counts from before any log or normalization step.")
  m <- rowsum(m, row[keep])                                  # a gene listed twice is added up
  share <- nrow(m) / nrow(ref)
  if (share < MIN_GENES) fail(sprintf(
    "Only %.0f%% of the human protein-coding genes are in this file, and I need at least %.0f%%. Upload the full table, including genes with zero counts.",
    floor(100 * share), 100 * MIN_GENES))
  whole <- colMeans(abs(m - round(m)) < 1e-6) > 0.999
  total <- colSums(m)
  # TPM, FPKM and log values add up to about a million or less and are not whole numbers
  if (any(!whole & total < 1.2e6)) fail("These look like normalized values (TPM, FPKM or log). Upload the raw read counts instead.")
  if (any(total < MIN_COUNTS)) fail("This sample has fewer than 1 million counted reads, which is too few to judge.")
  dimnames(m) <- list(ref$name[as.integer(rownames(m))], make.unique(names(samples)))
  m
}

# log2 counts per million, as in R/01_prepare.R
to_logcpm <- function(counts) log2(counts / sum(counts) * 1e6 + 1)

# Genes the file lacks are set to the training average, so they push the answer nowhere
fill_missing <- function(x, models, fam) {
  for (m in models) if (mean(m$genes %in% names(x)) < MIN_GENES) fail("Too many of the genes the model reads are missing from this file.")
  center <- c(unlist(unname(lapply(models, `[[`, "center"))), fam$center)
  need <- setdiff(names(center), names(x))
  c(x, center[need])
}

# How much of the sample the training tissues cannot explain. High = unfamiliar.
unfamiliar <- function(x, fam) {
  z <- x[names(fam$center)] - fam$center
  sqrt(mean((z - fam$axes %*% crossprod(fam$axes, z))^2))
}
