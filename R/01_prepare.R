# Builds one sample table and one expression matrix from the TCGA data that the
# two earlier pipelines downloaded, and splits patients into training and test.
suppressPackageStartupMessages({library(SummarizedExperiment); library(dplyr)})

BRCA_DIR <- Sys.getenv("BRCA_DIR", "../brca")
LUAD_DIR <- Sys.getenv("LUAD_DIR", "../genel")

load_cohort <- function(expr_file, clinical_file, organ, subtype_col) {
  se <- readRDS(expr_file)
  id <- colnames(se)
  samples <- tibble(
    sample_id = id,
    patient_id = substr(id, 1, 12),
    organ = organ,
    code = substr(id, 14, 15),
    ffpe = se$preservation_method %in% "FFPE",
    subtype = as.character(se[[subtype_col]])
  ) %>%
    filter(code %in% c("01", "11")) %>%
    # one tumor and one normal sample per patient: non-FFPE, first vial, latest plate
    arrange(ffpe, substr(sample_id, 14, 16), desc(substr(sample_id, 22, 25)), sample_id) %>%
    distinct(patient_id, code, .keep_all = TRUE) %>%
    mutate(
      tissue = ifelse(code == "11", paste("Normal", tolower(organ)), paste(organ, "cancer")),
      subtype = ifelse(code == "01", subtype, NA)
    )
  clinical <- as_tibble(readRDS(clinical_file)) %>%
    transmute(
      patient_id = submitter_id, sex = sex_at_birth, age = age_at_index,
      stage = ajcc_pathologic_stage,
      time = ifelse(vital_status == "Dead", days_to_death, days_to_last_follow_up),
      event = as.integer(vital_status == "Dead")
    )
  samples <- left_join(samples, clinical, by = "patient_id")
  # The PAM50 classes were developed in women; male breast cancer is excluded
  if (organ == "Breast") samples <- filter(samples, sex %in% "female")
  coding <- rowData(se)$gene_type == "protein_coding"
  counts <- assay(se, "unstranded")[coding, samples$sample_id]
  rownames(counts) <- make.unique(rowData(se)$gene_name[coding])
  list(samples = samples, counts = counts,
       genes = tibble(name = rownames(counts), ensembl = sub("\\.[0-9]+", "", rowData(se)$gene_id[coding])))
}

breast <- load_cohort(file.path(BRCA_DIR, "brca_expression_raw.rds"),
                      file.path(BRCA_DIR, "brca_clinical.rds"), "Breast", "paper_BRCA_Subtype_PAM50")
lung   <- load_cohort(file.path(LUAD_DIR, "expression_raw.rds"),
                      file.path(LUAD_DIR, "clinical_raw.rds"), "Lung", "paper_expression_subtype")
stopifnot(identical(rownames(breast$counts), rownames(lung$counts)))

samples <- bind_rows(breast$samples, lung$samples) %>%
  mutate(subtype = recode(subtype, Normal = "Normal-like", LumA = "Luminal A", LumB = "Luminal B",
                          Basal = "Basal-like", Her2 = "HER2-enriched",
                          "prox.-inflam" = "Proximal-inflammatory",
                          "prox.-prolif." = "Proximal-proliferative",
                          TRU = "Terminal respiratory unit"))
counts <- cbind(breast$counts, lung$counts)

# log2 counts per million: needs only the sample itself, so a new sample can be
# processed exactly like the training samples
logcpm <- log2(t(t(counts) / colSums(counts)) * 1e6 + 1)

# Split by PATIENT (30% test), stratified by organ and subtype, so a patient's
# tumor and normal samples never end up on different sides
set.seed(42)
patients <- samples %>%
  group_by(patient_id) %>%
  summarise(stratum = paste(organ[1], coalesce(na.omit(subtype)[1], "none"))) %>%
  group_by(stratum) %>%
  mutate(split = ifelse(row_number(runif(n())) <= round(0.3 * n()), "test", "train")) %>%
  ungroup()
samples <- left_join(samples, select(patients, patient_id, split), by = "patient_id")
stopifnot(!anyNA(samples$split), all(samples$sample_id == colnames(logcpm)))

saveRDS(list(samples = samples, logcpm = logcpm), "cache/tcga.rds")
# Raw counts of held-out samples (for the example file and the upload tests), and the
# protein-coding gene list that uploaded files are matched to
saveRDS(list(genes = breast$genes, counts = counts[, samples$split == "test"]), "cache/test_counts.rds")
print(count(samples, tissue, split)); print(count(filter(samples, !is.na(subtype)), organ, subtype, split), n = 30)

# Genes measured in METABRIC (used in 02_train.R so the breast model can be tested there)
metabric_file <- file.path(BRCA_DIR, "METABRIC.tsv.gz")
if (unname(tools::md5sum(metabric_file)) != "2791bc21c0e4d7a284dc659cb1471529")
  message("METABRIC.tsv.gz differs from the Zenodo original (incomplete download?); using its intact rows.")
mb <- suppressWarnings(readr::read_tsv(metabric_file, show_col_types = FALSE))
if (is.na(mb[[ncol(mb)]][nrow(mb)])) mb <- mb[-nrow(mb), ]   # row cut off mid-way
writeLines(sort(unique(na.omit(mb$HGNC_Symbol))), "cache/metabric_genes.txt")
