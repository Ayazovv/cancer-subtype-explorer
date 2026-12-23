# Cancer Subtype Explorer

**Can you tell a cancer by its genes?** This app takes a tissue sample from a
patient the model has never seen, reads its gene activity, and predicts:

1. whether it is healthy or cancer, and from breast or lung
2. which molecular subtype the cancer is

You can guess first, then reveal the real diagnosis, and see which genes decided it.

**[Try the live app](https://01a2a30b-31d4-41ae-d77d-e8c6a856797b.share.connect.posit.cloud/)** (it may take a few seconds to wake up)

[![The app showing a sample's gene barcode and predictions](docs/screenshot.png)](https://01a2a30b-31d4-41ae-d77d-e8c6a856797b.share.connect.posit.cloud/)

## Results

| Question | Tested on | Correct | Balanced* |
|---|---|---|---|
| Healthy or cancer, breast or lung? | 535 held-out TCGA samples | 99.6% | 98.6% |
| The same question, in other studies? | 20 CPTAC samples | 20 of 20 | |
| Which breast cancer subtype? | 325 held-out TCGA patients | 87% | 76% |
| Which lung cancer subtype? | 69 held-out TCGA patients | 88% | 87% |
| **Which breast cancer subtype, in another study?** | **1,756 METABRIC patients** | **72%** | **61%** |

\* The average over subtypes, so rare ones count as much as common ones.

METABRIC used a different technology (microarray, not RNA sequencing), and the
model was applied without retraining. Always answering "Luminal A" would score
40% there. The predicted subtypes also separate METABRIC patients by survival
(log-rank p ≈ 1e-11).

## Try your own file

The second tab takes raw RNA sequencing counts for a breast or lung sample (CSV or
tab-separated text, including gene count files from GDC, featureCounts and STAR).
An example file is included.

- **Checked first:** normalized values, incomplete tables, other species and
  non-text files are refused with a message that says what to upload instead.
- **Warned when unfamiliar:** the app measures how much of a sample the training
  tissues cannot explain. To test this, I hid one organ completely and checked
  whether its samples were flagged: 83% of lung and 87% of breast samples were.
  Fewer than 1% of familiar held-out samples were flagged by mistake.
- **Tried on other studies:** I ran 30 public samples through the upload code, chosen
  by a fixed rule before seeing any result. All 20 breast and lung samples from CPTAC
  were identified correctly, with no warnings. All 10 samples of colon, prostate,
  liver and kidney cancer were flagged. The test is small, and the colon samples
  passed the limit only narrowly, so expect some misses.
- **Not kept:** the file is read once and then deleted.

`R/05_test_upload.R` writes held-out patients to files, reads them back and checks
that the answers are identical, then tries 18 kinds of broken file.

## What I found when I checked my own results

An early version ran without errors and gave believable numbers. Two mistakes
were hiding in it:

- **Wrong labels.** The public subtype table has one row per *sample*, not per
  patient. 28 of 68 "normal-like" tumors had received the label of the healthy
  tissue next to the tumor.
- **Wrong patients.** Predictions were joined to patients by the wrong row
  number, so a survival chart was drawn from the wrong people.

## How it works

- **Data:** 1,770 samples from TCGA (breast and lung adenocarcinoma, plus healthy
  tissue taken near the tumors).
- **Split:** 30% of patients are held out. A patient's tumor and healthy sample
  always stay on the same side.
- **No leakage:** genes are chosen and scaled using training patients only.
- **Model:** elastic-net logistic regression. It scored slightly higher than a
  random forest on all three questions, using 114 to 250 genes instead of 1,000,
  and its answers can be explained gene by gene.

## Limits

- This is a research demo, **not a medical tool**.
- Telling breast from lung is easy, because the organs differ so much. The
  subtype is the hard part.
- It knows two cancers. Shown any other, it still answers breast or lung. The
  warning on uploaded files catches many of these, not all.
- Normal-like tumors are mostly missed (12% found in METABRIC); there were only
  28 to learn from.
- The lung subtypes and healthy breast tissue have not been tested in a second study.
- Healthy lung from CPTAC was recognized with less confidence (49% to 84%).
- All RNA sequencing files tested so far were processed by the same pipeline (GDC).
  Files processed another way may do worse.
- In METABRIC each gene was rescaled across the whole group, so that test does
  not show the model works on one new patient at a time.

## Run it

The app needs only R and the `shiny` package. Its data (0.5 MB) is included.

```r
shiny::runApp("app")
```

To rebuild everything from the raw data, set `BRCA_DIR` and `LUAD_DIR` to the
folders holding the TCGA downloads (and METABRIC in `BRCA_DIR`), then run the
scripts in `R/` in order, from this folder. They also need `SummarizedExperiment`,
`dplyr`, `readr`, `glmnet`, `ranger` and `survival`. `06_download_external.py` needs
only Python 3 and downloads 127 MB.

## Data sources

- TCGA-BRCA and TCGA-LUAD, NCI Genomic Data Commons
- Outside samples: CPTAC-2, CPTAC-3, TCGA-COAD, PRAD, LIHC and KIRC, same source
- METABRIC: Curtis et al., 2012, through [Zenodo record 18272235](https://zenodo.org/records/18272235)
