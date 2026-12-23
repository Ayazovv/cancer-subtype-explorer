# Cancer Subtype Explorer
# Everything shown comes from data/app_data.rds; predictions are computed live.
library(shiny)

source("upload.R", local = TRUE)   # reads and checks a visitor's own file
D <- readRDS("data/app_data.rds")
EXT <- read.csv("data/external.csv")   # samples from other studies, from R/07_test_external.R
options(shiny.maxRequestSize = 30 * 1024^2)
UNSURE_BELOW <- 0.6

ACCENT <- "#B0225F"; COOL <- "#3B5BA9"; INK <- "#2B2140"; SOFT <- "#625A73"; GREY <- "#C6C0D0"; PANEL <- "#FFFFFF"

ABOUT <- c(
  "Luminal A" = "The most common breast cancer subtype. It is driven by hormones, usually grows slowly and has the best outlook.",
  "Luminal B" = "Hormone-driven like luminal A, but it grows faster.",
  "HER2-enriched" = "Marked by high activity of the HER2 growth gene, which several modern drugs target.",
  "Basal-like" = "Usually lacks hormone receptors and HER2, so fewer targeted treatments apply.",
  "Normal-like" = "Its gene activity resembles healthy breast tissue. The least well-defined subtype.",
  "Terminal respiratory unit" = "Resembles the cells of the lung's small air sacs. Often linked to EGFR mutations.",
  "Proximal-inflammatory" = "Shows strong immune activity. Often linked to loss of the TP53 and NF1 genes.",
  "Proximal-proliferative" = "Dominated by growth signals. Often linked to KRAS and STK11 mutations."
)

# ---- Model ----
run_model <- function(m, x) {   # x = log2 counts per million, named by gene
  z <- (x[m$genes] - m$center) / m$scale
  eta <- m$coef[1, ] + drop(z %*% m$coef[-1, ])
  p <- exp(eta - max(eta)); p <- p / sum(p)
  best <- names(which.max(p))
  # How much each gene pushes toward the predicted class, relative to the other classes
  push <- z * (m$coef[-1, best] - rowMeans(m$coef[-1, ]))
  list(p = sort(p, decreasing = TRUE), best = best, z = z, push = sort(push, decreasing = TRUE))
}
predict_expr <- function(x, id = "") {
  tissue <- run_model(D$models$tissue, x)
  organ <- switch(tissue$best, "Breast cancer" = "breast", "Lung cancer" = "lung", NA)
  list(id = id, tissue = tissue, organ = organ, subtype = if (!is.na(organ)) run_model(D$models[[organ]], x))
}
predict_sample <- function(id) predict_expr(D$expr[, id], id)
predict_upload <- function(counts) {
  x <- fill_missing(to_logcpm(counts), D$models, D$familiar)
  r <- predict_expr(x)
  r$strange <- unfamiliar(x, D$familiar) > D$familiar$limit
  r
}
is_wrong <- function(id) {
  r <- predict_sample(id); s <- D$samples[D$samples$sample_id == id, ]
  r$tissue$best != s$tissue || (!is.na(s$subtype) && !identical(r$subtype$best, s$subtype))
}
WRONG <- vapply(D$samples$sample_id, is_wrong, logical(1))
POOLS <- list(
  any = D$samples$sample_id,
  breast = D$samples$sample_id[D$samples$tissue == "Breast cancer"],
  lung = D$samples$sample_id[D$samples$tissue == "Lung cancer"],
  normal = D$samples$sample_id[grepl("^Normal", D$samples$tissue)],
  wrong = D$samples$sample_id[WRONG]
)

pct <- function(p) if (p > 0.995) ">99%" else if (p < 0.005) "<1%" else paste0(round(100 * p), "%")

# ---- Figures (plain SVG, with a tooltip on every mark) ----
mix <- function(value, limit = 2.5) {   # low = blue, average = grey, high = pink
  v <- max(-1, min(1, value / limit))
  ramp <- colorRamp(if (v < 0) c("#E4E0EA", COOL) else c("#E4E0EA", ACCENT))
  rgb(ramp(abs(v)), maxColorValue = 255)
}

barcode <- function(z) {
  z <- z[order(names(z))]; n <- length(z); w <- 1000 / n
  tags$svg(viewBox = "0 0 1000 120", preserveAspectRatio = "none", class = "barcode", role = "img",
    `aria-label` = paste("Activity of", n, "genes in this sample"),
    lapply(seq_len(n), function(i) tags$rect(
      x = round((i - 1) * w, 2), y = 0, width = round(w * 0.86, 2), height = 120, fill = mix(z[i]),
      tags$title(sprintf("%s: %s", names(z)[i], if (z[i] > 0.5) "more active than average" else if (z[i] < -0.5) "less active than average" else "about average")))))
}

prob_bars <- function(p, unsure) {
  div(class = "bars", lapply(seq_along(p), function(i) div(class = paste("bar-row", if (i == 1) "top"),
    span(class = "bar-name", names(p)[i]),
    span(class = "bar-track", span(class = "bar-fill", style = sprintf("width:%.1f%%", max(0.6, 100 * p[i])))),
    span(class = "bar-value", pct(p[i])))),
    if (unsure) p(class = "unsure", "The model is not sure about this one: no answer reaches 60%."))
}

map_plot <- function(map, r, best) {
  # The model's own z-scores place the sample, so uploaded samples work too
  z <- (if (is.null(r$subtype)) r$tissue else r$subtype)$z
  me <- drop((z[names(map$center)] - map$center) %*% map$axes); me <- list(x = me[[1]], y = me[[2]])
  map <- map$points; xr <- range(map$x, me$x); yr <- range(map$y, me$y)
  W <- 520; H <- 400; pad <- 26
  sx <- function(v) pad + (v - xr[1]) / diff(xr) * (W - 2 * pad)
  sy <- function(v) H - pad - (v - yr[1]) / diff(yr) * (H - 2 * pad)
  map$on <- map$class == best
  map <- map[order(map$on), ]
  centers <- aggregate(cbind(x, y) ~ class, map, median)
  # Spread label heights so that they never sit on top of each other
  centers$ly <- sy(centers$y); centers <- centers[order(centers$ly), ]
  for (i in seq_len(nrow(centers))[-1]) centers$ly[i] <- max(centers$ly[i], centers$ly[i - 1] + 22)
  tags$svg(viewBox = paste(0, 0, W, H), role = "img", `aria-label` = paste("Map of samples;", best, "highlighted"),
    lapply(seq_len(nrow(map)), function(i) tags$circle(
      cx = round(sx(map$x[i]), 1), cy = round(sy(map$y[i]), 1), r = 4,
      fill = if (map$on[i]) ACCENT else GREY, `fill-opacity` = if (map$on[i]) 0.55 else 0.6, tags$title(map$class[i]))),
    lapply(seq_len(nrow(centers)), function(i) tags$text(
      x = round(min(max(sx(centers$x[i]), 90), W - 90)), y = round(centers$ly[i]), class = "map-label", centers$class[i])),
    tagList(
      tags$circle(cx = sx(me$x), cy = sy(me$y), r = 13, fill = "none", stroke = PANEL, `stroke-width` = 7),
      tags$circle(cx = sx(me$x), cy = sy(me$y), r = 13, fill = "none", stroke = INK, `stroke-width` = 3, tags$title("This sample")),
      tags$circle(cx = sx(me$x), cy = sy(me$y), r = 5, fill = INK)))
}

gene_plot <- function(run, n = 8) {
  g <- head(run$push[run$push > 0], n)
  div(class = "genes", lapply(names(g), function(k) div(class = "gene-row",
    span(class = "gene-name", k),
    span(class = "bar-track", span(class = "bar-fill", style = sprintf("width:%.0f%%;background:%s", 100 * g[k] / g[1], if (run$z[k] > 0) ACCENT else COOL))),
    span(class = "gene-dir", if (run$z[k] > 0) "more active" else "less active"))))
}

survival_plot <- function(sv, best, max_years) {
  W <- 760; H <- 330; L <- 48; R <- 232; TOP <- 14; B <- 44
  sx <- function(v) L + v / max_years * (W - L - R); sy <- function(v) TOP + (1 - v) * (H - TOP - B)
  classes <- unique(sv$steps$pred); classes <- c(setdiff(classes, best), intersect(classes, best))
  ends <- do.call(rbind, lapply(classes, function(k) {
    d <- sv$steps[sv$steps$pred == k & sv$steps$time <= max_years, ]
    data.frame(k = k, t = max(d$time), s = d$surv[which.max(d$time)])
  }))
  ends$ly <- sy(ends$s); ends <- ends[order(ends$ly), ]
  for (i in seq_len(nrow(ends))[-1]) ends$ly[i] <- max(ends$ly[i], ends$ly[i - 1] + 20)
  over <- max(0, max(ends$ly) - (H - B)); ends$ly <- ends$ly - over
  tags$svg(viewBox = paste(0, 0, W, H), role = "img", `aria-label` = "Survival curves by predicted subtype",
    lapply(c(0, .25, .5, .75, 1), function(v) tagList(
      tags$line(x1 = L, x2 = W - R, y1 = sy(v), y2 = sy(v), stroke = "#ECE8F1"),
      tags$text(x = L - 8, y = sy(v) + 5, class = "axis end", paste0(100 * v, "%")))),
    lapply(pretty(c(0, max_years), 5), function(v) if (v <= max_years) tags$text(x = sx(v), y = H - B + 20, class = "axis mid", v)),
    tags$text(x = sx(max_years / 2), y = H - 4, class = "axis mid", "Years since diagnosis"),
    lapply(classes, function(k) {
      d <- sv$steps[sv$steps$pred == k & sv$steps$time <= max_years, ]
      path <- paste0("M", sx(0), ",", sy(1), paste0("H", round(sx(d$time), 1), "V", round(sy(d$surv), 1), collapse = ""))
      five <- tail(c(1, d$surv[d$time <= 5]), 1)
      tip <- tags$title(sprintf("%s: %d patients, %d%% alive after 5 years", k, sv$n$n[sv$n$pred == k], round(100 * five)))
      tagList(tags$path(d = path, fill = "none", stroke = if (k == best) ACCENT else "#A9A1B6", `stroke-width` = if (k == best) 3.5 else 2),
              tags$path(d = path, fill = "none", stroke = "transparent", `stroke-width` = 14, `pointer-events` = "stroke", tip))
    }),
    lapply(seq_len(nrow(ends)), function(i) tagList(
      tags$line(x1 = sx(ends$t[i]) + 2, y1 = sy(ends$s[i]), x2 = W - R + 12, y2 = ends$ly[i], stroke = "#DAD5E2"),
      tags$text(x = W - R + 16, y = ends$ly[i] + 5, class = paste("km-label", if (ends$k[i] == best) "on"),
                sprintf("%s (%d)", ends$k[i], sv$n$n[sv$n$pred == ends$k[i]])))))
}

confusion <- function(tab) {
  tab <- tab[intersect(colnames(tab), rownames(tab)), ]
  share <- t(t(tab) / colSums(tab))
  div(class = "scroll", tags$table(class = "confusion",
    tags$thead(tags$tr(tags$th("Model said"), lapply(colnames(tab), function(k) tags$th(scope = "col", k)))),
    tags$tbody(lapply(rownames(tab), function(r) tags$tr(tags$th(scope = "row", r), lapply(colnames(tab), function(k) {
      v <- share[r, k]
      tags$td(style = sprintf("background:rgba(176,34,95,%.2f);color:%s", 0.85 * v, if (v > 0.6) "#fff" else INK), tab[r, k])
    }))))))
}

# Everything shown for one sample; `verdict` goes between the answer and its explanation
result_view <- function(r, verdict) {
  cancer <- !is.na(r$organ); final <- if (cancer) r$subtype else r$tissue
  unsure <- function(x) x$p[1] < UNSURE_BELOW
  map <- if (cancer) D$maps[[r$organ]] else D$maps$tissue
  tagList(
    tags$section(class = "strip",
      h2("The sample"), barcode(final$z),
      p(class = "key-line", span(class = "key", span(class = "chip", style = paste0("background:", COOL)), "less active than average"),
        span(class = "key", span(class = "chip", style = "background:#E4E0EA"), "average"),
        span(class = "key", span(class = "chip", style = paste0("background:", ACCENT)), "more active"),
        span(class = "count", paste(length(final$z), "genes the model reads")))),
    div(class = "steps",
      tags$section(h2("1. What tissue is it?"), prob_bars(r$tissue$p, unsure(r$tissue))),
      tags$section(h2("2. Which subtype?"),
        if (cancer) tagList(prob_bars(r$subtype$p, unsure(r$subtype)), p(class = "about", tags$b(r$subtype$best), ABOUT[[r$subtype$best]]))
        else p("The model sees healthy tissue, so there is no subtype to name."))),
    verdict,
    div(class = "steps why",
      tags$section(h2("Where it sits among other patients"),
        p("Each dot is a patient. Samples with similar gene activity sit close together. The ring is this sample; pink dots truly are ", tags$b(final$best, .noWS = "after"), "."),
        map_plot(map, r, final$best)),
      tags$section(h2("The genes that decided it"),
        p("These pushed the answer most strongly toward ", tags$b(final$best, .noWS = "after"), "."), gene_plot(final))),
    if (cancer && !isTRUE(r$strange)) tags$section(class = "survival", h2("What the predicted subtype means for survival"),
      p(if (r$organ == "breast") "Share of METABRIC patients still alive, grouped by the subtype this model predicted for them. These patients come from a different study than the training data."
        else sprintf("Share of held-out lung cancer patients still alive, grouped by predicted subtype. The groups are small and the evidence is borderline (p = %.3f), so read this as a hint, not a finding.", D$survival$lung$p)),
      div(class = "scroll", survival_plot(D$survival[[r$organ]], r$subtype$best, if (r$organ == "breast") 20 else 5))))
  }

R <- D$results
ui <- fluidPage(
  title = "Cancer Subtype Explorer", lang = "en",
  tags$head(
    tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
    tags$link(rel = "stylesheet", href = "https://fonts.googleapis.com/css2?family=Bricolage+Grotesque:opsz,wght@12..96,500;12..96,700&family=Atkinson+Hyperlegible:wght@400;700&display=swap"),
    tags$link(rel = "stylesheet", href = "style.css")
  ),
  tags$main(
    tags$header(
      h1("Can you tell a cancer by its genes?"),
      p(class = "lead", "Pick a tissue sample from a real patient the model has never seen. It reads the sample's gene activity, names the tissue, then names the cancer's subtype."),
      p(class = "notice", "A research demo built on public data. It is not a medical tool.")
    ),
    tabsetPanel(id = "tab", tabPanel("Test the model",
    div(class = "controls",
      selectInput("pool", "Choose from", c("Any sample" = "any", "Breast cancer" = "breast", "Lung cancer" = "lung",
        "Healthy tissue" = "normal", "Samples the model gets wrong" = "wrong"), selectize = FALSE, width = "290px"),
      actionButton("another", "Pick another sample")),
    uiOutput("sample")),
    tabPanel("Try your own file",
      div(class = "upload",
        div(p("Upload the ", tags$b("raw RNA sequencing counts"), " of a human breast or lung tissue sample: one row per gene, one column per sample, as CSV or tab-separated text. Gene count files from GDC, featureCounts and STAR work as they are."),
          p("Hospital reports, scans and home DNA tests such as 23andMe will not work, because they do not measure gene activity."),
          p(tags$b("Privacy."), " Remove names and patient IDs first. Your file is sent to the server running this app, read once and then deleted.")),
        div(fileInput("file", "Your file (up to 30 MB)", accept = c(".csv", ".tsv", ".txt", ".gz", ".counts"), buttonLabel = "Choose a file", placeholder = "Nothing chosen", width = "100%"),
          p(class = "or", actionButton("example", "Use the example file"),
            tags$a(href = "example_sample.csv", download = "example_sample.csv", "Download the example")))),
      uiOutput("choose"), uiOutput("own"))),
    tags$section(class = "evidence",
      h2("Does it work outside the lab it was trained in?"),
      p(sprintf("The models learned from %s samples in The Cancer Genome Atlas. On held-out patients from the same study they do well. The harder test is METABRIC: %s breast cancer patients from a different study, measured with a different technology. The model was applied there without retraining.",
                format(R$n_train, big.mark = ","), format(R$metabric$n, big.mark = ","))),
      tags$table(class = "scores",
        tags$thead(tags$tr(tags$th("Question"), tags$th("Tested on"), tags$th("Correct"))),
        tags$tbody(
          tags$tr(tags$td("Healthy or cancer, breast or lung?"), tags$td(sprintf("%d held-out samples", R$tcga$tissue$n)), tags$td(sprintf("%.1f%%", 100 * R$tcga$tissue$accuracy))),
          tags$tr(tags$td("The same question, in other studies?"), tags$td(sprintf("%d CPTAC samples", sum(EXT$known))), tags$td(sprintf("%d of %d", sum(EXT$right[EXT$known]), sum(EXT$known)))),
          tags$tr(tags$td("Which breast cancer subtype?"), tags$td(sprintf("%d held-out patients", R$tcga$breast$n)), tags$td(sprintf("%.0f%%", 100 * R$tcga$breast$accuracy))),
          tags$tr(tags$td("Which lung cancer subtype?"), tags$td(sprintf("%d held-out patients", R$tcga$lung$n)), tags$td(sprintf("%.0f%%", 100 * R$tcga$lung$accuracy))),
          tags$tr(class = "key", tags$td("Which breast cancer subtype, in another study?"), tags$td(sprintf("%s METABRIC patients", format(R$metabric$n, big.mark = ","))), tags$td(sprintf("%.0f%%", 100 * R$metabric$accuracy))))),
      p(sprintf("For comparison, always answering \"Luminal A\" would score %.0f%% in METABRIC.", 100 * R$metabric$baseline)),
      h3("Where it goes wrong in METABRIC"),
      p("Each column is a true subtype and each row is the model's answer. Many luminal B tumors are called luminal A, and normal-like tumors are mostly missed: the model had only 28 of them to learn from."),
      confusion(R$metabric$table),
      h2("What I found when I checked my own results"),
      p("An early version of this project ran without errors and gave believable numbers. Checking it by hand turned up two silent mistakes."),
      tags$ul(
        tags$li("28 of the 68 tumors labeled \"normal-like\" had been given the label of the healthy tissue next to the tumor."),
        tags$li("Predictions were matched to the wrong patients, so one survival chart was meaningless. Everything here is matched by sample ID instead of row number.")),
      h2("Limits"),
      tags$ul(
        tags$li("Telling breast from lung is easy, because the organs differ so much. The subtype is the hard part."),
        tags$li(sprintf("It knows two cancers. Shown any other, it still answers breast or lung. Uploaded files get a warning when they look unfamiliar, and in a small test that caught %d of %d samples of colon, prostate, liver and kidney cancer. It can still miss some.", sum(EXT$warned[!EXT$known]), sum(!EXT$known))),
        tags$li("The lung subtypes and healthy breast tissue have not been tested in a second study."),
        tags$li("In METABRIC, each gene was rescaled across the whole group, so that test does not show it works on one new patient at a time.")),
      p(class = "sources", "Data: TCGA-BRCA and TCGA-LUAD (NCI Genomic Data Commons); METABRIC (Curtis et al., 2012), Zenodo record 18272235.")
    )
  )
)

server <- function(input, output, session) {
  current <- reactiveVal(NULL); revealed <- reactiveVal(FALSE)
  pick <- function() {
    pool <- setdiff(POOLS[[input$pool]], isolate(current()))
    current(pool[sample.int(length(pool), 1)]); revealed(FALSE)
  }
  observeEvent(input$pool, pick())
  observeEvent(input$another, pick())
  observeEvent(input$reveal, revealed(TRUE))
  run <- reactive({ req(current()); predict_sample(current()) })

  output$sample <- renderUI(result_view(run(), uiOutput("truth")))

  # ---- The visitor's own file ----
  own <- reactiveVal(NULL)   # list(counts, example) or list(error)
  load_file <- function(path, example = FALSE) own(tryCatch(
    list(counts = read_counts(path, D$genes), example = example, at = Sys.time()),
    error = function(e) list(error = if (is.null(conditionCall(e))) conditionMessage(e) else "I could not read this file. Compare it with the example file.")))
  observeEvent(input$file, { on.exit(unlink(input$file$datapath)); load_file(input$file$datapath) })
  observeEvent(input$example, load_file("www/example_sample.csv", example = TRUE))
  output$choose <- renderUI({
    o <- own(); req(o$counts); if (ncol(o$counts) < 2) return(NULL)
    div(class = "controls", selectInput("column", sprintf("This file has %d samples. Show", ncol(o$counts)), colnames(o$counts), selectize = FALSE, width = "290px"))
  })
  output$own <- renderUI({
    o <- own(); if (is.null(o)) return(NULL)
    if (!is.null(o$error)) return(div(class = "problem", role = "alert", p(tags$b("This file cannot be used. "), o$error)))
    k <- if (ncol(o$counts) > 1 && isTRUE(input$column %in% colnames(o$counts))) input$column else 1
    r <- tryCatch(predict_upload(o$counts[, k]), error = function(e) conditionMessage(e))
    if (is.character(r)) return(div(class = "problem", role = "alert", p(tags$b("This file cannot be used. "), r)))
    found <- sum(D$genes$name %in% rownames(o$counts))
    tagList(
      if (r$strange) div(class = "problem", role = "alert", p(tags$b("Do not trust this answer. "),
        "This sample does not look like the breast and lung samples the model learned from. It may be another tissue or cancer, or it may have been measured differently.")),
      p(class = "notice", role = "status", sprintf("Read %s of %s protein-coding genes.", format(found, big.mark = ","), format(nrow(D$genes), big.mark = ","))),
      result_view(r, div(class = "truth", if (o$example) p(paste0("The example is a real held-out patient. The real diagnosis is ", D$example_truth, "."))
        else p("This is not a diagnosis. The app is a research demo, and it cannot check whether this answer is right. Talk to a doctor about any health question."))))
  })

  output$truth <- renderUI({
    r <- run(); s <- D$samples[D$samples$sample_id == r$id, ]
    if (!revealed()) return(div(class = "truth", p("Does the model have it right?"), tags$button(
      type = "button", class = "btn", id = "reveal", "Reveal the real diagnosis",
      # The button is rebuilt for every sample, which would reset a normal click counter
      onclick = "Shiny.setInputValue('reveal', Date.now(), {priority: 'event'})")))
    ok_tissue <- r$tissue$best == s$tissue
    ok_sub <- is.na(s$subtype) || identical(r$subtype$best, s$subtype)
    real <- if (is.na(s$subtype)) s$tissue else paste0(s$tissue, ", ", s$subtype)
    who <- paste0("Patient: ", s$sex, if (!is.na(s$age)) paste0(", age ", s$age),
                  if (!is.na(s$stage) && !is.na(s$subtype)) paste0(", ", tolower(substr(s$stage, 1, 1)), substr(s$stage, 2, 99)), ".")
    div(class = paste("truth open", if (ok_tissue && ok_sub) "right" else "wrong"), role = "status",
      p(class = "verdict", if (ok_tissue && ok_sub) "\u2713 Correct." else if (ok_tissue) "\u2717 Right tissue, wrong subtype." else "\u2717 Wrong.",
        paste0(" It is ", real, ".")), p(who))
  })
}

shinyApp(ui, server)
