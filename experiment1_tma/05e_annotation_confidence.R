## =============================================================================
## 05e_annotation_confidence.R
##
## How sure is each cell's label? (NTA / MTA TMAs, after 04; Segger by default)
##
## The labels come from clusters, so a cell inherits its cluster's name even when
## its own transcripts look more like another cell type. Per cell, within its
## compartment (Epithelial = Epithelial + Neural_NE, Immune, Stroma = Mesenchymal
## + Endothelial):
##   1. marker genes per label: the panel genes most specific to the label in that
##      compartment (mean log-normalised expression in the label minus the rest)
##   2. label profile = mean expression of the label's cells over those genes
##   3. similarity of the cell to every label profile (Pearson r over the genes)
##   4. margin = r(own label) - r(best other label) = the "runner-up"
##      margin < 0: the cell looks more like the runner-up than like its own label
##      small margin: hard call
## Cells with fewer than ANNOTCHECK_MIN_TX transcripts are not picked (too little
## to judge); labels named Unclear / Low_quality / Unknown are not picked either
## (already flagged) and are not used as runner-ups.
## Only cells INSIDE their core are picked: 02 gives a core_id up to
## CORE_MAX_DIST_FACTOR (1.25) x the core radius from the centre, so cells around and
## between the cores (debris, edge artefacts) carry one too. Picked: distance to the
## centre of the core <= ANNOTCHECK_CORE_FRAC x radius (tables/02_cores_all.csv), and the
## nearest core centre must be the cell's own core (else flagged in core_check).
## Only some compartments: ANNOTCHECK_COMPARTMENTS, e.g.
##   EXP1_ANNOTCHECK_COMPARTMENTS=Immune Rscript 05e_annotation_confidence.R
##
## Picked for viewing (05f_annotation_check_pdf.py):
##   per core x compartment the ANNOTCHECK_N_PER (default 3) lowest margins, and
##   the ANNOTCHECK_N_TOP (default 40) hardest cells overall (at most 3 per
##   label -> runner-up pair, so one confused pair does not fill the list), and
##   for comparison the ANNOTCHECK_N_EASY (default 2) clearest cells of every label
##   (highest margins; column easy_rank -> 00_easiest_cells.pdf).
##
## INPUT : xenium_<seg>_annotated.rds (04)
## OUTPUT: data/export/05e_hard_cells_<seg>.csv        picked cells + their markers and genes
##         data/export/05e_cell_labels_<seg>.csv.gz    every cell: position, label, margin (for context plots)
##         data/export/05e_label_colours_<seg>.csv     label -> colour (same as the 04 figures)
##         tables/05e_confidence_per_label_<seg>.csv   per label (cells inside the cores): cells, median margin, % below 0, main runner-up
##         figures/05e_margin_per_label_<seg>.png
## =============================================================================

source("config/config.R")
source("R/helpers.R")

ANNOTCHECK_MIN_TX   <- as.numeric(Sys.getenv("EXP1_ANNOTCHECK_MIN_TX", get0("ANNOTCHECK_MIN_TX", ifnotfound = 15)))
ANNOTCHECK_N_PER    <- as.integer(Sys.getenv("EXP1_ANNOTCHECK_N_PER", get0("ANNOTCHECK_N_PER", ifnotfound = 3)))
ANNOTCHECK_N_TOP    <- as.integer(Sys.getenv("EXP1_ANNOTCHECK_N_TOP", get0("ANNOTCHECK_N_TOP", ifnotfound = 40)))
ANNOTCHECK_N_EASY   <- as.integer(Sys.getenv("EXP1_ANNOTCHECK_N_EASY", get0("ANNOTCHECK_N_EASY", ifnotfound = 2)))
ANNOTCHECK_N_MARKERS <- get0("ANNOTCHECK_N_MARKERS", ifnotfound = 12)   # genes per label for the profiles
ANNOTCHECK_MIN_LABEL <- get0("ANNOTCHECK_MIN_LABEL", ifnotfound = 20)   # labels with fewer cells: no profile
ANNOTCHECK_SKIP_RX  <- get0("ANNOTCHECK_SKIP_RX", ifnotfound = "unclear|low_quality|unknown|unlabelled|^nan$")
ANNOTCHECK_LABEL_COL <- get0("ANNOTCHECK_LABEL_COL", ifnotfound = "cell_type")
ANNOTCHECK_CORE_FRAC <- as.numeric(Sys.getenv("EXP1_ANNOTCHECK_CORE_FRAC", get0("ANNOTCHECK_CORE_FRAC", ifnotfound = 1.0)))
ANNOTCHECK_COMPARTMENTS <- trimws(strsplit(Sys.getenv("EXP1_ANNOTCHECK_COMPARTMENTS",
  get0("ANNOTCHECK_COMPARTMENTS", ifnotfound = "Epithelial,Immune,Stroma")), ",")[[1]])
COMPARTMENT_OF <- c(Epithelial = "Epithelial", Neural_NE = "Epithelial", Immune = "Immune",
                    Mesenchymal = "Stroma", Endothelial = "Stroma", Fibroblast = "Stroma", Smooth_muscle_pericyte = "Stroma")
EXPORT_DIR <- file.path(PROJECT_DIR, "data", "export")
dir.create(EXPORT_DIR, showWarnings = FALSE, recursive = TRUE)

xen <- readRDS(obj_path("annotated"))
meta <- xen[[]]
if (!ANNOTCHECK_LABEL_COL %in% colnames(meta)) stop("No column '", ANNOTCHECK_LABEL_COL, "' in the object -- run 04 first.")
counts <- GetAssayData(xen, assay = "Xenium", layer = "counts")
lognorm <- tryCatch(GetAssayData(xen, assay = "Xenium", layer = "data"), error = function(e) NULL)
if (is.null(lognorm) || !length(lognorm) || identical(dim(lognorm), c(0L, 0L)) || max(lognorm[, seq_len(min(50, ncol(lognorm)))]) == 0) {
  message("No normalised layer -- log-normalising the counts as in 04.")
  tot <- Matrix::colSums(counts)
  lognorm <- counts %*% Matrix::Diagonal(x = stats::median(tot) / pmax(tot, 1)); lognorm@x <- log1p(lognorm@x)
  colnames(lognorm) <- colnames(counts)
}
rm(xen); invisible(gc())
genes_ok <- rownames(counts)[!grepl("^(NegControl|BLANK|Unassigned|Deprecated|Intergenic|antisense)", rownames(counts))]

cell <- data.frame(cell = rownames(meta), slide_id = meta$slide_id, core_id = meta$core_id,
                   x_um = meta$x_um, y_um = meta$y_um, lineage = as.character(meta$lineage),
                   label = as.character(meta[[ANNOTCHECK_LABEL_COL]]),
                   n_tx = Matrix::colSums(counts), n_genes = Matrix::colSums(counts > 0),
                   cell_area = if ("cell_area" %in% colnames(meta)) meta$cell_area else NA_real_, stringsAsFactors = FALSE)
cell$compartment <- unname(COMPARTMENT_OF[cell$lineage])
cell$label[is.na(cell$label)] <- "unlabelled"

## where is the cell relative to its core (02_cores_all.csv)?
cell$core_dist_rel <- NA_real_; cell$core_nearest <- NA_character_
cores_file <- file.path(TABLES_DIR, "02_cores_all.csv")
if (file.exists(cores_file)) {
  cores <- utils::read.csv(cores_file, stringsAsFactors = FALSE)
  cores <- cores[!is.na(cores$core_id) & !is.na(cores$x_center) & !is.na(cores$radius), ]
  for (sid in intersect(unique(cell$slide_id), unique(cores$slide_id))) {
    cs <- cores[cores$slide_id == sid, ]
    i <- which(cell$slide_id == sid)
    nn <- RANN::nn2(cs[, c("x_center", "y_center")], cbind(cell$x_um[i], cell$y_um[i]), k = 1)
    cell$core_nearest[i] <- cs$core_id[nn$nn.idx[, 1]]
    k <- match(cell$core_id[i], cs$core_id)
    cell$core_dist_rel[i] <- sqrt((cell$x_um[i] - cs$x_center[k])^2 + (cell$y_um[i] - cs$y_center[k])^2) / cs$radius[k]
  }
} else message("!! ", cores_file, " not found -- cells outside the cores are not removed.")
cell$core_check <- ifelse(is.na(cell$core_id), NA,
                   ifelse(is.na(cell$core_dist_rel), "no core geometry",
                   ifelse(!is.na(cell$core_nearest) & cell$core_nearest != cell$core_id,
                          paste0("nearest core centre is ", cell$core_nearest),
                   ifelse(cell$core_dist_rel > ANNOTCHECK_CORE_FRAC, "outside the core", "ok"))))
tt <- table(cell$core_check, useNA = "no")
message("Cells with a core_id: ", paste(sprintf("%s %s", names(tt), format(as.integer(tt), big.mark = ",")), collapse = "; "),
        "  (inside = within ", ANNOTCHECK_CORE_FRAC, " x radius)")
cell$skip_label <- grepl(ANNOTCHECK_SKIP_RX, tolower(cell$label))
cell$r_own <- NA_real_; cell$r_runner <- NA_real_; cell$margin <- NA_real_; cell$runner_up <- NA_character_
cell$own_markers <- NA_character_; cell$runner_markers <- NA_character_

## -----------------------------------------------------------------------
## per compartment: markers, label profiles, similarity of every cell
## -----------------------------------------------------------------------
markers_all <- list()
for (cp in c("Epithelial", "Immune", "Stroma")) {
  i <- which(cell$compartment %in% cp)
  if (length(i) < 50) next
  lab <- cell$label[i]
  tab <- table(lab[!cell$skip_label[i]])
  labs <- names(tab)[tab >= ANNOTCHECK_MIN_LABEL]
  if (length(labs) < 2) { message(cp, ": fewer than 2 labels with >= ", ANNOTCHECK_MIN_LABEL, " cells -- skipped"); next }
  X <- lognorm[genes_ok, i, drop = FALSE]
  ## mean per label (genes x labels) and mean of the rest of the compartment
  ind <- Matrix::sparseMatrix(i = seq_along(i), j = match(lab, labs, nomatch = 0) + 1, x = 1,
                              dims = c(length(i), length(labs) + 1))[, -1, drop = FALSE]
  colnames(ind) <- labs
  n_l <- Matrix::colSums(ind)
  sum_l <- as.matrix(X %*% ind); mean_l <- sweep(sum_l, 2, n_l, "/")
  tot <- Matrix::rowSums(X)
  mean_rest <- sweep(-sum_l + tot, 2, length(i) - n_l, "/")
  frac_l <- sweep(as.matrix((X > 0) %*% ind), 2, n_l, "/")
  spec <- (mean_l - mean_rest) * (frac_l >= 0.1)
  mk <- lapply(stats::setNames(labs, labs), function(l) {
    o <- order(spec[, l], decreasing = TRUE); g <- rownames(spec)[o[seq_len(ANNOTCHECK_N_MARKERS)]]
    g[spec[g, l] > 0]
  })
  markers_all[[cp]] <- mk
  G <- unique(unlist(mk))
  if (length(G) < 5) { message(cp, ": too few marker genes -- skipped"); next }
  prof <- mean_l[G, , drop = FALSE]
  pz <- scale(prof)                                     # z over genes, per label
  r <- matrix(NA_real_, length(i), length(labs), dimnames = list(NULL, labs))
  for (ch in split(seq_along(i), ceiling(seq_along(i) / 20000))) {
    xz <- as.matrix(X[G, ch, drop = FALSE])
    mu <- colMeans(xz); sdv <- apply(xz, 2, stats::sd)
    xz <- sweep(sweep(xz, 2, mu), 2, ifelse(sdv > 0, sdv, NA), "/")
    r[ch, ] <- crossprod(xz, pz) / (length(G) - 1)
  }
  own <- match(lab, labs)
  idx <- cbind(which(!is.na(own)), own[!is.na(own)])
  r_own <- rep(NA_real_, length(i)); r_own[idx[, 1]] <- r[idx]
  r_oth <- r; r_oth[idx] <- NA                           # own label out -> best of the others
  best <- max.col(replace(r_oth, is.na(r_oth), -Inf), ties.method = "first")
  r_run <- r_oth[cbind(seq_along(i), best)]
  cell$r_own[i] <- r_own; cell$r_runner[i] <- r_run; cell$runner_up[i] <- labs[best]
  cell$margin[i] <- r_own - r_run
  cell$own_markers[i] <- vapply(lab, function(l) if (l %in% labs) paste(head(mk[[l]], 6), collapse = ";") else NA_character_, "")
  cell$runner_markers[i] <- vapply(labs[best], function(l) paste(head(mk[[l]], 6), collapse = ";"), "")
  message(sprintf("%s: %s cells, %d labels, %d marker genes; margin < 0 for %.1f%% of labelled cells",
                  cp, format(length(i), big.mark = ","), length(labs), length(G), 100 * mean(cell$margin[i] < 0, na.rm = TRUE)))
}

## -----------------------------------------------------------------------
## pick cells
## -----------------------------------------------------------------------
cell$eligible <- !is.na(cell$margin) & !cell$skip_label & cell$n_tx >= ANNOTCHECK_MIN_TX & !is.na(cell$core_id) &
  cell$compartment %in% ANNOTCHECK_COMPARTMENTS & cell$core_check %in% c("ok", "no core geometry")
message("Picking from ", format(sum(cell$eligible), big.mark = ","), " cells (", paste(ANNOTCHECK_COMPARTMENTS, collapse = ", "),
        "; inside their core; >= ", ANNOTCHECK_MIN_TX, " transcripts)")
el <- cell[cell$eligible, ]
el <- el[order(el$margin), ]
per <- el |> dplyr::group_by(core_id, compartment) |> dplyr::slice_head(n = ANNOTCHECK_N_PER) |>
  dplyr::mutate(rank_in_core_compartment = dplyr::row_number()) |> dplyr::ungroup()
top <- el |> dplyr::group_by(label, runner_up) |> dplyr::slice_head(n = 3) |> dplyr::ungroup() |>
  dplyr::arrange(margin) |> dplyr::slice_head(n = ANNOTCHECK_N_TOP) |> dplyr::mutate(global_rank = dplyr::row_number())
easy <- el |> dplyr::arrange(dplyr::desc(margin)) |> dplyr::group_by(label) |> dplyr::slice_head(n = ANNOTCHECK_N_EASY) |>
  dplyr::ungroup() |> dplyr::arrange(compartment, label, dplyr::desc(margin)) |> dplyr::mutate(easy_rank = dplyr::row_number())
pick <- dplyr::full_join(as.data.frame(per), as.data.frame(top[, c("cell", "global_rank")]), by = "cell") |>
  dplyr::full_join(as.data.frame(easy[, c("cell", "easy_rank")]), by = "cell")
miss <- is.na(pick$label)
if (any(miss)) pick[miss, setdiff(colnames(per), c("cell", "rank_in_core_compartment"))] <-
  el[match(pick$cell[miss], el$cell), setdiff(colnames(per), c("cell", "rank_in_core_compartment"))]
## the cell's own counts: top genes
cc <- counts[, pick$cell, drop = FALSE]
pick$genes_in_cell <- vapply(seq_len(ncol(cc)), function(k) {
  v <- cc[, k]; v <- v[v > 0]; v <- sort(v, decreasing = TRUE)
  paste(sprintf("%s:%d", names(v), as.integer(v))[seq_len(min(25, length(v)))], collapse = ";") }, "")
pick$segger_cell_id <- substring(pick$cell, nchar(pick$slide_id) + 2)
pick <- pick[order(is.na(pick$global_rank), pick$global_rank, is.na(pick$easy_rank), pick$easy_rank,
                   pick$core_id, pick$compartment, pick$margin), ]
f <- file.path(EXPORT_DIR, sprintf("05e_hard_cells_%s.csv", SEGMENTATION))
utils::write.csv(pick, f, row.names = FALSE, na = "")
message("Picked ", nrow(pick), " cells (", sum(!is.na(pick$global_rank)), " in the overall top list, ", sum(!is.na(pick$easy_rank)),
        " clearest per label) -> ", f)

## every cell, for the context panels
lab_out <- cell[!is.na(cell$core_id), c("cell", "slide_id", "core_id", "x_um", "y_um", "compartment", "label", "margin", "core_check")]
lab_out$x_um <- round(lab_out$x_um, 2); lab_out$y_um <- round(lab_out$y_um, 2); lab_out$margin <- round(lab_out$margin, 3)
gz <- gzfile(file.path(EXPORT_DIR, sprintf("05e_cell_labels_%s.csv.gz", SEGMENTATION)), "w")
utils::write.csv(lab_out, gz, row.names = FALSE, na = ""); close(gz)
pal <- celltype_palette(cell$label, cell$lineage)
utils::write.csv(data.frame(label = names(pal), colour = unname(pal)),
                 file.path(EXPORT_DIR, sprintf("05e_label_colours_%s.csv", SEGMENTATION)), row.names = FALSE)

## per label summary + figure
inside <- !is.na(cell$margin) & !cell$skip_label & cell$core_check %in% c("ok", "no core geometry")   # cells inside the cores
summ <- cell[inside, ] |>
  dplyr::group_by(compartment, label) |>
  dplyr::summarise(n_cells = dplyr::n(), median_margin = round(stats::median(margin), 3),
                   pct_margin_below_0 = round(100 * mean(margin < 0), 1),
                   main_runner_up = names(sort(table(runner_up), decreasing = TRUE))[1],
                   markers = paste(head(markers_all[[compartment[1]]][[label[1]]], 6), collapse = ";"), .groups = "drop") |>
  dplyr::arrange(compartment, median_margin)
save_table(summ, paste0("05e_confidence_per_label_", SEGMENTATION))
print(as.data.frame(summ), row.names = FALSE)
d <- cell[inside, ]
## a label can sit in more than one compartment (e.g. cells of one label with different lineages):
## one row per compartment x label
d$key <- factor(paste(d$compartment, d$label, sep = "::"),
                levels = with(summ[order(summ$compartment, -summ$median_margin), ], paste(compartment, label, sep = "::")))
p <- ggplot(d, aes(margin, key, fill = compartment)) +
  scale_y_discrete(labels = function(x) sub("^.*::", "", x)) +
  geom_vline(xintercept = 0, colour = "grey40", linetype = 2) +
  geom_boxplot(outlier.size = 0.2, outlier.alpha = 0.2, linewidth = 0.3) +
  facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
  labs(x = "margin = r(own label) - r(best other label)   (< 0: looks more like another label)", y = NULL,
       title = "How clearly does each cell match its label?") +
  theme_bw(base_size = 10) + theme(legend.position = "none")
save_fig(p, paste0("05e_margin_per_label_", SEGMENTATION), width = 9, height = 2 + 0.22 * nrow(summ))
message("Done.")
