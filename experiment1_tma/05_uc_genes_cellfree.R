## =============================================================================
## 05_uc_genes_cellfree.R
##
## UC biopsies, after 04 / 04d: per core, for a few genes (default KRT7, CXCL1,
## SLC6A14, FCRL1, FCRLA; EXP1_UC_CF_GENES=KRT7,CXCL1 or UC_CF_GENES in config.R)
##
## A. CELL-FREE expression -- every decoded RNA molecule of the gene from
##    transcripts.parquet (qv >= UC_CF_QV, default 20 = 1% decoding error), counted
##    where it lies, whether or not segmentation put it in a cell:
##      cf_<G>_molecules            molecules in the core's tissue (the occupied 20 um bins,
##                                  the same area as in the other UC tables)
##      cf_<G>_per_mm2              molecules per mm^2 of tissue
##      cf_<G>_per_10k_molecules    per 10,000 molecules of ALL genes in the core (corrects
##                                  for cores with more or fewer molecules overall)
##      cf_<G>_log2_per_10k         log2(per_10k + 1)
##      cf_<G>_score_0_100          rank of the core among all cores, 0 = lowest, 100 = highest
##      cf_<G>_snr                  per_mm2 / per-probe density of the negative control probes
##                                  of the core (1 = background level; >> 1 = real signal)
##      cf_<G>_intraepithelial_per_mm2 / _extraepithelial_per_mm2   per mm^2 of each region
##      cf_<G>_near_<Epithelium|Immune|Stroma|Other>_pct  share of the molecules whose
##                                  NEAREST cell is of that compartment (no cell boundaries needed)
##      cf_<G>_pct_in_cells         % of the molecules that the segmentation counted inside cells
##    Molecules outside every core (glass, debris) are reported per slide as a background check.
##
## B. CELLS expressing the gene (>= UC_CF_POS_MIN transcripts in the cell):
##      <G>_pos_cells, <G>_pos_pct (of all cells), <G>_pos_density_per_mm2,
##      <G>_mean_per_cell, <G>_transcripts_per_pos_cell,
##      <G>_pos_cells_<compartment>, _pos_pct_of_<compartment>, _pos_<compartment>_density_per_mm2,
##      <G>_pos_cells_intraepithelial / _extraepithelial, with densities per region area
##    and a long table per core x cell type (04 label).
##
## Regions and areas as in 05_uc_cellscape_style_table.R (intraepithelial: >= 50% of the 10
## nearest cells epithelial, UC_TABLE_IE_*). Core names as in the CellScape tables (slide =
## FL0035Sector<s>, tma_core = A_1-c), so the table joins to them on tma_core.
##
## Xenium folder of each slide: config/slides.csv (xenium_dir); if that path moved, the same
## folder name is looked for in EXP1_UC_INPUT_DIR; or per slide
## EXP1_UC_XENIUM_DIRS="TMA_UC_A=/path/output-...,TMA_UC_CD=/path/output-...".
## Needs the R package arrow for transcripts.parquet (else transcripts.csv.gz is read: slow).
##
## INPUT : xenium_<seg>_annotated.rds (04 / 04d), transcripts.parquet of each slide,
##         de-identified clinical table (UC_CLINICAL_CSV)
## OUTPUT: data/export/05uc_cellfree_genes_per_core_<seg>.csv        (the table)
##         data/export/05uc_cellfree_pos_cells_per_celltype_<seg>.csv (long: core x cell type x gene)
##         tables/05uc_cellfree_outside_cores_<seg>.csv               (molecules off the cores, per slide)
## =============================================================================

source("config/config.R")
source("R/helpers.R")
source("R/uc_helpers.R")

UC_CF_GENES   <- trimws(strsplit(Sys.getenv("EXP1_UC_CF_GENES", paste(get0("UC_CF_GENES", ifnotfound = c("KRT7", "CXCL1", "SLC6A14", "FCRL1", "FCRLA")),
                                                                     collapse = ",")), ",")[[1]])
UC_CF_QV      <- as.numeric(Sys.getenv("EXP1_UC_CF_QV", get0("UC_CF_QV", ifnotfound = 20)))
UC_CF_POS_MIN <- get0("UC_CF_POS_MIN", ifnotfound = 1)
UC_CF_TOTALS  <- get0("UC_CF_TOTALS", ifnotfound = TRUE)      # count all molecules per core (for per_10k)
UC_CF_CLINICAL <- get0("UC_CF_CLINICAL", ifnotfound = TRUE)
CORE_BIN <- 20                                                 # um, as core_area_mm2()
CTRL_RX  <- "^(NegControl|BLANK|Unassigned|Deprecated|Intergenic|antisense)"
NEG_RX   <- "^(NegControlProbe|NegControlCodeword|BLANK)"
EXPORT_DIR <- file.path(PROJECT_DIR, "data", "export")
dir.create(EXPORT_DIR, showWarnings = FALSE, recursive = TRUE)
message("Genes: ", paste(UC_CF_GENES, collapse = ", "), " | molecules with qv >= ", UC_CF_QV)

## -----------------------------------------------------------------------
## 1. cells
## -----------------------------------------------------------------------
xen <- readRDS(obj_path("annotated"))
m <- uc_cell_table(xen)
cn <- GetAssayData(xen, assay = "Xenium", layer = "counts")
rm(xen); invisible(gc())
genes <- match_case(UC_CF_GENES, rownames(cn))
miss <- UC_CF_GENES[!genes %in% rownames(cn)]
if (length(miss)) message("!! Not on the panel (no cell columns): ", paste(miss, collapse = ", "))
gene_names <- UC_CF_GENES                                     # names used in the column names
X <- matrix(0, nrow(m), length(genes), dimnames = list(NULL, gene_names))
for (j in seq_along(genes)) if (genes[j] %in% rownames(cn)) X[, j] <- as.numeric(cn[genes[j], rownames(m)]) else X[, j] <- NA
panel <- rownames(cn)
rm(cn); invisible(gc())
m$intra <- uc_intraepithelial(m)
cores <- sort(unique(m$core_id))
COMPS <- c("Epithelium", "Immune", "Stroma", "Other")

## core tissue = occupied 20 um bins; a bin shared by two cores goes to the core with more cells in it
bin_key <- function(slide, x, y, b) paste(slide, floor(x / b), floor(y / b))
cb <- data.frame(key = bin_key(m$slide_id, m$x_um, m$y_um, CORE_BIN), core_id = m$core_id)
cb <- dplyr::count(cb, key, core_id) |> dplyr::arrange(key, dplyr::desc(n)) |> dplyr::distinct(key, .keep_all = TRUE)
ie_keys <- unique(bin_key(m$slide_id, m$x_um, m$y_um, UC_TABLE_IE_BIN)[m$intra])
area <- vapply(cores, function(cid) { i <- m$core_id == cid; core_area_mm2(m$x_um[i], m$y_um[i]) }, numeric(1))
area_ie <- pmin(area, vapply(cores, function(cid) { i <- m$core_id == cid & m$intra
  if (!any(i)) 0 else core_area_mm2(m$x_um[i], m$y_um[i], bin = UC_TABLE_IE_BIN) }, numeric(1)))

## -----------------------------------------------------------------------
## 2. molecules (cell-free)
## -----------------------------------------------------------------------
xen_dirs <- local({
  sl <- tryCatch(read_slides(), error = function(e) NULL)
  d <- if (!is.null(sl)) stats::setNames(vapply(sl$xenium_dir, resolve_path, ""), sl$slide_id) else character(0)
  alt <- Sys.getenv("EXP1_UC_INPUT_DIR", "")
  if (nzchar(alt)) for (s in names(d)) if (!dir.exists(d[[s]]) && dir.exists(file.path(alt, basename(d[[s]])))) d[[s]] <- file.path(alt, basename(d[[s]]))
  ov <- Sys.getenv("EXP1_UC_XENIUM_DIRS", "")
  if (nzchar(ov)) for (e in trimws(strsplit(ov, ",")[[1]])) { kv <- strsplit(e, "=", fixed = TRUE)[[1]]; d[[trimws(kv[1])]] <- trimws(kv[2]) }
  d
})
have_arrow <- requireNamespace("arrow", quietly = TRUE)
if (!have_arrow) message("R package 'arrow' not installed -- reading transcripts.csv.gz instead (slow). ",
                         "install.packages('arrow') for transcripts.parquet.")

## molecules of the genes (+ negative controls) in a box, and all-gene counts per 20 um bin
read_slide_tx <- function(xdir, bb) {
  pq <- file.path(xdir, "transcripts.parquet"); cz <- file.path(xdir, "transcripts.csv.gz")
  if (have_arrow && file.exists(pq)) {
    suppressPackageStartupMessages(library(arrow))
    ds <- arrow::open_dataset(pq) |>
      dplyr::filter(qv >= UC_CF_QV, x_location >= bb[1], x_location <= bb[3], y_location >= bb[2], y_location <= bb[4])
    tx <- tryCatch(ds |> dplyr::filter(feature_name %in% genes | grepl(NEG_RX, feature_name)) |>
                     dplyr::select(x_location, y_location, feature_name) |> dplyr::collect() |> as.data.frame(),
                   error = function(e) { message("  (negative controls not read: ", conditionMessage(e), ")")
                     ds |> dplyr::filter(feature_name %in% genes) |> dplyr::select(x_location, y_location, feature_name) |>
                       dplyr::collect() |> as.data.frame() })
    tot <- NULL
    if (isTRUE(UC_CF_TOTALS)) tot <- tryCatch(
      ds |> dplyr::filter(!grepl(CTRL_RX, feature_name)) |>
        dplyr::mutate(bx = floor(x_location / CORE_BIN), by = floor(y_location / CORE_BIN)) |>
        dplyr::count(bx, by) |> dplyr::collect() |> as.data.frame(),
      error = function(e) { message("  (all-gene totals not computed: ", conditionMessage(e), ")"); NULL })
  } else if (file.exists(cz)) {
    message("  reading ", cz)
    a <- if (requireNamespace("data.table", quietly = TRUE))
      as.data.frame(data.table::fread(cz, select = c("x_location", "y_location", "qv", "feature_name"))) else
      utils::read.csv(cz)[, c("x_location", "y_location", "qv", "feature_name")]
    a$feature_name <- as.character(a$feature_name)
    a <- a[a$qv >= UC_CF_QV & a$x_location >= bb[1] & a$x_location <= bb[3] & a$y_location >= bb[2] & a$y_location <= bb[4], ]
    tx <- a[a$feature_name %in% genes | grepl(NEG_RX, a$feature_name), c("x_location", "y_location", "feature_name")]
    tot <- NULL
    if (isTRUE(UC_CF_TOTALS)) { b <- a[!grepl(CTRL_RX, a$feature_name), ]
      tot <- dplyr::count(data.frame(bx = floor(b$x_location / CORE_BIN), by = floor(b$y_location / CORE_BIN)), bx, by) }
  } else stop("No transcripts.parquet / transcripts.csv.gz in ", xdir)
  tx$feature_name <- as.character(tx$feature_name)
  list(tx = tx, tot = tot)
}

mol <- list(); totals <- list(); outside <- list(); neg_probes <- character(0); done_slides <- character(0)
for (s in unique(m$slide_id)) {
  xdir <- if (s %in% names(xen_dirs)) xen_dirs[[s]] else ""
  if (!nzchar(xdir) || !dir.exists(xdir)) {
    message("!! Xenium folder of slide ", s, " not found ('", xdir, "') -- no cell-free columns for its cores. ",
            "Set EXP1_UC_XENIUM_DIRS=\"", s, "=/path/output-XETG...\" or EXP1_UC_INPUT_DIR.")
    next
  }
  ms <- m[m$slide_id == s, ]
  bb <- c(min(ms$x_um), min(ms$y_um), max(ms$x_um), max(ms$y_um)) + c(-1, -1, 1, 1) * CORE_BIN
  message("Slide ", s, ": ", xdir)
  r <- read_slide_tx(xdir, bb)
  tx <- r$tx
  tx$key <- bin_key(s, tx$x_location, tx$y_location, CORE_BIN)
  tx$core_id <- cb$core_id[match(tx$key, cb$key)]
  is_neg <- grepl(NEG_RX, tx$feature_name)
  neg_probes <- union(neg_probes, unique(tx$feature_name[is_neg]))
  ## background check: molecules of the genes outside every core
  g_out <- tx[!is_neg & is.na(tx$core_id), ]
  outside[[s]] <- data.frame(slide = s, gene = gene_names, molecules_outside_cores = as.integer(table(factor(g_out$feature_name, levels = genes))),
                             molecules_in_cores = as.integer(table(factor(tx$feature_name[!is_neg & !is.na(tx$core_id)], levels = genes))))
  tx <- tx[!is.na(tx$core_id), ]
  ## nearest cell (same slide) -> compartment; region from the 10 um intraepithelial bins
  nn <- RANN::nn2(as.matrix(ms[, c("x_um", "y_um")]), as.matrix(tx[, c("x_location", "y_location")]), k = 1)
  tx$near_comp <- ms$compartment[nn$nn.idx[, 1]]
  tx$intra <- bin_key(s, tx$x_location, tx$y_location, UC_TABLE_IE_BIN) %in% ie_keys
  mol[[s]] <- tx; done_slides <- c(done_slides, s)
  if (!is.null(r$tot)) {
    k <- paste(s, r$tot$bx, r$tot$by)
    totals[[s]] <- data.frame(core_id = cb$core_id[match(k, cb$key)], n = r$tot$n) |> dplyr::filter(!is.na(core_id))
  }
  message(sprintf("  %s molecules of the genes in cores, %s outside; %s negative-control molecules",
                  format(sum(!grepl(NEG_RX, tx$feature_name)), big.mark = ","), format(nrow(g_out), big.mark = ","),
                  format(sum(grepl(NEG_RX, tx$feature_name)), big.mark = ",")))
}
mol <- dplyr::bind_rows(mol)
have_cf <- nrow(mol) > 0
cf_cores <- unique(m$core_id[m$slide_id %in% done_slides])

## -----------------------------------------------------------------------
## 3. per core
## -----------------------------------------------------------------------
cols <- list()
add <- function(name, v) cols[[name]] <<- as.numeric(v)
cnt_core <- function(keep) as.numeric(table(factor(mol$core_id[keep], levels = cores)))
na_no_cf <- function(v) { v[!cores %in% cf_cores] <- NA; v }
rank100 <- function(v) { r <- rep(NA_real_, length(v)); ok <- !is.na(v)
  if (sum(ok) > 1) r[ok] <- 100 * (rank(v[ok], ties.method = "average") - 1) / (sum(ok) - 1) else r[ok] <- 50; r }
n_cells <- as.numeric(table(factor(m$core_id, levels = cores)))
add("n_cells", n_cells); add("area_mm2", area)
add("area_intraepithelial_mm2", area_ie); add("area_extraepithelial_mm2", area - area_ie)
tot_core <- if (length(totals)) { t <- dplyr::bind_rows(totals); as.numeric(tapply(t$n, factor(t$core_id, levels = cores), sum)) } else rep(NA, length(cores))
tot_core[is.na(tot_core) & cores %in% cf_cores & length(totals) > 0] <- 0
add("cf_all_genes_molecules", na_no_cf(tot_core))
add("cf_all_genes_per_mm2", na_no_cf(tot_core / area))
is_neg <- if (have_cf) grepl(NEG_RX, mol$feature_name) else logical(0)
neg_pp <- if (have_cf && length(neg_probes)) cnt_core(is_neg) / length(neg_probes) / area else rep(NA, length(cores))
add("cf_negcontrol_per_probe_per_mm2", na_no_cf(neg_pp))
add("cf_n_negcontrol_probes", rep(length(neg_probes), length(cores)))

comp_n <- lapply(stats::setNames(COMPS, COMPS), function(cp) as.numeric(table(factor(m$core_id[m$compartment == cp], levels = cores))))
reg_n <- list(intraepithelial = as.numeric(table(factor(m$core_id[m$intra], levels = cores))),
              extraepithelial = as.numeric(table(factor(m$core_id[!m$intra], levels = cores))))
reg_area <- list(intraepithelial = area_ie, extraepithelial = area - area_ie)
pct <- function(a, b) ifelse(b > 0, 100 * a / b, NA_real_)
dv <- function(a, b) ifelse(b > 0, a / b, NA_real_)
long <- list()
for (j in seq_along(gene_names)) {
  G <- gene_names[j]; gp <- genes[j]
  ## A. cell-free
  if (have_cf) {
    na_gene <- function(v) { if (!gp %in% panel) v[] <- NA; v }   # not on the panel -> NA, not 0
    g <- mol$feature_name == gp
    n <- cnt_core(g)
    add(paste0("cf_", G, "_molecules"), na_gene(na_no_cf(n)))
    add(paste0("cf_", G, "_per_mm2"), na_gene(na_no_cf(n / area)))
    p10k <- na_gene(na_no_cf(dv(n, tot_core) * 1e4))
    add(paste0("cf_", G, "_per_10k_molecules"), p10k)
    add(paste0("cf_", G, "_log2_per_10k"), na_gene(log2(p10k + 1)))
    add(paste0("cf_", G, "_score_0_100"), na_gene(rank100(if (all(is.na(p10k))) na_no_cf(n / area) else p10k)))
    add(paste0("cf_", G, "_snr"), na_gene(na_no_cf(dv(n / area, neg_pp))))
    for (rg in names(reg_area)) add(paste0("cf_", G, "_", rg, "_per_mm2"),
                                    na_gene(na_no_cf(dv(cnt_core(g & (if (rg == "intraepithelial") mol$intra else !mol$intra)), reg_area[[rg]]))))
    for (cp in COMPS) add(paste0("cf_", G, "_near_", cp, "_pct"), na_gene(na_no_cf(pct(cnt_core(g & mol$near_comp == cp), n))))
    in_cells <- as.numeric(tapply(X[, G], factor(m$core_id, levels = cores), sum))
    add(paste0("cf_", G, "_pct_in_cells"), na_gene(na_no_cf(pct(in_cells, n))))
  }
  ## B. cells
  x <- X[, G]
  pos <- !is.na(x) & x >= UC_CF_POS_MIN
  if (all(is.na(x))) pos[] <- NA
  pc <- as.numeric(tapply(pos, factor(m$core_id, levels = cores), sum))
  sx <- as.numeric(tapply(x, factor(m$core_id, levels = cores), sum))
  add(paste0(G, "_pos_cells"), pc); add(paste0(G, "_pos_pct"), pct(pc, n_cells))
  add(paste0(G, "_pos_density_per_mm2"), pc / area)
  add(paste0(G, "_mean_per_cell"), dv(sx, n_cells)); add(paste0(G, "_transcripts_per_pos_cell"), dv(sx, pc))
  for (cp in COMPS) {
    pcc <- as.numeric(tapply(pos & m$compartment == cp, factor(m$core_id, levels = cores), sum))
    add(paste0(G, "_pos_cells_", cp), pcc); add(paste0(G, "_pos_pct_of_", cp), pct(pcc, comp_n[[cp]]))
    add(paste0(G, "_pos_", cp, "_density_per_mm2"), pcc / area)
  }
  for (rg in names(reg_area)) {
    pr <- as.numeric(tapply(pos & (if (rg == "intraepithelial") m$intra else !m$intra), factor(m$core_id, levels = cores), sum))
    add(paste0(G, "_pos_cells_", rg), pr); add(paste0(G, "_pos_pct_of_", rg), pct(pr, reg_n[[rg]]))
    add(paste0(G, "_pos_", rg, "_density_per_mm2"), dv(pr, reg_area[[rg]]))
  }
  long[[G]] <- data.frame(core_id = m$core_id, compartment = m$compartment, cell_type = m$label, pos = pos, x = x) |>
    dplyr::group_by(core_id, compartment, cell_type) |>
    dplyr::summarise(n_cells = dplyr::n(), pos_cells = sum(pos), transcripts = sum(x), .groups = "drop") |>
    dplyr::mutate(gene = G, pos_pct = pct(pos_cells, n_cells), pos_density_per_mm2 = pos_cells / area[core_id])
}

## -----------------------------------------------------------------------
## 4. write
## -----------------------------------------------------------------------
xslide <- m$slide_id[match(cores, m$core_id)]
nm <- uc_cellscape_names(cores, xslide)
ct <- uc_core_table(m)[cores, , drop = FALSE]
out <- cbind(nm[, c("slide", "tma_core", "TMA_Sector_join", "Koordinate_join")],
             xenium_slide = nm$xenium_slide, xenium_slide_id = xslide, xenium_core_id = cores,
             patient_id = ct$patient_id, nancy = ct$nancy, as.data.frame(cols, check.names = FALSE),
             xenium_segmentation = SEGMENTATION, qv_min = UC_CF_QV)
if (isTRUE(UC_CF_CLINICAL)) {
  cl <- read_uc_clinical()
  jc <- if (!is.null(cl)) join_uc_clinical(ct, cl) else NULL
  if (!is.null(jc)) out <- cbind(out, jc[cores, setdiff(colnames(jc), c("core_id", UC_IDENTIFIER_COLS)), drop = FALSE])
}
out <- out[order(nm$order), , drop = FALSE]
f <- file.path(EXPORT_DIR, sprintf("05uc_cellfree_genes_per_core_%s.csv", SEGMENTATION))
utils::write.csv(out, f, row.names = FALSE, na = "NA")
message("Per-core table: ", nrow(out), " cores x ", ncol(out), " columns -> ", f)

lt <- dplyr::bind_rows(long)
lt <- cbind(nm[match(lt$core_id, cores), c("slide", "tma_core")], lt)
lt <- lt[order(lt$gene, nm$order[match(lt$core_id, cores)], lt$compartment, -lt$pos_cells), ]
f2 <- file.path(EXPORT_DIR, sprintf("05uc_cellfree_pos_cells_per_celltype_%s.csv", SEGMENTATION))
utils::write.csv(lt, f2, row.names = FALSE, na = "NA")
message("Positive cells per core x cell type -> ", f2)
if (length(outside)) {
  oc <- dplyr::bind_rows(outside)
  oc$pct_outside <- round(pct(oc$molecules_outside_cores, oc$molecules_outside_cores + oc$molecules_in_cores), 2)
  save_table(oc, paste0("05uc_cellfree_outside_cores_", SEGMENTATION))
  message("Molecules outside the cores (high % = background / debris, check):")
  print(oc, row.names = FALSE)
}
## quick look: median over cores
show <- intersect(c(paste0("cf_", gene_names, "_per_mm2"), paste0("cf_", gene_names, "_snr"), paste0("cf_", gene_names, "_pct_in_cells"),
                    paste0(gene_names, "_pos_pct"), paste0(gene_names, "_pos_density_per_mm2")), colnames(out))
print(data.frame(column = show, median_over_cores = signif(vapply(out[show], stats::median, numeric(1), na.rm = TRUE), 3)), row.names = FALSE)
message("Done.")
