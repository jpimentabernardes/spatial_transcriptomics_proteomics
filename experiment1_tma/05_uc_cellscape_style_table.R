## =============================================================================
## 05_uc_cellscape_style_table.R
##
## UC biopsies, after 04 / 04d: the Xenium version of the CellScape per-core table
## (2026_10_26_Per_Patient_Data_CU_FINAL_NB_TD.csv) -- one row per core, the same
## column names wherever the meaning carries over, so both tables can be read by the
## same code and compared column by column:
##
##   slide tma_core TMA_Sector_join Koordinate_join     core names as in CellScape
##   n_cells_total(_intraepithelial / _extraepithelial), n_cells_immune_*, areas
##   <celltype>_count, <celltype>_<region>_count         17 CellScape cell types
##   <celltype>_fraction, ..._Fraction_of_ImmuneCells, ..._Fraction_of_definedImmuneCells
##   <marker>_pos_count / _fraction, <marker>_in_<celltype>(_<region>)_count / _fraction
##   ratio_cd4_to_cd8 ..., n_immune_total_count, prop_*_in_immune / _in_tcells
##   ratio_intra_to_extra_*
##   mean_raw_Cell_<channel>_Mean(_in_<celltype>(_<region>))
##   *_density_per_mm2
##   xenium_* (Xenium-only QC columns) and the de-identified clinical columns
##
## What the columns mean for Xenium (also written to tables/05uc_cellscape_style_columns.csv):
##   - cell types: the immune categories of 05_uc_immune_density_table.R
##     (config/uc_density_categories.csv), plus
##       Enterocytes       = all epithelial cells (compartment Epithelium)
##       All_myeloid_cells = macrophages, monocytes and DCs (overlaps M1 / M2 / Special / DC, as in CellScape)
##       unidentified      = cells neither epithelial nor immune (stroma, unclear)
##       ProInflammation_T_cells: no Xenium definition yet -> NA (UC_TABLE_PROINFL_REGEX to set one)
##   - region: a cell is INTRAEPITHELIAL when >= UC_TABLE_IE_FRAC of its UC_TABLE_IE_K nearest
##     cells are epithelial (CellScape uses an epithelium mask); the intraepithelial area is
##     the area of the UC_TABLE_IE_BIN um bins those cells occupy, extraepithelial = the rest
##   - markers: protein channels become the transcripts of the matching gene(s)
##     (config/uc_cellscape_markers.csv); "positive" = >= UC_TABLE_POS_MIN transcripts
##   - mean_raw_Cell_<channel>_Mean = mean TRANSCRIPTS per cell (not an intensity);
##     the CellScape _RNA channels (CXCL10, IL6, ...) are the same genes: RNA vs RNA
##   - fractions and means with no cells below the line are NA (CellScape writes 0);
##     ratios x / 0 are Inf as in CellScape, 0 / 0 is NA
##   - not written: the Nucleus columns (no nucleus counts for segger cells), the
##     intratumoral / extratumoral columns (no tumour region in UC biopsies), mcc / cv / sec areas
##
## INPUT : xenium_<seg>_annotated.rds (04 / 04d), config/uc_density_categories.csv,
##         config/uc_cellscape_markers.csv, de-identified clinical table (UC_CLINICAL_CSV)
## OUTPUT: data/export/05uc_cellscape_style_per_core_<seg>.csv   (the table)
##         data/export/05uc_gene_mean_per_core_<seg>.csv         (mean transcripts per cell, every panel gene)
##         tables/05uc_cellscape_style_columns.csv               (what each column family means)
##         tables/05uc_cellscape_style_markers.csv               (marker -> genes found / missing)
## =============================================================================

source("config/config.R")
source("R/helpers.R")
source("R/uc_helpers.R")

UC_MARKERS_CSV      <- get0("UC_MARKERS_CSV", ifnotfound = file.path(CONFIG_DIR, "uc_cellscape_markers.csv"))
UC_TABLE_IE_K       <- get0("UC_TABLE_IE_K", ifnotfound = 10)       # nearest cells looked at
UC_TABLE_IE_FRAC    <- get0("UC_TABLE_IE_FRAC", ifnotfound = 0.5)   # share of them epithelial -> intraepithelial
UC_TABLE_IE_BIN     <- get0("UC_TABLE_IE_BIN", ifnotfound = 10)     # um, bins for the intraepithelial area
UC_TABLE_POS_MIN    <- get0("UC_TABLE_POS_MIN", ifnotfound = 1)     # transcripts for "marker positive"
UC_TABLE_PROINFL_REGEX <- get0("UC_TABLE_PROINFL_REGEX", ifnotfound = "")   # labels for ProInflammation_T_cells
UC_TABLE_CLINICAL   <- get0("UC_TABLE_CLINICAL", ifnotfound = TRUE)  # append the de-identified clinical columns
EXPORT_DIR <- file.path(PROJECT_DIR, "data", "export")
dir.create(EXPORT_DIR, showWarnings = FALSE, recursive = TRUE)

CS_TYPES <- c("All_myeloid_cells", "B_cells", "Dendritic_Cells", "Enterocytes", "Eosinophile_Granulocytes",
              "M1_Macrophages", "M2_Macrophages", "Neutrophile_Granulocytes", "Plasma_Cells", "ProInflammation_T_cells",
              "Special_Macrophages", "T_cells_CD4FOXP3", "T_cells_CD4", "T_cells_CD8FOXP3", "T_cells_CD8",
              "T_cells_GammaDelta", "unidentified")
IMM_TYPES <- setdiff(CS_TYPES, c("Enterocytes", "unidentified"))

## -----------------------------------------------------------------------
## 1. cells: cell type (CellScape names), region, marker transcripts
## -----------------------------------------------------------------------
cats <- read_uc_density_categories()
xen <- readRDS(obj_path("annotated"))
m <- uc_cell_table(xen)
counts <- GetAssayData(xen, assay = "Xenium", layer = "counts")[, rownames(m)]
rm(xen); invisible(gc())
m$category <- uc_density_category(m, counts, cats)
imm <- m$compartment == "Immune"; epi <- m$compartment == "Epithelium"

## membership: cells x cell types (All_myeloid_cells overlaps, as in CellScape)
memb <- matrix(FALSE, nrow(m), length(CS_TYPES), dimnames = list(NULL, CS_TYPES))
for (k in intersect(CS_TYPES, cats$category)) memb[, k] <- m$category %in% k
memb[, "Enterocytes"] <- epi
memb[, "unidentified"] <- !epi & !imm
memb[, "All_myeloid_cells"] <- imm & (m$category %in% c("M1_Macrophages", "M2_Macrophages", "Special_Macrophages", "Dendritic_Cells") |
                                        m$class %in% c("Macrophage", "Inflam_mono_mac", "IFN_macrophage", "DC"))
if (nzchar(UC_TABLE_PROINFL_REGEX)) memb[, "ProInflammation_T_cells"] <- imm & grepl(UC_TABLE_PROINFL_REGEX, tolower(m$label), perl = TRUE)
na_types <- c(if (!nzchar(UC_TABLE_PROINFL_REGEX)) "ProInflammation_T_cells",
              cats$category[!nzchar(cats$label_regex) & !cats$category %in% "T_cells_CD8FOXP3"],
              setdiff(IMM_TYPES, c(cats$category, "All_myeloid_cells", "ProInflammation_T_cells")))
na_types <- unique(intersect(na_types, CS_TYPES))
if (length(na_types)) message("No Xenium definition (written as NA): ", paste(na_types, collapse = ", "))
message("Cells per type: ", paste(sprintf("%s %s", CS_TYPES, format(colSums(memb), big.mark = ",")), collapse = "; "))

## intraepithelial: >= IE_FRAC of the IE_K nearest cells (same core) are epithelial
m$intra <- FALSE
for (i in split(seq_len(nrow(m)), m$core_id)) {
  if (length(i) < 3) { m$intra[i] <- epi[i]; next }
  k <- min(UC_TABLE_IE_K, length(i) - 1)
  nn <- RANN::nn2(as.matrix(m[i, c("x_um", "y_um")]), k = k + 1)$nn.idx[, -1, drop = FALSE]
  m$intra[i] <- rowMeans(matrix(epi[i][nn], nrow = length(i))) >= UC_TABLE_IE_FRAC
}
message(sprintf("Intraepithelial: %.1f%% of all cells, %.1f%% of immune cells (>= %.0f%% of the %d nearest cells epithelial)",
                100 * mean(m$intra), 100 * mean(m$intra[imm]), 100 * UC_TABLE_IE_FRAC, UC_TABLE_IE_K))

## marker transcripts per cell (cells x channels); a channel without any gene on the panel -> NA
mk <- read_config_csv(UC_MARKERS_CSV, stringsAsFactors = FALSE)
mk$pos_name[is.na(mk$pos_name)] <- ""
mk_genes <- lapply(mk$genes, function(g) trimws(unlist(strsplit(g, ";"))))
mk$genes_found <- vapply(mk_genes, function(g) { gm <- match_case(g, rownames(counts)); paste(gm[gm %in% rownames(counts)], collapse = ";") }, "")
mk$genes_missing <- vapply(mk_genes, function(g) paste(g[!match_case(g, rownames(counts)) %in% rownames(counts)], collapse = ";"), "")
save_table(mk, "05uc_cellscape_style_markers")
if (any(!nzchar(mk$genes_found))) message("Channels with no gene on the panel (NA columns): ",
                                          paste(mk$channel[!nzchar(mk$genes_found)], collapse = ", "))
if (any(nzchar(mk$genes_found) & nzchar(mk$genes_missing)))
  message("Channels with some genes missing: ", paste(sprintf("%s (no %s)", mk$channel, mk$genes_missing)[nzchar(mk$genes_found) & nzchar(mk$genes_missing)], collapse = ", "))
G <- sapply(seq_len(nrow(mk)), function(j) if (nzchar(mk$genes_found[j])) gene_sum(counts, mk_genes[[j]]) else rep(NA_real_, nrow(m)))
G <- matrix(G, nrow = nrow(m), dimnames = list(NULL, mk$channel))
pos_ch <- mk$channel[nzchar(mk$pos_name)]
P <- G[, pos_ch, drop = FALSE] >= UC_TABLE_POS_MIN
colnames(P) <- mk$pos_name[match(pos_ch, mk$channel)]

## -----------------------------------------------------------------------
## 2. per core
## -----------------------------------------------------------------------
cores <- sort(unique(m$core_id))
f_core <- factor(m$core_id, levels = cores)
csum <- function(x) {                      # column sums per core (x: vector or cells x k matrix)
  x <- as.matrix(x); x[is.na(x)] <- 0
  r <- rowsum(x * 1, f_core, reorder = FALSE)
  r[match(cores, rownames(r)), , drop = FALSE]
}
div <- function(a, b) { r <- a / b; r[is.nan(r)] <- NA; r }        # x / 0 = Inf, 0 / 0 = NA
frac <- function(a, b) { r <- a / b; r[!is.finite(r)] <- NA; r }   # share: no cells below the line = NA
REG <- c(global = "", intraepithelial = "_intraepithelial", extraepithelial = "_extraepithelial")
rmask <- list(global = rep(TRUE, nrow(m)), intraepithelial = m$intra, extraepithelial = !m$intra)

## areas
area <- vapply(cores, function(cid) { i <- m$core_id == cid; core_area_mm2(m$x_um[i], m$y_um[i]) }, numeric(1))
area_ie <- vapply(cores, function(cid) { i <- m$core_id == cid & m$intra
  if (!any(i)) 0 else core_area_mm2(m$x_um[i], m$y_um[i], bin = UC_TABLE_IE_BIN) }, numeric(1))
area_ie <- pmin(area_ie, area)
areas <- list(global = area, intraepithelial = area_ie, extraepithelial = area - area_ie)

cols <- list()
add <- function(name, v) cols[[name]] <<- as.numeric(v)

## cell numbers and areas
n_tot <- lapply(rmask, function(r) csum(r)[, 1])
n_imm <- lapply(rmask, function(r) csum(r & imm)[, 1])
n_def <- lapply(rmask, function(r) csum(r & imm & !is.na(m$category))[, 1])
add("n_cells_total", n_tot$global)
add("n_cells_total_intraepithelial", n_tot$intraepithelial)
add("n_cells_total_extraepithelial", n_tot$extraepithelial)
add("n_cells_intraepithelial_no_enterocytes", csum(m$intra & !epi)[, 1])
add("n_cells_immune_global", n_imm$global)
add("n_cells_immune_intraepithelial", n_imm$intraepithelial)
add("n_cells_immune_extraepithelial", n_imm$extraepithelial)
add("deeptissue_area_mm2", area)
add("deeptissue_area_mm2_intraepithelial", area_ie)
add("deeptissue_area_mm2_extraepithelial", area - area_ie)
add("intraepithelial_area_um2", area_ie * 1e6)
add("area_mm2", area)

## cell type counts and fractions
ct_n <- lapply(rmask, function(r) { x <- csum(memb & r); x[, na_types] <- NA; x })
for (k in CS_TYPES) add(paste0(k, "_count"), ct_n$global[, k])
for (k in CS_TYPES) for (g in c("extraepithelial", "intraepithelial")) add(paste0(k, REG[g], "_count"), ct_n[[g]][, k])
for (k in IMM_TYPES) add(paste0(k, "_fraction"), frac(ct_n$global[, k], n_imm$global))
for (k in CS_TYPES) {
  den_ie <- if (k == "Enterocytes") n_tot$intraepithelial else n_imm$intraepithelial
  add(paste0(k, "_intraepithelial_fraction"), frac(ct_n$intraepithelial[, k], den_ie))
  if (k %in% IMM_TYPES) {
    add(paste0(k, "_extraepithelial_Fraction_of_ImmuneCells"), frac(ct_n$extraepithelial[, k], n_imm$extraepithelial))
    for (g in c("intraepithelial", "extraepithelial"))
      add(paste0(k, REG[g], "_Fraction_of_definedImmuneCells"), frac(ct_n[[g]][, k], n_def[[g]]))
  }
}

## marker positive cells
na_pos <- colnames(P)[colSums(is.na(P)) > 0]          # marker gene(s) not on the panel -> NA, not 0
pos_n <- lapply(rmask, function(r) { x <- csum(P & r); x[, na_pos] <- NA; x })
for (p in colnames(P)) { add(paste0(p, "_pos_count"), pos_n$global[, p]); add(paste0(p, "_pos_fraction"), frac(pos_n$global[, p], n_tot$global)) }
pin <- list()                                     # pin[[region]][[celltype]] = cores x markers
for (g in names(REG)) for (k in CS_TYPES) { x <- csum(P & (memb[, k] & rmask[[g]])); x[, na_pos] <- NA; pin[[g]][[k]] <- x }
for (p in colnames(P)) for (k in CS_TYPES) {
  for (g in names(REG)) {
    v <- pin[[g]][[k]][, p]; if (k %in% na_types) v[] <- NA
    add(paste0(p, "_in_", k, REG[g], "_count"), v)
  }
}
for (p in colnames(P)) for (k in CS_TYPES) for (g in names(REG))
  add(paste0(p, "_in_", k, REG[g], "_fraction"), frac(cols[[paste0(p, "_in_", k, REG[g], "_count")]], ct_n[[g]][, k]))

## ratios and proportions (CellScape definitions: immune total = CD4 + CD8 + Treg + B + M1 + M2 + DC)
ratio_block <- function(x, pre) {
  cd4 <- x[, "T_cells_CD4"]; cd8 <- x[, "T_cells_CD8"]; tr <- x[, "T_cells_CD4FOXP3"]
  m1 <- x[, "M1_Macrophages"]; m2 <- x[, "M2_Macrophages"]; dc <- x[, "Dendritic_Cells"]
  add(paste0("ratio_", pre, "cd4_to_cd8"), div(cd4, cd8)); add(paste0("ratio_", pre, "tregs_to_cd4"), div(tr, cd4))
  add(paste0("ratio_", pre, "tregs_to_cd8"), div(tr, cd8)); add(paste0("ratio_", pre, "cd8_plus_cd4_to_tregs"), div(cd8 + cd4, tr))
  add(paste0("ratio_", pre, "cd4_to_tregs_plus_cd8"), div(cd4, tr + cd8)); add(paste0("ratio_", pre, "cd8_to_tregs_plus_cd4"), div(cd8, tr + cd4))
  add(paste0("ratio_", pre, "m1_to_m2"), div(m1, m2)); add(paste0("ratio_", pre, "dc_to_m1_plus_m2"), div(dc, m1 + m2))
}
props_block <- function(x, pre) {
  it <- x[, "T_cells_CD4"] + x[, "T_cells_CD8"] + x[, "T_cells_CD4FOXP3"]
  ii <- it + x[, "B_cells"] + x[, "M1_Macrophages"] + x[, "M2_Macrophages"] + x[, "Dendritic_Cells"]
  pre2 <- if (nzchar(pre)) paste0(pre, "_") else ""
  add(paste0("n_immune_total_", pre2, "count"), ii)
  for (q in list(c("cd4", "T_cells_CD4"), c("cd8", "T_cells_CD8"), c("tregs", "T_cells_CD4FOXP3"), c("bcell", "B_cells"),
                 c("m1", "M1_Macrophages"), c("m2", "M2_Macrophages"), c("dc", "Dendritic_Cells")))
    add(paste0("prop_", pre2, q[1], "_in_immune"), frac(x[, q[2]], ii))
  add(paste0("n_tcells_total_", pre2, "count"), it)
  for (q in list(c("cd4", "T_cells_CD4"), c("cd8", "T_cells_CD8"), c("tregs", "T_cells_CD4FOXP3")))
    add(paste0("prop_", pre2, q[1], "_in_tcells"), frac(x[, q[2]], it))
}
ratio_block(ct_n$global, "")
for (g in c("intraepithelial", "extraepithelial")) ratio_block(ct_n[[g]], paste0(g, "_"))
props_block(ct_n$global, "")
for (g in c("intraepithelial", "extraepithelial")) props_block(ct_n[[g]], g)
for (k in CS_TYPES) add(paste0("ratio_intra_to_extra_", k), div(ct_n$intraepithelial[, k], ct_n$extraepithelial[, k]))
for (p in colnames(P)) for (k in CS_TYPES)
  add(paste0("ratio_intra_to_extra_", p, "_in_", k), div(cols[[paste0(p, "_in_", k, "_intraepithelial_count")]],
                                                         cols[[paste0(p, "_in_", k, "_extraepithelial_count")]]))
add("ratio_intra_to_extra_n_immune_total", div(cols[["n_immune_total_intraepithelial_count"]], cols[["n_immune_total_extraepithelial_count"]]))
add("ratio_intra_to_extra_n_tcells_total", div(cols[["n_tcells_total_intraepithelial_count"]], cols[["n_tcells_total_extraepithelial_count"]]))

## mean transcripts per cell of each channel's gene(s)
na_ch <- mk$channel[!nzchar(mk$genes_found)]
mean_of <- function(mask) { s <- csum(G * mask); n <- csum(mask)[, 1]; r <- frac(s, n); r[, na_ch] <- NA; r }
mg <- mean_of(rep(TRUE, nrow(m)))
for (ch in mk$channel) add(paste0("mean_raw_Cell_", ch, "_Mean"), mg[, ch])
mct <- list()
for (g in names(REG)) for (k in CS_TYPES) { x <- mean_of(memb[, k] & rmask[[g]]); if (k %in% na_types) x[] <- NA; mct[[g]][[k]] <- x }
for (ch in mk$channel) for (k in CS_TYPES) add(paste0("mean_raw_Cell_", ch, "_Mean_in_", k), mct$global[[k]][, ch])
for (ch in mk$channel) for (k in CS_TYPES) for (g in c("intraepithelial", "extraepithelial"))
  add(paste0("mean_raw_Cell_", ch, "_Mean_in_", k, REG[g]), mct[[g]][[k]][, ch])

## densities (cells per mm^2 of the core / of the region)
dens <- function(v, g) div(v, areas[[g]])
add("n_cells_total_density_per_mm2", dens(n_tot$global, "global"))
for (g in c("intraepithelial", "extraepithelial")) add(paste0("n_cells_total", REG[g], "_density_per_mm2"), dens(n_tot[[g]], g))
add("n_cells_intraepithelial_no_enterocytes_density_per_mm2", dens(cols[["n_cells_intraepithelial_no_enterocytes"]], "intraepithelial"))
add("n_cells_immune_global_density_per_mm2", dens(n_imm$global, "global"))
for (g in c("intraepithelial", "extraepithelial")) add(paste0("n_cells_immune", REG[g], "_density_per_mm2"), dens(n_imm[[g]], g))
for (k in CS_TYPES) for (g in names(REG)) add(paste0(k, REG[g], "_density_per_mm2"), dens(ct_n[[g]][, k], g))
for (p in colnames(P)) add(paste0(p, "_pos_density_per_mm2"), dens(pos_n$global[, p], "global"))
for (p in colnames(P)) for (k in CS_TYPES) for (g in names(REG))
  add(paste0(p, "_in_", k, REG[g], "_density_per_mm2"), dens(cols[[paste0(p, "_in_", k, REG[g], "_count")]], g))
add("n_immune_total_density_per_mm2", dens(cols[["n_immune_total_count"]], "global"))
add("n_tcells_total_density_per_mm2", dens(cols[["n_tcells_total_count"]], "global"))
for (g in c("intraepithelial", "extraepithelial")) {
  add(paste0("n_immune_total_", g, "_density_per_mm2"), dens(cols[[paste0("n_immune_total_", g, "_count")]], g))
  add(paste0("n_tcells_total_", g, "_density_per_mm2"), dens(cols[[paste0("n_tcells_total_", g, "_count")]], g))
}

## Xenium-only columns
ntx <- Matrix::colSums(counts)
add("xenium_n_transcripts_total", csum(ntx)[, 1])
add("xenium_median_transcripts_per_cell", vapply(split(ntx, f_core), stats::median, numeric(1))[cores])
add("xenium_mean_cell_area_um2", if ("cell_area" %in% colnames(m)) frac(csum(m$cell_area)[, 1], n_tot$global) else NA)

## -----------------------------------------------------------------------
## 3. write
## -----------------------------------------------------------------------
xslide <- m$slide_id[match(cores, m$core_id)]
nm <- uc_cellscape_names(cores, xslide)
out <- cbind(nm[, c("slide", "tma_core", "TMA_Sector_join", "Koordinate_join")], as.data.frame(cols, check.names = FALSE),
             xenium_slide = nm$xenium_slide, xenium_slide_id = xslide, xenium_core_id = cores,
             xenium_segmentation = SEGMENTATION)
if (isTRUE(UC_TABLE_CLINICAL)) {
  cl <- read_uc_clinical()
  if (!is.null(cl)) {
    ct <- uc_core_table(m)[cores, , drop = FALSE]
    jc <- join_uc_clinical(ct, cl)
    if (!is.null(jc)) {
      jc <- jc[cores, setdiff(colnames(jc), c("core_id", UC_IDENTIFIER_COLS)), drop = FALSE]
      out <- cbind(out, jc)
      message("Clinical columns appended (de-identified only): ", paste(colnames(jc), collapse = ", "))
    }
  }
}
out <- out[order(nm$order), , drop = FALSE]
f <- file.path(EXPORT_DIR, sprintf("05uc_cellscape_style_per_core_%s.csv", SEGMENTATION))
utils::write.csv(out, f, row.names = FALSE, na = "NA")
message("CellScape-style table: ", nrow(out), " cores x ", ncol(out), " columns -> ", f)

## mean transcripts per cell of every panel gene, per core
ind <- Matrix::sparseMatrix(i = seq_len(nrow(m)), j = as.integer(f_core), x = 1, dims = c(nrow(m), length(cores)))
gm <- as.matrix(counts %*% ind); gm <- sweep(gm, 2, pmax(Matrix::colSums(ind), 1), "/")
gtab <- cbind(nm[, c("slide", "tma_core")], xenium_core_id = cores, n_cells = as.integer(Matrix::colSums(ind)),
              as.data.frame(t(gm), check.names = FALSE))[order(nm$order), , drop = FALSE]
f2 <- file.path(EXPORT_DIR, sprintf("05uc_gene_mean_per_core_%s.csv", SEGMENTATION))
utils::write.csv(gtab, f2, row.names = FALSE)
message("Mean transcripts per cell, ", nrow(counts), " genes -> ", f2)

dict <- data.frame(columns = c(
  "slide / tma_core / TMA_Sector_join / Koordinate_join", "n_cells_total(_intraepithelial/_extraepithelial)",
  "n_cells_immune_*", "deeptissue_area_mm2 / area_mm2", "deeptissue_area_mm2_intraepithelial / intraepithelial_area_um2",
  "<celltype>_count", "Enterocytes", "All_myeloid_cells", "unidentified", "ProInflammation_T_cells",
  "T_cells_CD4 / _CD8 / _CD4FOXP3 / _CD8FOXP3 / _GammaDelta",
  "<celltype>_fraction", "<celltype>_intraepithelial_fraction", "<celltype>_extraepithelial_Fraction_of_ImmuneCells",
  "<celltype>_<region>_Fraction_of_definedImmuneCells", "<marker>_pos_count / _fraction",
  "<marker>_in_<celltype>(_<region>)_count / _fraction", "ratio_* / prop_* / n_immune_total / n_tcells_total",
  "ratio_intra_to_extra_*", "mean_raw_Cell_<channel>_Mean(_in_<celltype>(_<region>))", "*_density_per_mm2", "xenium_*",
  "NA"),
  xenium_meaning = c(
    "CellScape core names from the Xenium core_id (slide = the CellScape slide UC_CELLSCAPE_SLIDE + Sector; the Xenium slide is in xenium_slide)",
    sprintf("all cells / intraepithelial (>= %.0f%% of the %d nearest cells epithelial) / the rest", 100 * UC_TABLE_IE_FRAC, UC_TABLE_IE_K),
    "cells of the immune compartment (04 lineage, corrected by the label)",
    "tissue area of the core: occupied 20 um bins (holes and torn edges not counted)",
    sprintf("occupied %d um bins of the intraepithelial cells; extraepithelial = core area - intraepithelial area", UC_TABLE_IE_BIN),
    "cells of that type (config/uc_density_categories.csv on the 04 labels)",
    "all epithelial cells", "macrophages, monocytes and DCs (overlaps M1 / M2 / Special / DC)",
    "cells neither epithelial nor immune (stroma, unclear)",
    if (nzchar(UC_TABLE_PROINFL_REGEX)) paste0("immune labels matching /", UC_TABLE_PROINFL_REGEX, "/") else "not defined for Xenium -> NA",
    sprintf("CD4 = T cells without CD8A / CD8B; FOXP3 >= %g transcript(s) -> FOXP3 types; TRDC >= %s -> GammaDelta",
            UC_DENSITY_FOXP3_MIN, format(UC_DENSITY_GD_TRDC_MIN)),
    "count / n_cells_immune_global", "intraepithelial count / n_cells_immune_intraepithelial (Enterocytes: / n_cells_total_intraepithelial)",
    "extraepithelial count / n_cells_immune_extraepithelial", "region count / immune cells of the region with a cell type",
    sprintf("cells with >= %g transcript(s) of the marker gene(s) (config/uc_cellscape_markers.csv); fraction of all cells", UC_TABLE_POS_MIN),
    "positive cells of that type (and region); fraction of the cells of that type",
    "CellScape definitions on the counts (immune total = CD4 + CD8 + Treg + B + M1 + M2 + DC; T cells = CD4 + CD8 + Treg)",
    "intraepithelial / extraepithelial count",
    "mean TRANSCRIPTS per cell of the channel's gene(s) (CellScape: mean intensity, or RNA probe signal for _RNA channels)",
    "count / area of the core or of the region", "Xenium-only QC: transcripts, median transcripts per cell, cell area",
    "no cells below the line, gene not on the panel, or no Xenium definition (CellScape writes 0 for empty fractions)"))
save_table(dict, "05uc_cellscape_style_columns")
message("Done.")
