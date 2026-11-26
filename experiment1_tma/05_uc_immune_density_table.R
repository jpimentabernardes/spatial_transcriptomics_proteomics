## =============================================================================
## 05_uc_immune_density_table.R
##
## UC biopsies, after 04 / 04d: one row per core with the density (cells per mm^2
## of tissue) of each immune population, in the layout of the CellScape tables:
##
##   slide  tma_core  TMA_Sector_join  Koordinate_join  B_cells_density_per_mm2 ...
##   FL0035SectorA  A_1-c  A  1c  17.7 ...
##
## Populations come from the 04 / 04d cell type labels, mapped in
## config/uc_density_categories.csv (category, regular expression on the label --
## edit it to change what counts as e.g. M1 / M2 macrophages). On top of the labels:
##   - CD4 is not on the panel: T cells WITHOUT CD8A / CD8B count as CD4; a generic
##     "T_cell" label is split by CD8A / CD8B (>= 1 transcript = CD8)
##   - FOXP3: CD4 / CD8 T cells with >= UC_DENSITY_FOXP3_MIN FOXP3 transcripts go to
##     T_cells_CD4FOXP3 / T_cells_CD8FOXP3 (as a FOXP3 stain would); the Treg label is CD4FOXP3
##   - optional gene rules per category (columns require_all / require_any of the csv: genes
##     separated by ";", each needing >= 1 transcript in the cell); rows with gene rules are
##     assigned FIRST, so e.g. Special_Macrophages takes its cells before M1 / M2 get the rest.
##     Special_Macrophages (CellScape: CD68+ CD163+ CD11c+) is a PROXY: CD68 and CD11c (ITGAX)
##     are not on the panel -> macrophage / monocyte labels with CD163 or VSIG4 (CD68 / CD163
##     macrophage marker) and a CD11c-like antigen-presenting signal (CD86 / CD80 / CD83 / FCER1A)
##   - a category with an empty regex is written as NA
## Each cell is counted once (first matching category: gene-rule rows, then the csv order).
##
## Area = tissue area of the core from the cells (occupied 20 um bins), so holes and
## torn edges are not counted; CellScape may use the annotated core area instead --
## compare ratios between cores rather than absolute numbers if they differ.
##
## slide = the CellScape slide (UC_CELLSCAPE_SLIDE, FL0035) + "Sector" + sector -> FL0035SectorA ... D,
## as in the CellScape tables (the Xenium slides FL0033 / FL0034 are in the counts table);
## tma_core = <sector>_<number>-<letter> (A_1-c), from the core_id.
##
## INPUT : xenium_<seg>_annotated.rds (04 / 04d), config/uc_density_categories.csv
## OUTPUT: data/export/05uc_immune_densities_per_core_<seg>.csv   (the table)
##         tables/05uc_immune_density_label_mapping.csv            (which label went where -- check it)
##         tables/05uc_immune_density_counts_per_core_<seg>.csv    (cell counts and area behind the densities)
## =============================================================================

source("config/config.R")
source("R/helpers.R")
source("R/uc_helpers.R")

EXPORT_DIR <- file.path(PROJECT_DIR, "data", "export")
dir.create(EXPORT_DIR, showWarnings = FALSE, recursive = TRUE)

## settings UC_DENSITY_CATEGORIES_CSV / _SLIDE_IDS / _FOXP3_MIN / _SPLIT_CD8: R/uc_helpers.R
cats <- read_uc_density_categories()
xen <- readRDS(obj_path("annotated"))
m <- uc_cell_table(xen)
counts <- GetAssayData(xen, assay = "Xenium", layer = "counts")[, rownames(m)]
rm(xen); invisible(gc())

## -----------------------------------------------------------------------
## 1. category per cell (immune cells only; first matching row of the csv wins)
## -----------------------------------------------------------------------
imm <- m$compartment == "Immune"
m$category <- uc_density_category(m, counts, cats)

map <- m[imm, ] |> count(label, category = ifelse(is.na(category), "(not counted)", category), name = "n_cells") |>
  arrange(category, desc(n_cells))
save_table(map, "05uc_immune_density_label_mapping")
message("Immune labels -> categories (check tables/05uc_immune_density_label_mapping.csv; edit ",
        basename(UC_DENSITY_CATEGORIES_CSV), " to change):")
print(as.data.frame(map |> group_by(category) |> summarise(n_cells = sum(n_cells), labels = paste(unique(label), collapse = ", "))),
      row.names = FALSE, right = FALSE)
empty <- cats$category[!nzchar(cats$label_regex) & !cats$category %in% c("T_cells_CD8FOXP3")]
if (length(empty)) message("No labels defined for: ", paste(empty, collapse = ", "), " -> NA in the table.")

## -----------------------------------------------------------------------
## 2. densities per core
## -----------------------------------------------------------------------
cores <- sort(unique(m$core_id))
area <- vapply(cores, function(cid) { i <- m$core_id == cid; core_area_mm2(m$x_um[i], m$y_um[i]) }, numeric(1))
cnt <- as.data.frame.matrix(table(factor(m$core_id, levels = cores), factor(m$category, levels = cats$category)))
dens <- sweep(as.matrix(cnt), 1, area, "/")
dens[, cats$category[!nzchar(cats$label_regex) & !cats$category %in% "T_cells_CD8FOXP3"]] <- NA
xslide <- m$slide_id[match(cores, m$core_id)]
nm <- uc_cellscape_names(cores, xslide)
out <- nm[, c("slide", "tma_core", "TMA_Sector_join", "Koordinate_join")]
for (c in cats$category) out[[paste0(c, "_density_per_mm2")]] <- dens[, c]
o <- order(nm$order)
out <- out[o, ]
f <- file.path(EXPORT_DIR, sprintf("05uc_immune_densities_per_core_%s.csv", SEGMENTATION))
utils::write.csv(out, f, row.names = FALSE, na = "NA")
message("Density table (", nrow(out), " cores) -> ", f)
qc <- data.frame(core_id = cores, xenium_slide = nm$xenium_slide, xenium_slide_id = xslide, tma_core = nm$tma_core, area_mm2 = round(area, 4),
                 n_cells = as.integer(table(factor(m$core_id, levels = cores))), cnt, check.names = FALSE)[o, ]
save_table(qc, paste0("05uc_immune_density_counts_per_core_", SEGMENTATION))
print(utils::head(out, 3), row.names = FALSE)
message("Done.")
