## =============================================================================
## 06_uc_fig3_export.R
##
## Per-cell input for 06_uc_fig3_spatial_panels.py from the UC Seurat object:
## label, niche, core, position and the raw counts.
##
## The niches are NOT recomputed: they come from the 05_uc_insights.R run whose
## per-core tables were used (data/processed/05uc_core_features.rds). k-means there
## has no fixed seed, so a new run could renumber N1-N8. The top labels per niche
## are printed below -- N3 should be inflamed / metaplastic epithelium and N8
## immune-dense lamina propria.
##
## INPUT : xenium_<seg>_annotated.rds (UC slides), data/processed/05uc_core_features.rds
## OUTPUT: data/export/06uc_fig3/cells.csv.gz   cell, core_id, label, compartment, niche, x_um, y_um
##         data/export/06uc_fig3/counts.mtx.gz  genes x cells (raw counts), genes.txt, cells.txt
##
## Run:   Rscript 06_uc_fig3_export.R
## =============================================================================

source("config/config.R")
source("R/helpers.R")
source("R/uc_helpers.R")

out <- file.path(PROJECT_DIR, "data", "export", "06uc_fig3")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
nf <- file.path(PROCESSED_DIR, "05uc_core_features.rds")
if (!file.exists(nf)) stop(nf, " not found -- the niches come from 05_uc_insights.R (Aim 2).")
niche <- readRDS(nf)$niche
message("Niches from ", nf, " (", format(file.info(nf)$mtime), "): ", format(length(niche), big.mark = ","), " cells")

xen <- readRDS(obj_path("annotated"))
m <- uc_cell_table(xen)
m$niche <- unname(niche[rownames(m)])
message(sprintf("Cells: %s in the UC cores, %s with a niche", format(nrow(m), big.mark = ","),
                format(sum(!is.na(m$niche)), big.mark = ",")))
if (mean(!is.na(m$niche)) < 0.9) warning("Fewer than 90% of the cells have a niche -- is the object the one 05_uc_insights.R used?")

## what is each niche? (check N3 / N8 against the per-core findings)
tt <- m[!is.na(m$niche), ] |> dplyr::count(niche, label) |> dplyr::group_by(niche) |>
  dplyr::mutate(pct = 100 * n / sum(n)) |> dplyr::slice_max(pct, n = 4) |>
  dplyr::summarise(top_labels = paste(sprintf("%s %.0f%%", label, pct), collapse = ", "), .groups = "drop")
print(as.data.frame(tt), row.names = FALSE, right = FALSE)
lc <- m |> dplyr::count(compartment, label) |> dplyr::arrange(compartment, dplyr::desc(n))
message("Labels per compartment (", length(unique(m$label)), " labels):")
for (cp in unique(lc$compartment)) message("  ", cp, ": ", paste(lc$label[lc$compartment == cp], collapse = ", "))

cells <- data.frame(cell = rownames(m), core_id = m$core_id, label = m$label, compartment = m$compartment, niche = m$niche,
                    x_um = round(m$x_um, 2), y_um = round(m$y_um, 2))
gz <- gzfile(file.path(out, "cells.csv.gz"), "w"); utils::write.csv(cells, gz, row.names = FALSE, na = ""); close(gz)

counts <- GetAssayData(xen, assay = "Xenium", layer = "counts")[, rownames(m)]
rm(xen); invisible(gc())
f <- file.path(out, "counts.mtx")
invisible(Matrix::writeMM(counts, f))
gzip_file <- function(p) { con_in <- file(p, "rb"); con_out <- gzfile(paste0(p, ".gz"), "wb")
  while (length(b <- readBin(con_in, "raw", 1e8))) writeBin(b, con_out); close(con_in); close(con_out); unlink(p) }
gzip_file(f)
writeLines(rownames(counts), file.path(out, "genes.txt"))
writeLines(colnames(counts), file.path(out, "cells.txt"))
message("-> ", out, " (", nrow(counts), " genes x ", format(ncol(counts), big.mark = ","), " cells)")
