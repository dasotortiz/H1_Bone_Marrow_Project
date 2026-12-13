# ==============================================================================
# H1-10 RNA vs ACCESSIBILITY OF EACH PEAK IN THE H1FX WINDOW (Xpand multiome)
# ==============================================================================
# One scatterplot per ATAC peak in the H1FX window (gene +/- extend_bp).
# Each point is one sample x cell-type group:
#   x = accessibility of the peak: peak counts summed over the group's cells,
#       divided by the group's total ATAC counts (log1p CPM)
#   y = H1-10 expression: AggregateExpression pseudobulk (log-normalised)
# Groups are kept if they have >= min_cells_per_sample cells, and cell types
# if >= min_samples_per_celltype samples pass (same thresholds as the
# TF ~ H1-10 script, correlation_plot_rna_rna_final.R; here the cell filter is
# applied per sample x cell-type group).
# Panel strips show the peak location (Downstream / Promoter / Upstream) and
# coordinates; the selected TFs with a motif site in each peak are in the
# motif_TFs column of the output tables.
#
# Statistics, per peak: two-sided Spearman cor.test with the asymptotic
# t approximation (exact = FALSE), as in the TF ~ H1-10 script; BH adjustment
# across the peaks of the window only. Each sample contributes one point per
# cell type, and these repeated donor observations are treated as independent
# (no donor term).
# No explicit handling of missing or constant values: groups without a match
# in both assays are dropped by the joins, and a constant variable would give
# NA for Rho and the p-value.
#
# Input : Xpand_atac_preprocessed.rds (from preprocessing_atac.R)
# Output: H1-10_RNA_vs_peak_accessibility.pdf
#         H1-10_RNA_vs_peak_accessibility_values.csv (values behind each point)
#         H1-10_RNA_vs_peak_accessibility_rho.csv    (Rho, p-value and FDR per peak)

# ==============================================================================
# 0. PACKAGES
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

# ==============================================================================
# 1. SETTINGS
# ==============================================================================
project_dir <- "/home/x_vazquem/workspace/h1_project"
outdir      <- file.path(project_dir, "results_final_final")

target_gene <- "H1-10"   # name in the RNA assay
anno_gene   <- "H1FX"    # name in the ATAC gene annotation (older Ensembl)
extend_bp   <- 2000      # window: H1FX +/- extend_bp, as in the coverage plot

# TFs whose motif sites are listed in the panel titles
motif_tfs <- c("ZBTB18", "RFX5", "MAZ", "EBF1", "ZNF680", "ZNF667")

# Cell types used as points; add "HSC", "MPP" for the whole lineage
correlation_celltypes <- c("CLP", "ProB", "PreB")
colors_celltypes <- c(HSC = "#00441B", MPP = "#00AF99", CLP = "#98D9E9",
                      ProB = "#0081C9", PreB = "#001588")

# Metadata column with the sample of each cell (derived from the barcode
# prefix if the column does not exist)
sample_col <- "sample_id"

# Pseudobulk QC - same thresholds as correlation_plot_rna_rna_final.R
min_cells_per_sample     <- 30
min_samples_per_celltype <- 3

# ==============================================================================
# 2. LOAD THE DATA
# ==============================================================================
xpand <- readRDS(file.path(outdir, "seurats/Xpand_atac_preprocessed.rds"))

if (!sample_col %in% colnames(xpand@meta.data)) {
  # preprocessing.R barcodes carry the sample as prefix: "_MO291_AAAC..."
  xpand[[sample_col]] <- sub("^_([^_]+)_.*$", "\\1", colnames(xpand))
}

# One counts layer for RNA (Assay5 can hold one layer per sample)
if (length(Layers(xpand[["RNA"]], search = "counts")) > 1) {
  xpand[["RNA"]] <- JoinLayers(xpand[["RNA"]])
}

# ==============================================================================
# 3. PEAKS OF THE WINDOW AND THE SELECTED TFs WITH A MOTIF IN EACH
# ==============================================================================
# Window built from plain coordinates (avoids the hg38 / GRCh38 genome-label clash)
h1_span <- range(Annotation(xpand)[Annotation(xpand)$gene_name == anno_gene])
region  <- GRanges(as.character(seqnames(h1_span)),
                   IRanges(start(h1_span) - extend_bp, end(h1_span) + extend_bp))

peaks_in_window <- subsetByOverlaps(StringToGRanges(rownames(xpand[["ATAC"]])), region)
peak_names      <- GRangesToString(peaks_in_window)   # same format as the ATAC rownames
message(length(peak_names), " peaks in the window: ", paste(peak_names, collapse = ", "))

# Selected TFs with at least one motif site in each peak
# (all JASPAR matrices of each TF, matched by exact name)
motif_names <- trimws(unlist(Motifs(xpand)@motif.names))   # names = motif IDs, values = TF names
peak_tfs <- vapply(seq_along(peaks_in_window), function(i) {
  hit <- motif_tfs[vapply(motif_tfs, function(tf) {
    ids <- intersect(names(motif_names)[motif_names == tf], names(Motifs(xpand)@positions))
    any(vapply(ids, function(id)
      overlapsAny(peaks_in_window[i], Motifs(xpand)@positions[[id]], ignore.strand = TRUE),
      logical(1)))
  }, logical(1))]
  if (length(hit) == 0) "no selected motif" else paste(hit, collapse = ", ")
}, character(1))

# Location of each peak relative to the H1-10 TSS (strand-aware):
# Promoter = contains the TSS, Upstream = 5' of the TSS, Downstream = 3' of it
h1_strand <- as.character(strand(h1_span))
if (!h1_strand %in% c("+", "-")) stop("H1FX annotation has no strand; cannot call upstream/downstream.")
tss <- if (h1_strand == "-") end(h1_span) else start(h1_span)

peak_location <- ifelse(
  start(peaks_in_window) <= tss & end(peaks_in_window) >= tss, "Promoter",
  ifelse((start(peaks_in_window) > tss) == (h1_strand == "-"), "Upstream", "Downstream")
)

peak_info <- tibble(peak_index = seq_along(peak_names),
                    peak       = peak_names,
                    Location   = factor(peak_location, levels = c("Downstream", "Promoter", "Upstream")),
                    motif_TFs  = peak_tfs)
print(peak_info)

# ==============================================================================
# 4. QC: SAMPLE x CELL-TYPE GROUPS WITH ENOUGH CELLS
# ==============================================================================
cell_meta <- tibble(cell      = colnames(xpand),
                    Sample_ID = as.character(xpand@meta.data[[sample_col]]),
                    Cell_Type = as.character(xpand$annotation_2))

valid_pairs <- cell_meta %>%
  filter(Cell_Type %in% correlation_celltypes) %>%
  count(Sample_ID, Cell_Type, name = "n_cells") %>%
  filter(n_cells >= min_cells_per_sample)

valid_celltypes <- valid_pairs %>%
  count(Cell_Type, name = "n_samples") %>%
  filter(n_samples >= min_samples_per_celltype) %>%
  pull(Cell_Type)

valid_pairs <- valid_pairs %>% filter(Cell_Type %in% valid_celltypes)
print(valid_pairs)

cells_keep <- cell_meta %>%
  semi_join(valid_pairs, by = c("Sample_ID", "Cell_Type")) %>%
  pull(cell)
if (length(cells_keep) == 0) stop("No cells passed the pseudobulk QC filter.")

xpand_sub <- subset(xpand, cells = cells_keep)
rm(xpand); gc()

# ==============================================================================
# 5. H1-10 RNA PSEUDOBULK
# ==============================================================================
agg_rna <- AggregateExpression(
  xpand_sub,
  assays        = "RNA",
  group.by      = c("annotation_2", sample_col),
  return.seurat = TRUE
)

rna_values <- tibble(
  Cell_Type = as.character(agg_rna$annotation_2),
  Sample_ID = as.character(agg_rna@meta.data[[sample_col]]),
  H1_10_RNA = as.numeric(FetchData(agg_rna, vars = target_gene)[, 1])
)

# ==============================================================================
# 6. PEAK ACCESSIBILITY PER GROUP: SUMMED COUNTS -> log1p(CPM)
# ==============================================================================
# One peak in one cell is mostly 0/1/2 reads, so reads are pooled per group
# first; the library size is the group's total counts over ALL peaks.
atac_counts <- GetAssayData(xpand_sub, assay = "ATAC", layer = "counts")
group_id    <- paste(xpand_sub@meta.data[[sample_col]], xpand_sub$annotation_2, sep = "|")
design      <- fac2sparse(group_id)   # groups x cells indicator matrix

summed   <- as.matrix(atac_counts[peak_names, , drop = FALSE] %*% t(design))   # peaks x groups
lib_size <- as.vector(design %*% colSums(atac_counts))
peak_acc <- log1p(sweep(summed, 2, lib_size, "/") * 1e6)
rm(atac_counts); gc()

atac_values <- as.data.frame(t(peak_acc), check.names = FALSE) %>%
  rownames_to_column("group") %>%
  separate(group, into = c("Sample_ID", "Cell_Type"), sep = "\\|") %>%
  pivot_longer(all_of(peak_names), names_to = "peak", values_to = "Peak_ATAC")

# ==============================================================================
# 7. JOIN RNA AND ATAC, RHO PER PEAK
# ==============================================================================
plot_values_all <- atac_values %>%
  inner_join(rna_values, by = c("Sample_ID", "Cell_Type")) %>%
  inner_join(peak_info, by = "peak")

n_matched <- nrow(distinct(plot_values_all, Sample_ID, Cell_Type))
if (n_matched < nrow(rna_values)) {
  warning(nrow(rna_values) - n_matched,
          " RNA pseudobulk group(s) had no matching ATAC group (sample / cell-type names differ?).")
}

# Rho, p-value and FDR per peak. Two-sided Spearman cor.test, asymptotic
# (exact = FALSE), as in the TF ~ H1-10 script; BH across the peaks of the
# window. The sample x cell-type groups are treated as independent points.
rho_table <- plot_values_all %>%
  group_by(peak_index, peak, Location, motif_TFs) %>%
  summarise(n_groups = n(),
            Rho      = cor(Peak_ATAC, H1_10_RNA, method = "spearman"),
            PValue   = cor.test(Peak_ATAC, H1_10_RNA, method = "spearman", exact = FALSE)$p.value,
            .groups  = "drop") %>%
  mutate(FDR = p.adjust(PValue, method = "BH"))
print(rho_table)

write_csv(plot_values_all, file.path(outdir, "H1-10_RNA_vs_peak_accessibility_values.csv"))
write_csv(rho_table,       file.path(outdir, "H1-10_RNA_vs_peak_accessibility_rho.csv"))

# ==============================================================================
# 8. SCATTERPLOTS: ONE PANEL PER PEAK, STACKED IN A COLUMN (shared x and y)
# ==============================================================================
shape_pool <- c(16, 17, 15, 18, 3, 7, 8, 0, 1, 2, 4, 5, 6, 9, 10, 11)

# Panels ordered Downstream -> Promoter -> Upstream (top -> bottom)
peak_levels <- peak_info$peak[order(peak_info$Location)]

plot_values <- plot_values_all %>%
  mutate(peak      = factor(peak, levels = peak_levels),
         Cell_Type = factor(Cell_Type, levels = correlation_celltypes),
         Sample_ID = factor(Sample_ID))

# Rho and FDR of each panel (from rho_table), drawn top-left
panel_labels <- rho_table %>%
  mutate(peak  = factor(peak, levels = peak_levels),
         label = sprintf(" Rho = %.2f\n FDR = %.2g", Rho, FDR))   # leading space: margin from the left

sample_shapes <- setNames(rep(shape_pool, length.out = nlevels(plot_values$Sample_ID)),
                          levels(plot_values$Sample_ID))

# Common axis limits and breaks, so every panel has the same x and y scale
x_limits <- range(plot_values$Peak_ATAC, na.rm = TRUE)
y_limits <- range(plot_values$H1_10_RNA, na.rm = TRUE)
x_breaks <- pretty(x_limits)
y_breaks <- pretty(y_limits)

figure_3f <- ggplot(plot_values, aes(x = Peak_ATAC, y = H1_10_RNA)) +
  geom_point(aes(color = Cell_Type, shape = Sample_ID), size = 3) +
  geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed", se = FALSE) +
  geom_text(data = panel_labels, aes(x = -Inf, y = Inf, label = label),
            hjust = 0, vjust = 1.2, size = 5) +
  scale_color_manual(values = colors_celltypes, breaks = correlation_celltypes, drop = FALSE) +
  scale_shape_manual(values = sample_shapes, drop = FALSE) +
  scale_x_continuous(breaks = x_breaks) +
  scale_y_continuous(breaks = y_breaks) +
  # coord limits (not scale limits) so geom_smooth keeps all its points
  coord_cartesian(xlim = range(x_limits, x_breaks), ylim = range(y_limits, y_breaks)) +
  # Two boxed strips above each panel: location (bold) and peak coordinates (grey).
  # Shared x scale, so the x axis is drawn only under the bottom panel
  ggh4x::facet_wrap2(vars(Location, peak), ncol = 1,
                     strip = ggh4x::strip_themed(
                       by_layer_x = TRUE,
                       text_x     = ggh4x::elem_list_text(face   = c("bold", "plain"),
                                                          size   = c(16, 12),
                                                          colour = c("black", "grey40")))) +
  labs(x = "ATAC accessibility", y = paste(target_gene, "expression"), color = "", shape = "") +
  theme_classic(base_size = 14) +
  theme(strip.background = element_rect(colour = "black", fill = "white", linewidth = 0.5),  # box around the strips
        axis.text        = element_text(size = 16),
        axis.title       = element_text(size = 16),
        legend.text      = element_text(size = 16),
        panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),     # box around each panel
        axis.line        = element_blank(),                                               # the border replaces the axis lines
        panel.spacing    = unit(0.8, "lines"))                                            # gap between panels

ggsave(file.path(outdir, "H1-10_RNA_vs_peak_accessibility.pdf"), plot = figure_3f,
       width = 6.5, height = 4 * nrow(peak_info), device = "pdf")
