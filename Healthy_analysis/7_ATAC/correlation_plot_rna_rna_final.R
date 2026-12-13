# ==============================================================================
# TF ~ H1-10 PSEUDOBULK CORRELATIONS (same method as the H1 x TF correlation script)
# ==============================================================================
# For every lineage x dataset, Spearman correlation between H1-10 and every
# JASPAR2024 TF on pseudobulked expression, computed exactly as before:
#   - cells of the dataset and of the lineage's cell types
#   - keep samples with >= min_cells_per_sample cells in ALL the lineage's
#     cell types; skip the lineage x dataset if < min_samples such samples
#   - AggregateExpression by cell type x sample (by sample if 1 cell type)
#   - Spearman cor.test per H1 x gene pair, BH per H1 gene across all genes
#     tested in that lineage x dataset
# All 7 H1 genes are still tested so the BH correction runs over the same
# genes as the original (identical FDR); only H1-10 is kept afterwards.
# The pseudobulk values are saved too, so each correlation can be plotted.
#
# Input : all_datasets_merged.rds, JASPAR2024_TFs.rds,
#         early_progenitors_out_TFs.rds (previous results, for a cross-check)
# Output: TF_H1-10_correlations.rds / .csv  (all TFs, every lineage x dataset)
#         TF_H1-10_pseudobulk_values.rds    (values behind each correlation, selected TFs)
#         TF_H1-10_scatter_<lineage>.pdf    (selected TFs vs H1-10, one panel per dataset)

# ==============================================================================
# 0. PACKAGES
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(purrr)
  library(stringr)
  library(patchwork)
})

# ==============================================================================
# 1. SETTINGS
# ==============================================================================
project_dir <- "/home/x_vazquem/workspace/h1_project"
merged_path   <- file.path(project_dir, "data/all_datasets_merged.rds")
tf_list_path  <- file.path(project_dir, "data/JASPAR2024_TFs.rds")
previous_path <- file.path(project_dir, "results_final_final/corr_early_progenitors_only_TFs.rds")
outdir        <- "/home/x_vazquem/workspace/h1_project/results_final_final"

target_gene <- "H1-10"
h1_genes    <- c("H1-0", "H1-1", "H1-2", "H1-3", "H1-4", "H1-5", "H1-10")   # all tested, for identical BH

lineage_defs <- list(
  early_progenitors         = c("HSC", "MPP"),
  Lymphocytes               = c("CLP", "ProB", "PreB"),
  Erythrocytes              = c("MEP", "ERP"),
  Monocytes_Dendritic_cells = c("MDP"),
  Eo_B_Mast                 = c("GMP", "Eo/B/Mast")
)
dataset_order <- c("Xpand", "Ainciburu", "Li", "HCA")

# Pseudobulk filters - same as the original script
min_cells_per_sample <- 30
min_samples          <- 3

# Selected TFs: pseudobulk values saved and plotted against H1-10
selected_tfs     <- c("ZBTB18", "RFX5", "MAZ", "EBF1", "ZNF680", "ZNF667")
plot_lineage     <- "Lymphocytes"
colors_celltypes <- c(HSC = "#00441B", MPP = "#00AF99", CLP = "#98D9E9",
                      ProB = "#0081C9", PreB = "#001588")

# ==============================================================================
# 2. CORRELATION FUNCTION (unchanged from the original script)
# ==============================================================================
compute_h1_correlations <- function(expr, h1_genes, all_genes) {
  # Keep only numeric columns
  expr <- expr[, sapply(expr, is.numeric), drop = FALSE]
  # All combinations of H1 and genes
  cors <- expand.grid(H1 = h1_genes, Gene = colnames(expr), stringsAsFactors = FALSE)
  # Correlation and p-value for each pair
  cors_stats <- mapply(function(h1, g) {
    if (h1 %in% colnames(expr) && g %in% colnames(expr)) {
      test <- cor.test(expr[[h1]], expr[[g]], method = "spearman", exact = FALSE)
      c(Correlation = as.numeric(test$estimate), PValue = test$p.value)
    } else {
      c(Correlation = NA, PValue = NA)
    }
  }, h1 = cors$H1, g = cors$Gene)
  cors$Correlation <- cors_stats["Correlation", ]
  cors$PValue      <- cors_stats["PValue", ]
  # BH per H1 gene (within this lineage x dataset)
  cors %>%
    group_by(H1) %>%
    mutate(FDR = p.adjust(PValue, method = "BH")) %>%
    ungroup()
}

# ==============================================================================
# 3. LOAD THE DATA
# ==============================================================================
all_datasets <- readRDS(merged_path)
tf_list      <- readRDS(tf_list_path)
all_genes    <- c(tf_list, h1_genes)
datasets     <- unique(all_datasets$Dataset)

# ==============================================================================
# 4. PSEUDOBULK + CORRELATIONS PER LINEAGE x DATASET
# ==============================================================================
cor_list <- list()
pb_list  <- list()

for (lin_name in names(lineage_defs)) {
  celltypes <- lineage_defs[[lin_name]]

  for (ds in datasets) {
    message("Analyzing ", ds, " / ", lin_name)

    # Cells of this dataset and lineage
    meta <- all_datasets@meta.data[which(all_datasets$Dataset == ds &
                                         all_datasets$annotation_2 %in% celltypes),
                                   c("sample", "annotation_2")]
    if (nrow(meta) == 0) {
      message("Skipping: no cells of ", lin_name, " in ", ds)
      next
    }

    # Samples with >= min_cells_per_sample cells in ALL the lineage's cell types
    valid_samples <- meta %>%
      count(sample, annotation_2) %>%
      filter(n >= min_cells_per_sample) %>%
      group_by(sample) %>%
      summarise(n_celltypes = n_distinct(annotation_2), .groups = "drop") %>%
      filter(n_celltypes == length(celltypes)) %>%
      pull(sample)

    if (length(valid_samples) < min_samples) {
      message("Skipping: not enough samples (", min_samples, ") with >=", min_cells_per_sample,
              " cells in ALL cell types in ", ds, " / ", lin_name)
      next
    }

    subset_obj <- subset(all_datasets, cells = rownames(meta)[meta$sample %in% valid_samples])

    # Pseudobulk: by cell type x sample, or by sample if the lineage has one cell type
    group_vars <- if (length(celltypes) > 1) c("annotation_2", "sample") else "sample"
    agg_obj    <- AggregateExpression(subset_obj, group.by = group_vars, return.seurat = TRUE)
    expr_data  <- FetchData(agg_obj, vars = c(all_genes, group_vars))
    if (length(celltypes) > 1) {
      expr_data <- expr_data %>%
        mutate(annotation_2 = factor(annotation_2, levels = celltypes)) %>%
        arrange(annotation_2)
    }

    # Correlations (all H1 genes x all genes, as in the original)
    cor_list[[paste(lin_name, ds)]] <- compute_h1_correlations(expr_data, h1_genes, all_genes) %>%
      mutate(Lineage = lin_name, Dataset = ds)

    # Pseudobulk values of H1-10 and the selected TFs
    keep_cols <- intersect(c(target_gene, selected_tfs), colnames(expr_data))
    pb_list[[paste(lin_name, ds)]] <- expr_data %>%
      rownames_to_column("pb_sample") %>%
      mutate(Lineage   = lin_name,
             Dataset   = ds,
             Cell_Type = if (length(celltypes) > 1) as.character(annotation_2) else celltypes,
             Sample_ID = as.character(sample)) %>%
      select(Lineage, Dataset, pb_sample, Cell_Type, Sample_ID, all_of(keep_cols))

    rm(subset_obj, agg_obj); gc()
  }
}

# ==============================================================================
# 5. KEEP TF ~ H1-10 AND SAVE
# ==============================================================================
tf_h1_cor <- bind_rows(cor_list) %>%
  filter(H1 == target_gene, Gene %in% tf_list) %>%
  arrange(Lineage, Dataset, desc(Correlation))
pb_values <- bind_rows(pb_list)

saveRDS(tf_h1_cor, file.path(outdir, "TF_H1-10_correlations.rds"))
write_csv(tf_h1_cor, file.path(outdir, "TF_H1-10_correlations.csv"))
saveRDS(pb_values, file.path(outdir, "TF_H1-10_pseudobulk_values.rds"))

# The selected TFs
print(tf_h1_cor %>% filter(Gene %in% selected_tfs) %>% arrange(Gene, Lineage, Dataset), n = Inf)

# ==============================================================================
# 6. CROSS-CHECK AGAINST THE PREVIOUS RESULTS
# ==============================================================================
# The previous file can be the nested list (lineage -> dataset -> table) or the
# flattened table; flatten it the same way as the original script if needed
previous_raw <- readRDS(previous_path)
previous <- if (is.data.frame(previous_raw)) {
  previous_raw
} else {
  purrr::imap_dfr(Filter(Negate(is.null), previous_raw), function(lineage_list, lineage_name) {
    purrr::imap_dfr(Filter(Negate(is.null), lineage_list), function(df, dataset_name) {
      df %>% mutate(Lineage = lineage_name, Dataset = dataset_name)
    })
  })
}
previous <- previous %>% filter(H1 == target_gene, Gene %in% tf_list)
check <- inner_join(tf_h1_cor, previous, by = c("Lineage", "Dataset", "H1", "Gene"),
                    suffix = c("", "_prev"))
if (nrow(check) == 0) {
  message("No lineage x dataset in common with the previous results.")
} else {
  message(nrow(check), " TF x lineage x dataset rows shared with the previous results; ",
          "max |delta Rho| = ", signif(max(abs(check$Correlation - check$Correlation_prev), na.rm = TRUE), 3),
          ", max |delta FDR| = ", signif(max(abs(check$FDR - check$FDR_prev), na.rm = TRUE), 3))
}
message("Lineages in the previous file: ", paste(unique(previous$Lineage), collapse = ", "))

# ==============================================================================
# 7. SCATTERPLOTS: SELECTED TFs vs H1-10 (shared x and y scales)
#    Xpand in one PDF (one column), the other datasets in another
# ==============================================================================
# TRUE : one x range for every panel
# FALSE: one x range per TF (row), shared across datasets; y is always shared
share_x_across_tfs <- TRUE

plot_values <- pb_values %>%
  filter(Lineage == plot_lineage) %>%
  pivot_longer(any_of(selected_tfs), names_to = "TF", values_to = "TF_expr") %>%
  rename(H1_10_expr = all_of(target_gene)) %>%
  filter(!is.na(TF_expr)) %>%
  mutate(TF        = factor(TF, levels = selected_tfs),
         Dataset   = as.character(Dataset),
         Cell_Type = factor(Cell_Type, levels = lineage_defs[[plot_lineage]]))

plot_labels <- tf_h1_cor %>%
  filter(Lineage == plot_lineage, Gene %in% selected_tfs) %>%
  transmute(TF          = factor(Gene, levels = selected_tfs),
            Dataset     = as.character(Dataset),
            label_left  = sprintf(" Rho = %.2f\n FDR = %.2g", Correlation, FDR),   # leading space: margin from the left
            label_right = sprintf("Rho = %.2f \nFDR = %.2g ", Correlation, FDR))   # trailing space: margin from the right

# Axis limits over every dataset of the lineage, so both PDFs use the same scales
x_limits <- range(plot_values$TF_expr, na.rm = TRUE)
y_limits <- range(plot_values$H1_10_expr, na.rm = TRUE)

# Per-TF x limits (used when share_x_across_tfs = FALSE)
x_scales_by_tf <- lapply(levels(plot_values$TF), function(tf) {
  lim <- range(plot_values$TF_expr[plot_values$TF == tf], na.rm = TRUE)
  rlang::new_formula(rlang::expr(TF == !!tf), rlang::expr(scale_x_continuous(limits = !!lim)))
})


# Xpand: one panel per TF, all in one row, TF name above each panel
make_tf_column <- function(ds, show_title = TRUE) {
  vals    <- plot_values %>% filter(Dataset == ds)
  labs_df <- plot_labels %>% filter(Dataset == ds)

  p <- ggplot(vals, aes(x = TF_expr, y = H1_10_expr)) +
    geom_point(aes(color = Cell_Type), size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed",
                se = FALSE, linewidth = 0.5) +
    geom_text(data = labs_df, aes(x = -Inf, y = -Inf, label = label_left),   # bottom-left corner
              hjust = 0, vjust = -0.3, size = 3) +
    scale_color_manual(values = colors_celltypes, drop = FALSE) +
    labs(x = "TF expression", y = paste(target_gene, "expression"),
         color = NULL, title = if (show_title) ds else NULL) +
    theme_classic() +
    theme(legend.position  = "bottom",
          plot.title       = element_text(face = "bold", size = 16, hjust = 0.5),
          strip.background = element_rect(colour = "black", fill = "white", linewidth = 0.5),  # box around the TF name
          strip.text       = element_text(face = "italic", size = 15),                     # TF (above each panel)
          axis.text        = element_text(size = 16),
          axis.title       = element_text(size = 16),
          legend.text      = element_text(size = 16),
          panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),        # box around each panel
          axis.line        = element_blank(),                                                  # the border replaces the axis lines
          panel.spacing    = unit(1, "lines"))                                                 # gap between panels

  # nrow = 1: all TFs side by side. Each panel gets its own x range (fitted to
  # that TF's Xpand values); the y scale stays shared, so the y axis is drawn
  # only on the first panel
  p + ggh4x::facet_wrap2(vars(TF), nrow = 1, scales = "free_x", axes = "x",
                         remove_labels = "y", drop = FALSE) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3),   # ~3 ticks per panel
                       expand = expansion(mult = 0.12)) +       # keeps ticks away from the panel edges
    coord_cartesian(ylim = y_limits)
}

# Xpand: one row, no title
ggsave(file.path(outdir, paste0("TF_H1-10_scatter_", plot_lineage, "_Xpand_row.pdf")),
       make_tf_column("Xpand", show_title = FALSE),
       width = 3 * nlevels(plot_values$TF) + 1, height = 4)


# Grid for several datasets: datasets on top, TFs on the right, boxed
# theme_classic strips and shared axes (tick labels on the outer panels only)
# Grid for several datasets: datasets on top, TFs on the right, boxed
# theme_classic strips and shared axes (tick labels on the outer panels only)
make_tf_grid <- function(ds_use) {
  ds_levels <- intersect(dataset_order, intersect(ds_use, unique(plot_values$Dataset)))
  vals <- plot_values %>%
    filter(Dataset %in% ds_levels) %>%
    mutate(Dataset = factor(Dataset, levels = ds_levels))
  labs_df <- plot_labels %>%
    filter(Dataset %in% ds_levels) %>%
    mutate(Dataset = factor(Dataset, levels = ds_levels))

  p <- ggplot(vals, aes(x = TF_expr, y = H1_10_expr)) +
    geom_point(aes(color = Cell_Type), size = 2.5) +
    geom_smooth(method = "lm", formula = y ~ x, color = "black", linetype = "dashed",
                se = FALSE, linewidth = 0.5) +
    geom_text(data = labs_df, aes(x = Inf, y = Inf, label = label_right),   # top-right corner
              hjust = 1, vjust = 1.2, size = 3) +
    scale_color_manual(values = colors_celltypes, drop = FALSE) +
    labs(x = "TF expression", y = paste(target_gene, "expression"), color = NULL) +
    theme_classic() +
    theme(legend.position  = "bottom",
          strip.text       = element_text(size = 14),                                     # boxed strips: datasets (top), TFs (right)
          strip.text.y     = element_text(face = "italic"),                               # TF names in italics
          axis.text        = element_text(size = 16),
          axis.title       = element_text(size = 16),
          legend.text      = element_text(size = 16),
          panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),  # box around each panel
          axis.line        = element_blank(),                                            # the border replaces the axis lines
          panel.spacing    = unit(0.4, "lines"),                                         # small gap between boxes
          )           # fainter lines in between

  # Rows = TFs (names on the right), columns = datasets (names on top)
  if (share_x_across_tfs) {
    p + facet_grid(rows = vars(TF), cols = vars(Dataset), drop = FALSE) +
      coord_cartesian(xlim = x_limits, ylim = y_limits)
  } else {
    p + ggh4x::facet_grid2(rows = vars(TF), cols = vars(Dataset),
                           scales = "free_x", independent = "x", drop = FALSE) +
      ggh4x::facetted_pos_scales(x = x_scales_by_tf) +
      coord_cartesian(ylim = y_limits)
  }
}

plot_height <- 2.5 * nlevels(plot_values$TF)

# The other datasets: datasets on top, TFs on the right
other_ds <- setdiff(intersect(dataset_order, unique(plot_values$Dataset)), "Xpand")
if (length(other_ds) > 0) {
  ggsave(file.path(outdir, paste0("TF_H1-10_scatter_", plot_lineage, "_other_datasets.pdf")),
         make_tf_grid(other_ds), width = 3 * length(other_ds) + 1, height = plot_height)
}



