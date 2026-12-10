library(ComplexHeatmap)

# Load recalls
Xpand <- read.csv('/ibex/user/sotoorda/H1_Bone_Marrow_Project/Additional_analysis/Recall_per_dataset/Xpand_recall_per_cell_type.csv')
Ainciburu <- read.csv('/ibex/user/sotoorda/H1_Bone_Marrow_Project/Additional_analysis/Recall_per_dataset/Ainciburu_recall_per_cell_type.csv')
Li <- read.csv('/ibex/user/sotoorda/H1_Bone_Marrow_Project/Additional_analysis/Recall_per_dataset/Li_recall_per_cell_type.csv')
HCA <- read.csv('/ibex/user/sotoorda/H1_Bone_Marrow_Project/Additional_analysis/Recall_per_dataset/HCA_recall_per_cell_type.csv')

# Define cell type order
celltype_order <- c(
  "HSC", "MPP", 'ProB', "PreB", "MEP", "ERP", "GMP", "Eo/B/Mast", "MDP"
)

# Combine datasets
recall_long <- bind_rows(
  Xpand %>% mutate(Dataset = "Xpand"),
  Ainciburu %>% mutate(Dataset = "Ainciburu"),
  Li %>% mutate(Dataset = "Li"),
  HCA %>% mutate(Dataset = "HCA")
) %>%
  select(Dataset, Cell_type, Recall)

# Convert to matrix: rows = cell types, columns = datasets
recall_mat <- recall_long %>%
  tidyr::pivot_wider(names_from = Dataset, values_from = Recall) %>%
  as.data.frame()

rownames(recall_mat) <- recall_mat$Cell_type
recall_mat$Cell_type <- NULL

recall_mat <- as.matrix(recall_mat[celltype_order, c("Xpand", "Ainciburu", "Li", "HCA")])

# Flip axes: datasets become rows, cell types become columns
recall_mat <- t(recall_mat)

# Color scale
col_fun <- colorRamp2(
  c(0, 0.5, 1),
  c("#efedf5", "#bcbddc", "#756bb1")
)

# Create heatmap
ht <- Heatmap(
  recall_mat,
  name = "Recall",
  col = col_fun,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 12),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 12),
  row_title = "Dataset",
  column_title = "Cell type",
  rect_gp = gpar(col = "white", lwd = 1),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(recall_mat[i, j])) {
      grid.text(
        sprintf("%.2f", recall_mat[i, j]),
        x, y,
        gp = gpar(fontsize = 12)
      )
    }
  },
  heatmap_legend_param = list(
    title = "Recall",
    at = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.50", "0.75", "1.00")
  )
)

# Export PDF
pdf(
  "/ibex/user/sotoorda/H1_Bone_Marrow_Project/Additional_analysis/Recall_per_dataset/Recall_heatmap.pdf",
  width = 7,
  height = 3
)

draw(ht, heatmap_legend_side = "right")
dev.off()
