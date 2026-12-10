library(ggplot2)
library(dplyr)
library(tidyr)
library(forcats)
library(Seurat)

all_datasets <- readRDS("/ibex/user/sotoorda/masterh1/public_data_analysis/merged_datasets/objects/all_datasets_merged.rds")

# ---------------------------------------------------------------------------
# Xpand only: dotplot using the metadata percentages already saved in the Seurat object
# ---------------------------------------------------------------------------

genes <- c("H1-0", "H1-10", "H1-1", "H1-2", "H1-3", "H1-4", "H1-5")

gene_cols <- c(
  "H1-0"  = "percent.H1.0",
  "H1-10" = "percent.H1.10",
  "H1-1"  = "percent.H1.1",
  "H1-2"  = "percent.H1.2",
  "H1-3"  = "percent.H1.3",
  "H1-4"  = "percent.H1.4",
  "H1-5"  = "percent.H1.5"
)

# Define lineage grouping for each cell population
lineage_map <- c(
  "HSC" = "EP",
  "MPP" = "EP",
  "CLP" = "Lymphoid",
  "ProB" = "Lymphoid",
  "PreB" = "Lymphoid",
  "MEP" = "Erythroid",
  "ERP" = "Erythroid",
  "MKP" = "Erythroid",
  "MDP" = "MDP",
  "GMP" = "Granulocyte",
  "Eo/B/Mast" = "Granulocyte"
)

# Keep only metadata for the datasets present in the object
population_order <- c(
  "MPP", "HSC",
  "PreB", "ProB", "CLP",
  "MKP", "ERP", "MEP",
  "MDP",
  "Eo/B/Mast", "GMP"
)

lineage_order <- c(
  "EP", "Lymphoid", "Erythroid",
  "MDP", "Granulocyte"
)

dataset_order <- intersect(c("Xpand", "Ainciburu", "Li", "HCA"), unique(all_datasets@meta.data$Dataset))
all_datasets <- subset(all_datasets, subset = annotation_2 %in% names(lineage_map))

pdf(
  file = "/ibex/user/sotoorda/H1_Bone_Marrow_Project/Additional_analysis/H1_percentage_dotplots_by_dataset_all_cells.pdf",
  onefile = TRUE,
  width = 6,
  height = 6
)

for (ds in dataset_order) {
  dataset_meta <- all_datasets@meta.data %>%
    tibble::rownames_to_column("cell") %>%
    filter(Dataset == ds) %>%
    mutate(
      population = as.character(annotation_2),
      lineage = recode(population, !!!lineage_map),
      population = factor(population, levels = population_order),
      lineage = factor(lineage, levels = lineage_order)
    )

  if (nrow(dataset_meta) == 0) next

  dataset_long <- dataset_meta %>%
    select(cell, population, lineage, dplyr::all_of(unname(gene_cols))) %>%
    pivot_longer(
      cols = -c(cell, population, lineage),
      names_to = "gene_col",
      values_to = "value"
    ) %>%
    mutate(
      gene = names(gene_cols)[match(gene_col, gene_cols)],
      gene = factor(gene, levels = names(gene_cols)),
      lineage = factor(lineage, levels = lineage_order)
    )

  plot_df <- dataset_long %>%
    group_by(gene, population, lineage) %>%
    summarise(
      pct_detected = mean(value > 0, na.rm = TRUE) * 100,
      mean_percentage = mean(value, na.rm = TRUE),
      median_percentage = median(value, na.rm = TRUE),
      n_positive_cells = sum(value > 0, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      population = factor(population, levels = population_order),
      lineage = factor(lineage, levels = lineage_order)
    ) %>%
    arrange(lineage, match(population, population_order))

    p <- ggplot(plot_df, aes(x = gene, y = population)) +
    geom_point(
      aes(size = pct_detected, fill = mean_percentage),
      shape = 21,
      colour = "black",
      stroke = 0.4,
      alpha = 0.9
    ) +
    facet_grid(lineage ~ ., scales = "free_y", space = "free_y") +
    scale_size_continuous(
      name = "% cells with transcript",
      range = c(1, 8)
    ) +
    scale_fill_gradientn(
      name = "Mean % all cells",
      colors = c("#EAF2FF", "#BFD7F5", "#7FA7D9", "#3E6FA7", "#0F2F5A")
    ) +
    labs(
      x = "Genes",
      y = "Cell population",
      title = paste0(ds, ": H1 gene percentage by lineage")
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 270, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10, angle = 320),
      strip.text.y = element_text(angle = 270),
      panel.grid = element_blank(),
      legend.position = "right",
      panel.spacing = unit(0.5, "lines")
    )

  print(p)
}

dev.off()


