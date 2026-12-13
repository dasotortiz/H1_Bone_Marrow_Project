# ==============================================================================
# TFBS IN EVERY ATAC PEAK OF THE H1-10 (H1FX) LOCUS
# ==============================================================================
#
# Input : xpand_atac_preprocessed_path (from preprocessing.R: peaks and
#         JASPAR2024 motif positions), TF lists
# Output: locus_tfbs_path - one row per TF with >= 1 site in any locus peak,
#         one TRUE/FALSE column per peak

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
project_dir <- "/home/x_vazquem/workspace/h1_project"
outdir      <- file.path(project_dir, "results_final_final")

xpand_atac_preprocessed_path <- file.path(outdir, "seurats/Xpand_atac_preprocessed.rds")
tfs_rds_path      <- file.path(project_dir, "data/JASPAR2024_TFs.rds")
rank_tf_list_path <- file.path(project_dir, "data/list_rank_product_tfs.txt")

locus_tfbs_path <- file.path(outdir, "H1_10_locus_peaks_TFBS.csv")

gene_atac <- "H1FX"   # H1-10 in the ATAC gene annotation
extend_bp <- 2000     # same window as the coverage plot (H1FX +/- 2 kb)

# H1-10 TSS (minus strand) and strict promoter (-1000/+200)
h1_10_tss_bp   <- 129316286L
promoter_start <- 129316087L
promoter_end   <- 129317286L

xpand_atac <- readRDS(xpand_atac_preprocessed_path)
DefaultAssay(xpand_atac) <- "ATAC"

# ==============================================================================
# 1. PEAKS IN THE H1-10 LOCUS
# ==============================================================================
peak_ids    <- rownames(xpand_atac[["ATAC"]])
peak_coords <- StringToGRanges(peak_ids, sep = c("-", "-"))
names(peak_coords) <- peak_ids

h1_anno <- Annotation(xpand_atac)[Annotation(xpand_atac)$gene_name == gene_atac]
if (length(h1_anno) == 0) stop(gene_atac, " not in the ATAC gene annotation.")
locus <- range(h1_anno)
strand(locus) <- "*"
locus <- locus + extend_bp

locus_peaks <- peak_coords[overlapsAny(peak_coords, locus)]
if (length(locus_peaks) == 0) stop("No ATAC peak in the ", gene_atac, " locus.")

# Label each peak by its position relative to the TSS. H1-10 is on the minus
# strand, so upstream = higher coordinates.
promoter <- GRanges(seqnames(locus), IRanges(promoter_start, promoter_end))
peak_mid <- (start(locus_peaks) + end(locus_peaks)) / 2
dist_kb  <- round(abs(peak_mid - h1_10_tss_bp) / 1000, 1)
peak_label <- case_when(
  overlapsAny(locus_peaks, promoter) ~ "promoter",
  peak_mid > h1_10_tss_bp            ~ paste0("upstream_", dist_kb, "kb"),
  TRUE                               ~ paste0("downstream_", dist_kb, "kb")
)
names(peak_label) <- names(locus_peaks)

print(tibble(Peak_ID = names(locus_peaks), Peak = peak_label,
             Start = start(locus_peaks), End = end(locus_peaks)))

# ==============================================================================
# 2. TF -> MONOMER MOTIF TABLE
# ==============================================================================
tfs_rds <- readRDS(tfs_rds_path)
all_tfs <- if (is.data.frame(tfs_rds)) {
  gene_col <- intersect(c("Gene", "TF", "gene", "tf"), colnames(tfs_rds))[1]
  unique(as.character(tfs_rds[[gene_col]]))
} else {
  unique(as.character(tfs_rds))
}
rank_tfs    <- unique(as.character(read_tsv(rank_tf_list_path, show_col_types = FALSE)$Gene))
tf_universe <- sort(unique(c(all_tfs, rank_tfs)))
tf_universe <- tf_universe[!is.na(tf_universe) & nzchar(tf_universe)]

motif_object    <- Motifs(xpand_atac[["ATAC"]])
motif_names_map <- GetMotifData(motif_object, slot = "motif.names")
motif_positions <- GetMotifData(motif_object, slot = "positions")

motif_tf_tbl <- tibble(
  Motif_ID   = rep(names(motif_names_map), lengths(motif_names_map)),
  Motif_Name = unlist(motif_names_map, use.names = FALSE)
) %>%
  filter(!grepl("::", Motif_Name, fixed = TRUE)) %>%   # drop dimer motifs
  mutate(TF = trimws(Motif_Name)) %>%
  filter(TF %in% tf_universe) %>%
  distinct(Motif_ID, TF)

# ==============================================================================
# 3. MOTIF SITES INSIDE EACH LOCUS PEAK
# ==============================================================================
tfbs_sites <- bind_rows(lapply(unique(motif_tf_tbl$Motif_ID), function(id) {
  if (is.null(motif_positions[[id]])) return(NULL)
  hits <- findOverlaps(motif_positions[[id]], locus_peaks, type = "within", ignore.strand = TRUE)
  if (length(hits) == 0L) return(NULL)
  tibble(Motif_ID = id, Peak_ID = names(locus_peaks)[subjectHits(hits)])
})) %>%
  inner_join(motif_tf_tbl, by = "Motif_ID") %>%
  mutate(Peak = factor(peak_label[Peak_ID], levels = unique(peak_label[order(start(locus_peaks))])))

# One row per TF, one TRUE/FALSE column per peak (5' -> 3' genomic order)
locus_tfbs <- tfbs_sites %>%
  distinct(TF, Peak) %>%
  mutate(has_TFBS = TRUE) %>%
  pivot_wider(names_from = Peak, values_from = has_TFBS, values_fill = FALSE,
              names_expand = TRUE) %>%
  arrange(TF)

write_csv(locus_tfbs, locus_tfbs_path)
message("Wrote: ", locus_tfbs_path, " (", nrow(locus_tfbs), " TFs with >= 1 site in a locus peak)")
message("TFs per peak: ",
        paste(names(locus_tfbs)[-1], colSums(locus_tfbs[-1]), sep = " = ", collapse = ", "))