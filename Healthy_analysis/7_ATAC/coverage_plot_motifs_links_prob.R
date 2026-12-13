# ==============================================================================
# H1-10 (H1FX) COVERAGE PLOT WITH THE MOTIF SITES OF SELECTED TFs
# ==============================================================================
#
# Input : Xpand_atac_preprocessed.rds (from 00_preprocessing.R: fragments,
#         peaks and JASPAR2024 motif positions)
# Output: coverage_H1-10_TF_motifs_links.pdf

# ==============================================================================
# 0. PACKAGES
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)         # Seurat object handling
  library(Signac)         # ATAC tracks (CoveragePlot, AnnotationPlot, PeakPlot)
  library(GenomicRanges)  # genomic intervals (GRanges) and overlaps
  library(dplyr)          # table manipulation
  library(ggplot2)        # the motif track is drawn with ggplot directly
  library(BSgenome.Hsapiens.NCBI.GRCh38)
})

# ==============================================================================
# 1. SETTINGS - everything you may want to change is here
# ==============================================================================
project_dir <- "/home/x_vazquem/workspace/h1_project"
outdir      <- file.path(project_dir, "results_final_final")

# TFs whose motif sites are drawn (one row each, first TF on top)
motif_tfs <- c("ZBTB18", "RFX5", "MAZ", "EBF1", "ZNF680", "ZNF667")

# Cell types shown in the coverage track, in this order, with their colours
lineage <- c("HSC", "MPP", "CLP", "ProB", "PreB")
colors_celltypes <- c(HSC = "#00441B", MPP = "#00AF99", CLP = "#98D9E9",
                      ProB = "#0081C9", PreB = "#001588")

# Plot window: the H1FX gene +/- extend_bp on each side
extend_bp <- 2000

# H1-10 promoter: TSS chr3:129316286 (minus strand), -1000 / +200 bp
promoter_string <- "3-129316087-129317286"

# How the motif marks are drawn. A real motif is ~10-20 bp, which would be a
# hairline in a ~5.5 kb window, so each mark is drawn motif_width_bp wide,
# centred on the real site.
motif_width_bp  <- 40   # drawn width (bp)
motif_linewidth <- 4    # thickness
motif_alpha     <- 1    # opacity (0 = invisible, 1 = solid)

# Cell types used to compute the peak-gene links (the coverage track still
# shows all of `lineage`)
link_celltypes <- c("ProB")
link_tag       <- paste(link_celltypes, collapse = "_")   # used in the output file names

# ==============================================================================
# 2. LOAD THE DATA
# ==============================================================================
xpand <- readRDS(file.path(outdir, "seurats/Xpand_atac_preprocessed.rds"))
DefaultAssay(xpand) <- "ATAC"

# Order the cell types so the coverage tracks follow the lineage (HSC first)
xpand$annotation_2 <- factor(xpand$annotation_2,
                             levels = unique(c(lineage, as.character(xpand$annotation_2))))
Idents(xpand) <- "annotation_2"

# ==============================================================================
# 3. DEFINE THE PLOT WINDOW, ITS PEAKS AND THE PROMOTER
# ==============================================================================
# The H1FX gene span, taken from the gene annotation of the object
h1_anno <- Annotation(xpand)[Annotation(xpand)$gene_name == "H1FX"]
h1_span <- range(h1_anno)

# Window = gene span +/- extend_bp. Built from plain coordinates on purpose:
# the annotation is labelled genome "hg38" and the motif positions "GRCh38"
# (same coordinates), and GenomicRanges refuses to compare the two labels.
region <- GRanges(as.character(seqnames(h1_span)),
                  IRanges(start(h1_span) - extend_bp, end(h1_span) + extend_bp))

# Peaks inside the window (peak names are "chr-start-end")
all_peaks       <- StringToGRanges(rownames(xpand[["ATAC"]]))
peaks_in_window <- subsetByOverlaps(all_peaks, region)
message(length(peaks_in_window), " peaks in the window: ",
        paste(GRangesToString(peaks_in_window), collapse = ", "))

# Promoter, shaded in the coverage track
promoter <- StringToGRanges(promoter_string)

# ==============================================================================
# 4. MOTIF SITES OF EACH TF INSIDE THE PEAKS OF THE WINDOW
# ==============================================================================
# For each TF:
#   a. find ALL its JASPAR motif IDs by exact name. A TF can have several matrices (e.g. distinct binding
#      modes), and a dimer such as "TAL1::TCF3" is never used for TCF3
#   b. take the genomic positions of that motif (stored by AddMotifs in
#      00_preprocessing.R)
#   c. keep the sites lying entirely inside one of the window's peaks
#   d. record the exact site, and whether it is also inside the promoter
motif_names <- trimws(unlist(Motifs(xpand)@motif.names))   # names = motif IDs, values = TF names

motif_sites <- bind_rows(lapply(motif_tfs, function(tf) {
  # a. every motif ID whose name is exactly this TF (ConvertMotifID would
  #    return only the first one)
  id <- names(motif_names)[motif_names == tf]
  id <- id[id %in% names(Motifs(xpand)@positions)]
  if (length(id) == 0) {
    warning("No JASPAR2024 motif positions for ", tf, " - row left empty.")
    return(NULL)
  }

  # b. all positions of the motif(s) in the genome, tagged with their ID
  positions <- unlist(GRangesList(lapply(id, function(i) {
    gr <- Motifs(xpand)@positions[[i]]
    mcols(gr) <- DataFrame(motif_id = rep(i, length(gr)))
    gr
  })))

  # c. only the sites wholly inside a peak of the window
  sites <- subsetByOverlaps(positions, peaks_in_window, type = "within", ignore.strand = TRUE)
  if (length(sites) == 0) return(NULL)

  # d. exact coordinates + which peak + inside the promoter or not
  data.frame(
    TF          = tf,
    motif_id    = sites$motif_id,
    start       = start(sites),
    end         = end(sites),
    peak        = GRangesToString(peaks_in_window)[findOverlaps(sites, peaks_in_window, select = "first")],
    in_promoter = overlapsAny(sites, promoter, type = "within", ignore.strand = TRUE)
  )
}))
if (nrow(motif_sites) == 0) stop("No motif sites of these TFs in the peaks of the window.")

# Exact sites, for checking or for the figure legend
print(motif_sites)

# Drawing coordinates: each mark motif_width_bp wide, centred on the site
motif_sites <- motif_sites %>%
  mutate(
    centre     = (start + end) / 2,
    draw_start = centre - motif_width_bp / 2,
    draw_end   = centre + motif_width_bp / 2,
    TF         = factor(TF, levels = rev(motif_tfs))   # first TF on top
  )


# ==============================================================================
# GETTING THE LINKS (CLP, ProB and PreB cells only)
# ==============================================================================
# GC content per peak, computed on the full object so every peak has it
# (LinkPeaks uses it to pick GC/accessibility-matched background peaks)
xpand <- RegionStats(xpand, genome = BSgenome.Hsapiens.NCBI.GRCh38)

# H1-10 coordinates under its RNA-assay name (the annotation still says H1FX)
h1 <- range(Annotation(xpand)[Annotation(xpand)$gene_name == "H1FX"])
h1_coords <- GRanges(as.character(seqnames(h1)), ranges(h1),
                     strand = strand(h1), gene_name = "H1-10")

# Correlate only across the cells of link_celltypes
xpand_links <- subset(xpand, idents = link_celltypes)
message(ncol(xpand_links), " cells used for LinkPeaks (",
        paste(link_celltypes, collapse = ", "), ")")

xpand_links <- LinkPeaks(xpand_links,
                         peak.assay       = "ATAC",
                         expression.assay = "RNA",
                         genes.use        = "H1-10",
                         method           = "spearman",
                         gene.coords      = h1_coords,
                         pvalue_cutoff    = 1,
                         score_cutoff     = 0)

# Copy the links into the full object, so LinkPlot(xpand, ...) draws them
Links(xpand) <- Links(xpand_links)
rm(xpand_links); gc()


# ==============================================================================
# 5. BUILD THE FOUR TRACKS
# ==============================================================================
# 5.1 Coverage: one row per cell type, promoter shaded
p_cov <- CoveragePlot(
  object           = xpand,
  region           = region,
  idents           = lineage,
  annotation       = FALSE,   # drawn separately (5.2)
  peaks            = FALSE,   # drawn separately (5.3)
  links            = FALSE,
  # region.highlight = peaks_in_window
) + scale_fill_manual(values = colors_celltypes)

# 5.2 Gene annotation
p_gene <- AnnotationPlot(xpand, region = region)

# 5.3 Peaks
p_peaks <- PeakPlot(xpand, region = region)

# Links
p_links <- LinkPlot(xpand, region = region)

# Symmetric limits around 0, so equal |score| gets equal colour intensity on both sides
max_abs <- max(abs(p_links$data$score))

p_links <- p_links +
  scale_color_gradient2(low = "#d8b365", mid = "#f5f5f5", high = "#5ab4ac",
                        midpoint = 0, limits = c(-max_abs, max_abs),
                        name = "Spearman\nscore")

# CSV FOR THE LINKS

# All peak-gene links from LinkPeaks (every peak within 500 kb of H1-10,
# since pvalue_cutoff = 1 and score_cutoff = 0)
links_all <- as.data.frame(Links(xpand))
links_all$padj      <- p.adjust(links_all$pvalue, method = "BH")   # multiple-testing correction
links_all$in_window <- overlapsAny(Links(xpand), region, type = "within", ignore.strand = TRUE)
links_all <- links_all[order(links_all$pvalue), ]                  # most significant first

write.csv(links_all, file.path(outdir, paste0("links_H1-10_", link_tag, ".csv")), row.names = FALSE)


# 5.4 Motifs: one row per TF (a TF without sites keeps an empty row).
# The x axis uses the same limits and the same 5% padding on each side as
# Signac's tracks above, so the motif marks line up with the peaks.
p_motif <- ggplot(motif_sites) +
  geom_segment(aes(x = draw_start, xend = draw_end, y = TF, yend = TF, color = TF),
               linewidth = motif_linewidth, alpha = motif_alpha) +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(limits = c(start(region), end(region)),
                     expand = expansion(mult = 0.05)) +
  labs(x = paste(as.character(seqnames(region)), "position (bp)"), y = "Motifs") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.y     = element_text(size = 9, color = "black"),
    axis.ticks.y    = element_blank(),
    axis.line.y     = element_blank()
  )

# ==============================================================================
# 6. STACK THE TRACKS AND SAVE
# ==============================================================================
# CombineTracks stacks the plots on one shared x axis (shown only at the bottom)
p <- CombineTracks(
  plotlist = list(p_cov, p_gene, p_peaks, p_links, p_motif),
  heights  = c(10, 2, 1, 3, 5)
)

ggsave(file.path(outdir, paste0("coverage_H1-10_motifs_links_", link_tag, ".pdf")), p,
       width = 6, height = 5)
