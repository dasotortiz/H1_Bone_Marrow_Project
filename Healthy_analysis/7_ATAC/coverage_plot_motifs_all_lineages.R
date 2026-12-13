# ==============================================================================
# H1-10 (H1FX) COVERAGE PLOTS WITH THE MOTIF SITES OF SELECTED TFs, PER LINEAGE
# ==============================================================================
#
# Input : Xpand_atac_preprocessed.rds (from preprocessing.R: fragments,
#         peaks and JASPAR2024 motif positions)
# Output: coverage_H1-10_motifs_<lineage>.pdf (one per lineage)

# ==============================================================================
# 0. PACKAGES
# ==============================================================================
suppressPackageStartupMessages({
  library(Seurat)         # Seurat object handling
  library(Signac)         # ATAC tracks (CoveragePlot, AnnotationPlot, PeakPlot)
  library(GenomicRanges)  # genomic intervals (GRanges) and overlaps
  library(dplyr)          # table manipulation
  library(ggplot2)        # the motif track is drawn with ggplot directly
})

# ==============================================================================
# 1. SETTINGS - everything you may want to change is here
# ==============================================================================
project_dir <- "/home/x_vazquem/workspace/h1_project"
outdir      <- file.path(project_dir, "results_final_final")

# TFs whose motif sites are drawn (one row each, first TF on top), and the
# colour of each one (used for its marks AND its name on the y axis).
# Neighbouring sites (MAZ/EBF1, ZBTB18/ZNF189) get clearly different colours.
motif_tfs    <- c("ZBTB18", "RFX5", "MAZ", "EBF1", "ZNF680", "ZNF667")
motif_colors <- c(ZBTB18 = "#CC79A7", RFX5 = "#D55E00", MAZ = "#009E73",
                  EBF1 = "#7B3294", ZNF680 = "#8C510A", ZNF667 = "#E69F00")

# Lineages: one PDF each, coverage rows in this order
lineages <- list(
  Eo_B_Mast           = c("HSC", "MPP", "GMP", "Eo/B/Mast"),
  Erythrocytes        = c("HSC", "MPP", "MEP", "ERP"),
  Monocytes_Dendritic = c("HSC", "MPP", "MDP"),
  Lymphocytes         = c("HSC", "MPP", "CLP", "ProB", "PreB")
)

# Colour of every cell type (replace the non-lymphoid ones with your paper palette)
# Colour of every cell type (paper palette)
colors_celltypes <- c(
  HSC         = "#00441B",
  MPP         = "#00AF99",
  CLP         = "#98D9E9",
  ProB        = "#0081C9",
  PreB        = "#001588",
  MEP         = "#F6313E",
  ERP         = "#8F1336",
  MKP         = "#46A040",
  GMP         = "#FFC179",
  `Eo/B/Mast` = "#FFA300",
  MDP         = "#AFAFAF"
)

# Coverage y-axis maximum. NULL = each lineage its own scale; a number (e.g. 84)
# = the same scale in every PDF, so the lineages can be compared by eye
coverage_ymax <- NULL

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

# Peak highlights, drawn behind the data of every track
highlight_color <- "#fff7cb"   # pale yellow
highlight_alpha <- 1           # opaque is fine: the boxes sit behind the data

# Labels
gene_label <- "H1-10"                   # name shown in the gene track (annotation says "H1FX")
x_title    <- "Chr3 position (bp)"

# Direction of transcription in the gene track. Signac only puts strand arrows
# on introns, and H1-10 has a single exon, so it shows none; we draw our own.
#   "tss"      : bent arrow at the TSS pointing in the direction of transcription
#   "chevrons" : white arrowheads inside the gene box
#   "both"     : both of them
strand_arrow_style  <- "both"
tss_arrow_length_bp <- 400    # length of the horizontal arm of the TSS arrow
tss_arrow_color     <- "black"
tss_arrow_linewidth <- 0.6
chevron_spacing_bp  <- 250    # distance between chevrons
chevron_color       <- "white"
arrow_head_size     <- 0.07   # arrowhead length (inches)

# PDF size: width fixed, height grows with the number of coverage rows
pdf_width           <- 6
height_per_celltype <- 0.6    # inches per coverage row
height_other_tracks <- 2      # inches for the gene, peak and motif tracks

# ==============================================================================
# 2. LOAD THE DATA
# ==============================================================================
xpand <- readRDS(file.path(outdir, "seurats/Xpand_atac_preprocessed.rds"))
DefaultAssay(xpand) <- "ATAC"

# Order the cell types so the coverage tracks follow each lineage (HSC first)
all_celltypes <- unique(unlist(lineages))
xpand$annotation_2 <- factor(xpand$annotation_2,
                             levels = unique(c(all_celltypes, as.character(xpand$annotation_2))))
Idents(xpand) <- "annotation_2"

missing_ct <- setdiff(all_celltypes, levels(droplevels(xpand$annotation_2)))
if (length(missing_ct) > 0) warning("Cell types not found in the object: ", paste(missing_ct, collapse = ", "))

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

# Promoter, used to flag motif sites inside it (in_promoter column)
promoter <- StringToGRanges(promoter_string)

# Show the current gene symbol in the gene track (only the label changes)
annotation_plot <- Annotation(xpand)
annotation_plot$gene_name[annotation_plot$gene_name == "H1FX"] <- gene_label
Annotation(xpand) <- annotation_plot

# ==============================================================================
# 4. MOTIF SITES OF EACH TF INSIDE THE PEAKS OF THE WINDOW
# ==============================================================================
# For each TF:
#   a. find ALL its JASPAR motif IDs by exact name. A TF can have several
#      matrices (e.g. distinct binding modes), and a dimer such as
#      "TAL1::TCF3" is never used for TCF3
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
# 5. TRACKS SHARED BY EVERY LINEAGE (genes, peaks, motifs)
# ==============================================================================
# Yellow peak boxes, put UNDER the existing layers of a track so they never
# cover the signal. CoveragePlot may return a patchwork, so unwrap it if needed.
highlight_layer <- annotate("rect",
                            xmin = start(peaks_in_window), xmax = end(peaks_in_window),
                            ymin = -Inf, ymax = Inf,
                            fill = highlight_color, alpha = highlight_alpha)
add_highlight <- function(p) {
  if (inherits(p, "patchwork")) {
    p[[1]] <- add_highlight(p[[1]])
    return(p)
  }
  p$layers <- c(list(highlight_layer), p$layers)
  p
}

# 5.1 Gene annotation, plus our own marks for the direction of transcription
p_gene <- AnnotationPlot(xpand, region = region)

# Strand and TSS of H1-10 (minus strand: TSS = end, transcription right -> left)
gene_strand <- as.character(strand(h1_span))
tss         <- if (gene_strand == "-") end(h1_span) else start(h1_span)
direction   <- if (gene_strand == "-") -1 else 1

# Height of the gene box and of its name in the track, read from Signac's plot,
# so the TSS arrow sits between them without changing the y limits
gene_y     <- layer_data(p_gene, 1)$y[1]
text_layer <- which(sapply(p_gene$layers, function(l) inherits(l$geom, "GeomText")))
label_y    <- if (length(text_layer)) layer_data(p_gene, text_layer[1])$y[1] else gene_y + 0.5
arrow_y    <- gene_y + 0.7 * (label_y - gene_y)

arrow_head <- arrow(length = unit(arrow_head_size, "inches"), type = "closed")

# Bent arrow: up from the TSS, then along the direction of transcription
if (strand_arrow_style %in% c("tss", "both")) {
  p_gene <- p_gene +
    annotate("segment", x = tss, xend = tss, y = gene_y, yend = arrow_y,
             colour = tss_arrow_color, linewidth = tss_arrow_linewidth) +
    annotate("segment", x = tss, xend = tss + direction * tss_arrow_length_bp,
             y = arrow_y, yend = arrow_y,
             colour = tss_arrow_color, linewidth = tss_arrow_linewidth,
             arrow = arrow_head)
}

# Chevrons: short arrows inside the gene box, all pointing the same way
if (strand_arrow_style %in% c("chevrons", "both")) {
  chev_x <- seq(start(h1_span) + chevron_spacing_bp / 2,
                end(h1_span)   - chevron_spacing_bp / 2,
                by = chevron_spacing_bp)
  p_gene <- p_gene +
    annotate("segment",
             x    = chev_x - direction * 30, xend = chev_x + direction * 30,
             y    = gene_y, yend = gene_y,
             colour = chevron_color, linewidth = 0.5,
             arrow = arrow(length = unit(arrow_head_size, "inches"),
                           type = "open", angle = 40))
}

# 5.2 Peaks
p_peaks <- PeakPlot(xpand, region = region)

# 5.3 Motifs: one row per TF (a TF without sites keeps an empty row).
# The x axis uses the same limits and the same 5% padding on each side as
# Signac's tracks above, so the motif marks line up with the peaks.
# The y-axis names take the colour of their TF; levels run bottom -> top.
p_motif <- ggplot(motif_sites) +
  geom_segment(aes(x = draw_start, xend = draw_end, y = TF, yend = TF, color = TF),
               linewidth = motif_linewidth, alpha = motif_alpha) +
  scale_color_manual(values = motif_colors) +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(limits = c(start(region), end(region)),
                     expand = expansion(mult = 0.05),
                     labels = scales::label_comma()) +
  labs(x = x_title, y = "Motifs") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.y     = element_text(size = 9, face = "bold",
                                   color = motif_colors[levels(motif_sites$TF)]),
    axis.ticks.y    = element_blank(),
    axis.line.y     = element_blank()
  )

shared_tracks <- lapply(list(p_gene, p_peaks, p_motif), add_highlight)

# ==============================================================================
# 6. ONE PDF PER LINEAGE: COVERAGE + SHARED TRACKS
# ==============================================================================
for (lin_name in names(lineages)) {
  celltypes <- intersect(lineages[[lin_name]], levels(droplevels(xpand$annotation_2)))
  if (length(celltypes) == 0) {
    warning("No cells for lineage ", lin_name, " - skipped.")
    next
  }
  message("Coverage plot: ", lin_name, " (", paste(celltypes, collapse = ", "), ")")

  # Coverage: one row per cell type of the lineage
  p_cov <- CoveragePlot(
    object      = xpand,
    region      = region,
    idents      = celltypes,
    ymax        = coverage_ymax,
    annotation  = FALSE,   # drawn separately (5.1)
    peaks       = FALSE,   # drawn separately (5.2)
    links       = FALSE
  ) + scale_fill_manual(values = colors_celltypes)

  # CombineTracks stacks the plots on one shared x axis (shown only at the bottom).
  # Coverage height scales with the number of cell types, so rows keep the same size.
  # Small top/bottom margins so the yellow boxes run almost unbroken between tracks.
  p <- CombineTracks(
    plotlist = c(list(add_highlight(p_cov)), shared_tracks),
    heights  = c(2 * length(celltypes), 2, 1, 4)   # coverage, genes, peaks, motifs
  ) & theme(plot.margin = margin(t = 1, r = 5.5, b = 1, l = 5.5))

  ggsave(file.path(outdir, paste0("coverage_H1-10_motifs_", lin_name, ".pdf")), p,
         width  = pdf_width,
         height = height_per_celltype * length(celltypes) + height_other_tracks)
}
