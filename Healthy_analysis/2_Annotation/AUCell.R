library(Seurat)
library(AUCell)
library(mixtools)
library(scCustomize)
library(dplyr)
library(tidyr)
library(ggplot2)


xpand <- readRDS(file = '/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/objects/individual_datasets/final_version/xpand_final_annot.rds')
ainci <- readRDS(file = '/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/objects/individual_datasets/final_version/ainci_final_annot.rds')
li <- readRDS(file = '/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/objects/individual_datasets/final_version/li_final_annot.rds')
integrated <- readRDS(file = "/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/objects/integrated_datasets_filtered_final_annotation.rds")

pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/UMAP_integrated_colors.pdf")
DimPlot(integrated, group.by = "new_annot", reduction = "umap_integrated_rpca", cols = colors)
DimPlot(integrated, group.by = "Dataset", reduction = "umap_integrated_rpca")
dev.off()

ST_HSC <- c(
  "MT3", "LPPR1", "DDX11", "KLF1", "PRDM8", "KIAA0664", "MYC", "ZAP70", 
  "GYPC", "FRMD6", "NDC80", "MAL", "IGFBP7", "ARX", "ARID2", "BUB1", 
  "SNORA36B", "MARCKSL1", "TNFSF13B", "TSPAN7", "ITGAL", "ZEB2", "DSC2", 
  "SLC40A1", "MEX3B", "NCRNA00173", "MGC33556", "TRERF1", "KAZALD1", 
  "GATA1", "DUSP10", "ADRA2A", "DCN", "KRTAP19-7", "PPP1R8", "ORC6L", 
  "TMEM229B", "RNASE3", "C6orf154", "CST7", "CD163", "LOC728989", "ARG1", 
  "EREG", "FAM123A", "MT1F", "SFMBT2", "DUSP10", "CNRIP1", "LRRC10", 
  "ZNF521", "VSTM1", "RNF130", "CPB1", "ESCO2", "KCNH2", "C16orf81", 
  "ZNF829", "RNFT2", "SOX4", "FLJ43093", "GPR45", "CRYM", "LILRA2", "HCST", 
  "FAM24A", "P2RY14", "LAT", "MLF1IP", "HBD", "RAB7B", "DUSP10", "KRT35", 
  "DHRS9", "TMEM22", "IL24", "SLC6A18", "CDT1", "IGLL3", "C1orf186", 
  "DHRS9", "PRDM2", "SPINK4", "CPPED1", "IGLL1", "PHACTR4", "MYC", 
  "C2orf32", "CLCNKA", "IL1RL1", "RYR3", "PRG2", "SLC18A2", "HSH2D", 
  "CNRIP1", "CPA3", "FCER1A", "HPGDS", "ZBTB16", "ZBTB16", "CDC45L", 
  "ZBTB16", "CDK6"
)

LT_HSC <- c(
  "PSRC1", "F12", "DEFA4", "MAF", "HLF", "C4orf18", "UBE2C", "HIST2H3C", 
  "AMICA1", "AVP", "FKBP9L", "GLI2", "C19orf33", "E2F2", "THY1", "NUSAP1", 
  "C4orf18", "SLC22A17", "TUBA4A", "EVI1", "CCDC42", "ZNF467", "ACOX2", 
  "FXYD6", "ID1", "HJURP", "AURKA", "CHD5", "CTSG", "RAB31", "FKBP9", 
  "DBNDD1", "BSX", "MYL9", "FGFR3", "PRC1", "C14orf73", "HIST1H3G", "BEX5", 
  "CDC2", "NCAPG", "ACACB", "NRBP2", "HMMR", "SNAP25", "LY6H", "MPDZ", 
  "RRAS", "C12orf48", "CNTNAP1", "AGPAT9", "ACVRL1", "CFH", "SLC26A11", 
  "FANCD2", "CEACAM1", "KIF2C", "LY6H", "FGD2", "HIST1H3B", "HLA-DMB", 
  "CDH7", "ProSAPiP1", "IER3", "NCRNA00200", "KLF5", "CDCA3", "AHRR", 
  "NCKAP1", "PTRF", "CCNF", "UCHL1", "NTN5", "EPHX2", "KIF11", "ST8SIA1", 
  "SPP1", "LY6G5C", "PRDM16", "MEG3", "PREX2", "ADCY4", "ANXA3", "SELM", 
  "CCDC46", "TRPM4", "CDC25B", "DLGAP5", "AZU1", "C3orf14", "TNFRSF25", 
  "TTLL7", "AURKA", "CMTM8", "DMKN", "C5orf32", "DHFR", "PDE10A", "GIMAP4", 
  "PTGR1", "KIFC1", "ASF1B", "PPP1R13B", "KIF15", "KIAA1598", "SCN8A", 
  "BEX1", "AURKB", "KLHDC8B", "CDA", "FGF20", "CLEC9A", "LRRC32", "IFI30", 
  "STAB1", "CDC20", "C14orf139", "CECR1", "FAM20C", "CENPA", "FGF20", 
  "C21orf63", "SIRPA", "PROCR", "MAP3K6", "WFS1", "TNFRSF4", "LYZ", "MYCT1", 
  "ECHDC2", "C9orf127", "LRRC29", "TMOD1", "DEFA1", "LOC731314", "CLEC7A"
)

merge <- merge(x = xpand, y = c(ainci, li))
merge <- JoinLayers(merge)

geneSets <- list(ST_HSC=ST_HSC, LT_HSC=LT_HSC)
cells_AUC <- AUCell_run(GetAssayData(merge, layer = 'counts'), geneSets)
AUC_xpand <- AUCell_run(GetAssayData(xpand, layer = 'counts'), geneSets)
AUC_ainci <- AUCell_run(GetAssayData(ainci, layer = 'counts'), geneSets)
AUC_li <- AUCell_run(GetAssayData(li, layer = 'counts'), geneSets)

### Plotting the AUC scores

tmp <- FetchData(integrated, vars=c('umapintegratedrpca_1', 'umapintegratedrpca_2', 'Dataset', 'new_annot'))
scores <- t(as.data.frame(getAUC(cells_AUC)))


tmp_scores <- merge(tmp, scores, by= "row.names")

pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/AUC_score.pdf")
tmp_scores <- tmp_scores[order(tmp_scores$ST_HSC),]
ggplot(tmp_scores, aes(x=umapintegratedrpca_1, y=umapintegratedrpca_2, color=scale(ST_HSC))) +
  ggrastr::geom_point_rast(size=1, alpha=0.8) +
  scale_color_viridis_c() +
  facet_wrap(~Dataset) +
  theme_classic()

tmp_scores <- tmp_scores[order(tmp_scores$LT_HSC),]
ggplot(tmp_scores, aes(x=umapintegratedrpca_1, y=umapintegratedrpca_2, color=scale(LT_HSC))) +
  ggrastr::geom_point_rast(size=1, alpha=0.8) +
  scale_color_viridis_c() +
  facet_wrap(~Dataset) +
  theme_classic()
dev.off()

### For plotting UMAP
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)
cells <- getAssignments(cells_assignment)

integrated$cell_test <- ifelse(rownames(integrated@meta.data) %in% cells[[1]], "ST_HSC", 
                        ifelse(rownames(integrated@meta.data) %in% cells[[2]], "LT_HSC", "Not assigned"))

integrated$cell_test_2 <- ifelse(rownames(integrated@meta.data) %in% cells_st_hsc, "ST_HSC", 
                        ifelse(rownames(integrated@meta.data) %in% cells_lt_hsc, "LT_HSC", "Not assigned"))

set.seed(333)
pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/AUCell_ST_LT_HSC.pdf")
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE)
Meta_Highlight_Plot(seurat_object = integrated, meta_data_column = "cell_test",
    meta_data_highlight = c("ST_HSC", 'LT_HSC'), highlight_color = c("firebrick", "dodgerblue"),
    background_color = "lightgray", reduction ='umap_integrated_rpca')
Meta_Highlight_Plot(seurat_object = integrated, meta_data_column = "cell_test_2",
    meta_data_highlight = c("ST_HSC", 'LT_HSC'), highlight_color = c("firebrick", "dodgerblue"),
    background_color = "lightgray", reduction ='umap_integrated_rpca')
dev.off()



#### PLOTTING DENSITY PLOTS

tmp <- FetchData(integrated, vars='Dataset')
df_merge <- t(as.data.frame(getAUC(cells_AUC)))
tmp_scores <- merge(tmp, df_merge, by= "row.names")

# Plot density for ST_HSC
pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/Density_ST_HSC.pdf")
ggplot(tmp_scores, aes(x = ST_HSC, fill = Dataset, color = Dataset)) +
  geom_density(alpha = 0.4) +
  theme_minimal() +
  labs(title = "Density Plot of ST_HSC Across Datasets",
       x = "ST_HSC Expression",
       y = "Density") +
  theme(legend.position = "top")

# Plot density for LT_HSC
ggplot(tmp_scores, aes(x = LT_HSC, fill = Dataset, color = Dataset)) +
  geom_density(alpha = 0.4) +
  theme_minimal() +
  labs(title = "Density Plot of LT_HSC Across Datasets",
       x = "LT_HSC Expression",
       y = "Density") +
  theme(legend.position = "top")
dev.off()








##### USING ONLY HSC, MPP and HSC_MPP CELLS #########

subset_hsc <- subset(integrated, subset = new_annot  %in% c("HSC", "MPP_HSC"))
AUC_hsc <- AUCell_run(GetAssayData(subset_hsc, layer = 'counts'), geneSets)
tmp <- FetchData(integrated, vars=c('umapintegratedrpca_1', 'umapintegratedrpca_2', 'Dataset', 'new_annot'))
scores <- t(as.data.frame(getAUC(AUC_hsc)))
tmp_scores <- merge(tmp, scores, by= "row.names")

pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/AUC_score_hsc.pdf")
tmp_scores <- tmp_scores[order(tmp_scores$ST_HSC),]
ggplot(tmp_scores, aes(x=umapintegratedrpca_1, y=umapintegratedrpca_2, color=scale(ST_HSC))) +
  ggrastr::geom_point_rast(size=1, alpha=0.8) +
  scale_color_viridis_c() +
  facet_wrap(~Dataset) +
  theme_classic()

tmp_scores <- tmp_scores[order(tmp_scores$LT_HSC),]
ggplot(tmp_scores, aes(x=umapintegratedrpca_1, y=umapintegratedrpca_2, color=scale(LT_HSC))) +
  ggrastr::geom_point_rast(size=1, alpha=0.8) +
  scale_color_viridis_c() +
  facet_wrap(~Dataset) +
  theme_classic()
dev.off()

### For plotting UMAP
cells_assignment <- AUCell_exploreThresholds(AUC_hsc, plotHist=TRUE, assign=TRUE)
cells <- getAssignments(cells_assignment)
AUC_df <- t(getAUC(AUC_hsc))
cells_st_hsc <- rownames(AUC_df)[AUC_df[,1] > 0.1]
cells_lt_hsc <- rownames(AUC_df)[AUC_df[,2] > 0.05]
length(cells_st_hsc)
cells_st_hsc <- getAUC(AUC_hsc)[,1] > 0.12

integrated$cell_test <- ifelse(rownames(integrated@meta.data) %in% cells[[1]], "ST_HSC", 
                        ifelse(rownames(integrated@meta.data) %in% cells[[2]], "LT_HSC", "Not assigned"))

integrated$cell_test_2 <- ifelse(rownames(integrated@meta.data) %in% cells_st_hsc, "ST_HSC", 
                        ifelse(rownames(integrated@meta.data) %in% cells_lt_hsc, "LT_HSC", "Not assigned"))

getThresholdSelected(cells_assignment)

set.seed(333)
pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/AUCell_hsc.pdf")
cells_assignment <- AUCell_exploreThresholds(AUC_hsc, plotHist=TRUE, assign=TRUE)
Meta_Highlight_Plot(seurat_object = integrated, meta_data_column = "cell_test",
    meta_data_highlight = c("ST_HSC", 'LT_HSC'), highlight_color = c("firebrick", "dodgerblue"),
    background_color = "lightgray", reduction ='umap_integrated_rpca')
Meta_Highlight_Plot(seurat_object = integrated, meta_data_column = "cell_test_2",
    meta_data_highlight = c("ST_HSC", 'LT_HSC'), highlight_color = c("firebrick", "dodgerblue"),
    background_color = "lightgray", reduction ='umap_integrated_rpca')
Meta_Highlight_Plot(seurat_object = integrated, meta_data_column = "cell_test_2",
    meta_data_highlight = c("ST_HSC", 'LT_HSC'), highlight_color = c("firebrick", "dodgerblue"),
    background_color = "lightgray", reduction ='umap_integrated_rpca')  
dev.off()

#### PLOTTING DENSITY PLOTS

tmp <- FetchData(integrated, vars='Dataset')
df_merge <- t(as.data.frame(getAUC(AUC_hsc)))
tmp_scores <- merge(tmp, df_merge, by= "row.names")

# Plot density for ST_HSC
pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/Density_ST_HSC.pdf")
ggplot(tmp_scores, aes(x = ST_HSC, fill = Dataset, color = Dataset)) +
  geom_density(alpha = 0.4) +
  theme_minimal() +
  labs(title = "Density Plot of ST_HSC Across Datasets",
       x = "ST_HSC AUC score",
       y = "Density") +
  theme(legend.position = "top")

# Plot density for LT_HSC
ggplot(tmp_scores, aes(x = LT_HSC, fill = Dataset, color = Dataset)) +
  geom_density(alpha = 0.4) +
  theme_minimal() +
  labs(title = "Density Plot of LT_HSC Across Datasets",
       x = "LT_HSC AUC score",
       y = "Density") +
  theme(legend.position = "top")
DimPlot(integrated, group.by = "Dataset", reduction = "umap_integrated_rpca")
dev.off()








#######
### PLOTS ITZIAR ###
###

library(UCell)
library(viridis)
AUC_int <- AddModuleScore_UCell(integrated, features = geneSets, assay = 'RNA')
colnames(AUC_int@meta.data)
signature.names <- paste0(names(geneSets), '_UCell')
AUC_int <- subset(AUC_int, subset = new_annot  %in% c("HSC", "MPP_HSC"))

FeaturePlot(AUC_int, features = signature.names ,order = T, repel = TRUE, pt.size = 0.5) & theme(title = (element_text(size=12))) &
  scale_colour_gradientn(colours = viridis(n = 5, option = 'D'))

VlnPlot(AUC_int, features = signature.names, pt.size = 0.1, group.by = 'new_annot') & theme(title =(element_text(size=8)),axis.text.y = element_text(size = 7),axis.title.x = element_blank(),axis.text.x = element_text(size = 7,hjust = 0.5, angle = 0))

pdf("/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/plots/Visualization/VlnPlot_AUC.pdf")
FeaturePlot(AUC_int, features = signature.names,reduction= 'umap_integrated_rpca' ,order = T, repel = TRUE, pt.size = 0.5) & theme(title = (element_text(size=12))) &
  scale_colour_gradientn(colours = viridis(n = 5, option = 'D'))
VlnPlot(AUC_int, features = signature.names, pt.size = 0.1, group.by = 'new_annot', alpha = 0) & theme(title =(element_text(size=8)),axis.text.y = element_text(size = 7),axis.title.x = element_blank(),axis.text.x = element_text(size = 7,hjust = 0.5, angle = 0))
dev.off()

table(AUC_int$annotation_2)

# RENAME MPP_HSC TO HSC

AUC_int$annotation_2 <- ifelse(AUC_int$new_annot == "MPP_HSC", "HSC", as.character(AUC_int$new_annot))
AUC_int$annotation_2 <- factor(AUC_int$annotation_2, levels = c('HSC', 'MPP', 'CLP', 'ProB', 'PreB', 'ERP', 'Eo/B/Mast', 'GMP', 'MDP', 'MEP', 'MKP'))
table(AUC_int$annotation_2)
saveRDS(AUC_int, file = "/ibex/user/sotoorda/masterh1/public_data_analysis/3_datasets_analysis/objects/integrated_datasets_filtered_final_annotation.rds")