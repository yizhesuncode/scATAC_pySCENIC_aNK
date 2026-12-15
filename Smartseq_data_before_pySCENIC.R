#Prepare all the packages below for the following running

library(cowplot) 
library(ggplotify)
library(reshape2)
library(scales)
library(stats)
library(rlang)
library(viridis)
library(devtools)
library(stringr)
library(ggplot2)
library(Seurat)
library(dplyr)
library(ggpubr)
library(Seurat)
library(dplyr)
library(DoubletFinder)
library(shinythemes)
library(ggsci)
library(immunedeconv)
library(tibble)
library(org.Hs.eg.db)
library(RcisTarget)
library(ComplexHeatmap)
library(ComplexHeatmap)
library(infercnv)
library(devtools)
library(scHCL)
library(harmony)
library(SCopeLoomR)
library(igraph)
library(readxl) 
library(dittoSeq)
library(ggpubr)
library(HGNChelper)

#Read the seurat object with already clustered from 7 ovarian patients
#Standard workflow using SCTranform; RunPCA; RunHarmony;RunUMAP,FindNeighbors, FindClusters

IPLA_NK_merge=readRDS("~/data_my_single_cell/Rds_file/IPLA_NK_merge.rds")

IPLA_NK_merge@meta.data[1:5,]
FeaturePlot(IPLA_NK_merge,features = c("PRDM1","STAT2"),reduction = "umap",label = T)

IPLA_NK_merge@meta.data$patient_ID <- case_when(
  grepl("^IPLA1062", rownames(IPLA_NK_merge@meta.data)) ~ "Smartseq3_ov1",
  grepl("^IPLA1065", rownames(IPLA_NK_merge@meta.data))   ~ "Smartseq3_ov2",
  grepl("^VZB001", rownames(IPLA_NK_merge@meta.data))   ~ "Smartseq2_ov1",
  grepl("^VZB002", rownames(IPLA_NK_merge@meta.data))   ~ "Smartseq2_ov2",
  grepl("^VZB003", rownames(IPLA_NK_merge@meta.data))   ~ "Smartseq2_ov3",
  grepl("^VZB004", rownames(IPLA_NK_merge@meta.data))   ~ "Smartseq2_ov4",
  grepl("^VZB005", rownames(IPLA_NK_merge@meta.data))   ~ "Smartseq2_ov5",
  TRUE ~ "Unknown"
)

library(dittoSeq)



Idents(IPLA_NK_merge) <- "Cluster_final"
cors <- dittoColors(13) 
#Visualize the UMAP 
DimPlot(
  IPLA_NK_merge,
  reduction = "umap",
  label = TRUE,
  label.size = 5,
  cols = cors
) +
  labs(
    title = "UMAP of NK Cell Clusters from Smartseq3"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_text(size = 15),       
    axis.text = element_text(size = 12),       
    legend.text = element_text(size = 14),     
    legend.title = element_text(size = 14),     
    plot.title = element_text(hjust = 0.5, size = 16),  
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  xlab("UMAP_1") + ylab("UMAP_2")


#NK cell annotation using scType 



source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

#Load our annotation dataset
NKdb5_ = "~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx"
tissue = "Immune system"

#a=read.xlsx("~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx")


gs_list = gene_sets_prepare(NKdb5_, tissue)

es.max = sctype_score(scRNAseqData = IPLA_NK_merge[["SCT"]]@scale.data, scaled = TRUE, 
                      gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)


cL_resutls = do.call("rbind", lapply(unique(IPLA_NK_merge@meta.data$Cluster_final), function(cl){
  es.max.cl = sort(rowSums(es.max[ ,rownames(IPLA_NK_merge@meta.data[IPLA_NK_merge@meta.data$Cluster_final==cl, ])]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(IPLA_NK_merge@meta.data$Cluster_final==cl)), 10)
}))

NKsctype_scores = cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  
NKsctype_scores$type[as.numeric(as.character(NKsctype_scores$scores)) < NKsctype_scores$ncells/4] = "Unknown"
NKsctype_scores
results=as.data.frame(NKsctype_scores)

#Save the annotation results
write.csv(results,"~/IPLA_tumor_NK_Pyscenic/csv_files/Clusters_annotation_merged_aNK_annotation_IPLA.csv")



#Load ILC dataset ###For revision
NKdb5_ = "~/data_my_single_cell/annotation_ref/ILC_signatures.xlsx"
tissue = "Immune system"

gs_list = gene_sets_prepare(NKdb5_, tissue)

es.max = sctype_score(scRNAseqData = IPLA_NK_merge[["SCT"]]@scale.data, scaled = TRUE, 
                      gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)


cL_resutls = do.call("rbind", lapply(unique(IPLA_NK_merge@meta.data$Cluster_final), function(cl){
  es.max.cl = sort(rowSums(es.max[ ,rownames(IPLA_NK_merge@meta.data[IPLA_NK_merge@meta.data$Cluster_final==cl, ])]), decreasing = !0)
  head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(IPLA_NK_merge@meta.data$Cluster_final==cl)), 10)
}))

NKsctype_scores = cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  
NKsctype_scores$type[as.numeric(as.character(NKsctype_scores$scores)) < NKsctype_scores$ncells/4] = "Unknown"
NKsctype_scores






##Add the NK annotation result
cf <- as.character(IPLA_NK_merge$Cluster_final)

IPLA_NK_merge$Cluster_final <- dplyr::recode(
  cf,
  "Cluster_1" = "Cluster_1(Adaptive NK)",
  "Cluster_8" = "Cluster_8(Conventional NK)",
  "Cluster_4" = "Cluster_4(Inflamed NK)"
)

IPLA_NK_merge$Cluster_final <- factor(IPLA_NK_merge$Cluster_final)
IPLA_NK_merge$Cluster_final



##Visualize total NK cells distribution within the patients

df_all <- IPLA_NK_merge@meta.data %>%
  as.data.frame() %>%
  dplyr::count(patient_ID, name = "n")

df_all$patient_ID <- factor(df_all$patient_ID, levels = c(
  "Smartseq3_ov1", "Smartseq3_ov2", "Smartseq2_ov1", "Smartseq2_ov2", "Smartseq2_ov3",
  "Smartseq2_ov4", "Smartseq2_ov5"
))

ggplot(df_all, aes(x = reorder(patient_ID, -n), y = n, fill = patient_ID)) +
  geom_col(width = 0.7, color = "white", show.legend = FALSE) +
  geom_text(aes(label = n), vjust = -0.4, size = 5) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Total cell contributions by patients",
    x = "Patient ID",
    y = "Number of cells"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5), 
    axis.text.x = element_text(angle = 45,size = 20,hjust = 1),
    axis.text.y  = element_text(size = 20),
    axis.title.x = element_text(size = 20),           
    axis.title.y = element_text(size = 20)  
  )


##Visualize the adaptive NK distribution within the patients
table(IPLA_NK_merge$patient_ID[IPLA_NK_merge$Cluster_final == "Cluster_1(Adaptive NK)"])


df <- IPLA_NK_merge@meta.data %>%
  as.data.frame() %>%
  dplyr::filter(Cluster_final == "Cluster_1(Adaptive NK)") %>%
  dplyr::count(patient_ID)

ggplot(df, aes(x = reorder(patient_ID, -n), y = n, fill = patient_ID)) +
  geom_col(width = 0.7, color = "white", show.legend = FALSE) + 
  geom_text(aes(label = n), vjust = -0.4, size = 6) +
  scale_fill_brewer(palette = "Set2") + 
  labs(
    title = "Distribution of patients within Cluster_1 (Adaptive NK)",
    x = "Patient ID",
    y = "Number of cells"
  ) +
  theme_minimal(base_size = 18) +  # 简洁主题
  theme(
    plot.title = element_text(hjust = 0.5), 
    axis.text.x = element_text(angle = 45,size = 20,hjust = 1),
    axis.text.y  = element_text(size = 20),
    axis.title.x = element_text(size = 20),           
    axis.title.y = element_text(size = 20)  
  )


#Use addmodulescore to score the adaptive NK cluster (Cluster 1)
#Read our annotation geneset

NK_annotation=read_xlsx("~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx")
aNK_gene <- strsplit(NK_annotation$geneSymbolmore1[1], ",")[[1]]
aNK_gene<- trimws(aNK_gene)  
aNK_gene<- unique(aNK_gene)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(aNK_gene),
  name = "aNK_Score"
)
#Set Cluster 1 as the reference group 
ref_group <- "Cluster_1"
df <- IPLA_NK_merge@meta.data %>%
  dplyr::select(aNK_Score1, Cluster_final) %>%
  dplyr::rename(score = aNK_Score1, group = Cluster_final) %>%
  dplyr::mutate(group = as.factor(group))

mat <- pairwise.wilcox.test(df$score, df$group, p.adjust.method = "BH")$p.value

# Initialize the list
pval_list <- list()

# One situation：ref_group  in rownames
if (ref_group %in% rownames(mat)) {
  idx <- which(!is.na(mat[ref_group, ]))
  if (length(idx) > 0) {
    pval_list[[length(pval_list) + 1]] <- data.frame(
      group1 = ref_group,
      group2 = names(idx),
      p.adj = unname(mat[ref_group, idx])
    )
  }
}

# One situation:ref_group in colnames
if (ref_group %in% colnames(mat)) {
  idx <- which(!is.na(mat[, ref_group]))
  if (length(idx) > 0) {
    pval_list[[length(pval_list) + 1]] <- data.frame(
      group1 = rownames(mat)[idx],
      group2 = ref_group,
      p.adj = unname(mat[idx, ref_group])
    )
  }
}

# Combine all the results
pval_df <- do.call(rbind, pval_list)

# Add y.position
pval_df$y.position <- seq(max(df$score) * 1.05, by = 0.2, length.out = nrow(pval_df))

# Transder p vaule to asterisk marks
pval_df$p.signif <- cut(pval_df$p.adj,
                        breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
                        labels = c("****", "***", "**", "*", "ns"))

#Visualize the violin map showing the comparsion of aNK score across all the clusters
ggviolin(
  df, x = "group", y = "score",
  fill = "group",
  palette = cors,
  trim = FALSE,           
  draw_quantiles = NULL   
) +
  geom_jitter(
    width = 0.15,
    size = 1,
    alpha = 0.8,
    shape = 16,            
    color = "black"
  ) +
 # stat_pvalue_manual(
 #   pval_df,
 #   label = "p.signif",
 #   y.position = "y.position",
  #  tip.length = 0.01,
  #  size = 4.5
 # ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2) 
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),        
    axis.line = element_line(color = "black", size = 0.4),
    axis.ticks = element_line(size = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 20),
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 20),
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "Adaptive NK Module Score"
  )


################################
#########For revision############
#========================
# 1. read annotation
#========================
library(Seurat)
library(dplyr)
library(tidyr)
library(ggpubr)
library(readxl)

NK_annotation <- read_xlsx("~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx")

# aNK genes
aNK_gene <- strsplit(NK_annotation$geneSymbolmore1[1], ",")[[1]]
aNK_gene <- trimws(aNK_gene)
aNK_gene <- unique(aNK_gene)

# ILC genes
# 这里我默认 ILC gene list 在 geneSymbolmore1 的第4行
# 如果你的 ILC 基因不是第4行，请把 4 改成对应行号
ILC1_gene <- strsplit(NK_annotation$geneSymbolmore1[6], ",")[[1]]
ILC1_gene <- trimws(ILC1_gene)
ILC1_gene <- unique(ILC1_gene)



# 2. keep genes existing in object
#========================
aNK_gene_use <- intersect(aNK_gene, rownames(IPLA_NK_merge))
ILC1_gene_use <- intersect(ILC1_gene, rownames(IPLA_NK_merge))

cat("aNK genes found in object:", length(aNK_gene_use), "\n")
cat("ILC1 genes found in object:", length(ILC1_gene_use), "\n")

#========================
# 3. calculate module scores
#========================
IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(aNK_gene_use),
  name = "aNK_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC1_gene_use),
  name = "ILC1_Score"
)

#========================
# 4. make long-format dataframe
#========================
df_long <- IPLA_NK_merge@meta.data %>%
  dplyr::select(Cluster_final, aNK_Score1, ILC1_Score1) %>%
  dplyr::rename(
    group = Cluster_final,
    aNK = aNK_Score1,
    ILC1 = ILC1_Score1
  ) %>%
  pivot_longer(
    cols = c(aNK, ILC1),
    names_to = "Signature",
    values_to = "score"
  ) %>%
  mutate(
    group = factor(group),
    Signature = factor(Signature, levels = c("aNK", "ILC1"))
  )

#========================
# 5. compare aNK vs ILC1 within each cluster
#========================
stat.test <- compare_means(
  score ~ Signature,
  group.by = "group",
  data = df_long,
  method = "wilcox.test"
)

y.max <- df_long %>%
  group_by(group) %>%
  summarise(y.position = max(score, na.rm = TRUE) + 0.05)

stat.test <- left_join(stat.test, y.max, by = "group")

#========================
# 6. plot: violin only, no boxplot
#========================
p <- ggviolin(
  df_long,
  x = "group",
  y = "score",
  fill = "Signature",
  color = "Signature",
  palette = c("aNK" = "#D55E00", "ILC1" = "#0072B2"),
  trim = FALSE,
  position = position_dodge(0.8)
) +
  geom_jitter(
    aes(color = Signature),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    size = 0.5,
    alpha = 0.5,
    shape = 16
  ) +
  stat_pvalue_manual(
    stat.test,
    label = "p.signif",
    y.position = "y.position",
    xmin = "group",
    xmax = "group",
    tip.length = 0.01,
    size = 4
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 20),
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 20),
    legend.title = element_blank(),
    legend.position = "right"
  ) +
  labs(
    x = NULL,
    y = "Module Score"
  )

print(p)




###ILC2
# 1. read annotation
#========================
NK_annotation <- read_xlsx("~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx")

# aNK genes
aNK_gene <- strsplit(NK_annotation$geneSymbolmore1[1], ",")[[1]]
aNK_gene <- trimws(aNK_gene)
aNK_gene <- unique(aNK_gene)

# ILC2 genes
ILC2_gene <- strsplit(NK_annotation$geneSymbolmore1[7], ",")[[1]]
ILC2_gene <- trimws(ILC2_gene)
ILC2_gene <- unique(ILC2_gene)

#========================
# 2. keep genes existing in object
#========================
aNK_gene_use <- intersect(aNK_gene, rownames(IPLA_NK_merge))
ILC2_gene_use <- intersect(ILC2_gene, rownames(IPLA_NK_merge))

cat("aNK genes found in object:", length(aNK_gene_use), "\n")
cat("ILC2 genes found in object:", length(ILC2_gene_use), "\n")

#========================
# 3. calculate module scores
#========================
IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(aNK_gene_use),
  name = "aNK_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC2_gene_use),
  name = "ILC2_Score"
)

#========================
# 4. make long-format dataframe
#========================
df_long <- IPLA_NK_merge@meta.data %>%
  dplyr::select(Cluster_final, aNK_Score1, ILC2_Score1) %>%
  dplyr::rename(
    group = Cluster_final,
    aNK = aNK_Score1,
    ILC2 = ILC2_Score1
  ) %>%
  pivot_longer(
    cols = c(aNK, ILC2),
    names_to = "Signature",
    values_to = "score"
  ) %>%
  mutate(
    group = factor(group),
    Signature = factor(Signature, levels = c("aNK", "ILC2"))
  )

#========================
# 5. compare aNK vs ILC2 within each cluster
#========================
stat.test <- compare_means(
  score ~ Signature,
  group.by = "group",
  data = df_long,
  method = "wilcox.test"
)

y.max <- df_long %>%
  group_by(group) %>%
  summarise(y.position = max(score, na.rm = TRUE) + 0.05)

stat.test <- left_join(stat.test, y.max, by = "group")

#========================
# 6. plot: violin only, no boxplot
#========================
p <- ggviolin(
  df_long,
  x = "group",
  y = "score",
  fill = "Signature",
  color = "Signature",
  palette = c("aNK" = "#D55E00", "ILC2" = "#0072B2"),
  trim = FALSE,
  position = position_dodge(0.8)
) +
  geom_jitter(
    aes(color = Signature),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    size = 0.5,
    alpha = 0.5,
    shape = 16
  ) +
  stat_pvalue_manual(
    stat.test,
    label = "p.signif",
    y.position = "y.position",
    xmin = "group",
    xmax = "group",
    tip.length = 0.01,
    size = 4
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 20),
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 20),
    legend.title = element_blank(),
    legend.position = "right"
  ) +
  labs(
    x = NULL,
    y = "Module Score"
  )

print(p)

###################################
##########ILC3#####################
####################################

NK_annotation <- read_xlsx("~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx")

# aNK genes
aNK_gene <- strsplit(NK_annotation$geneSymbolmore1[1], ",")[[1]]
aNK_gene <- trimws(aNK_gene)
aNK_gene <- unique(aNK_gene)

# ILC3 genes
ILC3_gene <- strsplit(NK_annotation$geneSymbolmore1[8], ",")[[1]]
ILC3_gene <- trimws(ILC3_gene)
ILC3_gene <- unique(ILC3_gene)

#========================
# 2. keep genes existing in object
#========================
aNK_gene_use <- intersect(aNK_gene, rownames(IPLA_NK_merge))
ILC3_gene_use <- intersect(ILC3_gene, rownames(IPLA_NK_merge))

cat("aNK genes found in object:", length(aNK_gene_use), "\n")
cat("ILC3 genes found in object:", length(ILC3_gene_use), "\n")

#========================
# 3. calculate module scores
#========================
IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(aNK_gene_use),
  name = "aNK_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC3_gene_use),
  name = "ILC3_Score"
)

#========================
# 4. make long-format dataframe
#========================
df_long <- IPLA_NK_merge@meta.data %>%
  dplyr::select(Cluster_final, aNK_Score1, ILC3_Score1) %>%
  dplyr::rename(
    group = Cluster_final,
    aNK = aNK_Score1,
    ILC3 = ILC3_Score1
  ) %>%
  pivot_longer(
    cols = c(aNK, ILC3),
    names_to = "Signature",
    values_to = "score"
  ) %>%
  mutate(
    group = factor(group),
    Signature = factor(Signature, levels = c("aNK", "ILC3"))
  )

#========================
# 5. compare aNK vs ILC3 within each cluster
#========================
stat.test <- compare_means(
  score ~ Signature,
  group.by = "group",
  data = df_long,
  method = "wilcox.test"
)

y.max <- df_long %>%
  group_by(group) %>%
  summarise(y.position = max(score, na.rm = TRUE) + 0.05)

stat.test <- left_join(stat.test, y.max, by = "group")

#========================
# 6. plot: violin only, no boxplot
#========================
p <- ggviolin(
  df_long,
  x = "group",
  y = "score",
  fill = "Signature",
  color = "Signature",
  palette = c("aNK" = "#D55E00", "ILC3" = "#0072B2"),
  trim = FALSE,
  position = position_dodge(0.8)
) +
  geom_jitter(
    aes(color = Signature),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    size = 0.5,
    alpha = 0.5,
    shape = 16
  ) +
  stat_pvalue_manual(
    stat.test,
    label = "p.signif",
    y.position = "y.position",
    xmin = "group",
    xmax = "group",
    tip.length = 0.01,
    size = 4
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 20),
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 20),
    legend.title = element_blank(),
    legend.position = "right"
  ) +
  labs(
    x = NULL,
    y = "Module Score"
  )

print(p)

#########################
#========================
NK_annotation <- read_xlsx("~/data_my_single_cell/annotation_ref/NK_annotation_6.xlsx")

#========================
# 2. define gene sets
#========================
# aNK genes
aNK_gene <- strsplit(NK_annotation$geneSymbolmore1[1], ",")[[1]]
aNK_gene <- trimws(aNK_gene)
aNK_gene <- unique(aNK_gene)

# ILC1 genes
ILC1_gene <- strsplit(NK_annotation$geneSymbolmore1[6], ",")[[1]]
ILC1_gene <- trimws(ILC1_gene)
ILC1_gene <- unique(ILC1_gene)

# ILC2 genes
ILC2_gene <- strsplit(NK_annotation$geneSymbolmore1[7], ",")[[1]]
ILC2_gene <- trimws(ILC2_gene)
ILC2_gene <- unique(ILC2_gene)

# ILC3 genes
ILC3_gene <- strsplit(NK_annotation$geneSymbolmore1[8], ",")[[1]]
ILC3_gene <- trimws(ILC3_gene)
ILC3_gene <- unique(ILC3_gene)

#========================
# 3. keep genes existing in Seurat object
#========================
aNK_gene_use  <- intersect(aNK_gene, rownames(IPLA_NK_merge))
ILC1_gene_use <- intersect(ILC1_gene, rownames(IPLA_NK_merge))
ILC2_gene_use <- intersect(ILC2_gene, rownames(IPLA_NK_merge))
ILC3_gene_use <- intersect(ILC3_gene, rownames(IPLA_NK_merge))

cat("aNK genes found in object:", length(aNK_gene_use), "\n")
cat("ILC1 genes found in object:", length(ILC1_gene_use), "\n")
cat("ILC2 genes found in object:", length(ILC2_gene_use), "\n")
cat("ILC3 genes found in object:", length(ILC3_gene_use), "\n")

#========================
# 4. calculate module scores
#    如果之前已经算过，可以跳过这一步
#========================
IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(aNK_gene_use),
  name = "aNK_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC1_gene_use),
  name = "ILC1_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC2_gene_use),
  name = "ILC2_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC3_gene_use),
  name = "ILC3_Score"
)

#========================
# 5. subset Cluster_1 only
#========================
df_long <- IPLA_NK_merge@meta.data %>%
  dplyr::filter(Cluster_final == "Cluster_1") %>%
  dplyr::select(aNK_Score1, ILC1_Score1, ILC2_Score1, ILC3_Score1) %>%
  dplyr::rename(
    aNK  = aNK_Score1,
    ILC1 = ILC1_Score1,
    ILC2 = ILC2_Score1,
    ILC3 = ILC3_Score1
  ) %>%
  pivot_longer(
    cols = c(aNK, ILC1, ILC2, ILC3),
    names_to = "Signature",
    values_to = "score"
  ) %>%
  mutate(
    Signature = factor(Signature, levels = c("aNK", "ILC1", "ILC2", "ILC3"))
  )

#========================
# 6. manually calculate only 3 comparisons
#    aNK vs ILC1 / ILC2 / ILC3
#========================
stat.test <- data.frame(
  group1 = c("aNK", "aNK", "aNK"),
  group2 = c("ILC1", "ILC2", "ILC3"),
  p = c(
    wilcox.test(score ~ Signature,
                data = subset(df_long, Signature %in% c("aNK", "ILC1")))$p.value,
    wilcox.test(score ~ Signature,
                data = subset(df_long, Signature %in% c("aNK", "ILC2")))$p.value,
    wilcox.test(score ~ Signature,
                data = subset(df_long, Signature %in% c("aNK", "ILC3")))$p.value
  )
)

# multiple testing correction
stat.test$p.adj <- p.adjust(stat.test$p, method = "BH")

# significance labels
stat.test$p.signif <- cut(
  stat.test$p.adj,
  breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
  labels = c("****", "***", "**", "*", "ns")
)

# automatic y positions (robust, no length mismatch)
y_base <- max(df_long$score, na.rm = TRUE)
stat.test$y.position <- seq(
  from = y_base + 0.08,
  by = 0.06,
  length.out = nrow(stat.test)
)

print(stat.test)

#========================
# 7. plot
#========================
p <- ggviolin(
  df_long,
  x = "Signature",
  y = "score",
  fill = "Signature",
  color = "Signature",
  palette = c(
    "aNK"  = "#D55E00",
    "ILC1" = "#0072B2",
    "ILC2" = "#009E73",
    "ILC3" = "#CC79A7"
  ),
  trim = FALSE
) +
  geom_jitter(
    aes(color = Signature),
    width = 0.15,
    size = 0.5,
    alpha = 0.5,
    shape = 16
  ) +
  stat_pvalue_manual(
    stat.test,
    label = "p.signif",
    y.position = "y.position",
    tip.length = 0.01,
    size = 4
  ) +
  scale_y_continuous(
    limits = c(min(df_long$score, na.rm = TRUE), max(stat.test$y.position) + 0.05)
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 18),
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 18),
    plot.title = element_text(size = 18),
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "Module Score",
    title = "Adaptive_NK_cells"
  )

print(p)



# 1. read annotation file
#========================
NK_annotation <- read_xlsx("~/data_my_single_cell/annotation_ref/ILC_signatures.xlsx")

#========================
# 2. define gene sets
#========================
# ILC1 genes
ILC1_gene <- strsplit(NK_annotation$geneSymbolmore1[1], ",")[[1]]
ILC1_gene <- trimws(ILC1_gene)
ILC1_gene <- unique(ILC1_gene)

# ILC2 genes
ILC2_gene <- strsplit(NK_annotation$geneSymbolmore1[2], ",")[[1]]
ILC2_gene <- trimws(ILC2_gene)
ILC2_gene <- unique(ILC2_gene)

# ILC3 genes
ILC3_gene <- strsplit(NK_annotation$geneSymbolmore1[3], ",")[[1]]
ILC3_gene <- trimws(ILC3_gene)
ILC3_gene <- unique(ILC3_gene)

# NK genes
NK_gene <- strsplit(NK_annotation$geneSymbolmore1[4], ",")[[1]]
NK_gene <- trimws(NK_gene)
NK_gene <- unique(NK_gene)

#========================
# 3. keep genes existing in object
#========================
ILC1_gene_use <- intersect(ILC1_gene, rownames(IPLA_NK_merge))
ILC2_gene_use <- intersect(ILC2_gene, rownames(IPLA_NK_merge))
ILC3_gene_use <- intersect(ILC3_gene, rownames(IPLA_NK_merge))
NK_gene_use   <- intersect(NK_gene, rownames(IPLA_NK_merge))

cat("ILC1 genes found in object:", length(ILC1_gene_use), "\n")
cat("ILC2 genes found in object:", length(ILC2_gene_use), "\n")
cat("ILC3 genes found in object:", length(ILC3_gene_use), "\n")
cat("NK genes found in object:", length(NK_gene_use), "\n")

#========================
# 4. calculate module scores
#========================
IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC1_gene_use),
  name = "ILC1_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC2_gene_use),
  name = "ILC2_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(ILC3_gene_use),
  name = "ILC3_Score"
)

IPLA_NK_merge <- AddModuleScore(
  object = IPLA_NK_merge,
  features = list(NK_gene_use),
  name = "NK_Score"
)

#========================
# 5. make dataframe
#========================
df_score <- IPLA_NK_merge@meta.data %>%
  dplyr::select(
    Cluster_final,
    ILC1_Score1,
    ILC2_Score1,
    ILC3_Score1,
    NK_Score1
  ) %>%
  dplyr::rename(
    group = Cluster_final,
    ILC1 = ILC1_Score1,
    ILC2 = ILC2_Score1,
    ILC3 = ILC3_Score1,
    NK   = NK_Score1
  ) %>%
  mutate(group = factor(group))

#========================
# 6. long format for plotting
#========================
df_long <- df_score %>%
  pivot_longer(
    cols = c(NK, ILC1, ILC2, ILC3),
    names_to = "Signature",
    values_to = "score"
  ) %>%
  mutate(
    Signature = factor(Signature, levels = c("NK", "ILC1", "ILC2", "ILC3"))
  )

#========================
# 7. violin plot across all clusters
#========================
p1 <- ggviolin(
  df_long,
  x = "group",
  y = "score",
  fill = "Signature",
  color = "Signature",
  palette = c(
    "NK"   = "#D55E00",
    "ILC1" = "#0072B2",
    "ILC2" = "#009E73",
    "ILC3" = "#CC79A7"
  ),
  trim = FALSE,
  position = position_dodge(0.9)
) +
  geom_jitter(
    aes(color = Signature),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.9
    ),
    size = 0.4,
    alpha = 0.4,
    shape = 16
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
    axis.text.y = element_text(size = 13),
    axis.title = element_text(size = 16),
    legend.title = element_blank(),
    legend.position = "right"
  ) +
  labs(
    x = NULL,
    y = "Module Score"
  )

print(p1)

#========================
# 8. average score per cluster (heatmap)
#========================
df_avg <- df_score %>%
  group_by(group) %>%
  summarise(
    NK   = mean(NK, na.rm = TRUE),
    ILC1 = mean(ILC1, na.rm = TRUE),
    ILC2 = mean(ILC2, na.rm = TRUE),
    ILC3 = mean(ILC3, na.rm = TRUE)
  ) %>%
  as.data.frame()

rownames(df_avg) <- df_avg$group
df_avg$group <- NULL

pheatmap(
  mat = as.matrix(df_avg),
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  main = "Average module scores by cluster",
  fontsize = 12,
  fontsize_row = 16,
  fontsize_col = 16,
  cellwidth = 35,
  cellheight = 25
)
#========================
# 9. NK dominance score
#========================
df_score <- df_score %>%
  mutate(
    ILC_max = pmax(ILC1, ILC2, ILC3),
    NK_dominance = NK - ILC_max
  )

IPLA_NK_merge$NK_dominance <- df_score$NK_dominance

#========================
# 10. plot NK dominance score
#========================
p2 <- ggviolin(
  df_score,
  x = "group",
  y = "NK_dominance",
  fill = "group",
  palette = cors,
  trim = FALSE
) +
  geom_jitter(
    width = 0.15,
    size = 0.4,
    alpha = 0.4,
    shape = 16,
    color = "black"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
    axis.text.y = element_text(size = 13),
    axis.title = element_text(size = 16),
    legend.position = "none"
  ) +
  labs(
    x = NULL,
    y = "NK score - max(ILC1, ILC2, ILC3)"
  )

print(p2)

#========================
# 11. summarize cluster-level dominance
#========================
df_dominance_avg <- df_score %>%
  group_by(group) %>%
  summarise(
    mean_NK_dominance = mean(NK_dominance, na.rm = TRUE),
    median_NK_dominance = median(NK_dominance, na.rm = TRUE),
    n_cells = n()
  )

print(df_dominance_avg)









####
IPLA_NK_merge=readRDS("~/data_my_single_cell/Rds_file/IPLA_NK_merge.rds")

IPLA_NK_merge@meta.data[1:5,]


aNK <- subset(IPLA_NK_merge, subset = Cluster_final == "Cluster_1")

aNK_matrix <- GetAssayData(aNK, assay = "SCT", slot = "counts")

# 1) 去掉核糖体,线粒体基因
rm_pattern <- "^(RPL|RPS|MRPL|MRPS|MT-|MTRNR|MTRNR2L|HIST)"
keep <- !grepl(rm_pattern, rownames(aNK_matrix))
aNK_matrix_noRibo <- aNK_matrix[keep, ]


# （可选）检查一下到底去掉了多少
c(
  n_gene_before = nrow(aNK_matrix),
  n_gene_after  = nrow(aNK_matrix_noRibo),
  n_ribo_removed = sum(!keep)
)

saveRDS(aNK_matrix_noRibo,"~/IPLA_tumor_NK_Pyscenic/For_revision/aNK_matrix_noRibo.rds")


FeaturePlot



























































###########Prepare the Pyscenic-required input ###########

#Extract the expression matrix 
Idents(IPLA_NK_merge) <- "Cluster_final"
write.csv(t(as.matrix(IPLA_NK_merge@assays$SCT@counts)),file = "~/IPLA_tumor_NK_Pyscenic/IPLA_NK_exp.csv")

#Enter into the pyscenic miniconda environment
library(reticulate)
use_condaenv("pyscenic", required = TRUE)
###########Start the pyscenic in Linux server using Shell script 

###########Prepare the files for pyscenic downstream analysis 

#Build the function to prepare multiple files required for the pyscenic downstream analysis in Python
ct
seurat_to_adata <- function(object,#seurat object
                            Dimension=c('UMAP','TSNE'),#Types of reduction
                            path){#Save directory
  seurat_obj <- object
  seurat_obj$barcode <- colnames(seurat_obj)
  if(Dimension=='UMAP'){
    cell.embeddings<- seurat_obj@reductions$umap@cell.embeddings
    seurat_obj$UMAP_1 <- cell.embeddings[,1]
    seurat_obj$UMAP_2 <- cell.embeddings[,2]
  }else{
    
    cell.embeddings<- seurat_obj@reductions$tsne@cell.embeddings
    seurat_obj$TSNE_1 <- cell.embeddings[,1]
    seurat_obj$TSNE_2 <- cell.embeddings[,2]
  }
  
  #Save metadata
  write.csv(seurat_obj@meta.data, file=paste0(path,'metadata.csv'), quote=F, row.names=F)
  #Save counts matrix
  counts_matrix <- GetAssayData(seurat_obj, assay='SCT', slot='counts')
  writeMM(counts_matrix, file=paste0(path, 'counts.mtx'))
  #Save PCA reduction
  write.csv(seurat_obj@reductions$pca@cell.embeddings, file=paste0(path,'pca.csv'), quote=F,row.names=F)
  
  #Save gene name
  write.table(data.frame('gene'=rownames(counts_matrix)),file=paste0(path,'gene_names.csv'),
              quote=F,row.names=F,col.names=F)
}

  

#Run the function seurat_to_adata
seurat_to_adata(IPLA_NK_merge,Dimension='UMAP',path = '~/IPLA_tumor_NK_Pyscenic/seurat_')

#
library(reticulate)
use_condaenv("pyscenic", required = TRUE)



##Visualize the Violin map comparing the CRCP and MTFP1 between cluster 1 and other clusters
#CRCP expression
#Create two groups：Cluster_1 vs Others
IPLA_NK_merge$CRCP_group <- ifelse(IPLA_NK_merge$Cluster_final == "Cluster_1", "Cluster_1", "Other")

# Extract the expression matrix (normalized data)
df_expr <- FetchData(IPLA_NK_merge, vars = c("CRCP", "CRCP_group"), slot = "data", assay = "SCT")

nice_colors <- c("Cluster_1" = "#fc8d62", "Other" = "#a6cee3")

# Visualize the comparison by violin map
ggplot(df_expr, aes(x = CRCP_group, y = CRCP, fill = CRCP_group)) +
  geom_violin(
    trim = FALSE,
    scale = "width",
    color = "gray30",        
    linewidth = 0.6,
    alpha = 0.85            
  ) +
  geom_jitter(
    width = 0.15,
    height = 0.05,
    shape = 21,              
    color = "black",
    fill = "black",
    size = 1.6,
    stroke = 0.3,
    alpha = 0.5
  ) +
  stat_compare_means(
    method = "wilcox.test", #Wilcoxon T test was used to compare
    comparisons = list(c("Cluster_1", "Other")),
    label = "p.signif",
    label.y = max(df_expr$CRCP, na.rm = TRUE) * 1.08,
    tip.length = 0.02,
    size = 6
  ) +
  scale_fill_manual(values = nice_colors) +
  theme_classic(base_size = 16) +
  labs(
    x = "",
    y = expression(italic("CRCP") * " Expression"),
    title = expression(italic("CRCP") * " Expression")
  ) +
  theme(
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 16),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none"
  )


#MTFP1 expression
# Cluster_1 vs Other
df_expr <- FetchData(IPLA_NK_merge, vars = c("MTFP1", "Cluster_final"))
df_expr$Group <- ifelse(df_expr$Cluster_final == "Cluster_1", "Cluster_1", "Other")


nice_colors <- c("Cluster_1" = "#fc8d62", "Other" = "#a6cee3")

ggplot(df_expr, aes(x = Group, y = MTFP1, fill = Group)) +
  geom_violin(
    trim = FALSE,
    scale = "width",
    color = "gray30",
    linewidth = 0.6,
    alpha = 0.85
  ) +
  geom_jitter(
    width = 0.15,
    size = 1.6,
    color = "black",
    alpha = 0.6
  ) +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Cluster_1", "Other")),
    label = "p.signif",
    label.y = max(df_expr$MTFP1, na.rm = TRUE) * 1.08,
    tip.length = 0.02,
    size = 6
  ) +
  scale_fill_manual(values = nice_colors) +
  theme_classic(base_size = 16) +
  labs(
    x = "",
    y = expression(italic("MTFP1") * " Expression"),
    title = expression(italic("MTFP1") * " Expression")
  ) +
  theme(
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 16),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none"
  )








