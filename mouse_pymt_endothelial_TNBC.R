library(Seurat)
library(ggplot2)
library(dplyr)
library(plyr)
library(data.table)
library(magrittr)
library(clusterProfiler)
library(clustree)
library(Matrix)
library(ggrepel)
library(tidyverse)
library(patchwork)
library(RColorBrewer)
library(Cairo)
library(ComplexHeatmap)
library(ggplot2)
library(cowplot)
library(dplyr)
library(stringr)
library(viridis)
library(UCell)
library(future)
library(MAST)
library(tibble)
library(scales)

#clean your environment
rm(list = ls())

#Loading Pymt-N Endothelial Cells 
df1 <- readRDS("")
#Loading Pymt-M Endothelial Cells 
df2<- readRDS("")

ob.list <- list(df1, df2)

df.anchors <- FindIntegrationAnchors(
  object.list = ob.list,
  assay = NULL,
  reference = NULL,
  anchor.features = 2000,
  scale = TRUE,
  normalization.method = c("LogNormalize", "SCT"),
  sct.clip.range = NULL,
  reduction = "rpca",
  l2.norm = TRUE,
  dims = 1:30,
  k.anchor = 1,
  k.filter = 200,
  k.score = 30,
  max.features = 200,
  nn.method = "annoy",
  n.trees = 50,
  eps = 0,
  verbose = TRUE
)
#Finding the anchors: Actual integration is happening here
df <- IntegrateData(anchorset = df.anchors, 
                    dims = 1:30,
                    preserve.order = T)   #under console, type ">df enter" to see number of integrated cells. Check data has been integrated by typing "DeafultAssay(df)"

#QC should be always ran on the integrated data set and not on RNA. RNA is only for gene expression analysis. Set the default assay to "integrated" or "RNA"
DefaultAssay(df) <- "RNA"
DefaultAssay(df) <- "integrated"
df <- ScaleData(df, 
                do.center = T,
                do.scale = F)

df <- RunPCA(df, 
             npcs = 50,
             ndims.print = 1:5, 
             nfeatures.print = 5)

#Find the neighbors
df <- FindNeighbors(df, 
                    reduction = "pca", 
                    dims = 1:30,
                    k.param = 30)

#Find clusters: The higher the resolution, the more populations
# Increase the maximum size of globals

df <- FindClusters(df, 
                   algorithm = 1,
                   random.seed = 100,
                   resolution = c(0.5), #set the resolutions you'd like to run here
                   verbose = FALSE)

df <- RunUMAP(df, 
              dims = 1:30, 
              reduction = "pca", 
              n.neighbors = 50, 
              min.dist = 1, 
              spread = 1,
              metric = "euclidean", 
              seed.use = 1,
              dim.embed = 2
)

DimPlot(df, 
        reduction = "umap", 
        group.by = c("integrated_snn_res.0.5"  #change the resolution to get the number of of clusters you desire
        ),
        label = T,              
        label.size = 4,
        pt.size = 0.1
) + ggtitle("UMAP Pymt-N+M Endothelial Cell Enriched")

DimPlot(df, 
        reduction = "umap", 
        group.by = c("orig.ident"  #change the resolution to get the number of of clusters you desire
        ),
        label = T,              
        label.size = 4,
        pt.size = 0.1
) + ggtitle("Integrated UMAP of PyMT-M and PyMT-N Tumors Enriched for Endothelial Cells")

View(df)
df@meta.data

#######Manual Cluster Annotation:
#Identify Marker Genes for Each Cluster:
markers <- FindAllMarkers(df, 
                          only.pos = TRUE, 
                          min.pct = 0.25, 
                          logfc.threshold = 0.25)

top_markers <- markers %>% group_by(cluster) %>% top_n(10, avg_log2FC)
View(top_markers)

# Get the top marker genes per cluster
top_markers <- markers %>% 
  group_by(cluster) %>% 
  top_n(10, avg_log2FC) %>%  # Select the top 10 markers for each cluster
  arrange(cluster, desc(avg_log2FC))  # Arrange them by cluster and log fold change

# Concatenate top genes for each cluster into a single row
top_genes_per_cluster <- top_markers %>%
  group_by(cluster) %>%
  summarise(top_genes = paste(gene, collapse = ", "))  # Concatenate the top genes into one row per cluster

# View the result
top_genes_per_cluster
View(top_genes_per_cluster)

#Visualize Marker Gene Expression Across Clusters:
library(patchwork)
FeaturePlot(df, features = c("Pecam1", "Vwf", "Cdh5", "Esam", "Cd34")) +
  plot_annotation(
    title = "Expression of canonical endothelial cell markers (Pecam1, Vwf, Cdh5, Esam, Cd34)"
  ) &
  theme(
    text = element_text(
      family = "Helvetica",  # Set all text to Helvetica
      size = 11              # Base text size (axis labels, legends, etc.)
    ),
    plot.title = element_text(
      family = "Helvetica",
      size = 13,             # Slightly larger title (recommended for figure clarity)
      face = "bold",
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )
#Cd45 expresson of immune cells
FeaturePlot(df, features = "Ptprc") +
  plot_annotation(title = "Expression of Immune Cells Marker Ptprc (CD45)") &
  theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

#Annotate Clusters:
Idents(df) <- df$integrated_snn_res.0.5
new_cluster_ids <- c("Tumor Cells", "Tumor Cells", "Endothelial Cells", "Tumor Cells", "Immune Cells", "Tumor Cells", "Immune Cells","Endothelial Cells", "Immune Cells" , "Fibroblast", "Tumor Cells") # List of your annotations for each cluster
names(new_cluster_ids) <- levels(df)
df <- RenameIdents(df, new_cluster_ids)

#Set the clustering resolution you want to annotate
Idents(df) <- df$integrated_snn_res.0.5
#Define your annotation labels
new_cluster_ids <- c(
  "Tumor Cells", "Tumor Cells", "Endothelial Cells", "Tumor Cells",
  "Immune Cells", "Tumor Cells", "Immune Cells", "Endothelial Cells",
  "Immune Cells", "Fibroblast", "Tumor Cells"
)
#Assign names to match cluster levels
names(new_cluster_ids) <- levels(df)
#Rename identities in the object
df <- RenameIdents(df, new_cluster_ids)
#Save these as a new metadata column
df$cell_type_annotation <- Idents(df)
#Check metadata
head(df@meta.data)
#save annotated cells on RDS
saveRDS(df, file = "/Users/luisbecerra/Desktop/Integration_Endothelial_cells_pymt_M_and_N 2/Publication ready/Pymt_M_and_N_integrated_annotated.rds")

DimPlot(
  df,
  reduction = "umap",
  label = TRUE
) +
  ggtitle("Annotated UMAP of Cell Types Identified in PyMT-M and PyMT-N Tumors") +
  theme(
    text = element_text(
      family = "Helvetica",  # set Helvetica globally
      size = 11              # base text size
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,             # slightly larger for figure clarity
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11)
  )

#subset for Endothelial Cells
## when subseting for a population like Endothelial Cells, you need to run PCA from the begining so it occupies the whole UMAP
Vascular <- subset(df, subset = cell_type_annotation == "Endothelial Cells")

DefaultAssay(Vascular) <- "integrated" #QC should be always ran on the integrated data set and not on RNA. RNA is only for gene expression analysis. Set the default assay to "integrated" or "RNA"
DefaultAssay(Vascular) <- "RNA"

Vascular <- ScaleData(Vascular, 
                      do.center = T,
                      do.scale = F)

Vascular <- RunPCA(Vascular, 
                   npcs = 50,
                   ndims.print = 1:5, 
                   nfeatures.print = 5)

#Find the neighbors
Vascular <- FindNeighbors(Vascular, 
                          reduction = "pca", 
                          dims = 1:30,
                          k.param = 30)

#Find clusters: The higher the resolution, the more populations
# Increase the maximum size of globals

Vascular <- FindClusters(Vascular, 
                         algorithm = 1,
                         random.seed = 100,
                         resolution = c(0.75), #set the resolutions you'd like to run here
                         verbose = FALSE)

Vascular <- RunUMAP(Vascular, 
                    dims = 1:30, 
                    reduction = "pca", 
                    n.neighbors = 50, 
                    min.dist = 0.5, 
                    spread = 1,
                    metric = "euclidean", 
                    seed.use = 1,
                    dim.embed = 2
)

#Dimplot by clusters within a cell population use "integrated_snn_res.0.5" ansd the number is a resolution
# --- (1) Endothelial subclusters ---
p1 <- DimPlot(Vascular,
              reduction = "umap",
              group.by = "integrated_snn_res.0.75",
              label = TRUE) +
  ggtitle("UMAP Visualization of Endothelial Cells Subclusters") +
  theme(
    plot.title = element_text(
      hjust = 0.5,   # centers title
      face = "bold", # makes title bold
      size = 16      # adjust font size if desired
    )
  )
p1
# --- (2) Tumor origin ---
p2 <- DimPlot(Vascular,
              reduction = "umap",
              group.by = "orig.ident",
              label = TRUE) +
  ggtitle("UMAP Visualization of Endothelial Cells by Tumor Origin") +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    )
  )
p2
#combination of these both side by side
combined_plot <- p1 + p2  # patchwork automatically arranges side by side

# --- Optional: Add a shared annotation (like a figure label or overall title)
combined_plot + plot_annotation(
  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18))
)

#test
# --- (1) Endothelial subclusters ---
p1 <- DimPlot(
  Vascular,
  reduction = "umap",
  group.by = "integrated_snn_res.0.75",
  label = TRUE
) +
  ggtitle("UMAP Visualization of Endothelial Cell Subclusters") +
  theme(
    text = element_text(
      family = "Helvetica",  # set Helvetica globally
      size = 11              # base font size
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11)
  )

# --- (2) Tumor origin ---
p2 <- DimPlot(
  Vascular,
  reduction = "umap",
  group.by = "orig.ident",
  label = TRUE
) +
  ggtitle("UMAP Visualization of Endothelial Cells by Tumor Origin") +
  theme(
    text = element_text(
      family = "Helvetica",
      size = 11
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11)
  )

# --- (3) Combine both plots side by side ---
library(patchwork)
combined_plot <- p1 + p2

# --- (4) Add shared annotation/title if needed ---
combined_plot + plot_annotation(
  theme = theme(
    text = element_text(family = "Helvetica", size = 11)
  )
)

#Stack bar----------------------------------------------------------------
# Determine the number of distinct colors needed
num_colors <- length(unique(Vascular$integrated_snn_res.0.75))
Vascular$orig.ident <- paste(Vascular$orig.ident, sep = "_")
# Create a table of counts for Clinical_Subtype and integrated_snn_res.0.75
count_table <- table(Vascular$orig.ident, Vascular$integrated_snn_res.0.75)
# Calculate proportions within each Clinical_Subtype
prop_table <- prop.table(count_table, margin = 1)
# Convert to a data frame
prop_df <- as.data.frame(prop_table)
# Rename columns for clarity
colnames(prop_df) <- c("orig.ident", "integrated_snn_res.0.75", "Proportion")
# Create the stacked bar plot
ggplot(prop_df, aes(x = orig.ident, y = Proportion, fill = integrated_snn_res.0.75)) + 
  geom_bar(stat = "identity") + 
  scale_y_continuous(labels = scales::percent) +  # Format y-axis as percentage
  labs(
    x = NULL, 
    y = "Proportion", 
    fill = "Subclusters", 
    title = "Proportion of Endothelial Subclusters Across Tumor Origins"
  ) + 
  theme_minimal() + 
  theme(
    text = element_text(
      family = "Helvetica",  # use Helvetica globally
      size = 11              # base font size
    ),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,             # larger title for readability
      hjust = 0.5
    )
  )

#DEG and Volcano Plot for Vascular Endothelial Cells

# ---------------------- DEG + Volcano for Endothelial Cells (PyMT-M vs PyMT-N) ----------------------
set.seed(123)

# 0) Settings
out_dir <- "/Users/luisbecerra/Desktop/Integration_Endothelial_cells_pymt_M_and_N 2/Publication ready"
dir.create(out_dir, showWarnings = FALSE)

# 1) Differential Expression ---------------------------------------------------
DefaultAssay(Vascular) <- "RNA"               # do NOT DE on "integrated"
# sanity: check groups exist
print(table(Vascular$orig.ident))

# identities = orig.ident (e.g., "PyMT_M_vasculature" vs "PyMT_N_vasculature")
Idents(Vascular) <- Vascular$orig.ident

# optional: loosen thresholds during discovery; you can filter later for the volcano
markers <- FindMarkers(
  Vascular,
  ident.1 = "PyMT_M_vasculature",
  ident.2 = "PyMT_N_vasculature",
  test.use = "MAST",            # or "wilcox" if you prefer
  logfc.threshold = 0,          # keep unbiased for now; filter later
  min.pct = 0.1,
  latent.vars = c("nFeature_RNA","percent.mt")
)

# save raw DE results
de_path <- file.path(out_dir, "DEG_Vascular_M_vs_Vascular_N.csv")
write.csv(markers, de_path)
# 2) Prepare data for Volcano --------------------------------------------------
Vascular_M_vs_N <- read.csv(de_path, row.names = 1, check.names = FALSE)

# ensure numeric
num_cols <- intersect(c("avg_log2FC","p_val_adj"), colnames(Vascular_M_vs_N))
Vascular_M_vs_N[num_cols] <- lapply(Vascular_M_vs_N[num_cols], function(x) as.numeric(as.character(x)))

# classify Up/Down/NS (edit thresholds here)
logfc_cut <- 0.5
padj_cut  <- 0.05

Vascular_M_vs_N$diffexpressed <- "Not significant"
Vascular_M_vs_N$diffexpressed[Vascular_M_vs_N$avg_log2FC >  logfc_cut & Vascular_M_vs_N$p_val_adj < padj_cut] <- "Upregulated"
Vascular_M_vs_N$diffexpressed[Vascular_M_vs_N$avg_log2FC < -logfc_cut & Vascular_M_vs_N$p_val_adj < padj_cut] <- "Downregulated"
Vascular_M_vs_N$diffexpressed <- factor(Vascular_M_vs_N$diffexpressed,
                                        levels = c("Downregulated","Not significant","Upregulated"))

# label top significant genes by adjusted p-value (change N if you want more genes names)
N_label <- 100
sig_idx <- which(Vascular_M_vs_N$p_val_adj < padj_cut)
ord_sig <- sig_idx[order(Vascular_M_vs_N$p_val_adj[sig_idx])]
top_to_label <- rownames(Vascular_M_vs_N)[head(ord_sig, N_label)]
Vascular_M_vs_N$delabel <- ifelse(rownames(Vascular_M_vs_N) %in% top_to_label,
                                  rownames(Vascular_M_vs_N), NA)

# avoid -Inf in -log10
minval <- 1e-300
Vascular_M_vs_N$p_val_adj2 <- pmax(Vascular_M_vs_N$p_val_adj, minval)

#add genes that you want to see
# Add two genes to the forced label list
genes_to_force_label <- c("Ifi27l2a", "Col4a2")

Vascular_M_vs_N$delabel <- ifelse(
  rownames(Vascular_M_vs_N) %in% c(top_to_label, genes_to_force_label),
  rownames(Vascular_M_vs_N),
  NA
)

# 3) Volcano plot --------------------------------------------------------------
p <- ggplot(Vascular_M_vs_N,
            aes(x = avg_log2FC, y = -log10(p_val_adj2),
                color = diffexpressed, label = delabel)) +
  geom_vline(xintercept = c(-logfc_cut, logfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  geom_point(size = 1) +
  scale_color_manual(values = c(
    "Downregulated" = "#00AFBB",
    "Not significant" = "grey60",
    "Upregulated" = "#bb0c00"
  )) +
  coord_cartesian(xlim = c(-4, 4), ylim = c(20, 80)) +
  labs(
    color = NULL,
    x = expression("log"[2]*"FC"),
    y = expression("-log"[10]*"adj. p-value"),
    title = "Volcano Plot of Differentially Expressed Genes in PyMT-M vs. PyMT-N Endothelial Cells"
  ) +
  geom_text_repel(max.overlaps = Inf, size = 9, na.rm = TRUE) +
  theme_classic() +
  theme(
    text = element_text(
      family = "Helvetica",  # Apply Helvetica globally
      size = 16              # Base font size
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 11,             # Larger for readability
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11)
  )
print(p)

####Pretty version volcano plot
p <- ggplot(Vascular_M_vs_N,
            aes(x = avg_log2FC, y = -log10(p_val_adj2),
                color = diffexpressed, label = delabel)) +
  geom_vline(xintercept = c(-logfc_cut, logfc_cut), linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 1.2, alpha = 0.8) +
  scale_color_manual(values = c(
    "Downregulated" = "#0072B2",
    "Not significant" = "grey70",
    "Upregulated" = "#D55E00"
  )) +
  coord_cartesian(xlim = c(-6, 6), ylim = c(0, 80)) +
  labs(
    title = "Volcano Plot of Differentially Expressed Genes in PyMT-M vs. PyMT-N Endothelial Cells",
    x = expression("log"[2]*"FC"),
    y = expression("-log"[10]*"adj. p-value"),
    color = NULL
  ) +
  geom_text_repel(
    max.overlaps = 50,
    size = 3,
    box.padding = 0.4,
    point.padding = 0.25,
    na.rm = TRUE
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    legend.position = "top",
    legend.justification = "center",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
  )

print(p)

# save
ggsave(filename = file.path(out_dir, "Volcano_PyMTM_vs_PyMTN_VascularEC.png"),
       plot = p, width = 8, height = 6, dpi = 300)

# 4) (Optional) Also save a filtered DE table used for labels/plot thresholds
filtered <- Vascular_M_vs_N %>%
  mutate(gene = rownames(Vascular_M_vs_N)) %>%
  filter(p_val_adj < padj_cut, abs(avg_log2FC) >= logfc_cut) %>%
  arrange(p_val_adj)
write.csv(filtered, file.path(out_dir, "DEG_Vascular_M_vs_Vascular_N_filtered.csv"), row.names = FALSE)

# ---------------- Pathway Enrichment between two groups (GSEA) ----------------
# Input: a DE table with columns: gene symbol as rownames OR "gene", avg_log2FC, p_val_adj
# Example file name below – change to your file:
infile <- "DEG_Vascular_M_vs_Vascular_N.csv"   # <-- your DE results

spp <- "mouse"                                  # set to "human" if needed
if (spp == "mouse") {
  organism_pkg <- "org.Mm.eg.db"; species_code <- "Mus musculus"; kegg_org <- "mmu"
} else {
  organism_pkg <- "org.Hs.eg.db"; species_code <- "Homo sapiens"; kegg_org <- "hsa"
}

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(DOSE)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(msigdbr)
  library(org.Mm.eg.db)  # loaded; harmless if human is picked, but you can comment this line
  library(org.Hs.eg.db)
})

#set directory
setwd("/Users/luisbecerra/Desktop/Integration_Endothelial_cells_pymt_M_and_N 2/Publication ready")
# ---- Load DE table
de <- read.csv(infile, row.names = 1, check.names = FALSE)
de$gene <- rownames(de)

#run mouse organism
library(org.Mm.eg.db)

# ---- Build ranked vector (named numeric): log2FC per gene symbol
rank_tbl <- de |>
  dplyr::select(gene, avg_log2FC) |>
  dplyr::filter(!is.na(avg_log2FC)) |>
  dplyr::group_by(gene) |>
  dplyr::summarise(avg_log2FC = avg_log2FC[which.max(abs(avg_log2FC))],
                   .groups = "drop") |>
  dplyr::arrange(dplyr::desc(avg_log2FC))

# ---- Map SYMBOL -> ENTREZ
conv <- clusterProfiler::bitr(rank_tbl$gene,
                              fromType = "SYMBOL", toType = "ENTREZID",
                              OrgDb = get(organism_pkg))

rank_merged <- rank_tbl |>
  dplyr::inner_join(conv, by = c("gene" = "SYMBOL")) |>
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

geneList <- rank_merged$avg_log2FC
names(geneList) <- rank_merged$ENTREZID
geneList <- sort(geneList, decreasing = TRUE)


# ---------------- GSEA: GO (BP/CC/MF or ALL) ----------------
gse_go <- clusterProfiler::gseGO(
  geneList      = geneList,
  OrgDb         = get(organism_pkg),
  ont           = "ALL",
  keyType       = "ENTREZID",
  minGSSize     = 10,
  maxGSSize     = 800,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = FALSE,
  eps           = 0          # <- fixes the warning
)


# ---------------- GSEA: KEGG ----------------
gse_kegg <- gseKEGG(
  geneList     = geneList,
  organism     = kegg_org,         # "mmu" for mouse, "hsa" for human
  minGSSize    = 10,
  pvalueCutoff = 0.05,
  pAdjustMethod= "BH",
  verbose      = FALSE
)

# ---------------- Plots (edit showCategory to taste) ----------------
p_go <- dotplot(gse_go, showCategory = 15, split = ".sign") + 
  facet_grid(. ~ .sign) +
  ggtitle("Gene Ontology Enrichment (GSEA) of Endothelial Cells from PyMT-M vs PyMT-N Tumors") +
  theme_minimal() +
  theme(
    text = element_text(
      family = "Helvetica",  # Apply Helvetica globally
      size = 11              # Base font size
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    strip.text = element_text(size = 11, face = "bold")
  )

#clean Mus musculus from the name of every pathway of the KEGG
gse_kegg@result$Description <- gsub(" - Mus musculus \\(house mouse\\)", "", gse_kegg@result$Description)

p_kegg <- dotplot(gse_kegg, showCategory = 15, split = ".sign") + 
  facet_grid(. ~ .sign) +
  ggtitle("KEGG Pathway Enrichment (GSEA) of Endothelial Cells from PyMT-M vs PyMT-N Tumors") +
  theme_minimal() +
  theme(
    text = element_text(
      family = "Helvetica",
      size = 11
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    strip.text = element_text(size = 11, face = "bold")
  )

print(p_go)
print(p_kegg)

# ---------------- GSEA: Hallmark (MSigDB) ----------------
library(msigdbr)
# 1) Get Hallmark sets (gs_name, gene_symbol)
msig_h <- msigdbr(species = species_code, category = "H") |>
  dplyr::select(gs_name, gene_symbol)

# 2) Map SYMBOL -> ENTREZ to match your geneList IDs
msig_conv <- clusterProfiler::bitr(msig_h$gene_symbol,
                                   fromType = "SYMBOL", toType = "ENTREZID",
                                   OrgDb = get(organism_pkg))

# 3) Build TERM2GENE as a 2-col data.frame (gs_name, ENTREZID)
term2gene_h <- msig_h |>
  dplyr::inner_join(msig_conv, by = c("gene_symbol" = "SYMBOL")) |>
  dplyr::distinct(gs_name, ENTREZID) |>
  dplyr::rename(term = gs_name, gene = ENTREZID)

# (Optional) TERM2NAME if you want prettier names (here same as term)
term2name_h <- term2gene_h |>
  dplyr::distinct(term) |>
  dplyr::mutate(name = term)

# 4) Ensure your geneList is sorted, named by ENTREZ (characters), no NAs
geneList <- sort(geneList, decreasing = TRUE)
names(geneList) <- as.character(names(geneList))
geneList <- geneList[!is.na(names(geneList))]

# 5) Run GSEA
gse_hallmark <- clusterProfiler::GSEA(
  geneList      = geneList,
  TERM2GENE     = term2gene_h,     # <-- data.frame, not a list
  TERM2NAME     = term2name_h,     # optional
  minGSSize     = 10,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = FALSE,
  seed          = TRUE,
  eps           = 0
)

# 6) Plot
#clean halmark word from each pathway name
# ---------------- Clean Hallmark Pathway Names ----------------
gse_hallmark@result$Description <- gsub("HALLMARK_", "", gse_hallmark@result$Description)
gse_hallmark@result$Description <- gsub("_", " ", gse_hallmark@result$Description)

# ---------------- Dot Plot ----------------
p_h <- enrichplot::dotplot(gse_hallmark, showCategory = 15, split = ".sign") +
  facet_grid(. ~ .sign) +
  ggtitle("Hallmark Pathway Enrichment Analysis of Endothelial Cells from PyMT-M vs PyMT-N Tumors") +
  theme_minimal() +
  theme(
    text = element_text(
      family = "Helvetica",  # Apply Helvetica globally
      size = 11              # Base font size
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11),
    strip.text = element_text(size = 11, face = "bold")
  )

print(p_h)

####Pull genes from interferon gamma response pathway in Gene Ontologyn (GO) gene sets
### then compare response to IFN-G between endothelial in pytm-M vs N
species    <- "Mus musculus"
ontologies <- c("GO:BP", "GO:CC", "GO:MF")

# 1) Pull all GO terms + member genes (mouse)
msig_go <- lapply(ontologies, function(subc) {
  msigdbr::msigdbr(species = species, category = "C5", subcategory = subc) %>%
    dplyr::select(ontology = gs_subcat, go_id = gs_id, term = gs_name, gene_symbol)
}) %>% dplyr::bind_rows()

# 2) How many genes per GO term
go_counts <- msig_go %>%
  dplyr::count(ontology, go_id, term, name = "n_genes") %>%
  dplyr::arrange(ontology, dplyr::desc(n_genes), term)

# 3) Open in RStudio’s Data Viewer (top-left)
View(msig_go)     # long mapping: one row per (GO term, gene)
View(go_counts)   # summary: one row per GO term with gene counts

## Hallmark (MSigDB H): de-redundant, coherent, great for scores and figures.
# 1) Pull ALL Hallmark sets (mouse) with member genes
hallmark <- msigdbr::msigdbr(species = species, category = "H") |>
  dplyr::select(hallmark = gs_name, gene_symbol)

# 2) How many genes per Hallmark term
hall_counts <- hallmark |>
  dplyr::count(hallmark, name = "n_genes") |>
  dplyr::arrange(dplyr::desc(n_genes), hallmark)

# 3) Open in RStudio Data Viewer (top-left)
View(hallmark)     # long mapping: one row per (Hallmark set, gene)
View(hall_counts)  # summary: one row per Hallmark set with gene counts
# the name of pathway is "HALLMARK_INTERFERON_GAMMA_RESPONSE" and contains 210 genes. Create a score from this one

# --- Hallmark IFN-γ score for endothelial cells (mouse) ---
# 1) Get the Hallmark IFN-γ genes (mouse)
genes <- msigdbr(species = "Mus musculus", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_GAMMA_RESPONSE") %>%
  pull(gene_symbol) %>% unique()

genes <- intersect(genes, rownames(Vascular))  # keep only genes present
length(genes) #check how many genes are present in "vascular" from the whole pathway

# 2) Score (Seurat). The column will be "HALLMARK_INTERFERON_GAMMA_RESPONSE1"
DefaultAssay(Vascular) <- "RNA"
Vascular <- AddModuleScore(Vascular, features = list(genes),
                           name = "HALLMARK_INTERFERON_GAMMA_RESPONSE")

score_col <- grep("^HALLMARK_INTERFERON_GAMMA_RESPONSE", 
                  colnames(Vascular@meta.data), value = TRUE)[1]
print(score_col)  # e.g., "HALLMARK_INTERFERON_GAMMA_RESPONSE1"

# 3) Plot
FeaturePlot(Vascular, features = score_col, reduction = "umap") +
  ggtitle("Interferon-Gamma Response Signature Score in Endothelial Cells") +
  theme(
    plot.title = element_text(
      hjust = 0.5,   # center
      face = "bold", # bold
      size = 16
    )
  )
VlnPlot(Vascular, features = score_col, group.by = "orig.ident", pt.size = 0)

#add statistic to this
# make sure `condition` exists and `score_col` points to your AddModuleScore column
# e.g., score_col <- grep("^HALLMARK_INTERFERON_GAMMA_RESPONSE", colnames(Vascular@meta.data), value=TRUE)[1]
# 0) pick your score column if you haven't already
score_col <- grep("^HALLMARK_INTERFERON_GAMMA_RESPONSE", 
                  colnames(Vascular@meta.data), value = TRUE)[1]

# 1) build analysis table (keep only the two groups)
df_scores <- Vascular@meta.data %>%
  transmute(
    score = .data[[score_col]],
    condition = case_when(
      orig.ident == "PyMT_M_vasculature" ~ "PyMT-M",
      orig.ident == "PyMT_N_vasculature" ~ "PyMT-N",
      TRUE ~ NA_character_
    )
  ) %>% 
  filter(!is.na(condition), !is.na(score))

# 2) Wilcoxon rank–sum test (two-sided)
w <- wilcox.test(score ~ condition, data = df_scores, exact = FALSE)
w
# 3) format p-value and stars
p_txt <- ifelse(w$p.value < 1e-4, formatC(w$p.value, format = "e", digits = 2),
                signif(w$p.value, 3))
stars <- if (w$p.value < 0.001) "***" else if (w$p.value < 0.01) "**" else if (w$p.value < 0.05) "*" else "ns"
lab <- paste0("Wilcoxon p = ", p_txt, " (", stars, ")")

# 4) plot with annotation
y_rng <- range(df_scores$score, na.rm = TRUE)
y_pos <- y_rng[2] + 0.08 * diff(y_rng)

ggplot(df_scores, aes(condition, score, fill = condition)) +
  geom_violin(trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
  annotate("text", x = 1.5, y = y_pos, label = lab, size = 3.8) +
  expand_limits(y = y_pos) +
  theme_classic() +
  labs(
    title = "Interferon-Gamma Response Scores in Endothelial Cells from PyMT-M vs PyMT-N Tumors",
    x = NULL,
    y = "Interferon-Gamma Response Score"
  ) +
  theme(
    text = element_text(
      family = "Helvetica",  # Set global font
      size = 11              # Base text size
    ),
    legend.position = "none",
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11)
  )

### plot both side by side (Feature plot and Violin Plot)
library(patchwork)

# --- (1) FeaturePlot ---
p1 <- FeaturePlot(Vascular, features = score_col, reduction = "umap") +
  ggtitle("Interferon-Gamma Response Score in Endothelial Cells") +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    )
  )

# --- (2) Violin Plot ---
p2 <- ggplot(df_scores, aes(condition, score, fill = condition)) +
  geom_violin(trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
  annotate("text", x = 1.5, y = y_pos, label = lab, size = 3.8) +
  expand_limits(y = y_pos) +
  theme_classic() +
  labs(
    title = "Interferon-Gamma Response Scores in Endothelial Cells from PyMT-M vs PyMT-N Tumors",
    x = NULL,
    y = "Interferon-Gamma Response Score"
  ) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    )
  )

# --- (3) Combine side by side ---
combined_plot <- p1 + p2 + plot_layout(widths = c(1.2, 1))  # adjust ratio if needed

# --- (4) Display ---
combined_plot

#Subclusters into type of endothelial cell
# Let's detect the right cluster column just in case:
cluster_col <- if ("integrated_snn_res.0.75" %in% colnames(Vascular@meta.data))
  "integrated_snn_res.0.75" else "seurat_clusters"

Idents(Vascular) <- Vascular@meta.data[[cluster_col]]

# ---------------- Vessel-type signatures (mouse) ----------------
DefaultAssay(Vascular) <- "RNA"

bec_sigs_raw <- list(
  ARTERIAL  = c("Efnb2","Sox17","Gja5","Notch4","Hey1"),
  VENOUS    = c("Ephb4","Nr2f2","Nrp2"),
  CAPILLARY = c("Rgcc","Ca4","Mfsd2a","Slc16a1"),
  LYMPHATIC = c("Prox1","Lyve1","Pdpn","Flt4","Ccl21a","Ccl21b","Ackr2")  # lymphatic ECs
)
present <- rownames(Vascular)
fix_genes <- function(g) present[na.omit(match(toupper(g), toupper(present)))]
bec_sigs <- lapply(bec_sigs_raw, fix_genes)

#Score ALL signatures in ONE call, then rename ----------------
pre_cols <- colnames(Vascular@meta.data)
Vascular <- AddModuleScore(
  Vascular,
  features = unname(bec_sigs),   # list of gene sets
  name     = "ECSTATE_",         # single prefix to avoid TIP-only naming
  nbin     = 16,
  ctrl     = 50,
  assay    = "RNA"
)
post_cols <- colnames(Vascular@meta.data)
new_cols  <- setdiff(post_cols, pre_cols)
# order ECSTATE_1, ECSTATE_2, ...
new_cols  <- new_cols[order(as.integer(sub(".*_", "", new_cols)))]

# rename to readable names (TIP_score, ..., LEC_GENERAL_score)
new_names <- paste0(names(bec_sigs), "_score")
colnames(Vascular@meta.data)[match(new_cols, colnames(Vascular@meta.data))] <- new_names
score_cols <- new_names

# ---------------- 4) Visualize scores ----------------
FeaturePlot(Vascular, features = score_cols, ncol = 3) +
  ggtitle("Endothelial programs (incl. LEC)")
DotPlot(Vascular, features = score_cols, group.by = cluster_col) +
  RotatedAxis() +
  ggtitle("Program Scores Across Endothelial Cell Subclusters") +
  theme(
    plot.title = element_text(
      hjust = 0.5,   # center
      face = "bold", # bold
      size = 16
    )
  )
### manual label of subcluster endothelial cells
## 0) Pick the cluster column you used
cluster_col <- if ("integrated_snn_res.0.75" %in% colnames(Vascular@meta.data))
  "integrated_snn_res.0.75" else "seurat_clusters"

## 1) Define your manual labels (names = cluster IDs as characters)
label_map <- c(
  "0" = "Arterial",
  "1" = "Arterial-Capillary",
  "2" = "Capillary",
  "3" = "Venous",
  "4" = "Lymphatic",
  "5" = "Capillary"
)

## (optional) sanity check
present_cl <- unique(as.character(Vascular@meta.data[[cluster_col]]))
missing    <- setdiff(names(label_map), present_cl)
if (length(missing) > 0) message("These clusters are not present: ", paste(missing, collapse=", "))

## 2) Create the manual state vector aligned to cells and add as metadata
cl_lab <- as.character(Vascular@meta.data[[cluster_col]])
ec_state_manual <- unname(label_map[cl_lab])      # drop names so Seurat aligns by position
names(ec_state_manual) <- colnames(Vascular)      # explicit alignment by cell barcode
Vascular <- AddMetaData(Vascular, ec_state_manual, col.name = "ec_state_manual")

## 3) Plot with your manual labels
DimPlot(Vascular, group.by = "ec_state_manual", label = TRUE) +
  ggtitle("Endothelial Cell Subclusters Classified by Vessel Type") +
  theme(
    text = element_text(
      family = "Helvetica",  # Apply Helvetica globally
      size = 11              # Base font size
    ),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,             # Larger title for clarity
      hjust = 0.5
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11)
  )

## 4) (optional) composition by condition using your manual labels
Vascular$condition <- ifelse(Vascular$orig.ident=="PyMT_M_vasculature","PyMT-M","PyMT-N")
tbl <- table(Vascular$ec_state_manual, Vascular$condition)
prop.table(tbl, margin = 2)  # proportions within each condition


#stack bar with new labels
#Stack bar----------------------------------------------------------------
# Determine the number of distinct colors needed
num_colors <- length(unique(Vascular$integrated_snn_res.0.75))

Vascular$orig.ident <- paste(Vascular$orig.ident, sep = "_")

# Create a table of counts for Clinical_Subtype and integrated_snn_res.0.75
count_table <- table(Vascular$orig.ident, Vascular$integrated_snn_res.0.75)

# Calculate proportions within each Clinical_Subtype
prop_table <- prop.table(count_table, margin = 1)

# Convert to a data frame
prop_df <- as.data.frame(prop_table)

# Rename columns for clarity
colnames(prop_df) <- c("orig.ident", "integrated_snn_res.0.75", "Proportion")

# Create the stacked bar plot
ggplot(prop_df, aes(x = orig.ident, y = Proportion, fill = integrated_snn_res.0.75)) + 
  geom_bar(stat = "identity") + 
  scale_y_continuous(labels = scales::percent) +  # Format y-axis as percentage
  labs(x = NULL, y = "Proportion", fill = "Subclusters", title = "Subclusters of Endothelial Cells Across Pymt Mouse Tumors") + 
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Optional: Rotate x-axis labels 

#stack bar but includes types of endothelial cells
# Which column has your clusters?
cluster_col <- if ("integrated_snn_res.0.75" %in% colnames(Vascular@meta.data))
  "integrated_snn_res.0.75" else "seurat_clusters"

# Your intended labels
label_map <- c(
  "0" = "Arterial",
  "1" = "Arterial-Capillary",
  "2" = "Capillary",
  "3" = "Venous",
  "4" = "Lymphatic",
  "5" = "Capillary"
)

# Make sure every present cluster has a label (else mark as Unlabeled)
present_cl <- sort(unique(as.character(Vascular@meta.data[[cluster_col]])))
missing <- setdiff(present_cl, names(label_map))
if (length(missing) > 0) {
  message("Unlabeled clusters detected: ", paste(missing, collapse = ", "),
          " -> assigning 'Unlabeled'")
  label_map <- c(label_map, setNames(rep("Unlabeled", length(missing)), missing))
}

# Create the manual-label vector aligned to **cells**
ec_state_manual <- unname(label_map[as.character(Vascular@meta.data[[cluster_col]])])
ec_state_manual[is.na(ec_state_manual)] <- "Unlabeled"
names(ec_state_manual) <- colnames(Vascular)  # ensure alignment by cell barcode

# Add to metadata
Vascular <- AddMetaData(Vascular, ec_state_manual, col.name = "ec_state_manual")

# Quick sanity check
print(table(Vascular@meta.data[[cluster_col]], Vascular$ec_state_manual, useNA = "ifany"))

# Table: orig.ident × manual EC state
count_table <- table(Vascular$orig.ident, Vascular$ec_state_manual)

# Proportions within each orig.ident
prop_df <- as.data.frame(prop.table(count_table, margin = 1))
colnames(prop_df) <- c("orig.ident", "ec_state_manual", "Proportion")

# If you only want the two tumor types, you can instead use:
# Vascular$condition <- ifelse(Vascular$orig.ident == "PyMT_M_vasculature","PyMT-M","PyMT-N")
# count_table <- table(Vascular$condition, Vascular$ec_state_manual)
# prop_df <- as.data.frame(prop.table(count_table, margin = 1))
# colnames(prop_df) <- c("condition", "ec_state_manual", "Proportion")

library(scales)
# Plot
ggplot(prop_df, aes(x = orig.ident, y = Proportion, fill = ec_state_manual)) +
  geom_col() +
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = NULL,
    y = "Proportion",
    fill = "Endothelial cell type",
    title = "Distribution of Endothelial Cell Types Across PyMT Tumors"
  ) +
  theme_minimal() +
  theme(
    text = element_text(
      family = "Helvetica",  # Apply Helvetica globally
      size = 11              # Base font size
    ),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 16,
      hjust = 0.5
    )
  )

########## Create a Dot Plot of each subcluster of Endothelial cells and hallmarks pathways upregulated in each subcluster 
### we need to start with the top genes upregulated from each subcluster and then make enrichment score based on pathways those genes are prresent
### then we create an enrichment score of each subcluster and then pull them all together to see what pathways are shared and which are specific
### then create a dot plot or heatmap showing the top 5-10 pathway of each subcluster.
## be careful if a pathways is not score in one of the subcluster it might give error. if so, score manually with a 0
#Identify Marker Genes for Each Cluster:
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2)
  library(msigdbr); library(clusterProfiler)
  library(pheatmap)
})

# -------- 0) pick your cluster column (resolution 0.75) ----------
cluster_col <- if ("integrated_snn_res.0.75" %in% colnames(Vascular@meta.data))
  "integrated_snn_res.0.75" else "seurat_clusters"
Idents(Vascular) <- Vascular@meta.data[[cluster_col]]

# -------- 1) Top markers per subcluster --------------------------
DefaultAssay(Vascular) <- "RNA"
markers <- FindAllMarkers(Vascular, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

# Optional quick browse
View(top_markers)
marker_list <- split(top_markers$gene, top_markers$cluster)
marker_list <- lapply(marker_list, unique)

# -------- 2) MSigDB Hallmarks (mouse) -> TERM2GENE ---------------
library(msigdbr)
hm <- msigdbr(species = "Mus musculus", category = "H") %>%
  dplyr::select(term = gs_name, gene_symbol)

# Make TERM2GENE match your matrix symbols (case-safe)
present <- rownames(Vascular)
present_upper <- toupper(present)
upper2orig <- setNames(present, present_upper)

hm$gene_symbol <- upper2orig[toupper(hm$gene_symbol)]
hm <- hm[!is.na(hm$gene_symbol), ]  # keep only genes present in your object

TERM2GENE <- hm %>% dplyr::select(term, gene_symbol)
universe  <- present

# 2) ORA per cluster (top-10 marker genes)
#    Score = -log10(FDR); size = GeneRatio
enrich_list <- lapply(names(marker_list), function(cl){
  genes <- upper2orig[toupper(marker_list[[cl]])]
  genes <- genes[!is.na(genes)]
  if (length(genes) < 5) return(NULL)
  
  e <- enricher(gene = genes,
                TERM2GENE = TERM2GENE,
                universe = universe,
                pAdjustMethod = "BH",
                pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10)
  
  df <- as.data.frame(e)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  # numeric GeneRatio
  GRnum <- sapply(df$GeneRatio, function(x) {
    a <- strsplit(x, "/")[[1]]; as.numeric(a[1]) / as.numeric(a[2])
  })
  
  dplyr::tibble(
    Cluster     = cl,
    Pathway     = df$Description,
    Score       = -log10(df$p.adjust + 1e-300), # avoid -Inf
    GeneRatio   = GRnum,
    p_adjust    = df$p.adjust
  )
})

enrich_df <- dplyr::bind_rows(enrich_list)
if (nrow(enrich_df) == 0) stop("No Hallmark enrichments found for these marker lists.")

# 3) Pick top 5 pathways per cluster & fill missing with 0
# order clusters as in your Seurat object
cluster_col <- if ("integrated_snn_res.0.75" %in% colnames(Vascular@meta.data))
  "integrated_snn_res.0.75" else "seurat_clusters"
cl_order <- sort(unique(as.character(Vascular@meta.data[[cluster_col]])))
enrich_df$Cluster <- factor(enrich_df$Cluster, levels = cl_order)

K <- 10
top10 <- enrich_df %>%
  dplyr::group_by(Cluster) %>%
  dplyr::slice_max(order_by = Score, n = K, with_ties = FALSE) %>%
  dplyr::ungroup()
paths_to_plot <- unique(top10$Pathway)

plot_df <- enrich_df %>%
  dplyr::filter(Pathway %in% paths_to_plot) %>%
  dplyr::select(Cluster, Pathway, Score, GeneRatio) %>%
  tidyr::complete(Cluster, Pathway, fill = list(Score = 0, GeneRatio = 0))  # <- zeros where missing

# 4A) Dot plot (bubble chart)
ggplot(plot_df, aes(x = Cluster, y = Pathway)) +
  geom_point(aes(size = GeneRatio, color = Score)) +
  scale_color_viridis_c(option = "C") +
  scale_size(range = c(2, 10)) +
  labs(title = "Hallmark enrichment of top markers per EC subcluster (Pymt)",
       x = "EC subcluster", y = NULL,
       size = "GeneRatio", color = "-log10(FDR)") +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(size = 9))

# 4B) (optional) Heatmap
# install.packages("pheatmap") if needed
# library(pheatmap)
plot_df$Pathway <- gsub("^HALLMARK_", "", plot_df$Pathway)
plot_df$Pathway <- gsub("_", " ", plot_df$Pathway)
mat <- plot_df %>%
  dplyr::select(Cluster, Pathway, Score) %>%
  tidyr::pivot_wider(names_from = Cluster, values_from = Score, values_fill = 0) %>%
  tibble::column_to_rownames("Pathway") %>% as.matrix()
pheatmap::pheatmap(mat, color = colorRampPalette(c("white","red"))(101),
                   main = "Hallmark Enrichment of Endothelial Cell Subclusters", border_color = NA)

###### order heatmap in a better way
suppressPackageStartupMessages({
  library(pheatmap)
  library(seriation)
})

# 0) Clean matrix (drop all-zero rows)
M <- mat[rowSums(mat) > 0, , drop = FALSE]

# 1) Row z-score (center each pathway across clusters)
Mz <- t(scale(t(M)))              # z-score per row
Mz[is.na(Mz)] <- 0                # if any row was constant

# 2) Order rows/cols by correlation + Optimal Leaf Ordering (OLO)
d_rows <- as.dist(1 - cor(t(Mz), method = "spearman"))
d_cols <- as.dist(1 - cor(Mz,     method = "spearman"))

o_rows <- seriate(d_rows, method = "OLO")
o_cols <- seriate(d_cols, method = "OLO")

row_order <- get_order(o_rows)
col_order <- get_order(o_cols)

Mz <- Mz[row_order, col_order, drop = FALSE]

# 3) Symmetric diverging palette centered at 0
rng <- max(abs(Mz))
brks <- seq(-rng, rng, length.out = 201)
cols <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(length(brks) - 1)
# (blue–white–red; swap for another diverging scheme if you prefer)

# 4) Plot
# Set Helvetica globally for all plots
par(family = "Helvetica")

pheatmap::pheatmap(
  Mz,
  color            = cols,
  breaks           = brks,
  cluster_rows     = FALSE,   # rows already ordered
  cluster_cols     = FALSE,
  border_color     = NA,
  show_rownames    = TRUE,
  show_colnames    = TRUE,
  fontsize_row     = 11,       # row names 
  fontsize_col     = 11,      # column labels (matches base font)
  angle_col        = 45,
  main             = "Hallmark Enrichment of Endothelial Cell Subclusters",
  fontsize         = 11,      # base font size for legend, annotations, etc.
  fontsize_number  = 11       # (optional) if numeric annotations are used
)
