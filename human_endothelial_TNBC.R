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
library(msigdbr)


#clean your environment
rm(list = ls())

#loading human data from NAVI
df<- readRDS("")

##UMAP: Clusters can be changed when group.by = Clinical_Subtype, Molecular_Subtype, PAM50_Prediction, Ki67
DimPlot(df, 
        reduction = "umap", 
        group.by = c("Cell_Type_Annotation" # Clinical_Subtype, Ki67
        ),
        label = T,              
) + ggtitle("Human Breast Cancer Microenvironment")
##UMAP highlighting Endothelial Cells
Idents(df) <- "Cell_Type_Annotation"

# Build a palette that greys everything except Endothelial Cells
levs <- levels(df$Cell_Type_Annotation)
cols <- setNames(rep("grey80", length(levs)), levs)
cols["Endothelial Cells"] <- "#1E90FF"  #1f78b4, #e31a1c

p <- DimPlot(df,
             reduction = "umap",
             group.by  = "Cell_Type_Annotation",
             label     = TRUE,
             repel     = TRUE,
             pt.size   = 0.5,
             raster    = TRUE) +
  scale_color_manual(values = cols) +
  ggtitle("Endothelial Cells Within the Human Breast Cancer Microenvironment") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid  = element_blank(),
    axis.title  = element_blank(),
    axis.text   = element_blank(),
    legend.title= element_blank(),
    plot.title  = element_text(hjust = 0.5, face = "bold", size = 16)
  )
p

TNBC <- subset(df, subset = Clinical_Subtype == "TNBC")
Endo <- subset(df, subset = Cell_Type_Annotation == "Endothelial Cells")
Endo_TNBC <- subset(TNBC, subset = Cell_Type_Annotation == "Endothelial Cells")

DefaultAssay(Endo) <- "integrated"
DefaultAssay(Endo) <- "RNA"
DefaultAssay(TNBC) <- "integrated"
DefaultAssay(TNBC) <- "RNA"
DefaultAssay(Endo_TNBC) <- "integrated"
DefaultAssay(Endo_TNBC) <- "RNA"

Endo <- ScaleData(Endo, 
                  do.center = T,
                  do.scale = F)

Endo <- RunPCA(Endo, 
               npcs = 50,
               ndims.print = 1:5, 
               nfeatures.print = 5)

#Find the neighbors
Endo <- FindNeighbors(Endo, 
                      reduction = "pca", 
                      dims = 1:30,
                      k.param = 30)

#Find clusters: The higher the resolution, the more populations
# Increase the maximum size of globals

Endo <- FindClusters(Endo, 
                     algorithm = 1,
                     random.seed = 100,
                     resolution = c(0.5), #set the resolutions you'd like to run here
                     verbose = FALSE)

Endo <- RunUMAP(Endo, 
                dims = 1:30, 
                reduction = "pca", 
                n.neighbors = 50, 
                min.dist = 0.5, 
                spread = 1,
                metric = "euclidean", 
                seed.use = 1,
                dim.embed = 2
)

#simpler UMAP
DimPlot(
  Endo,
  reduction = "umap",
  group.by = "integrated_snn_res.0.5",  # change resolution as desired
  label = TRUE
) +
  ggtitle("UMAP Visualization of Human Endothelial Cell Subclusters") +
  theme(
    plot.title = element_text(
      face = "bold",   # makes title bold
      hjust = 0.5      # centers the title
    )
  )

DimPlot(
  Endo,
  reduction = "umap",
  group.by = "Clinical_Subtype",  # change resolution as desired
  label = TRUE
) +
  ggtitle("UMAP Visualization of Human Endothelial Cell Across Clinical Subtypes") +
  theme(
    plot.title = element_text(
      face = "bold",   # makes title bold
      hjust = 0.5      # centers the title
    )
  )

#Dimplot by clusters within a cell population use "integrated_snn_res.0.5" ansd the number is a resolution
DimPlot(Endo,
        reduction = "umap",
        group.by = "integrated_snn_res.0.5",  # cluster resolution
        label = TRUE,
        repel = TRUE,                         # avoids overlapping labels
        pt.size = 0.6,                        # adjust dot size
        raster = TRUE                         # improves rendering for large data
) +
  ggtitle("UMAP Visualization of Human Endothelial Cell Subclusters") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text = element_blank(),
    legend.title = element_blank(),
    plot.title = element_text(
      hjust = 0.5,    # centers the title
      face = "bold",  # makes it bold
      size = 16       # adjust font size
    )
  )
#prettier with line
DimPlot(Endo,
        reduction = "umap",
        group.by = "integrated_snn_res.0.5",  # adjust resolution for cluster granularity
        label = TRUE,
        repel = TRUE,
        pt.size = 0.6,
        raster = TRUE
) +
  ggtitle("UMAP Visualization of Human Endothelial Cell Subclusters") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10),
    axis.line = element_line(color = "black", linewidth = 0.5),  # add axis lines
    axis.ticks = element_line(color = "black")                   # add tick marks
  ) +
  xlab("UMAP 1") +
  ylab("UMAP 2")

#### umap by BC type
DimPlot(Endo,
        reduction = "umap",
        group.by = "Clinical_Subtype",  # adjust resolution for cluster granularity
        label = TRUE,
        repel = TRUE,
        pt.size = 1,
        raster = TRUE
) +
  ggtitle("UMAP Visualization of Human Endothelial Cell Across Clinical Subtypes") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    ),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 10),
    axis.line = element_line(color = "black", linewidth = 0.5),  # add axis lines
    axis.ticks = element_line(color = "black")                   # add tick marks
  ) +
  xlab("UMAP 1") +
  ylab("UMAP 2")


#look at this same umap only in TNBC
# subset to TNBC only
Endo_TNBC <- subset(Endo, subset = Clinical_Subtype == "TNBC")

# UMAP of TNBC cells — color by whatever you care about
# (A) color by endothelial clusters (example uses Seurat clusters)
DimPlot(
  Endo_TNBC,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
) + ggtitle("UMAP Visualization of Human TNBC Endothelial Cell Subclusters")

DimPlot(
  Endo_TNBC,
  reduction = "umap",
  group.by = "Clinical_Subtype",
  label = TRUE
) + ggtitle("UMAP Visualization of Human TNBC Endothelial Cell")

#display at same time
p1 <- DimPlot(
  Endo_TNBC,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
) +
  ggtitle("UMAP Visualization of Human TNBC Endothelial Cell Subclusters") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

p2 <- DimPlot(
  Endo_TNBC,
  reduction = "umap",
  group.by = "Clinical_Subtype",
  label = TRUE
) +
  ggtitle("UMAP Visualization of Human TNBC Endothelial Cell") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

# 🟢 Combine both plots side by side
p1 | p2

# 🔵 (Optional) Stack vertically instead
# p1 / p2


#Stack bar----------------------------------------------------------------
# Determine the number of distinct colors needed
num_colors <- length(unique(Endo$integrated_snn_res.0.5))
Endo$Clinical_Subtype <- paste(Endo$Clinical_Subtype, sep = "_")
# Create a table of counts for Clinical_Subtype and integrated_snn_res.0.5
count_table <- table(Endo$Clinical_Subtype, Endo$integrated_snn_res.0.5)
# Calculate proportions within each Clinical_Subtype
prop_table <- prop.table(count_table, margin = 1)
# Convert to a data frame
prop_df <- as.data.frame(prop_table)
# Rename columns for clarity
colnames(prop_df) <- c("Clinical_Subtype", "integrated_snn_res.0.5", "Proportion")
# Create the stacked bar plot
ggplot(prop_df, aes(x = Clinical_Subtype, y = Proportion, fill = integrated_snn_res.0.5)) +
  geom_bar(stat = "identity") +
  scale_y_continuous(labels = scales::percent) +  # Format y-axis as percentage
  labs(
    x = NULL,
    y = "Proportion",
    fill = "Subclusters",
    title = "Proportion of Human Endothelial Subclusters Across Clinical Subtypes"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(
      hjust = 0.5,   # centers the title
      face = "bold", # makes title bold
      size = 14      # optional: adjust size
    )
  )

#Normalize the macrophage count per total cells in each patient within TNBC 
# Subsetting TNBC
TNBC <- subset(df, subset = Clinical_Subtype == "TNBC")
# Extract the metadata
metadata <- TNBC@meta.data
view(metadata)

#Calculate total cell counts per patient. Count number of cells per Patient_ID
cell_counts_TNBC <- metadata %>%
  group_by(Patient_ID) %>%
  summarise(Cell_Count = n()) %>%
  arrange(desc(Cell_Count))  # Optional: Sort in descending order
# Print the result
print(cell_counts_TNBC)

#macrophage counts per patient
macrophage_counts_TNBC <- metadata %>%
  filter(Cell_Type_Annotation == "Macrophages") %>%
  group_by(Patient_ID) %>%
  summarise(Macrophage_Count = n()) %>%
  arrange(desc(Macrophage_Count))  # Optional: Sort in descending order
# Print the result
print(macrophage_counts_TNBC)
print(macrophage_counts_TNBC, n = Inf)

# Make sure Patient_ID is a character type for proper merging
cell_counts_TNBC$Patient_ID <- as.character(cell_counts_TNBC$Patient_ID)
macrophage_counts_TNBC$Patient_ID <- as.character(macrophage_counts_TNBC$Patient_ID)

# Merge macrophage counts with total cell counts
combined_counts <- left_join(macrophage_counts_TNBC, cell_counts_TNBC, by = "Patient_ID")
# Rename the columns for clarity
colnames(combined_counts) <- c("Patient_ID", "Macrophage_Count", "Total_Cell_Count")

# Normalize macrophage counts
combined_counts <- combined_counts %>%
  mutate(Normalized_Macrophage_Count = Macrophage_Count / Total_Cell_Count)
# View the combined and normalized counts
print(combined_counts)
view(combined_counts)

# Optionally, you can add this information back to the TNBC metadata if needed
TNBC@meta.data <- TNBC@meta.data %>%
  left_join(combined_counts[, c("Patient_ID", "Normalized_Macrophage_Count")], by = "Patient_ID")
# Check the updated metadata
print(head(TNBC@meta.data))

# Create a bar plot of Normalized Macrophage Counts
ggplot(combined_counts, aes(x = Patient_ID, y = Normalized_Macrophage_Count, fill = Patient_ID)) +
  geom_bar(stat = "identity") +
  labs(title = "Normalized Macrophage Counts per Patient",
       x = "Patient ID",
       y = "Normalized Macrophage Count") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_discrete(guide = FALSE)  # Remove legend if not needed

##order patients from highest to lowest count
# Reorder bars by macrophage count, but keep fill colors consistent
combined_counts$Patient_ID <- factor(
  combined_counts$Patient_ID,
  levels = combined_counts$Patient_ID[order(combined_counts$Normalized_Macrophage_Count, decreasing = TRUE)]
)

ggplot(
  combined_counts,
  aes(x = Patient_ID, y = Normalized_Macrophage_Count, fill = Patient_ID)
) +
  geom_bar(stat = "identity") +
  labs(
    title = "Normalized Macrophage Counts per TNBC Patient",
    x = "Patient ID",
    y = "Normalized Macrophage Count"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  ) +
  scale_fill_discrete(guide = FALSE)  # keeps your existing colors

#----------------subgroup TNBC patients into high and low macrophage based on macrophage normalized count------------------------------------------------------ 
# Calculate the median of Normalized_Macrophage_Count
median_value <- median(combined_counts$Normalized_Macrophage_Count, na.rm = TRUE)

# Print the median value for reference
print(paste("Median Normalized Macrophage Count:", median_value))

# Add a new column to combined_counts to categorize patients
combined_counts <- combined_counts %>%
  mutate(Macrophage_Group = ifelse(Normalized_Macrophage_Count > median_value, "High", "Low"))

# View the updated combined_counts
print(head(combined_counts))
view(combined_counts)

# Count the number of patients in each Macrophage_Group
patient_group_counts <- table(combined_counts$Macrophage_Group)
# Convert to a data frame for easier viewing
patient_group_counts_df <- as.data.frame(patient_group_counts)
colnames(patient_group_counts_df) <- c("Macrophage_Group", "Patient_Count")
# View the counts
print(patient_group_counts_df)

#To know the patients in each macrophage group in a list and Create a list of patients categorized by Macrophage_Group
high_macrophage_patients <- combined_counts %>%
  filter(Macrophage_Group == "High") %>%
  pull(Patient_ID)

low_macrophage_patients <- combined_counts %>%
  filter(Macrophage_Group == "Low") %>%
  pull(Patient_ID)

# Print the patient lists
cat("High Macrophage Patients:", paste(high_macrophage_patients, collapse = ", "), "\n")
cat("Low Macrophage Patients:", paste(low_macrophage_patients, collapse = ", "), "\n")

# Define patient groups
high_macrophage_patients <- c("0106", "0126", "BC_12", "BC_7", "BC3", "BC5", "BC8", "CID3946", "CID4465", "CID4495", "CID4515", "P1", "Patient 5", "PT039")
low_macrophage_patients <- c("0114", "0135", "BC_10", "BC_11", "BC_2", "BC_4", "BC_5", "CID44041", "CID44971", "P4", "Patient 1", "Patient 2", "Patient 3", "PT081", "PT089")

# Add a new column for macrophage groups
Endo$Macrophage_Group <- ifelse(Endo$Patient_ID %in% low_macrophage_patients, "low_macrophage",
                                ifelse(Endo$Patient_ID %in% high_macrophage_patients, "high_macrophage", "other"))

# Check the unique values to ensure the new column is correctly added
print(unique(Endo$Macrophage_Group))

# Update the active identity in the Seurat object based on the new macrophage group
Endo <- SetIdent(Endo, value = "Macrophage_Group")

# Visualize the UMAP plot based on Macrophage_Group
DimPlot(Endo, 
        reduction = "umap", 
        group.by = "Macrophage_Group", 
        label = TRUE) + 
  ggtitle("UMAP Plot of TNBC Cells by Macrophage Group patients")

Endo_TNBC <- subset(Endo, subset = Clinical_Subtype == "TNBC")
DimPlot(Endo_TNBC, 
        reduction = "umap", 
        group.by = "Macrophage_Group", 
        label = TRUE) + 
  ggtitle("UMAP Plot of TNBC Cells by Macrophage Group patients")

#best version of umap for high and low macrophage groups
# 1) Make sure Patient_ID is character so matching works
Endo_TNBC$Patient_ID <- as.character(Endo_TNBC$Patient_ID)

# 2) Your labeled patient lists 
high_macrophage_patients <- c("0106","0126","BC_12","BC_7","BC3","BC5","BC8",
                              "CID3946","CID4465","CID4495","CID4515","P1",
                              "Patient 5","PT039")
low_macrophage_patients  <- c("0114","0135","BC_10","BC_11","BC_2","BC_4","BC_5",
                              "CID44041","CID44971","P4","Patient 1","Patient 2",
                              "Patient 3","PT081","PT089")

keep_patients <- unique(c(high_macrophage_patients, low_macrophage_patients))

# 3) Assign group labels 
Endo_TNBC$Macrophage_Group <- ifelse(Endo_TNBC$Patient_ID %in% low_macrophage_patients,  "low_macrophage",
                                     ifelse(Endo_TNBC$Patient_ID %in% high_macrophage_patients, "high_macrophage", "other"))

# 4) SUBSET patients ONLY 
Endo <- subset(Endo_TNBC, subset = Patient_ID %in% keep_patients)

# Convert to factor first, then drop unused levels
Endo$Macrophage_Group <- factor(
  Endo$Macrophage_Group, 
  levels = c("high_macrophage", "low_macrophage")
)

# 5) Dropping any leftover unused levels (if any)
Endo$Macrophage_Group <- droplevels(Endo$Macrophage_Group)

# (optional) sanity checks
table(Endo$Macrophage_Group)           # only high/low
length(unique(Endo$Patient_ID))        

# 6) Plot
DimPlot(Endo,
        reduction = "umap",
        group.by = "Macrophage_Group",
        label = TRUE) +
  ggtitle("UMAP Visualization of TNBC Endothelial Cells by Macrophage Group Patients") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

#Stack bar for TNBC Endo only----------------------------------------------------------------
# Determine the number of distinct colors needed
#charbar for high vs low macrophage
Endo_TNBC <- subset(Endo, subset = Clinical_Subtype == "TNBC")

# Determine the number of distinct colors needed
num_colors <- length(unique(Endo_TNBC$integrated_snn_res.0.5))

Endo_TNBC$Macrophage_Group <- paste(Endo_TNBC$Macrophage_Group, sep = "_")

# Create a table of counts for Clinical_Subtype and Ki67
count_table <- table(Endo_TNBC$Macrophage_Group, Endo_TNBC$integrated_snn_res.0.5)

# Calculate proportions within each Clinical_Subtype
prop_table <- prop.table(count_table, margin = 1)

# Convert to a data frame
prop_df <- as.data.frame(prop_table)

# Rename columns for clarity
colnames(prop_df) <- c("Macrophage_Group", "integrated_snn_res.0.5", "Proportion")

# NEW: keep only high/low groups and drop "other" (also sets x-axis order)
prop_df <- subset(prop_df, Macrophage_Group %in% c("high_macrophage","low_macrophage"))

# drop the unused level and set axis order
prop_df$Macrophage_Group <- droplevels(prop_df$Macrophage_Group)
prop_df$Macrophage_Group <- factor(prop_df$Macrophage_Group,
                                   levels = c("low_macrophage","high_macrophage"))


# Create the stacked bar plot
ggplot(prop_df, aes(x = Macrophage_Group, y = Proportion, fill = integrated_snn_res.0.5)) +
  geom_bar(stat = "identity") +
  scale_y_continuous(labels = scales::percent) +  # Format y-axis as percentage
  labs(
    title = "Proportion of TNBC Endothelial Cell SubClusters by Macrophage Group",
    x = "Macrophage Group",
    y = "Proportion",
    fill = "Subclusters"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(
      hjust = 0.5,   # center the title
      face = "bold", # bold title
      size = 14      # optional: adjust size
    )
  )

#### Create a Dot Plot of each subcluster of Endothelial cells and hallmarks pathways upregulated in each subcluster 
### we need to start with the top genes upregulated from each subcluster and then make enrichment score based on pathways those genes are prresent
### then we create an enrichment score of each subcluster and then pull themm all together to see what pathways are shared and which are specific
### then create a dot plot or heatmap showing the top 5 pathway of each subcluster.
## be careful if a pathways is not score in one of the subcluster it might give error. if so, score manually with a 0
#Identify Marker Genes for Each Cluster:
Idents(Endo_TNBC) <- "integrated_snn_res.0.5"
markers <- FindAllMarkers(Endo_TNBC, 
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

#set directory to save file
setwd("")

# Save table
write.csv(top_markers, "top10_markers_per_subcluster_long.csv", row.names = FALSE)
#Compact table (one row per subcluster, genes concatenated)
write.csv(top_genes_per_cluster, "top10_genes_per_subcluster_compact.csv", row.names = FALSE)

###### Add the top genes to the UMP of TNBC Endothelial Cells
## 1) Use your clustering as identities
Idents(Endo_TNBC) <- "integrated_snn_res.0.5"   # or "seurat_clusters"

## 2) Get top markers per subcluster (top 3 shown in legend to keep it readable)
markers <- FindAllMarkers(
  Endo_TNBC,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
markers$gene <- rownames(markers)

legend_genes <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
  summarise(label = paste0(cluster, ": ", paste(gene, collapse = ", ")),
            .groups = "drop")

## 3) Build a label map that matches your cluster levels
clust_levels <- levels(Idents(Endo_TNBC))
lab_map <- setNames(legend_genes$label, legend_genes$cluster)
labels_in_order <- lab_map[clust_levels]  # ensures order matches the legend

## 4) Plot UMAP; replace legend labels; center/bold title
p <- DimPlot(
  Endo_TNBC,
  reduction = "umap",
  group.by = "integrated_snn_res.0.5",
  label = TRUE, repel = TRUE
) +
  ggtitle("UMAP of TNBC Endothelial Subclusters With Top Genes") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Keep colors the same, but swap legend text
p +
  scale_color_discrete(
    breaks = clust_levels,         # keep cluster order
    labels = labels_in_order       # show "cluster: gene1, gene2, gene3"
  ) +
  guides(color = guide_legend(title = "Subclusters (top genes)")) +
  theme(
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 10, face = "bold"),
    legend.key.size = unit(0.5, "lines")
  )


##continue looking into pathways each gene is enriched
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2)
  library(msigdbr); library(clusterProfiler)
})

#---------------------------
# 0) Top markers per cluster
#---------------------------
# (You already ran this; keep here for completeness)
DefaultAssay(Endo_TNBC) <- "RNA"
markers <- FindAllMarkers(Endo_TNBC, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top_markers <- markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(order_by = avg_log2FC, n = 10) %>%
  dplyr::ungroup()

marker_list <- split(top_markers$gene, top_markers$cluster)
marker_list <- lapply(marker_list, unique)
view(marker_list)

#-----------------------------------------
# 1) Hallmark gene sets (human, MSigDB "H")
#-----------------------------------------
species <- "Homo sapiens"  # change to "Mus musculus" if you switch to mouse
hm <- msigdbr(species = species, category = "H") %>%
  dplyr::select(term = gs_name, gene_symbol)

# Make TERM2GENE match your matrix symbols (case-safe)
present <- rownames(Endo_TNBC)
present_upper <- toupper(present)
upper2orig <- setNames(present, present_upper)

hm$gene_symbol <- upper2orig[toupper(hm$gene_symbol)]
hm <- hm[!is.na(hm$gene_symbol), ]  # keep only genes present in your object

TERM2GENE <- hm %>% dplyr::select(term, gene_symbol)
universe  <- present

#-------------------------------------------
# 2) ORA per cluster (top-10 marker genes)
#    Score = -log10(FDR); size = GeneRatio
#-------------------------------------------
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

#---------------------------------------------------------
# 3) Pick top 5 pathways per cluster & fill missing with 0
#---------------------------------------------------------
# order clusters as in your Seurat object
cluster_col <- if ("integrated_snn_res.0.5" %in% colnames(Endo_TNBC@meta.data))
  "integrated_snn_res.0.5" else "seurat_clusters"
cl_order <- sort(unique(as.character(Endo_TNBC@meta.data[[cluster_col]])))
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

#--------------------------------
# 4A) Dot plot (bubble chart)
#--------------------------------
ggplot(plot_df, aes(x = Cluster, y = Pathway)) +
  geom_point(aes(size = GeneRatio, color = Score)) +
  scale_color_viridis_c(option = "C") +
  scale_size(range = c(2, 10)) +
  labs(title = "Hallmark enrichment of top markers per EC subcluster (TNBC)",
       x = "EC subcluster", y = NULL,
       size = "GeneRatio", color = "-log10(FDR)") +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(size = 9))

#--------------------------------
# 4B) (optional) Heatmap
#--------------------------------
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
# Remove "HALLMARK" or "HALLMARK_" from all pathway names
rownames(Mz) <- gsub("^HALLMARK[_ ]?", "", rownames(Mz), ignore.case = TRUE)
rownames(Mz) <- gsub("_", " ", rownames(Mz), ignore.case = TRUE)

# Then plot
pheatmap::pheatmap(
  Mz,
  color            = cols,
  breaks           = brks,
  cluster_rows     = FALSE,   # already ordered
  cluster_cols     = FALSE,
  border_color     = NA,
  show_rownames    = TRUE,
  show_colnames    = TRUE,
  fontsize_row     = 8,
  fontsize_col     = 11,
  angle_col        = 45,
  main             = "Hallmark Enrichment of Endothelial Cell Subclusters"
)

#-------------------------------------------------------
# 5) Shared vs. specific pathways (simple summaries)
#-------------------------------------------------------
thr <- -log10(0.05)  # treat FDR < 0.05 as enriched
shared_tbl <- enrich_df %>%
  dplyr::mutate(hit = Score >= thr) %>%
  dplyr::group_by(Pathway) %>%
  dplyr::summarise(n_clusters = sum(hit), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(n_clusters))

specific <- enrich_df %>%
  dplyr::mutate(hit = Score >= thr) %>%
  dplyr::group_by(Pathway) %>%
  dplyr::filter(any(hit)) %>%
  dplyr::ungroup() %>%
  dplyr::semi_join(shared_tbl %>% dplyr::filter(n_clusters == 1), by = "Pathway") %>%
  dplyr::group_by(Cluster) %>%
  dplyr::slice_max(order_by = Score, n = 5, with_ties = FALSE) %>%
  dplyr::arrange(Cluster, dplyr::desc(Score))

# Print quick summaries
print(head(shared_tbl, 10))   # most shared
print(specific)               # top specific per cluster


#DEG and Volcano Plot for Vascular Endothelial Cells

# ---------------------- DEG + Volcano for Endothelial Cells (PyMT-M vs PyMT-N) ----------------------
set.seed(123)

# 0) Settings
out_dir <- "/Users/zhanglab/Desktop/Human Publication Ready"
dir.create(out_dir, showWarnings = FALSE)

# 1) Differential Expression ---------------------------------------------------
DefaultAssay(Endo_TNBC) <- "RNA"               # do NOT DE on "integrated"
# sanity: check groups exist
print(table(Endo_TNBC$Macrophage_Group))

# identities = Macrophage_Group (e.g., "high_macrophage" vs "low_macrophage")
Idents(Endo_TNBC) <- Endo_TNBC$Macrophage_Group

# optional: loosen thresholds during discovery; you can filter later for the volcano
markers <- FindMarkers(
  Endo_TNBC,
  ident.1 = "high_macrophage",
  ident.2 = "low_macrophage",
  test.use = "MAST",            # or "wilcox" if you prefer
  logfc.threshold = 0,          # keep unbiased for now; filter later
  min.pct = 0.1,
  latent.vars = c("nFeature_RNA","percent.mt")
)

# save raw DE results
de_path <- file.path(out_dir, "DEG_Endo_high_mac_vs_Endo_low_mac.csv")
write.csv(markers, de_path)
# 2) Prepare data for Volcano --------------------------------------------------
Endo_TNBC_high_mac_vs_low_mac <- read.csv(de_path, row.names = 1, check.names = FALSE)

# ensure numeric
num_cols <- intersect(c("avg_log2FC","p_val_adj"), colnames(Endo_TNBC_high_mac_vs_low_mac))
Endo_TNBC_high_mac_vs_low_mac[num_cols] <- lapply(Endo_TNBC_high_mac_vs_low_mac[num_cols], function(x) as.numeric(as.character(x)))

# classify Up/Down/NS (edit thresholds here)
logfc_cut <- 0.5
padj_cut  <- 0.05

Endo_TNBC_high_mac_vs_low_mac$diffexpressed <- "Not significant"
Endo_TNBC_high_mac_vs_low_mac$diffexpressed[Endo_TNBC_high_mac_vs_low_mac$avg_log2FC >  logfc_cut & Endo_TNBC_high_mac_vs_low_mac$p_val_adj < padj_cut] <- "Upregulated"
Endo_TNBC_high_mac_vs_low_mac$diffexpressed[Endo_TNBC_high_mac_vs_low_mac$avg_log2FC < -logfc_cut & Endo_TNBC_high_mac_vs_low_mac$p_val_adj < padj_cut] <- "Downregulated"
Endo_TNBC_high_mac_vs_low_mac$diffexpressed <- factor(Endo_TNBC_high_mac_vs_low_mac$diffexpressed,
                                                      levels = c("Downregulated","Not significant","Upregulated"))

# label top significant genes by adjusted p-value (change N if you want more genes names)
N_label <- 100
sig_idx <- which(Endo_TNBC_high_mac_vs_low_mac$p_val_adj < padj_cut)
ord_sig <- sig_idx[order(Endo_TNBC_high_mac_vs_low_mac$p_val_adj[sig_idx])]
top_to_label <- rownames(Endo_TNBC_high_mac_vs_low_mac)[head(ord_sig, N_label)]
Endo_TNBC_high_mac_vs_low_mac$delabel <- ifelse(rownames(Endo_TNBC_high_mac_vs_low_mac) %in% top_to_label,
                                                rownames(Endo_TNBC_high_mac_vs_low_mac), NA)

# avoid -Inf in -log10
minval <- 1e-300
Endo_TNBC_high_mac_vs_low_mac$p_val_adj2 <- pmax(Endo_TNBC_high_mac_vs_low_mac$p_val_adj, minval)

# 3) Volcano plot --------------------------------------------------------------
p <- ggplot(Endo_TNBC_high_mac_vs_low_mac,
            aes(x = avg_log2FC, y = -log10(p_val_adj2),
                color = diffexpressed, label = delabel)) +
  geom_vline(xintercept = c(-logfc_cut, logfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  geom_point(size = 1) +
  scale_color_manual(values = c("Downregulated" = "#00AFBB",
                                "Not significant" = "grey60",
                                "Upregulated" = "#bb0c00")) +
  coord_cartesian(xlim = c(-4, 4.5), ylim = c(0, 65)) +
  labs(color = NULL,
       x = expression("log"[2]*"FC"),
       y = expression("-log"[10]*"adj. p-value"),
       title = "Volcano Plot of Differentially Expressed Genes in High-MAC vs. Low-MAC Endothelial Cells") +
  geom_text_repel(max.overlaps = Inf, size = 3, na.rm = TRUE) +
  theme_classic() +
  theme(
    plot.title = element_text(
      hjust = 0.5,   # centers the title
      face = "bold", # makes it bold
      size = 16      # optional: adjust font size
    )
  )
print(p)

####Pretty version volcano plot
p <- ggplot(Endo_TNBC_high_mac_vs_low_mac,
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
  coord_cartesian(xlim = c(-4, 4.5), ylim = c(0, 65)) +
  labs(
    title = "Volcano Plot of Differentially Expressed Genes in High-MAC vs. Low-MAC Endothelial Cells",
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

# 4) (Optional) Also save a filtered DE table used for labels/plot thresholds
filtered <- Endo_TNBC_high_mac_vs_low_mac %>%
  mutate(gene = rownames(Endo_TNBC_high_mac_vs_low_mac)) %>%
  filter(p_val_adj < padj_cut, abs(avg_log2FC) >= logfc_cut) %>%
  arrange(p_val_adj)
write.csv(filtered, file.path(out_dir, "DEG_Endo_TNBC_high_mac_vs_low_mac_filtered.csv"), row.names = FALSE)

# ---------------- Pathway Enrichment between two groups (GSEA) ----------------
# Input: a DE table with columns: gene symbol as rownames OR "gene", avg_log2FC, p_val_adj
# Example file name below – change to your file:
infile <- "DEG_Endo_high_mac_vs_Endo_low_mac.csv"   # <-- your DE results

if (spp == "human") {
  organism_pkg <- "org.Hs.eg.db"
  kegg_org     <- "hsa"           # human
} else if (spp == "mouse") {
  organism_pkg <- "org.Mm.eg.db"
  kegg_org     <- "mmu"           # mouse
} else {
  stop("spp must be 'human' or 'mouse'")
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
setwd("/Users/zhanglab/Desktop/Human Publication Ready")
# ---- Load DE table
de <- read.csv(infile, row.names = 1, check.names = FALSE)
de$gene <- rownames(de)

# load the package properly
library(AnnotationDbi)
library(clusterProfiler)
library(package = organism_pkg, character.only = TRUE)
#run human organism
library(org.Hs.eg.db)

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
  ggtitle("Gene Ontology Enrichment (GSEA) of Endothelial Cells from High-MAC vs Low-MAC Tumors") +
  theme(
    plot.title = element_text(
      hjust = 0.5,   # center
      face = "bold", # bold
      size = 16      # adjust as needed
    )
  )

p_kegg <- dotplot(gse_kegg, showCategory = 15, split = ".sign") + 
  facet_grid(. ~ .sign) +
  ggtitle("KEGG Pathway Enrichment (GSEA) of Endothelial Cells from High-MAC vs Low-MAC Tumors") +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 16
    )
  )

print(p_go); print(p_kegg);

#check all GO pathways
head(gse_go@result)
# Create a proper data frame
go_results <- gse_go@result
# Check number of unique terms
length(unique(go_results$ID))  # should be 237
# Save it
write.csv(go_results,
          file = "GSEA_GO_Enrichment_Endo_TNBC.csv",
          row.names = FALSE)

cat("✅ Saved:", nrow(go_results), "GO terms to GSEA_GO_Enrichment_Endo_TNBC.csv\n")


# ---------------- GSEA: Hallmark (MSigDB) ----------------
library(msigdbr)
species_code <- "Homo sapiens"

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
gse_hallmark@result$Description <- gsub("HALLMARK_", "", gse_hallmark@result$Description)
gse_hallmark@result$Description <- gsub("_", " ", gse_hallmark@result$Description)
p_h <- enrichplot::dotplot(gse_hallmark, showCategory = 15, split = ".sign") +
  facet_grid(. ~ .sign) +
  ggtitle("Hallmark Pathway Enrichment Analysis of Endothelial Cells from High-MAC vs Low-MAC Tumors") +
  theme(
    plot.title = element_text(
      hjust = 0.5,   # center
      face = "bold", # bold
      size = 16      # adjust as desired
    )
  )
print(p_h)

#compare major cells in the TME between macrophage groups
# Step 1: Calculate the total number of cells per patient
cell_counts_df <- TNBC@meta.data %>%
  group_by(Patient_ID) %>%
  summarise(Total_Cell_Count = n(), .groups = 'drop')
view(cell_counts_df)

# Step 2: Subset for the specified cell types and create individual cell type counts per patient
cell_types_of_interest <- c("Macrophages", "Perivascular-like (PVL) Cells", 
                            "CD8+ T Cells", "CD4+ T Cells", 
                            "Regulatory T Cells", "Monocytes", 
                            "Neutrophils", "Fibroblasts", 
                            "Endothelial Cells", "NK Cells", "Reprogrammed NK Cells",
                            "MDSCs", "Plasma Cells", "B Cells", "Dendritic Cells", 
                            "Mast Cells", "Myoephithelial Cells")

# Initialize the cell_counts_df to hold the patient IDs and their total counts
cell_counts_data <- data.frame(Patient_ID = unique(TNBC@meta.data$Patient_ID))

# Step 3: Count each cell type per patient
cell_counts_data <- cell_counts_df  # Start with total cell count per patient

for (cell_type in cell_types_of_interest) {
  
  cell_count <- TNBC@meta.data %>%
    filter(Cell_Type_Annotation == cell_type) %>%
    group_by(Patient_ID) %>%
    summarise(!!paste0("Count_", cell_type) := n(), .groups = 'drop')
  
  # Merge cell type counts with the main dataset
  cell_counts_data <- left_join(cell_counts_data, cell_count, by = "Patient_ID")
}

# Step 4: Replace NAs with 0 (for patients without a specific cell type)
cell_counts_data[is.na(cell_counts_data)] <- 0

# Normalize cell counts by total cell count per patient
for (cell_type in cell_types_of_interest) {
  cell_counts_data[[paste0("Norm_", cell_type)]] <- cell_counts_data[[paste0("Count_", cell_type)]] / cell_counts_data$Total_Cell_Count
}

# Convert to data frame if needed
normalized_df <- as.data.frame(cell_counts_data)
# View the processed data
View(normalized_df)

# Select only normalized counts for heatmap
heatmap_data <- normalized_df %>%
  dplyr::select(starts_with("Norm_")) %>%
  as.matrix()

# Generate Heatmap
pheatmap(heatmap_data,
         scale = "row",  
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "ward.D2",
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = "Normalized Cell Counts Across TNBC Patients")

# Define patient groups 
high_macrophage_patients <- c("0106","0126","BC_12","BC_7","BC3","BC5","BC8",
                              "CID3946","CID4465","CID4495","CID4515","P1",
                              "Patient 5","PT039")
low_macrophage_patients  <- c("0114","0135","BC_10","BC_11","BC_2","BC_4","BC_5",
                              "CID44041","CID44971","P4","Patient 1","Patient 2",
                              "Patient 3","PT081","PT089")

# Add a column for the macrophage group (1 for high, 0 for low). Assign Macrophage Group (1 = High, 0 = Low)
normalized_df <- normalized_df %>%
  mutate(Macrophage_Group = case_when(
    Patient_ID %in% high_macrophage_patients ~ 1,
    Patient_ID %in% low_macrophage_patients ~ 0,
    TRUE ~ NA_real_  # Assign NA to patients not in either group
  ))
# View the updated dataframe
View(normalized_df)

# Compute median cell type values for each macrophage group
median_df <- normalized_df %>%
  group_by(Macrophage_Group) %>%
  summarise(across(starts_with("Norm_"), median, na.rm = TRUE))

# View the result
View(median_df)

#Group data by macrophage groups and calculate median values
median_df <- median_df %>%
  group_by(Macrophage_Group) %>%
  summarise(across(starts_with("Norm_"), median, na.rm = TRUE))

# Convert median_df into a matrix for heatmap
heatmap_data <- as.data.frame(median_df)
row.names(heatmap_data) <- ifelse(heatmap_data$Macrophage_Group == 1, "High Macrophage", "Low Macrophage")
heatmap_data <- heatmap_data[, -1]  # Remove the Macrophage_Group column

#heatmap for Cell Types Across High/Low Macrophage Groups
pheatmap(heatmap_data, 
         cluster_rows = FALSE, 
         cluster_cols = TRUE, 
         display_numbers = TRUE,
         main = "Correlation Between Cell Types and Macrophage Groups")

# Using the help() function
help(pheatmap)

# Alternatively, using the ? operator
?pheatmap

###---------------------------group cell number by macrophage high and low by columns-------------------------------------------------

# Step 1: Prepare the data
# Filter out patients with 0 macrophages
filtered_df <- normalized_df %>%
  filter(`Count_Macrophages` > 0)
view(filtered_df)

# Convert to a standard data frame
normalized_df <- as.data.frame(normalized_df)

# Ensure required columns exist
if (!"Macrophage_Group" %in% colnames(normalized_df)) {
  stop("Error: 'Macrophage_Group' column is missing in normalized_df.")
}

# Reshape the data into long format for ggplot
long_df <- normalized_df %>%
  dplyr::select(Patient_ID, Macrophage_Group, starts_with("Count_")) %>%
  tidyr::pivot_longer(cols = starts_with("Count_"), 
                      names_to = "Cell_Type", 
                      values_to = "Cell_Count") %>%
  mutate(Cell_Type = gsub("Count_", "", Cell_Type))  # Remove "Count_" prefix
# View the reshaped data
View(long_df)

# Step 1: Perform t-tests for each cell type
t_test_results <- long_df %>%
  group_by(Cell_Type) %>%
  summarise(t_test_p_value = t.test(Cell_Count ~ Macrophage_Group)$p.value)

# View the t-test results
print(t_test_results)

# Add significance labels to the t_test_results
t_test_results <- t_test_results %>%
  mutate(Significance = ifelse(t_test_p_value < 0.001, "***",
                               ifelse(t_test_p_value < 0.01, "**",
                                      ifelse(t_test_p_value < 0.05, "*", ""))))

# Step 2: Prepare the plotting data by merging significance data
long_df <- long_df %>%
  left_join(t_test_results, by = "Cell_Type")

ggplot(long_df, aes(x = Cell_Type, y = Cell_Count, fill = factor(Macrophage_Group))) + 
  geom_bar(stat = "summary", fun = "median", position = position_dodge(width = 0.75), 
           width = 0.6, color = "black") +  # Median bars
  
  geom_jitter(aes(color = factor(Macrophage_Group)), 
              position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.75), 
              size = 2, alpha = 0.7) +  # Dots for individual patients
  
  # Add significance labels - FIXED
  geom_text(data = t_test_results, aes(x = Cell_Type, y = max(long_df$Cell_Count) * 1.1, 
                                       label = Significance), 
            size = 5, fontface = "bold", color = "black", inherit.aes = FALSE) +
  
  # Set colors for high and low macrophage groups
  scale_fill_manual(values = c("0" = "blue", "1" = "red"), 
                    labels = c("Low Macrophage", "High Macrophage"), 
                    name = "Macrophage Group") +
  
  scale_color_manual(values = c("0" = "blue", "1" = "red")) +  # Color the dots
  
  labs(x = "Cell Type", y = "Number of Cells", 
       title = "Cell Count per Cell Type with Macrophage Groups (High vs Low)",
       subtitle = "Dots represent individual patients; asterisks indicate significant differences") +
  
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Tilt x-axis labels for readability
