################################################################################
## Topic Model Z-Score Analysis: Cross-Cell-Line Comparison
################################################################################
##
## PURPOSE:
##   This script loads topic model outputs from two conditions (e.g., cell lines),
##   filters low-count modules, computes bidirectional z-scores (factor-wise and
##   module-wise) with reciprocal masking, produces heatmaps/dendrograms of
##   the combined factor z-score matrix, and builds master region-module
##   assignment tables with genomic annotations.
##
## INPUT FILE FORMAT:
##   For EACH condition, the following files are required inside its topic model
##   output directory (topics_path).These files are produced by RMD HDP code referenced
##   in https://doi.org/10.1186/s12864-016-3434-3.
##
##   1. Dictionary file (*Dictioinary.txt):
##      - Tab-delimited, no header.
##      - Column 1: factor/TF names (used as column names for the topics matrix).
##
##   2. Topics data file (e.g., 00500-topics.dat):
##      - Space-delimited, no header.
##      - Rows = modules (topics), Columns = factors.
##      - Values = factor contribution weights per module.
##      - Column count must match the number of entries in the dictionary file.
##
##   3. Word-assignments file (e.g., 00500-word-assignments.dat):
##      - Space-delimited, WITH header row.
##      - Required columns: d (document/region index, 0-based),
##                          w (word/factor index, 0-based),
##                          z (topic/module index, 0-based).
##      - These are converted to 1-based indexing upon loading.
##
##   4. Full region annotation file (e.g., *d150.min3.full.txt):
##      - Tab-delimited, no header.
##      - 9 columns: Region (format "chr_num:start-end"), Length, #Sites, TFs
##        (comma-separated), TFIDs, Signals, Pos, Motifs, #Motif.
##      - Note: Region chromosome is stored without "chr" prefix (e.g., "1:100-200");
##        the script prepends "chr" during parsing.
##
## USER CONFIGURATION:
##   Edit the "User Configuration" section below to specify:
##     - cell_line_vec: character vector of two condition names
##     - topics_paths: list of two directory paths to topic model outputs
##     - dict_files / topics_files / word_assign_files / region_files: filenames
##     - result_path: output directory for results
##     - cutoff: minimum region count to retain a module (default: 500)
##     - factors_to_exclude: factors to drop from heatmap (e.g., "ZNF143")
##
## OUTPUT:
##   - Module z-score tables (one per condition): *_module_zscore_output_list.txt
##   - Factor z-score tables (one per condition): *_factor_zscore_output_list.txt
##   - Heatmap of combined factor z-scores across conditions
##   - Dendrogram of module clustering
##   - Bar plot of region counts per module with cutoff line
##   - Density plot of unique factors per region by condition
##   - Master region-module assignment tables: *.full.region.assignments.txt
##
################################################################################

# ==============================================================================
# 1. LOAD REQUIRED PACKAGES
# ==============================================================================

library(ComplexHeatmap)  # Heatmap(), rowAnnotation()
library(matrixStats)    # colSds(), rowSds()
library(amap)           # Dist() with Pearson distance support
library(viridis)        # plasma() color palette
library(ggplot2)        # plotting (region count bar plot, density plot)
library(circlize)       # color mapping functions (ComplexHeatmap dependency)
library(stringr)        # str_split_fixed() for parsing region coordinates
library(GenomicRanges)  # makeGRangesFromDataFrame() for genomic interval objects
library(reshape2)       # dcast() for reshaping word assignments to wide format
library(plyr)           # join() for merging region annotations

# ==============================================================================
# 2. USER CONFIGURATION
# ==============================================================================
## Modify the variables below to match your dataset and directory structure.

## Condition (cell line) names — exactly two conditions for comparison
cell_line_vec <- c("HepG2", "K562")
cell_line1    <- cell_line_vec[1]
cell_line2    <- cell_line_vec[2]

## Suffix appended to condition 2 module IDs in combined plots (to distinguish)
condition2_suffix <- "_k"

## Paths to topic model output directories (one per condition, same order)
topics_paths <- list(
  "/labs/mpsnyder/smwhite4/RMD/HepG2/HepG2_common/hepg2.commonfactors.qval.102722/",
  "/labs/mpsnyder/smwhite4/RMD/K562_mydata/K562_commonFactors_only/k562.commonfactors.qval.102722/"
)

## File names within each topics_path directory
## Dictionary files: tab-delimited, no header, col1 = factor names
dict_files <- c(
  "0_BS_clusters.hepg2.commonfactors.qval.102722.Dictioinary.txt",
  "0_BS_clusters.k562.commonfactors.qval.102722.Dictioinary.txt"
)

## Topics data files: space-delimited, no header, rows=modules, cols=factors
topics_files <- c("00500-topics.dat", "00900-topics.dat")

## Word-assignment files: space-delimited with header; columns d, w, z (0-based)
word_assign_files <- c("00500-word-assignments.dat", "00900-word-assignments.dat")

## Full region annotation files: tab-delimited, no header.
## Columns: Region (format "chr:start-end"), Length, #Sites, TFs, TFIDs,
##          Signals, Pos, Motifs, #Motif
region_files <- c(
  "0_BS_clusters.hepg2.commonfactors.qval.102722.d150.min3.full.txt",
  "0_BS_clusters.k562.commonfactors.qval.102722.d150.min3.full.txt"
)

## Output directory for results
result_path <- "/labs/mpsnyder/smwhite4/RMD/Compare_Datasets_CommonFactors/k562.vs.hepg2.entire_topic_model/Final.List.CommonFactorsModel/"

## Minimum number of regions a module must have to be retained
cutoff <- 500

## Factors to exclude from the heatmap (but kept in z-score tables)
factors_to_exclude <- c("ZNF143")

## Colors for each condition in plots
condition_colors <- c("#DE2B7C", "#2BD5DE")
names(condition_colors) <- cell_line_vec

## Heatmap clustering parameters
col_dist_method <- "euclidean"   # distance for clustering factors (columns)
col_clus_method <- "ward.D"      # agglomeration for factor dendrogram
row_dist_method <- "pearson"     # distance for clustering modules (rows)
row_clus_method <- "average"     # agglomeration for module dendrogram

# ==============================================================================
# 3. LOAD DATA
# ==============================================================================
## Load topic model outputs for each condition into lists
## Each element: dictionary, topics matrix, and word assignments
TF_dicts      <- list()
topics_data   <- list()
word_assigns  <- list()

for (i in seq_along(cell_line_vec)) {
  ## Read factor dictionary (maps column indices to factor names)
  TF_dicts[[i]] <- read.table(
    paste0(topics_paths[[i]], dict_files[i]),
    sep = "\t", stringsAsFactors = FALSE, header = FALSE
  )

  ## Read topics matrix (modules x factors) and assign factor names as columns
  td <- read.table(
    paste0(topics_paths[[i]], topics_files[i]),
    sep = " ", stringsAsFactors = FALSE
  )
  ## Remove any columns that are entirely NA (artifact of trailing delimiters)
  td <- td[, apply(td, 2, function(x) !any(is.na(x)))]
  colnames(td) <- TF_dicts[[i]][, 1]
  topics_data[[i]] <- td

  ## Read word-assignment file and convert from 0-based to 1-based indexing
  wa <- read.table(
    paste0(topics_paths[[i]], word_assign_files[i]),
    sep = " ", header = TRUE
  )
  wa$d <- wa$d + 1  # region indices: 0-based -> 1-based
  wa$w <- wa$w + 1  # word/factor indices: 0-based -> 1-based
  wa$z <- wa$z + 1  # topic/module indices: 0-based -> 1-based
  word_assigns[[i]] <- wa
}

names(TF_dicts)     <- cell_line_vec
names(topics_data)  <- cell_line_vec
names(word_assigns) <- cell_line_vec

# ==============================================================================
# 4. FILTER LOW-REGION-COUNT MODULES
# ==============================================================================
## For each condition, count the number of unique regions assigned to each module.
## Modules with fewer regions than `cutoff` are removed from downstream analysis.

region_counts <- list()
for (i in seq_along(cell_line_vec)) {
  ## Count unique regions per module (deduplicate by document and topic columns)
  wa_dedup <- word_assigns[[i]][!duplicated(word_assigns[[i]][, c(1, 3)]), ]
  rc <- as.data.frame(table(wa_dedup$z))
  rc$Var1  <- as.numeric(as.character(rc$Var1))
  rc$group <- cell_line_vec[i]
  region_counts[[i]] <- rc
}

## Prepare combined data frame for plotting
## Append suffix to condition 2 module IDs so they are distinguishable
region_counts[[2]]$Var1 <- paste0(region_counts[[2]]$Var1, condition2_suffix)
rpt_combined <- rbind(region_counts[[1]], region_counts[[2]])
rpt_combined <- rpt_combined[order(rpt_combined$Freq), ]
rpt_combined$Var1 <- factor(rpt_combined$Var1, levels = rpt_combined$Var1)

## Bar plot: log10 region count per module, with cutoff line
regions_cutoff_plot <- ggplot(rpt_combined, aes(x = Var1, y = log10(Freq), fill = group)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = log10(cutoff), linetype = "dashed", color = "black") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  theme(legend.title = element_blank()) +
  ylab("Region count (log10)") +
  xlab("Modules") +
  scale_fill_manual(values = condition_colors)
print(regions_cutoff_plot)
## Optionally save:
# ggsave(plot = regions_cutoff_plot,
#        paste0(result_path, cutoff, "cutoff_regions.per.module.pdf"),
#        width = 20, height = 8)

## Remove modules below the region-count cutoff
## (strip the suffix back off condition 2 for filtering)
region_counts_clean <- region_counts
region_counts_clean[[2]]$Var1 <- gsub(paste0(condition2_suffix, "$"), "",
                                      region_counts_clean[[2]]$Var1)

for (i in seq_along(cell_line_vec)) {
  low_modules <- region_counts_clean[[i]]$Var1[region_counts_clean[[i]]$Freq < cutoff]
  topics_data[[i]]  <- topics_data[[i]][!rownames(topics_data[[i]]) %in% low_modules, ]
  word_assigns[[i]] <- word_assigns[[i]][word_assigns[[i]]$z %in% rownames(topics_data[[i]]), ]
}

## Remove factors that have zero total weight across ALL conditions
## (only remove if the factor is zero-sum in BOTH conditions, not just one)
zero_factors_per_condition <- lapply(topics_data, function(td) {
  colnames(td)[apply(td, 2, function(x) sum(x) == 0)]
})
consistent_zero_factors <- Reduce(intersect, zero_factors_per_condition)

if (length(consistent_zero_factors) > 0) {
  for (i in seq_along(cell_line_vec)) {
    topics_data[[i]] <- topics_data[[i]][, !colnames(topics_data[[i]]) %in% consistent_zero_factors]
  }
}

## Tag each condition's topics data with a group label
for (i in seq_along(cell_line_vec)) {
  topics_data[[i]]$group <- cell_line_vec[i]
}

# ==============================================================================
# 5. COMPUTE BIDIRECTIONAL Z-SCORES WITH RECIPROCAL MASKING
# ==============================================================================
## Strategy:
##   1. Factor z-score (column-wise): For each factor, compute z-score across all
##      modules. Values below 0 are set to 0 (we only care about above-average
##      contributions).
##   2. Module z-score (row-wise): For each module, compute z-score across all
##      factors. Values below 0 are set to 0.
##   3. Reciprocal masking (module -> factor): If a factor's module z-score is 0
##      (i.e., the factor is not a notable contributor to that module), override
##      the corresponding factor z-score to 0 as well.
##   4. Reciprocal masking (factor -> module): If a factor's column z-score is 0
##      (i.e., the module is not notably driven by that factor overall), override
##      the corresponding module z-score to 0 as well.
##   This two-way filtering ensures that a factor-module pair is retained only if
##   the relationship is notable from BOTH perspectives.

module_zscore_output_list <- list()
factor_zscore_output_list <- list()

for (i in seq_along(cell_line_vec)) {
  ## Extract the numeric matrix (drop the 'group' column)
  mat_oi <- as.matrix(topics_data[[i]][, !colnames(topics_data[[i]]) %in% "group"])

  ## --- Step 1: Factor z-score (column-wise) ---
  ## Z = (value - column_mean) / column_sd; clamp negatives to 0
  col_zscore <- t((t(mat_oi) - colMeans(mat_oi)) / colSds(mat_oi))
  col_zscore[col_zscore < 0]   <- 0
  col_zscore[is.na(col_zscore)] <- 0
  keep <- rownames(col_zscore)

  ## --- Step 2: Module z-score (row-wise) ---
  ## Z = (value - row_mean) / row_sd; clamp negatives to 0
  row_zscore   <- t((mat_oi - rowMeans(mat_oi)) / rowSds(mat_oi))
  row_zscore[row_zscore < 0] <- 0
  row_zscore_t <- t(row_zscore)
  row_zscore_t <- row_zscore_t[rownames(row_zscore_t) %in% keep, ]

  ## --- Step 3: Mask factor z-scores using module z-scores ---
  ## If module z-score == 0 for a factor-module pair, set factor z-score to 0
  for (k in seq_len(ncol(row_zscore_t))) {
    col_zscore[, k] <- ifelse(row_zscore_t[, k] == 0, 0, col_zscore[, k])
  }
  ## Remove modules where ALL factor z-scores are now 0
  col_zscore <- col_zscore[rowSums(col_zscore) != 0, ]

  ## --- Step 4: Mask module z-scores using factor z-scores ---
  ## If factor z-score == 0 for a factor-module pair, set module z-score to 0
  row_z_adjusted <- row_zscore_t[rownames(row_zscore_t) %in% rownames(col_zscore), ]
  for (k in seq_len(ncol(col_zscore))) {
    row_z_adjusted[, k] <- ifelse(col_zscore[, k] == 0, 0, row_z_adjusted[, k])
  }
  ## Remove modules where ALL module z-scores are now 0
  row_z_adjusted <- row_z_adjusted[rowSums(row_z_adjusted) != 0, ]

  module_zscore_output_list[[i]] <- row_z_adjusted
  factor_zscore_output_list[[i]] <- col_zscore
}

names(module_zscore_output_list) <- cell_line_vec
names(factor_zscore_output_list) <- cell_line_vec

## Write z-score tables to files
for (i in seq_along(module_zscore_output_list)) {
  write.table(
    module_zscore_output_list[[i]],
    paste0(result_path, names(module_zscore_output_list)[i], "_module_zscore_output_list.txt"),
    sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE
  )
}
for (i in seq_along(factor_zscore_output_list)) {
  write.table(
    factor_zscore_output_list[[i]],
    paste0(result_path, names(factor_zscore_output_list)[i], "_factor_zscore_output_list.txt"),
    sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE
  )
}

# ==============================================================================
# 6. COMBINE FACTOR Z-SCORES AND GENERATE HEATMAP
# ==============================================================================

## Combine factor z-score matrices from both conditions into one data frame.
## Condition 2 module row names get a suffix to distinguish them.
factor_combined_df <- as.data.frame(factor_zscore_output_list[[1]])
factor_combined_df$group <- cell_line1

temp_df <- as.data.frame(factor_zscore_output_list[[2]])
rownames(temp_df) <- paste0(rownames(temp_df), condition2_suffix)
temp_df$group <- cell_line2

factor_combined_df <- rbind(factor_combined_df, temp_df)

## Remove factors that are all-zero across the combined matrix.
## NOTE: The original code's indexing also dropped the 'group' column as a side
## effect, but this was a latent bug that never triggered because earlier filtering
## (consistent zero-factor removal in Section 5) already eliminated such columns.
## This version explicitly preserves 'group' for correctness.
numeric_cols <- colnames(factor_combined_df)[colnames(factor_combined_df) != "group"]
all_zero_factors <- numeric_cols[colSums(factor_combined_df[, numeric_cols]) == 0]
if (length(all_zero_factors) > 0) {
  factor_combined_df <- factor_combined_df[, !colnames(factor_combined_df) %in% all_zero_factors]
}

## Create a version excluding user-specified factors for the heatmap
factor_combined_df_plot <- factor_combined_df[,
  !colnames(factor_combined_df) %in% factors_to_exclude]

## ---- Heatmap: Factor z-scores across all modules from both conditions ----
## Column dendrogram: cluster factors by Euclidean distance (ward.D)
## Row dendrogram: cluster modules by Pearson distance (average linkage)
plot_mat <- as.matrix(factor_combined_df_plot[,
  !colnames(factor_combined_df_plot) %in% "group"])

col_dend <- as.dendrogram(hclust(
  amap::Dist(t(plot_mat), method = col_dist_method),
  method = col_clus_method
))

row_dend <- as.dendrogram(hclust(
  amap::Dist(as.matrix(factor_combined_df[,
    !colnames(factor_combined_df) %in% "group"]),
    method = row_dist_method),
  method = row_clus_method
))

## Row annotation: color bars indicating which condition each module belongs to
row_ha <- rowAnnotation(
  bar = factor_combined_df$group,
  col = list(bar = condition_colors)
)

## Draw the heatmap
Heatmap(
  plot_mat,
  cluster_columns = col_dend,
  cluster_rows    = row_dend,
  col             = plasma(20),
  name            = "Factor z-score",
  right_annotation = row_ha
)

## Draw the row dendrogram separately
plot(row_dend)

## Extract the module ordering from the dendrogram (for downstream use)
rowInd           <- order.dendrogram(row_dend)
comb_data_ordered <- rownames(factor_combined_df[rowInd, ])
## Optionally save:
# write.table(comb_data_ordered,
#             paste0(result_path, "combinedheatmap.order.txt"),
#             sep = "\t", row.names = FALSE, col.names = FALSE)

# ==============================================================================
# 7. LOAD AND REFORMAT REGION ANNOTATIONS
# ==============================================================================
## Load the full region annotation files for each condition. These contain genomic
## coordinates in "chr:start-end" format along with metadata (bound TFs, signals,
## motifs, etc.). The region strings are parsed into separate chr/start/end columns
## and converted to GRanges objects for potential downstream overlap analyses.

options(scipen = 100, digits = 4)  # prevent scientific notation in coordinates

region_col_names <- c("Region", "Length", "#Sites", "TFs", "TFIDs",
                      "Signals", "Pos", "Motifs", "#Motif")

full_annotation_list <- list()

for (i in seq_along(cell_line_vec)) {
  ## Read region annotation file
  full_df <- read.table(
    paste0(topics_paths[[i]], region_files[i]),
    sep = "\t", header = FALSE
  )
  colnames(full_df) <- region_col_names

  ## Parse "chr:start-end" region strings into separate columns
  region_split <- str_split_fixed(full_df$Region, ":", 2)
  coord_split  <- str_split_fixed(region_split[, 2], "-", 2)
  full_df$chr   <- paste0("chr", region_split[, 1])
  full_df$start <- as.numeric(coord_split[, 1])
  full_df$end   <- as.numeric(coord_split[, 2])

  ## Assign row-based document IDs (used to link back to word assignments)
  full_df$d <- rownames(full_df)

  ## Convert to GRanges object (useful for overlap analyses)
  full_GR <- unique(makeGRangesFromDataFrame(
    full_df[, c("chr", "start", "end", "d")],
    keep.extra.columns = TRUE, ignore.strand = TRUE,
    seqinfo = NULL, seqnames.field = "chr",
    start.field = "start", end.field = "end",
    starts.in.df.are.0based = FALSE
  ))

  full_annotation_list[[i]] <- full_df
}
names(full_annotation_list) <- cell_line_vec

# ==============================================================================
# 8. FACTORS-PER-REGION DENSITY PLOT
# ==============================================================================
## For each region, count the number of unique TFs bound. This produces a density
## plot comparing the distribution of TF co-binding across conditions.

factors_per_region_list <- list()

for (i in seq_along(cell_line_vec)) {
  tmp <- full_annotation_list[[i]]
  tmp$group <- cell_line_vec[i]

  ## Count unique comma-separated TF names per region
  tmp$unique.factors.per.region <- sapply(
    tmp$TFs, function(x) length(unique(unlist(str_split(x, ","))))
  )

  factors_per_region_list[[i]] <- tmp[, c("group", "#Sites", "unique.factors.per.region")]
}

factors_per_region_df <- do.call(rbind, factors_per_region_list)
colnames(factors_per_region_df) <- c("group", "factors.per.region", "unique.factors.per.region")

## Density plot of log2(unique factors per region) by condition
fpr_plot <- ggplot(factors_per_region_df,
                   aes(x = log2(unique.factors.per.region), fill = group)) +
  geom_density(alpha = 0.4) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 16), legend.position = "right") +
  xlab("Factors per Region (log2)") +
  scale_fill_manual(values = condition_colors)
print(fpr_plot)
## Optionally save:
# ggsave(fpr_plot, file = paste0(result_path, "factors_per_region.density.pdf"),
#        width = 5, height = 4)

## Report mean unique factors per region and Wilcoxon test
for (cl in cell_line_vec) {
  cat(cl, "mean unique factors per region:",
      mean(factors_per_region_df$unique.factors.per.region[
        factors_per_region_df$group == cl]), "\n")
}
wilcox.test(unique.factors.per.region ~ group, data = factors_per_region_df)

# ==============================================================================
# 9. BUILD MASTER REGION-MODULE ASSIGNMENT TABLE
# ==============================================================================
## For each condition, reshape the word-assignment data into a binary
## region-by-module matrix (1 = region assigned to module, 0 = not), then
## merge with region annotations (coordinates and TFs). This produces a master
## table written to disk for downstream analysis.

for (i in seq_along(cell_line_vec)) {
  ## Reshape word assignments: rows = regions (d), columns = modules (z)
  wa_wide <- reshape2::dcast(word_assigns[[i]][, c("d", "z")], d ~ z)

  ## Convert counts to binary (1 = assigned, 0 = not)
  wa_binary <- wa_wide[, 2:ncol(wa_wide)]
  wa_binary[wa_binary > 0] <- 1
  wa_binary$d <- wa_wide$d

  ## Merge with region annotations (chr, start, end, TFs)
  wa_annotated <- plyr::join(
    wa_binary,
    full_annotation_list[[i]][, c("chr", "start", "end", "d", "TFs")],
    by = "d", type = "left"
  )

  ## Write master table
  write.table(
    wa_annotated,
    paste0(result_path, cell_line_vec[i], ".full.region.assignments.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
}
