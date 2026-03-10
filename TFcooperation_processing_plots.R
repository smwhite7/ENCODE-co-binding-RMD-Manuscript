################################################################################
## TF Cooperation: Prediction Model Processing, Motif Filtering, and Plots
################################################################################
##
## PURPOSE:
##   This script processes TF pair cooperation prediction results, filters
##   pairs by motif similarity to remove trivially similar TF pairs, annotates
##   with protein-protein interaction (PPI) data, and generates publication
##   figures including volcano plots, dependency scatter plots, and interaction
##   heatmaps.
##
## WORKFLOW:
##   1. Load prediction model results and binding correlation data
##   2. Merge predictions with correlations, apply QC filters
##   3. Filter TF pairs by motif similarity (JASPAR clusters + k-mer/sliding
##      window on consensus sequences) and annotate with PPI scores
##   4. Generate volcano plots, dependency scatter, significance heatmap,
##      and bidirectional/unidirectional interaction counts
##
## INPUT FILES (all paths configurable in Section 2):
##   - Model QC list: tab-delimited, columns include cell.line and TF
##   - Additional model QC: tab-delimited, columns include target, tissue_name,
##     motif_qc (pass/fail)
##   - Prediction results: tab-delimited, columns include cell.line, TF1, TF2,
##     log2_fold_change, qvalue_paired_wilcox_test, qvalues_paired_t_test
##   - Correlation results (one per condition): tab-delimited, columns include
##     TF1, TF2, mod, cor, n.intersect
##   - STRING PPI: protein.info and protein.physical.links files
##   - Vierstra motif data: motifs file and archetypes file
##   - JASPAR motif data: alignment table and central motifs IDs file
##
## OUTPUT:
##   - Filtered prediction tables (all pairs and significant-only)
##   - Volcano plots (colored by significance and by motif similarity)
##   - Dependency scatter plot (bidirectional TF pair effects)
##   - Interaction heatmap with PPI overlay
##   - Top-15 interaction heatmap per condition
##   - Bidirectional/unidirectional pair counts
##
################################################################################

# ==============================================================================
# 1. LOAD REQUIRED PACKAGES
# ==============================================================================

library(plyr)             # join()
library(dplyr)            # data manipulation, %>%, mutate, filter, etc.
library(tidyr)            # pivot_wider()
library(reshape2)         # melt(), dcast()
library(ggplot2)          # plotting
library(ggrepel)          # geom_text_repel() (available if needed)
library(ComplexHeatmap)   # Heatmap()
library(circlize)         # colorRamp2()
library(viridis)          # viridis color palette
library(grid)             # gpar(), grid.rect(), grid.points()
library(data.table)       # %like% operator
library(stringr)          # string operations

# ==============================================================================
# 2. USER CONFIGURATION
# ==============================================================================

## Base paths
result_path   <- "/labs/mpsnyder/smwhite4/RMD/Compare_Datasets_CommonFactors/k562.vs.hepg2.entire_topic_model/Final.List.CommonFactorsModel/"
interact_path <- paste0(result_path, "MBWS.interactors/")

## Condition names
cell_line_vec <- c("HepG2", "K562")

## Condition colors
condition_colors <- c("HepG2" = "#DE2B7C", "K562" = "#2BD5DE")

## Model QC files (in result_path)
model_qc_file         <- "PredictionModels/ModelList_VivekApproved.txt"
model_qc_addl_file    <- "PredictionModels/shannon_additional_models_with_metadata.txt"

## Prediction result files (in result_path)
prediction_file       <- "tf1_with_tf2_motif_scrambled_median.tsv"
prediction_new_file   <- "PredictionModels/CoboundRegions_2023Method_predictionRESULT_revision.txt"

## Correlation result files (in interact_path)
## One per condition, same order as cell_line_vec
correlation_files <- c(
  "hepg2.interaction.pearson.042723.txt",
  "k562.interaction.pearson.042723.txt"
)

## STRING PPI files
ppi_info_file  <- "/labs/mpsnyder/smwhite4/Cell_Line_Data/STRING/9606.protein.info.v11.5.txt"
ppi_links_file <- "/labs/mpsnyder/smwhite4/Cell_Line_Data/STRING/9606.protein.physical.links.v11.5.txt.gz"

## Motif data files
vierstra_motifs_file     <- "/labs/mpsnyder/smwhite4/Cell_Line_Data/Viestra.Motifs/Viestra.motifs.txt"
vierstra_archetypes_file <- "/labs/mpsnyder/smwhite4/Cell_Line_Data/Viestra.Motifs/Viestra.archetypes.txt"
jaspar_clusters_file     <- "/labs/mpsnyder/smwhite4/Cell_Line_Data/JASPAR.Motifs/alignment_table.tab"
jaspar_headmotif_file    <- "/labs/mpsnyder/smwhite4/Cell_Line_Data/JASPAR.Motifs/JASPAR_2022_matrix_clustering_vertebrates_CORE_central_motifs_IDs.tab"

## Significance thresholds for TF pair predictions
log2fc_threshold  <- log2(1 / 1.2)   # log2 fold-change cutoff (symmetric)
qvalue_threshold  <- 0.001            # q-value cutoff for significance
pvalue_floor      <- 1e-300           # replace p/q-values of 0 with this

## Motif similarity filtering thresholds
kmer_min_length       <- 6     # min shared k-mer length to flag
sliding_sim_threshold <- 0.75  # min sliding window similarity to flag
sliding_min_overlap   <- 0.80  # min overlap fraction for sliding window

## TFs to exclude from analysis (condition-specific)
## Format: list of vectors, one per condition (same order as cell_line_vec)
tfs_to_exclude <- list(
  c(),           # HepG2: none
  c("ZNF143")   # K562: remove ZNF143
)

## TF pair labels to highlight in dependency scatter plot
highlight_pairs <- c("ID_BCL6_FOXA1", "ID_FOXA1_NR2F6", "ID_ATF2_JUND")

## Number of top interactions to show per condition in panel heatmap
n_top_interactions <- 15

# ==============================================================================
# 3. LOAD DATA
# ==============================================================================

## ---- 3a. STRING Protein-Protein Interaction data ----
metadata_ppi <- read.table(ppi_info_file, sep = "\t", quote = "",
                            row.names = NULL, stringsAsFactors = FALSE)
colnames(metadata_ppi) <- metadata_ppi[1, ]
metadata_ppi <- metadata_ppi[-1, ]

ppi <- read.table(ppi_links_file, sep = " ", quote = "",
                   row.names = NULL, stringsAsFactors = FALSE)
colnames(ppi) <- ppi[1, ]
ppi <- ppi[-1, ]

## ---- 3b. Model QC lists ----
## Primary QC list: approved models per condition
model_qc <- read.table(paste0(result_path, model_qc_file),
                         sep = "\t", header = TRUE, stringsAsFactors = FALSE)
colnames(model_qc)[1:2] <- c("cell.line", "TF")

## Additional QC: models that failed motif QC (Nov 2024 update)
model_qc_addl <- read.csv(paste0(result_path, model_qc_addl_file),
                            sep = "\t", header = TRUE, stringsAsFactors = FALSE)
models_to_remove <- model_qc_addl[model_qc_addl$motif_qc == "fail", ]

## ---- 3c. Binding correlation data ----
## Load per-condition correlation results and combine.
## Note: correlations are computed in one direction only (TF1->TF2). We create
## a reversed copy (TF1<->TF2 swapped) so that joins with predictions (which
## test both directions) work correctly.
cor_dfs <- list()
for (i in seq_along(cell_line_vec)) {
  df <- read.table(paste0(interact_path, correlation_files[i]),
                    sep = "\t", stringsAsFactors = FALSE, header = TRUE)
  df$cell.line <- cell_line_vec[i]
  df <- df[!duplicated(df), ]
  df <- df[!is.na(df$cor), ]
  cor_dfs[[i]] <- df
}
original_cor <- do.call(rbind, cor_dfs)

## Create reversed copy and combine
original_cor_rev <- original_cor
colnames(original_cor_rev) <- c("TF2", "TF1", "mod", "cor", "n.intersect", "cell.line")
original_cor <- rbind(original_cor, original_cor_rev)

## ---- 3d. Prediction results ----
## Load original and revision predictions, combine
predict_df <- read.table(paste0(result_path, prediction_file),
                          sep = "\t", stringsAsFactors = FALSE, header = TRUE)
colnames(predict_df)[1:3] <- c("cell.line", "TF1", "TF2")

predict_new <- read.table(paste0(result_path, prediction_new_file),
                            sep = "\t", stringsAsFactors = FALSE, header = TRUE)
colnames(predict_new)[1:3] <- c("cell.line", "TF1", "TF2")

predict_combined <- rbind(predict_df, predict_new)
predict_combined <- predict_combined[predict_combined$cell.line != "", ]

# ==============================================================================
# 4. MERGE AND FILTER PREDICTIONS
# ==============================================================================
## Merge correlation data with prediction data, apply QC filters, and label
## significant pairs.

## Right-join: keep all predictions, add correlation where available
data_merged <- plyr::join(
  original_cor[, !colnames(original_cor) %in% "mod"],
  predict_combined,
  by = c("TF1", "TF2", "cell.line"), type = "right"
)

## Deduplicate by (TF1, TF2, cell.line), keeping smallest log2FC
data_merged <- data_merged[order(data_merged$log2_fold_change, decreasing = FALSE), ]
data_merged <- data_merged[!duplicated(data_merged[, c("TF1", "TF2", "cell.line")]), ]

## Label significant pairs (log2FC beyond threshold AND q-value < cutoff)
data_merged$group <- ifelse(
  data_merged$log2_fold_change < log2fc_threshold &
    data_merged$qvalue_paired_wilcox_test < qvalue_threshold,
  "sig", "unsig"
)
data_merged$group <- ifelse(
  data_merged$log2_fold_change > -log2fc_threshold &
    data_merged$qvalue_paired_wilcox_test < qvalue_threshold,
  "sig", data_merged$group
)

## Floor zero p/q-values
data_merged$pvalue_paired_t_test <- ifelse(
  data_merged$qvalue_paired_wilcox_test == 0 |
    data_merged$qvalue_paired_wilcox_test < pvalue_floor,
  pvalue_floor, data_merged$qvalue_paired_wilcox_test
)

## ---- Apply QC filters ----
## Keep only TF1 models that passed QC for each condition
qc_filtered <- list()
for (i in seq_along(cell_line_vec)) {
  cl <- cell_line_vec[i]
  cl_data <- data_merged[data_merged$cell.line == cl, ]
  approved_tfs <- unique(model_qc$TF[model_qc$cell.line == cl])
  qc_filtered[[i]] <- cl_data[cl_data$TF1 %in% approved_tfs, ]
}
data_qc <- do.call(rbind, qc_filtered)

## Remove models that failed motif QC (Nov 2024 update)
data_qc <- data_qc[!(data_qc$TF1 %in% models_to_remove$target &
                        data_qc$cell.line %in% models_to_remove$tissue_name), ]

## Remove condition-specific excluded TFs
for (i in seq_along(cell_line_vec)) {
  if (length(tfs_to_exclude[[i]]) > 0) {
    for (tf in tfs_to_exclude[[i]]) {
      data_qc <- data_qc[!(data_qc$TF1 == tf & data_qc$cell.line == cell_line_vec[i]), ]
      data_qc <- data_qc[!(data_qc$TF2 == tf & data_qc$cell.line == cell_line_vec[i]), ]
    }
  }
}

# ==============================================================================
# 5. MOTIF SIMILARITY FILTERING
# ==============================================================================
## Remove TF pairs whose motifs are too similar, using two complementary methods:
##   A) JASPAR cluster: flag pairs where TF1 and TF2 share a JASPAR cluster
##   B) Consensus sequence: flag pairs where motif sequences share a k-mer
##      of length >= kmer_min_length OR have sliding window similarity >= threshold
##
## TF1 is the predicted TF (its model is used); TF2 is the motif-scrambled TF.

## ---- 5a. Load motif databases ----

## Vierstra motif and archetype data
motif_lookup <- read.table(vierstra_motifs_file, sep = "\t", header = TRUE)
motif_lookup$Motif <- gsub("\\_.*", "", motif_lookup$Motif)
motif_arch <- read.table(vierstra_archetypes_file, sep = "\t", header = TRUE)
motif_master <- plyr::join(motif_arch, motif_lookup, by = "Cluster_ID")

## JASPAR cluster data
jaspar_clusters <- read.table(jaspar_clusters_file, sep = "\t",
                               header = TRUE, stringsAsFactors = FALSE)
## Reformat JASPAR IDs: "xxx_MA1234.5_yyy" -> "MA1234.5"
jaspar_clusters$id <- gsub(".*_MA", "", jaspar_clusters$id)
jaspar_clusters$id <- paste0("MA", jaspar_clusters$id)
tmp <- matrix(unlist(strsplit(jaspar_clusters$id, split = "_")), ncol = 2, byrow = TRUE)
jaspar_clusters$id <- paste(tmp[, 1], tmp[, 2], sep = ".")
jaspar_headmotif <- read.table(jaspar_headmotif_file, sep = "\t",
                                stringsAsFactors = FALSE)

## ---- 5b. Create unique pair IDs and flag same-JASPAR-cluster pairs ----
create_id <- function(tf1, tf2) {
  paste0("ID_", paste(sort(c(tf1, tf2)), collapse = "_"))
}
data_qc$ID <- mapply(create_id, data_qc$TF1, data_qc$TF2)
df_assess <- data_qc

## Check each pair for shared JASPAR cluster membership
idx_same_jaspar <- c()
for (i in seq_len(nrow(data_qc))) {
  motif1 <- unique(jaspar_clusters$cluster[toupper(jaspar_clusters$name) == data_qc$TF1[i]])
  motif2 <- unique(jaspar_clusters$cluster[toupper(jaspar_clusters$name) == data_qc$TF2[i]])
  if (length(motif1) > 0 && length(motif2) > 0 && any(motif1 %in% motif2)) {
    idx_same_jaspar <- c(idx_same_jaspar, data_qc$ID[i])
  }
}
df_assess$samejaspar <- ifelse(df_assess$ID %in% idx_same_jaspar, "Yes", "No")

## ---- 5c. Annotate DNA-binding domain (DBD) from Vierstra ----
for (i in seq_len(nrow(df_assess))) {
  for (tf_col in c("TF1", "TF2")) {
    tf_name <- df_assess[[tf_col]][i]
    motif_names <- unique(as.character(motif_master$Name[motif_master$Motif == tf_name]))
    dbd_names   <- unique(as.character(motif_master$DBD[motif_master$Motif == tf_name]))

    motif_str <- if (length(motif_names) > 1) paste(motif_names, collapse = ", ")
                 else if (length(motif_names) == 1) motif_names
                 else NA_character_
    dbd_str <- if (length(dbd_names) > 1) paste(dbd_names, collapse = ", ")
               else if (length(dbd_names) == 1) dbd_names
               else NA_character_

    df_assess[[paste0(tf_col, ".motif")]][i] <- motif_str
    df_assess[[paste0(tf_col, ".dbd")]][i]   <- dbd_str
  }
}

df_intermediate <- df_assess
df_intermediate$sameDBD <- ifelse(df_intermediate$TF1.dbd == df_intermediate$TF2.dbd,
                                   "Yes", "No")

## ---- 5d. Consensus sequence similarity (k-mer + sliding window) ----
## Reverse complement helper
revcomp <- function(seq) {
  bases <- strsplit(toupper(seq), "")[[1]]
  comp <- c("A" = "T", "T" = "A", "G" = "C", "C" = "G")
  paste0(rev(comp[bases]), collapse = "")
}

## Method 1: Shared k-mer detection
get_kmers <- function(seq, k) {
  seq <- toupper(seq)
  n <- nchar(seq)
  if (n < k) return(character(0))
  sapply(1:(n - k + 1), function(i) substr(seq, i, i + k - 1))
}

longest_shared_kmer <- function(s1, s2, min_k = kmer_min_length) {
  s1 <- toupper(s1); s2 <- toupper(s2); s2rc <- revcomp(s2)
  max_k <- min(nchar(s1), nchar(s2))
  for (kk in max_k:min_k) {
    kmers1 <- get_kmers(s1, kk)
    kmers2 <- unique(c(get_kmers(s2, kk), get_kmers(s2rc, kk)))
    if (length(intersect(kmers1, kmers2)) > 0) {
      return(list(k = kk, kmer = intersect(kmers1, kmers2)[1]))
    }
  }
  return(list(k = 0, kmer = NA_character_))
}

## Method 2: Sliding window similarity
sliding_sim <- function(s1, s2, min_overlap_frac = sliding_min_overlap) {
  s1_chars <- strsplit(toupper(s1), "")[[1]]
  s2_chars <- strsplit(toupper(s2), "")[[1]]
  n1 <- length(s1_chars); n2 <- length(s2_chars)
  if (n1 == 0 || n2 == 0) return(0)

  shorter <- min(n1, n2)
  min_overlap <- max(6L, as.integer(shorter * min_overlap_frac))
  min_consec  <- max(4L, as.integer(shorter * 0.5))
  best <- 0

  for (offset in (-(n2 - 1)):(n1 - 1)) {
    s1_start <- max(1L, offset + 1L)
    s1_end   <- min(n1, offset + n2)
    if (s1_start > s1_end) next
    overlap <- s1_end - s1_start + 1L
    if (overlap < min_overlap) next

    s2_start <- s1_start - offset
    matches <- 0L; max_run <- 0L; current_run <- 0L
    for (k in seq_len(overlap)) {
      if (s1_chars[s1_start + k - 1L] == s2_chars[s2_start + k - 1L]) {
        matches <- matches + 1L; current_run <- current_run + 1L
        if (current_run > max_run) max_run <- current_run
      } else { current_run <- 0L }
    }
    if (max_run < min_consec) next
    score <- matches / overlap
    if (score > best) best <- score
  }
  return(best)
}

best_sliding_sim <- function(s1, s2) {
  max(sliding_sim(s1, s2), sliding_sim(s1, revcomp(s2)))
}

## Build motif consensus lookup (JASPAR priority)
motif_lookup_priority <- motif_lookup %>%
  mutate(Consensus = as.character(Consensus), Motif_lower = tolower(as.character(Motif))) %>%
  group_by(Motif_lower) %>%
  arrange(ifelse(Database == "Jaspar2018", 0, 1)) %>%
  mutate(has_jaspar = any(Database == "Jaspar2018")) %>%
  dplyr::filter(Database == "Jaspar2018" | !has_jaspar) %>%
  ungroup()

motif_by_tf <- motif_lookup_priority %>%
  distinct(Motif_lower, Consensus) %>%
  group_by(Motif_lower) %>%
  summarise(consensus_seqs = list(unique(Consensus)), .groups = "drop")
motif_map <- setNames(motif_by_tf$consensus_seqs, motif_by_tf$Motif_lower)

## Combined scoring function for each TF pair
get_pair_info <- function(tf1, tf2) {
  seqs1 <- motif_map[[tolower(tf1)]]; seqs2 <- motif_map[[tolower(tf2)]]
  if (is.null(seqs1) || is.null(seqs2)) {
    return(list(max_sim = NA_real_, best_motif1 = NA_character_,
                best_motif2 = NA_character_, shared_kmer_len = NA_integer_,
                shared_kmer = NA_character_, flag = FALSE))
  }
  max_sim <- 0; best_s1 <- ""; best_s2 <- ""
  max_kmer_len <- 0; best_kmer <- NA_character_

  for (s1 in seqs1) {
    for (s2 in seqs2) {
      sim <- best_sliding_sim(s1, s2)
      if (sim > max_sim) { max_sim <- sim; best_s1 <- s1; best_s2 <- s2 }
      kmer_result <- longest_shared_kmer(s1, s2)
      if (kmer_result$k > max_kmer_len) {
        max_kmer_len <- kmer_result$k; best_kmer <- kmer_result$kmer
      }
    }
  }
  flag <- (max_sim >= sliding_sim_threshold) | (max_kmer_len >= kmer_min_length)
  return(list(max_sim = round(max_sim, 3), best_motif1 = best_s1,
              best_motif2 = best_s2, shared_kmer_len = max_kmer_len,
              shared_kmer = best_kmer, flag = flag))
}

## Apply to all pairs
cat("Computing motif similarities...\n")
results <- lapply(seq_len(nrow(df_intermediate)), function(i) {
  if (i %% 500 == 0) cat("  Processing row", i, "of", nrow(df_intermediate), "\n")
  get_pair_info(df_intermediate$TF1[i], df_intermediate$TF2[i])
})

df_intermediate$max_motif_similarity <- sapply(results, function(x) x$max_sim)
df_intermediate$best_motif_TF1       <- sapply(results, function(x) x$best_motif1)
df_intermediate$best_motif_TF2       <- sapply(results, function(x) x$best_motif2)
df_intermediate$shared_kmer_len      <- sapply(results, function(x) x$shared_kmer_len)
df_intermediate$shared_kmer          <- sapply(results, function(x) x$shared_kmer)
df_intermediate$motif_flag           <- sapply(results, function(x) x$flag)

cat("\nFlagged by method:\n")
cat("  Shared k-mer (>=", kmer_min_length, "):", sum(df_intermediate$shared_kmer_len >= kmer_min_length, na.rm = TRUE), "\n")
cat("  Sliding sim (>=", sliding_sim_threshold, "):", sum(df_intermediate$max_motif_similarity >= sliding_sim_threshold, na.rm = TRUE), "\n")
cat("  Either (combined):", sum(df_intermediate$motif_flag, na.rm = TRUE), "\n")
cat("  Total pairs:", nrow(df_intermediate), "\n")

## ---- 5e. Annotate with PPI scores ----
id_map <- metadata_ppi %>%
  dplyr::select(preferred_name, string_protein_id) %>%
  distinct()

df_intermediate <- df_intermediate %>%
  dplyr::select(-any_of(c("PPI", "protein1", "protein2"))) %>%
  left_join(id_map, by = c("TF1" = "preferred_name")) %>%
  rename(protein1 = string_protein_id) %>%
  left_join(id_map, by = c("TF2" = "preferred_name")) %>%
  rename(protein2 = string_protein_id) %>%
  left_join(ppi, by = c("protein1", "protein2")) %>%
  rename(PPI_fwd = combined_score) %>%
  left_join(ppi, by = c("protein1" = "protein2", "protein2" = "protein1")) %>%
  rename(PPI_rev = combined_score) %>%
  mutate(PPI = coalesce(PPI_fwd, PPI_rev)) %>%
  dplyr::select(-protein1, -protein2, -PPI_fwd, -PPI_rev)

df_intermediate$PPI[is.na(df_intermediate$PPI)] <- 0

## ---- 5f. Apply motif similarity filter ----
df_final <- df_intermediate %>% dplyr::filter(motif_flag == FALSE | is.na(motif_flag))
df_final$sig_cl <- paste(df_final$group, df_final$cell.line, sep = "_")

cat("\nAfter motif similarity filtering:\n")
cat("  Total unique pairs:", length(unique(df_final$ID)), "\n")
cat("  Significant pairs:", length(unique(df_final$ID[df_final$group == "sig"])), "\n")
tmp_sig <- df_final[df_final$group == "sig" & !duplicated(df_final$ID), ]
cat("  Significant with no known PPI:", sum(tmp_sig$PPI == 0), "\n")

# ==============================================================================
# 6. WRITE OUTPUT TABLES
# ==============================================================================

write.table(df_intermediate,
            paste0(result_path, "PredictionModels/TFpair.modelpredictions.ALL.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(df_final,
            paste0(result_path, "PredictionModels/TFpair.modelpredictions.motifsimilarityfiltered.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ==============================================================================
# 7. VOLCANO PLOTS
# ==============================================================================

## Volcano: colored by significance and condition
volcano_sig <- ggplot(df_final,
    aes(x = log2_fold_change, y = -log10(qvalue_paired_wilcox_test), color = sig_cl)) +
  geom_point(alpha = 0.6, shape = 16) +
  theme_classic() +
  scale_color_manual(values = c(
    paste0("sig_", cell_line_vec[1])   = condition_colors[1],
    paste0("sig_", cell_line_vec[2])   = condition_colors[2],
    paste0("unsig_", cell_line_vec[1]) = "black",
    paste0("unsig_", cell_line_vec[2]) = "black"
  ))
print(volcano_sig)

## Volcano: colored by motif similarity
volcano_motif <- ggplot(df_final,
    aes(x = log2_fold_change, y = -log10(qvalue_paired_wilcox_test),
        color = max_motif_similarity)) +
  geom_point(alpha = 0.6, shape = 16) +
  theme_classic() +
  scale_color_gradient2(low = "#008080", mid = "grey", high = "orange",
                         midpoint = 0.5, name = "Motif\nSimilarity") +
  xlim(-3.4, 0.5)
print(volcano_motif)

# ==============================================================================
# 8. DEPENDENCY SCATTER PLOT
# ==============================================================================
## For bidirectional TF pairs, compare the effect when TF1's motif is scrambled
## vs when TF2's motif is scrambled.

dep_df <- df_intermediate %>%
  mutate(
    ID_TF1 = sub("ID_(.*)_.*", "\\1", ID),
    ID_TF2 = sub("ID_.*_(.*)", "\\1", ID),
    dep_col = ifelse(TF2 == ID_TF1, "depTF1", "depTF2")
  ) %>%
  dplyr::select(cell.line, ID, dep_col, log2_fold_change, motif_flag) %>%
  group_by(cell.line, ID) %>%
  mutate(motif_flagged = any(motif_flag, na.rm = TRUE)) %>%
  ungroup() %>%
  dplyr::select(-motif_flag) %>%
  pivot_wider(id_cols = c(cell.line, ID, motif_flagged),
              names_from = dep_col, values_from = log2_fold_change)

dep_df$labeled <- dep_df$ID %in% highlight_pairs

scatter <- ggplot(dep_df, aes(x = depTF1, y = depTF2)) +
  geom_point(aes(color = cell.line, shape = motif_flagged), alpha = 0.6, size = 2) +
  geom_point(data = dep_df %>% dplyr::filter(labeled),
             color = "red", size = 2, alpha = 0.8) +
  geom_point(data = dep_df %>% dplyr::filter(motif_flagged),
             shape = 1, size = 2, color = "black", stroke = 0.5) +
  theme_classic() +
  scale_color_manual(values = condition_colors) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 16), guide = "none") +
  geom_hline(yintercept = log2fc_threshold, linetype = "dashed", size = 1) +
  geom_vline(xintercept = log2fc_threshold, linetype = "dashed", size = 1) +
  geom_text(aes(label = ifelse(ID %in% highlight_pairs, as.character(ID), "")),
            hjust = 0.5, vjust = -0.5, size = 3, angle = 25)
print(scatter)

# ==============================================================================
# 9. SIGNIFICANCE HEATMAP WITH PPI OVERLAY
# ==============================================================================
## Categorize significant TF pairs by cross-condition status:
##   1 = significant in both conditions
##   2 = significant in condition 1, tested in condition 2
##   3 = significant in condition 1, not tested in condition 2
##   4 = significant in condition 2, tested in condition 1
##   5 = significant in condition 2, not tested in condition 1
##   6 = self-pair (TF1 == TF2)
## PPI interactions are overlaid as dots on the heatmap.

sig_df <- df_final[df_final$group == "sig", ]
sig_df$ID_dir <- paste0(sig_df$TF1, "_", sig_df$TF2)
df_intermediate$ID_dir <- paste0(df_intermediate$TF1, "_", df_intermediate$TF2)

## Get significant and tested pair sets per condition
sig_kept <- df_intermediate %>%
  dplyr::filter(group == "sig", motif_flag == FALSE) %>%
  dplyr::select(ID_dir, cell.line) %>% distinct()
tested <- df_intermediate %>%
  dplyr::select(ID_dir, cell.line) %>% distinct()

sig_cond1  <- sig_kept$ID_dir[sig_kept$cell.line == cell_line_vec[1]]
sig_cond2  <- sig_kept$ID_dir[sig_kept$cell.line == cell_line_vec[2]]
tested_cond1 <- tested$ID_dir[tested$cell.line == cell_line_vec[1]]
tested_cond2 <- tested$ID_dir[tested$cell.line == cell_line_vec[2]]

sig_df <- sig_df %>%
  mutate(category = case_when(
    TF1 == TF2 ~ 6,
    ID_dir %in% sig_cond1 & ID_dir %in% sig_cond2 ~ 1,
    ID_dir %in% sig_cond1 & ID_dir %in% tested_cond2 ~ 2,
    ID_dir %in% sig_cond1 & !ID_dir %in% tested_cond2 ~ 3,
    ID_dir %in% sig_cond2 & ID_dir %in% tested_cond1 ~ 4,
    ID_dir %in% sig_cond2 & !ID_dir %in% tested_cond1 ~ 5,
    TRUE ~ NA_real_
  ))

## Write significant pairs table
write.table(sig_df,
            paste0(result_path, "PredictionModels/TFpair.SIGmodelpredictions.motifsimilarityfiltered.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

## Build category matrix (TF1 x TF2)
sig_dcast <- as.data.frame(suppressWarnings(
  reshape2::dcast(sig_df, TF1 ~ TF2, value.var = "category", fun.aggregate = min)
))
rownames(sig_dcast) <- sig_dcast$TF1
sig_dcast <- sig_dcast[, !colnames(sig_dcast) %in% "TF1"]
## Set self-pairs to category 6
for (i in seq_len(ncol(sig_dcast))) {
  if (rownames(sig_dcast)[i] %in% colnames(sig_dcast)) {
    sig_dcast[rownames(sig_dcast) == colnames(sig_dcast)[i], i] <- 6
  }
}
sig_dcast[!is.finite(as.matrix(sig_dcast))] <- 0
sig_matrix <- as.matrix(sig_dcast)

## Build PPI indicator matrix for dot overlay
ppi_dcast <- as.data.frame(suppressWarnings(
  reshape2::dcast(sig_df, TF1 ~ TF2, value.var = "PPI", fun.aggregate = max)
))
ppi_dcast[is.na(ppi_dcast)] <- 0
ppi_dcast <- ppi_dcast[, !colnames(ppi_dcast) %in% "TF1"]
colnames(ppi_dcast) <- seq_len(ncol(ppi_dcast))
ppi_dcast <- apply(ppi_dcast, 2, as.numeric)
ppi_mat <- as.matrix(ppi_dcast)
rownames(ppi_mat) <- seq_len(nrow(ppi_mat))
ppi_dots <- as.data.frame(which(ppi_mat > 0, arr.ind = TRUE))
ppi_dots$paste <- paste(ppi_dots$row, ppi_dots$col, sep = "_")

## Plot heatmap
col_fun <- colorRamp2(c(0, 1, 2, 3, 4, 5, 6),
                        c("white", "#7e20f7", "#DE2B7C", "#750e3c",
                          "#2BD5DE", "#28989e", "black"))

print(Heatmap(sig_matrix, col = col_fun,
              row_dend_width = unit(4, "cm"),
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.rect(x, y, w, h, gp = gpar(fill = NA, col = NA))
                if (paste(i, j, sep = "_") %in% ppi_dots$paste) {
                  grid.points(x, y, pch = 16, size = unit(2, "mm"))
                }
              }))

# ==============================================================================
# 10. TOP INTERACTIONS PANEL HEATMAP
# ==============================================================================
## Show the top N most significant interactions per condition as a two-column
## heatmap (one column per condition).

top_per_condition <- list()
for (cl in cell_line_vec) {
  cl_sig <- sig_df[sig_df$cell.line == cl, ]
  cl_sig <- cl_sig[order(cl_sig$log2_fold_change, decreasing = FALSE), ]
  top_ids <- unique(cl_sig$ID_dir)[seq_len(min(n_top_interactions, length(unique(cl_sig$ID_dir))))]
  top_per_condition[[cl]] <- top_ids
}

all_top_ids <- unique(unlist(top_per_condition))
tmp_top <- df_intermediate[df_intermediate$ID_dir %in% all_top_ids, ]
tmp_top_melt <- reshape2::melt(tmp_top[, c("ID_dir", "cell.line", "log2_fold_change")],
                                id.vars = c("cell.line", "ID_dir"))
tmp_top_dcast <- reshape2::dcast(tmp_top_melt, ID_dir ~ cell.line,
                                  value.var = "value", fun.aggregate = min)
## Replace infinite values with 0 (pair not tested in that condition)
tmp_top_dcast <- rapply(tmp_top_dcast, function(x) {
  if (is.numeric(x)) x[is.infinite(x)] <- 0; return(x)
}, how = "replace")
rownames(tmp_top_dcast) <- tmp_top_dcast$ID_dir
tmp_top_dcast <- tmp_top_dcast[order(tmp_top_dcast[[cell_line_vec[1]]], decreasing = TRUE), ]

col_fun_top <- colorRamp2(c(-1.5, -0.75, 0), c("#1cd2ae", "#487cec", "white"))
tmp_plot <- tmp_top_dcast[, cell_line_vec]
tmp_plot[tmp_plot == 0] <- NA  # zero = not tested, show as grey
print(Heatmap(tmp_plot, cluster_rows = FALSE, col = col_fun_top, na_col = "grey"))

# ==============================================================================
# 11. BIDIRECTIONAL AND UNIDIRECTIONAL PAIR COUNTS
# ==============================================================================
## Count pairs where the interaction is significant in both directions (TF1->TF2
## and TF2->TF1) vs only one direction, per condition and shared.

get_bidir <- function(df, cl) {
  df %>%
    dplyr::filter(cell.line == cl) %>%
    group_by(ID) %>%
    dplyr::filter(n() > 1) %>%
    pull(ID) %>% unique()
}

get_unidir <- function(df_all, bidir_ids, cl) {
  df_all %>%
    dplyr::filter(cell.line == cl, group == "sig", !ID %in% bidir_ids) %>%
    pull(ID) %>% unique()
}

bidir_cond1 <- get_bidir(sig_df, cell_line_vec[1])
bidir_cond2 <- get_bidir(sig_df, cell_line_vec[2])
bidir_both  <- intersect(bidir_cond1, bidir_cond2)

unidir_cond1 <- get_unidir(df_final, bidir_cond1, cell_line_vec[1])
unidir_cond2 <- get_unidir(df_final, bidir_cond2, cell_line_vec[2])
unidir_both  <- intersect(unidir_cond1, unidir_cond2)

cat("\n=== Bidirectional ===\n")
cat(cell_line_vec[1], ":", length(bidir_cond1), "\n")
cat(cell_line_vec[2], ":", length(bidir_cond2), "\n")
cat("Shared:", length(bidir_both), "\n")

cat("\n=== Unidirectional ===\n")
cat(cell_line_vec[1], ":", length(unidir_cond1), "\n")
cat(cell_line_vec[2], ":", length(unidir_cond2), "\n")
cat("Shared:", length(unidir_both), "\n")
