################################################################################
## Similar Modules: Cross-Condition Module Matching and Pathway Enrichment
################################################################################
##
## PURPOSE:
##   This script identifies "similar" modules between two conditions by cutting
##   the module dendrogram at a specified height and finding clusters that contain
##   modules from BOTH conditions. It then:
##     1. Produces a dot plot of factor z-scores for similar module pairs
##     2. Runs pathway enrichment (GO:BP and Hallmark) on genes mapped to each
##        similar module, and visualizes results as a heatmap
##
## PREREQUISITES:
##   This script requires objects from two prior scripts:
##
##   From topic_model_zscore_analysis.R:
##     - factor_combined_df       (Section 6: combined factor z-scores, both conditions)
##     - result_path              (Section 2: output directory)
##     - cell_line_vec            (Section 2: condition names)
##     - condition2_suffix        (Section 2: suffix for condition 2 module IDs, e.g. "_k")
##     - condition_colors         (Section 2: named color vector)
##
##   From gene_mapping_all_modules.R:
##     - module_genes             (Section 3: named list of gene mappings per module)
##     OR the script will load the saved RDS files from result_path.
##
## USER CONFIGURATION:
##   Edit the parameters below to adjust:
##     - dend_cut_height: dendrogram cut height for defining similar modules
##     - top_n_genes: number of top-expressed genes to use for enrichment
##     - top_n_pathways: max pathways to retain per module
##     - enrichment_pvalue_cutoff: p-value threshold for significant pathways
##     - expression_column: named vector mapping condition names to expression
##       column names in the gene mapping data frames
##
## OUTPUT:
##   - similar.modules.df.txt: table of similar module assignments
##   - Dot plot of factor z-scores for similar modules
##   - Pathway enrichment heatmaps (GO:BP and Hallmark) as PDFs
##   - Pathway enrichment tables (significant terms only) as text files
##
################################################################################

# ==============================================================================
# 1. LOAD REQUIRED PACKAGES
# ==============================================================================

library(amap)             # Dist() with Pearson distance
library(data.table)       # %like% operator
library(ggplot2)          # dot plots
library(viridis)          # viridis color scales
library(reshape2)         # melt(), dcast()
library(ComplexHeatmap)   # Heatmap(), HeatmapAnnotation()
library(circlize)         # colorRamp2()
library(msigdbr)          # MSigDB gene set collections
library(clusterProfiler)  # enricher()
library(dplyr)            # select_if(), left_join(), %>%
library(grid)             # gpar()

# ==============================================================================
# 2. USER CONFIGURATION
# ==============================================================================

## Dendrogram cut height for defining similar module clusters.
## Modules from different conditions that fall into the same cluster at this
## height are considered "similar".
dend_cut_height <- 0.3

## Pathway enrichment parameters
top_n_genes              <- 500    # top expressed genes per module for enrichment
top_n_pathways           <- 50     # max pathways to keep per module
enrichment_pvalue_cutoff <- 0.01   # p-value cutoff for significant pathways
heatmap_sig_threshold    <- 0.01   # -log10 threshold below which values are zeroed

## Map each condition name to the expression column in the gene mapping data.
## The gene mapping data frames (from gene_mapping_all_modules.R) should contain
## a column with expression values for each condition, named as specified here.
expression_column <- c("HepG2" = "HepG2", "K562" = "K562")

## Output subdirectory for similar module results
similar_path <- paste0(result_path, "similar.modules/")

## These should already be in your environment from prior scripts:
##   factor_combined_df, result_path, cell_line_vec, condition2_suffix,
##   condition_colors

## Negation of %like% operator (from data.table)
`%notlike%` <- Negate(`%like%`)

# ==============================================================================
# 3. IDENTIFY SIMILAR MODULES ACROSS CONDITIONS
# ==============================================================================
## Cluster all modules (from both conditions) using Pearson distance on factor
## z-scores, then cut the dendrogram at dend_cut_height. Modules from different
## conditions that land in the same cluster are "similar".

## Build dendrogram from the full combined factor z-score matrix
zscore_mat <- as.matrix(factor_combined_df[, !colnames(factor_combined_df) %in% "group"])
row_dend <- as.dendrogram(hclust(
  amap::Dist(zscore_mat, method = "pearson"),
  method = "average"
))

## Cut dendrogram into clusters at specified height
cutree_clusters <- cutree(row_dend, h = dend_cut_height)
cutree_df <- data.frame(
  clusters = cutree_clusters,
  modules  = names(cutree_clusters),
  stringsAsFactors = FALSE
)

## Identify clusters containing modules from BOTH conditions.
## Condition 2 modules are identified by condition2_suffix in their names.
clusters_cond2 <- cutree_df$clusters[grepl(paste0(condition2_suffix, "$"), cutree_df$modules)]
clusters_cond1 <- cutree_df$clusters[!grepl(paste0(condition2_suffix, "$"), cutree_df$modules)]
shared_clusters <- intersect(clusters_cond2, clusters_cond1)

similar_modules_df <- cutree_df[cutree_df$clusters %in% shared_clusters, ]
similar_modules_df$cell.line <- ifelse(
  grepl(paste0(condition2_suffix, "$"), similar_modules_df$modules),
  cell_line_vec[2], cell_line_vec[1]
)

## Save similar modules table
dir.create(similar_path, showWarnings = FALSE, recursive = TRUE)
write.table(similar_modules_df, paste0(similar_path, "similar.modules.df.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ==============================================================================
# 4. DOT PLOT OF FACTOR Z-SCORES FOR SIMILAR MODULES
# ==============================================================================
## Subset the combined factor z-score matrix to only similar modules, remove
## all-zero factors, and produce a dot plot ordered by dendrogram.

## Subset to similar modules only
factor_similar <- factor_combined_df[rownames(factor_combined_df) %in% similar_modules_df$modules, ]

## Remove factors that are all-zero across similar modules (exclude 'group' column)
numeric_cols <- colnames(factor_similar)[colnames(factor_similar) != "group"]
nonzero_factors <- numeric_cols[colSums(factor_similar[, numeric_cols]) > 0]
factor_similar <- factor_similar[, c(nonzero_factors, "group")]

## Re-assign group labels based on suffix
factor_similar$group <- ifelse(
  grepl(paste0(condition2_suffix, "$"), rownames(factor_similar)),
  cell_line_vec[2], cell_line_vec[1]
)

## Compute dendrograms for ordering: columns by Euclidean/ward.D, rows by Pearson/average
sim_mat <- as.matrix(factor_similar[, !colnames(factor_similar) %in% "group"])
col_dend_sim <- as.dendrogram(hclust(
  amap::Dist(t(sim_mat), method = "euclidean"), method = "ward.D"
))
row_dend_sim <- as.dendrogram(hclust(
  amap::Dist(sim_mat, method = "pearson"), method = "average"
))

## Reorder data by dendrograms
df_plot <- sim_mat[order.dendrogram(row_dend_sim), order.dendrogram(col_dend_sim)]
df_plot <- as.data.frame(df_plot)
df_plot$topic <- rownames(df_plot)
df_plot$group <- ifelse(
  grepl(paste0(condition2_suffix, "$"), df_plot$topic),
  cell_line_vec[2], cell_line_vec[1]
)

## Melt to long format for ggplot; zero values become NA (not plotted)
df_long <- reshape2::melt(df_plot, id.vars = c("topic", "group"))
df_long$topic <- factor(df_long$topic, levels = unique(df_long$topic))
df_long$value[df_long$value == 0] <- NA

## Dot plot: size = factor z-score, color = condition
dot_plot <- ggplot(df_long, aes(x = topic, y = variable)) +
  geom_point(aes(size = value, color = group)) +
  theme_bw(base_size = 14) +
  coord_flip() +
  scale_fill_viridis_c(option = "plasma") +
  ylab(NULL) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 14),
        panel.grid.major.x = element_blank()) +
  scale_size_continuous(range = c(0, 4))
print(dot_plot)
## Optionally save:
# ggsave(plot = dot_plot,
#        filename = paste0(similar_path, "similarmodules.dotplot.pdf"),
#        width = 20, height = 10, useDingbats = FALSE)

# ==============================================================================
# 5. PATHWAY ENRICHMENT FOR SIMILAR MODULES
# ==============================================================================
## For each similar module, run gene set enrichment using the top N expressed
## genes (ranked by condition-specific expression). Two gene set databases are
## used: GO Biological Process (C5:GO:BP) and Hallmark (H).

## Load gene mapping results (from gene_mapping_all_modules.R)
## If module_genes is already in the environment, this will overwrite it with
## the saved RDS versions.
module_genes_loaded <- list()
for (cl_name in cell_line_vec) {
  rds_file <- paste0(result_path, cl_name, ".modulemappedgenes.within1500.list.rds")
  module_genes_loaded[[cl_name]] <- readRDS(rds_file)
}

## Strip suffix from similar_modules_df module names for matching RDS keys
## (RDS files store module IDs without the condition suffix)
similar_modules_clean <- similar_modules_df
similar_modules_clean$modules <- gsub(
  paste0(condition2_suffix, "$"), "", similar_modules_clean$modules
)

## Load MSigDB gene set databases
C5_db <- as.data.frame(
  msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>%
    dplyr::select(gs_name, entrez_gene, gene_symbol)
)
H_db <- as.data.frame(
  msigdbr(species = "Homo sapiens", category = "H") %>%
    dplyr::select(gs_name, entrez_gene, gene_symbol)
)
gene_db_list <- list(C5_GOBP = C5_db, Hallmark = H_db)

## Run enrichment for each condition and gene set database
## Results stored as: pe_results[[condition]][[db_name]][[module_id]] = enrichment df
pe_results <- list()

for (p in seq_along(cell_line_vec)) {
  cl_name <- cell_line_vec[p]
  expr_col <- expression_column[cl_name]

  ## Get module names for this condition that are in the similar set
  sim_module_ids <- similar_modules_clean$modules[
    similar_modules_clean$cell.line == cl_name
  ]
  gene_list <- module_genes_loaded[[cl_name]][
    names(module_genes_loaded[[cl_name]]) %in% sim_module_ids
  ]

  pe_results[[cl_name]] <- list()

  for (db_name in names(gene_db_list)) {
    db <- gene_db_list[[db_name]]
    db_results <- list()

    for (i in seq_along(gene_list)) {
      mod_id <- names(gene_list)[i]
      tmp <- gene_list[[i]]

      ## Rank genes by expression (descending) and take top N
      tmp <- tmp[order(tmp[[expr_col]], decreasing = TRUE), ]
      genes_for_enrichment <- unique(tmp$symbol[seq_len(min(top_n_genes, nrow(tmp)))])

      ## Run enrichment
      enrich_result <- enricher(
        genes_for_enrichment,
        TERM2GENE = db[, c("gs_name", "gene_symbol")],
        pAdjustMethod = "fdr",
        maxGSSize = 500
      )

      db_results[[i]] <- enrich_result@result[order(enrich_result@result$pvalue), ]
      names(db_results)[i] <- mod_id
      message(paste0("Done: ", cl_name, " ", mod_id, " (", db_name, ")"))
    }

    pe_results[[cl_name]][[db_name]] <- db_results
  }
}

# ==============================================================================
# 6. PATHWAY ENRICHMENT HEATMAPS
# ==============================================================================
## For each gene set database, combine enrichment results across all similar
## modules, filter to significant pathways, and plot as a heatmap ordered by
## the original module dendrogram.

## Database labels for output file naming
db_file_labels <- c(C5_GOBP = "C5_GOBP", Hallmark = "Hallmark")

for (db_name in names(gene_db_list)) {

  ## ---- Collect enrichment results into per-condition data frames ----
  ## For each condition: combine all modules into one data frame, tracking
  ## the top pathways (up to top_n_pathways per module with p <= cutoff)
  combined_per_condition <- list()
  top_pathways_per_condition <- list()

  for (cl_name in cell_line_vec) {
    db_results <- pe_results[[cl_name]][[db_name]]
    all_dfs <- list()
    top_paths <- c()

    for (i in seq_along(db_results)) {
      tmp_df <- db_results[[i]]
      tmp_df$z <- names(db_results)[i]
      tmp_df <- tmp_df[order(tmp_df$qvalue), ]

      ## Collect top pathways: first module gets top_n_pathways unconditionally,
      ## subsequent modules contribute only significant pathways
      if (i == 1) {
        top_paths <- c(top_paths, tmp_df$Description[seq_len(
          min(top_n_pathways, nrow(tmp_df)))])
      } else {
        sig <- tmp_df[tmp_df$pvalue <= enrichment_pvalue_cutoff, ]
        n_keep <- min(top_n_pathways, nrow(sig))
        if (n_keep > 0) {
          top_paths <- c(top_paths, sig$Description[seq_len(n_keep)])
        }
      }
      all_dfs[[i]] <- tmp_df
    }

    combined_df <- do.call(rbind, all_dfs)
    combined_df <- combined_df[, c("z", "qvalue", "Description")]
    combined_df$cell.line <- cl_name

    ## Append condition suffix to condition 2 module IDs (to match factor_combined_df)
    if (cl_name == cell_line_vec[2]) {
      combined_df$z <- paste0(combined_df$z, condition2_suffix)
    }

    combined_per_condition[[cl_name]] <- combined_df
    top_pathways_per_condition[[cl_name]] <- top_paths
  }

  ## ---- Merge conditions and reshape to wide format ----
  all_top_pathways <- unique(unlist(top_pathways_per_condition))
  combined_pathway <- do.call(rbind, combined_per_condition)

  pathway_wide <- reshape2::dcast(combined_pathway, z ~ Description, value.var = "qvalue")
  rownames(pathway_wide) <- pathway_wide$z
  pathway_wide <- pathway_wide[, !colnames(pathway_wide) %in% "z"]

  ## Filter to top pathways and those with at least one significant hit
  pathway_wide <- pathway_wide[, colnames(pathway_wide) %in% all_top_pathways, drop = FALSE]
  pathway_wide <- pathway_wide %>% select_if(~ any(. <= enrichment_pvalue_cutoff))

  ## Convert to -log10(qvalue); NA becomes 0
  pathway_wide <- -log10(pathway_wide)
  pathway_wide[is.na(pathway_wide)] <- 0

  ## ---- Order rows by the original module dendrogram ----
  rowInd <- order.dendrogram(row_dend)
  dend_order <- rownames(factor_combined_df[rowInd, ])
  module_order <- dend_order[dend_order %in% rownames(pathway_wide)]

  pathway_wide$z <- rownames(pathway_wide)
  pathway_ordered <- left_join(
    data.frame(z = module_order, stringsAsFactors = FALSE),
    pathway_wide, by = "z"
  )
  pathway_ordered$cl <- ifelse(
    grepl(paste0(condition2_suffix, "$"), pathway_ordered$z),
    cell_line_vec[2], cell_line_vec[1]
  )

  ## ---- Prepare heatmap data ----
  heatmap_mat <- pathway_ordered[, !colnames(pathway_ordered) %in% c("z", "cl")]

  ## Export significant entries (non-zero) as a melted table
  export_df <- cbind(heatmap_mat, pathway_ordered[, c("z", "cl")])
  export_melt <- reshape2::melt(export_df, id.vars = c("z", "cl"))
  export_melt <- export_melt[export_melt$value != 0, ]
  colnames(export_melt) <- c("Module", "Cell Line", "GO Term", "-log10(P Value)")
  ## Remove HP_ terms if present (human phenotype ontology, not GO)
  export_melt <- export_melt[!grepl("^HP_", export_melt$`GO Term`), ]

  ## Zero out non-significant values for cleaner heatmap
  heatmap_mat[heatmap_mat < -log10(heatmap_sig_threshold)] <- 0

  ## Column dendrogram for pathway clustering
  col_dend_pe <- as.dendrogram(hclust(
    amap::Dist(as.matrix(t(heatmap_mat)), method = "euclidean"),
    method = "ward.D2"
  ))

  ## Row annotation: condition color bar
  row_ha <- HeatmapAnnotation(
    bar = pathway_ordered$cl,
    col = list(bar = condition_colors)
  )
  col_fun <- colorRamp2(c(0, 4, 8), c("white", "#487cec", "#1cd2ae"))

  ## ---- Plot and save ----
  file_label <- db_file_labels[db_name]

  pdf(paste0(similar_path, file_label, "_pathwayenrichment.top", top_n_pathways,
             "pathways.", top_n_genes, "genes.pdf"),
      width = 20, height = 16)
  print(Heatmap(
    as.matrix(t(heatmap_mat)),
    cluster_columns = FALSE,
    cluster_rows = col_dend_pe,
    col = col_fun,
    name = "-log10(pvalue)",
    top_annotation = row_ha,
    row_names_gp = gpar(fontsize = 10)
  ))
  dev.off()

  write.table(
    export_melt,
    paste0(similar_path, file_label, "_pathwayenrichment.top", top_n_pathways,
           "pathways.", top_n_genes, "genes.SIGonly.txt"),
    sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE
  )
}
