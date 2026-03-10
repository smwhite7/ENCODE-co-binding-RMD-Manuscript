################################################################################
## Gene Mapping: Assign Genes to Topic Model Modules via TSS and PCHiC
################################################################################
##
## PURPOSE:
##   For each module in each condition, this script maps genomic regions to genes
##   using a two-pronged strategy:
##     A) TSS-proximal: regions within +/- tss_window of a gene's TSS are
##        assigned directly via Ensembl gene annotations.
##     B) Distal: regions farther than tss_window from any TSS are linked to
##        genes via promoter-capture HiC (PCHiC) interactions.
##   Results are filtered to expressed genes and saved as RDS files.
##
## PREREQUISITES:
##   This script requires objects produced by the topic model z-score analysis
##   script (topic_model_zscore_analysis.R). Specifically:
##     - factor_zscore_output_list  (from Section 5: z-score computation)
##     - word_assigns               (from Section 3: data loading, filtered in Section 4)
##     - full_annotation_list       (from Section 7: region annotation loading)
##     - cell_line_vec, result_path (from Section 2: user configuration)
##   Run that script first, or ensure these objects are in your R environment.
##
## ADDITIONAL EXTERNAL DATA REQUIRED:
##   The following must be loaded separately (not produced by either script):
##
##   1. pchic_list: named list (one element per condition) of GRanges objects
##      containing promoter-capture HiC interactions. Must include metadata
##      columns: bait_chr, bait_start, bait_end, avg_score.
##
##   2. pchic_list.baitonly: named list (one element per condition) of GRanges
##      objects containing only the bait regions from PCHiC data, with
##      avg_score metadata.
##
##   3. expression_celline: data frame with columns 'symbol' (gene symbol) and
##      'log2fc' (log2 fold-change or expression value). Used to filter gene
##      mappings to expressed genes only.
##
## USER CONFIGURATION:
##   Edit the parameters below to adjust:
##     - max_region_width: max bp width of regions to include
##     - tss_window: distance from TSS for promoter-proximal assignment
##     - pchic_maxgap: max gap for PCHiC overlap with distal regions
##     - pchic_bait_maxgap: max gap for PCHiC bait overlap with TSS regions
##
## OUTPUT:
##   - Per-condition RDS files: <condition>.modulemappedgenes.within<tss_window>.list.rds
##     Each is a named list (names = module IDs) of data frames with columns:
##     seqnames, start, end, symbol, d, avg_score, log2fc
##
################################################################################

# ==============================================================================
# 1. LOAD REQUIRED PACKAGES
# ==============================================================================

library(GenomicRanges)        # makeGRangesFromDataFrame()
library(EnsDb.Hsapiens.v86)   # human gene annotations (GRCh38/hg38)
library(ChIPpeakAnno)         # annotatePeakInBatch(), findOverlapsOfPeaks(), addGeneIDs()
library(org.Hs.eg.db)         # gene ID mapping (Ensembl -> symbol)
library(plyr)                 # join()

# ==============================================================================
# 2. USER CONFIGURATION
# ==============================================================================

## Gene mapping parameters
max_region_width  <- 2000   # max width (bp) of regions to include in gene mapping
tss_window        <- 1500   # distance from TSS to consider a region promoter-proximal
pchic_maxgap      <- 1000   # max gap (bp) for PCHiC overlap with non-TSS regions
pchic_bait_maxgap <- 2500   # max gap (bp) for PCHiC bait overlap with TSS regions

## These should already be in your environment from topic_model_zscore_analysis.R:
##   cell_line_vec, result_path, factor_zscore_output_list,
##   word_assigns, full_annotation_list
##
## These must be loaded separately:
##   pchic_list, pchic_list.baitonly, expression_celline

# ==============================================================================
# 3. MAP MODULES TO GENES VIA TSS PROXIMITY AND PROMOTER-CAPTURE HI-C
# ==============================================================================
## For each module in each condition:
##   1. Retrieve regions assigned to the module via word assignments
##   2. Filter to regions <= max_region_width bp
##   3. Annotate regions relative to Ensembl gene TSSs
##   4. Split into TSS-proximal and distal sets
##   5. Link distal regions to genes via PCHiC bait overlap
##   6. Combine, deduplicate, and filter to expressed genes

## Build gene annotation reference from Ensembl (hg38)
annoData <- toGRanges(EnsDb.Hsapiens.v86, feature = "gene")

## Initialize output: a list of lists, indexed by condition then module
module_genes <- list()

for (p in seq_along(cell_line_vec)) {
  cl_name <- cell_line_vec[p]
  fzs     <- factor_zscore_output_list[[cl_name]]
  wa_sub  <- word_assigns[[cl_name]]

  ## List to hold gene mappings for each module in this condition
  condition_module_genes <- list()

  for (j in seq_len(nrow(fzs))) {
    module_id <- rownames(fzs)[j]

    ## ---- Retrieve and filter regions for this module ----
    region_ids  <- unique(wa_sub$d[wa_sub$z %in% module_id])
    full_df_sub <- full_annotation_list[[cl_name]]
    full_df_sub <- full_df_sub[full_df_sub$d %in% region_ids, ]
    full_df_sub <- full_df_sub[(full_df_sub$end - full_df_sub$start) <= max_region_width, ]

    ## Convert to GRanges for annotation
    regions_GR <- unique(makeGRangesFromDataFrame(
      full_df_sub[, c("chr", "start", "end", "d")],
      keep.extra.columns = TRUE, ignore.strand = TRUE,
      seqinfo = NULL, seqnames.field = "chr",
      start.field = "start", end.field = "end",
      starts.in.df.are.0based = FALSE
    ))

    ## ------------------------------------------------------------------
    ## A) TSS-PROXIMAL GENE ASSIGNMENT
    ## ------------------------------------------------------------------
    ## Annotate all regions relative to nearest gene features, then subset
    ## to those within +/- tss_window of a TSS
    overlaps_anno <- annotatePeakInBatch(regions_GR, AnnotationData = annoData,
                                         select = "all")
    overlaps_anno <- overlaps_anno[!is.na(overlaps_anno$distancetoFeature), ]

    tss_hits <- overlaps_anno[between(overlaps_anno$distancetoFeature,
                                       -tss_window, tss_window), ]
    tss_hits <- addGeneIDs(annotatedPeak = tss_hits,
                           orgAnn = "org.Hs.eg.db",
                           feature_id_type = "ensembl_gene_id",
                           IDs2Add = "symbol")

    ## ------------------------------------------------------------------
    ## B) DISTAL GENE ASSIGNMENT VIA PROMOTER-CAPTURE HI-C
    ## ------------------------------------------------------------------
    ## Regions NOT near a TSS are linked to genes through PCHiC interactions.
    ## The PCHiC bait coordinates are annotated to the nearest gene.
    non_tss_hits <- overlaps_anno[!between(overlaps_anno$distancetoFeature,
                                            -tss_window, tss_window), ]

    ## Overlap non-TSS regions with PCHiC interaction data
    non_tss_pchic_ol <- findOverlapsOfPeaks(
      unique(non_tss_hits[, "d"]),
      pchic_list[[cl_name]],
      maxgap = pchic_maxgap
    )

    ## Extract PCHiC peaks that overlap non-TSS regions
    ol_peak_names <- non_tss_pchic_ol$peaklist[[
      paste0("unique.non_tss_hits....d...///pchic_list..cl_name..")
    ]]@elementMetadata$peakNames@unlistData

    pchic_peaks <- as.data.frame(
      non_tss_pchic_ol$all.peaks$pchic_list..cl_name..[
        non_tss_pchic_ol$all.peaks$pchic_list..cl_name..@ranges@NAMES %in% ol_peak_names, ]
    )

    ## Join with overlap results to get bait coordinates and region IDs
    pchic_peaks <- plyr::join(
      pchic_peaks,
      non_tss_pchic_ol$overlappingPeaks[[
        paste0("unique.non_tss_hits....d...///pchic_list..cl_name..")
      ]][, c("bait_chr", "bait_start", "bait_end", "avg_score", "d")],
      by = c("bait_chr", "bait_start", "bait_end", "avg_score"),
      type = "inner"
    )

    ## Convert PCHiC bait regions to GRanges and annotate to nearest gene
    pchic_bait_GR <- unique(makeGRangesFromDataFrame(
      pchic_peaks[, c("bait_chr", "bait_start", "bait_end", "avg_score", "d")],
      keep.extra.columns = TRUE, ignore.strand = TRUE,
      seqinfo = NULL, seqnames.field = "bait_chr",
      start.field = "bait_start", end.field = "bait_end",
      starts.in.df.are.0based = FALSE
    ))

    pchic_bait_anno <- annotatePeakInBatch(pchic_bait_GR,
                                            AnnotationData = annoData,
                                            select = "all")
    pchic_bait_anno <- pchic_bait_anno[
      between(pchic_bait_anno$shortestDistance, -tss_window, tss_window), ]
    pchic_bait_anno <- addGeneIDs(annotatedPeak = pchic_bait_anno,
                                   orgAnn = "org.Hs.eg.db",
                                   feature_id_type = "ensembl_gene_id",
                                   IDs2Add = "symbol")

    ## ------------------------------------------------------------------
    ## C) COMBINE TSS AND NON-TSS GENE MAPPINGS
    ## ------------------------------------------------------------------

    ## Format TSS hits
    tss_df <- as.data.frame(tss_hits)[, c("seqnames", "start", "end", "symbol", "d")]

    ## Check which TSS-proximal regions also overlap PCHiC baits (to add scores)
    tss_GR <- unique(makeGRangesFromDataFrame(
      tss_df, keep.extra.columns = TRUE, ignore.strand = TRUE,
      seqinfo = NULL, seqnames.field = "seqnames",
      start.field = "start", end.field = "end",
      starts.in.df.are.0based = FALSE
    ))

    tss_bait_ol <- findOverlapsOfPeaks(tss_GR, pchic_list.baitonly[[cl_name]],
                                        maxgap = pchic_bait_maxgap)
    tss_with_score <- as.data.frame(
      tss_bait_ol$overlappingPeaks[[
        paste0("tss_GR///pchic_list.baitonly..cl_name..")
      ]]
    )[, c("seqnames", "start", "end", "symbol", "d", "avg_score")]

    ## TSS regions without PCHiC overlap get NA for avg_score
    tss_df$avg_score <- NA
    ## Remove from each set the entries present in the other to avoid duplicates
    tss_df <- tss_df[!(tss_df$start %in% tss_with_score$start &
                        tss_df$end %in% tss_with_score$end), ]
    tss_with_score <- tss_with_score[!(tss_with_score$start %in% tss_df$start &
                                        tss_with_score$end %in% tss_df$end), ]

    ## Format non-TSS (PCHiC-linked) hits
    non_tss_df <- as.data.frame(pchic_bait_anno)[,
      c("seqnames", "start", "end", "symbol", "d", "avg_score")]

    ## Merge all gene mappings
    combined_genes <- rbind(tss_with_score, tss_df, non_tss_df)

    ## ------------------------------------------------------------------
    ## D) FILTER AND DEDUPLICATE
    ## ------------------------------------------------------------------
    ## Remove entries with no gene symbol
    combined_genes <- combined_genes[!is.na(combined_genes$symbol), ]
    ## Deduplicate by gene symbol (promoter-bound assignments take priority
    ## since they appear first in the rbind order)
    combined_genes <- combined_genes[!duplicated(combined_genes$symbol), ]
    ## Retain only genes present in the expression data
    combined_genes <- plyr::join(combined_genes, expression_celline,
                                  by = "symbol", type = "left")
    combined_genes <- combined_genes[!is.na(combined_genes$log2fc), ]

    condition_module_genes[[j]] <- combined_genes
    names(condition_module_genes)[j] <- module_id
  }

  module_genes[[cl_name]] <- condition_module_genes
}

# ==============================================================================
# 4. SAVE RESULTS
# ==============================================================================

for (cl_name in cell_line_vec) {
  saveRDS(
    module_genes[[cl_name]],
    file = paste0(result_path, cl_name, ".modulemappedgenes.within",
                  tss_window, ".list.rds")
  )
}
