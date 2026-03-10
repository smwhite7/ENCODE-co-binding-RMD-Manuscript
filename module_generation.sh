#!/bin/bash

###############################################################################
# Module Generation: Region Clustering and Topic Modeling
###############################################################################
#
# PURPOSE:
#   This script performs two steps to identify co-binding modules from
#   chromatin-associated protein (CAP) binding data:
#
#   Step 1 (GEM/RMD): Clusters overlapping binding sites across CAPs into
#     genomic regions, producing a region-by-factor matrix.
#
#   Step 2 (HDP): Runs Hierarchical Dirichlet Process topic modeling
#     (Guo and Gifford, 2017) on the region-by-factor matrix to discover
#     co-binding modules (topics).
#
# INPUT:
#   - Genome chromosome sizes file: tab-delimited, columns = chrom, size
#   - TF peak file list: a text file listing paths to peak files (one per line),
#     in BED format. Used by GEM/RMD to identify co-bound regions.
#   - The HDP input file is produced by Step 1 (GEM/RMD output).
#
# OUTPUT (from Step 1 - GEM/RMD):
#   - Region-by-factor matrix and associated files in OUT_DIR, including:
#     *d${DISTANCE}.min${MIN_SITE}.HDP.txt  (input for HDP)
#     *d${DISTANCE}.min${MIN_SITE}.full.txt  (full region annotations)
#     *Dictioinary.txt  (factor dictionary)
#
# OUTPUT (from Step 2 - HDP):
#   - Topic model results in HDP_OUT_DIR, including:
#     ${HDP_MAX_ITER}-topics.dat  (module x factor weight matrix)
#     ${HDP_MAX_ITER}-word-assignments.dat  (region-factor-module assignments)
#
# DEPENDENCIES:
#   - Java (for GEM)
#   - GEM jar file (https://groups.csail.mit.edu/cgs/gem/)
#   - HDP binary (Guo and Gifford, 2017;
#     https://github.com/gyuanfan/HDP)
#
# USAGE:
#   # Edit the USER CONFIGURATION section below, then:
#   bash module_generation.sh
#
#   # Or with SLURM:
#   sbatch module_generation.sh
#
###############################################################################

# Uncomment for SLURM submission:
# #SBATCH --job-name=module_gen
# #SBATCH --output=module_gen_%j.out
# #SBATCH --error=module_gen_%j.err
# #SBATCH --time=24:00:00
# #SBATCH --mem=20G
# #SBATCH --cpus-per-task=4

set -euo pipefail

# =============================================================================
# USER CONFIGURATION
# =============================================================================

## Paths to tools
GEM_JAR="/path/to/gem.jar"
HDP_BIN="/path/to/hdp"

## Genome chromosome sizes (tab-delimited: chrom \t size)
CHROM_SIZES="/path/to/hg38.chrom.sizes"

## Input: text file listing peak file paths (one per line), in BED format
TF_PEAK_FILE="/path/to/peak_file_list.txt"

## GEM/RMD parameters
DISTANCE=150         # max distance (bp) between sites to merge into a region
MIN_SITE=3           # min number of binding sites per region
PEAK_FORMAT="bed"    # input peak file format (bed, narrowPeak, etc.)
OUT_PREFIX="output"  # output file prefix for GEM/RMD results

## HDP parameters
HDP_ETA=0.1          # Dirichlet hyperparameter
HDP_INIT_TOPICS=60   # initial number of topics
HDP_MAX_ITER=1000    # maximum training iterations
HDP_RANDOM_SEED=0    # random seed for reproducibility

## HDP input: path to the HDP-formatted file produced by GEM/RMD (Step 1).
## After Step 1 completes, this file will be located at:
##   <OUT_PREFIX>/<GEM output prefix>.d${DISTANCE}.min${MIN_SITE}.HDP.txt
## Set this path before running Step 2. Example:
HDP_INPUT=""

## HDP output directory (where topic model results are written)
HDP_OUT_DIR=""

## Java memory allocation for GEM
JAVA_MEM="15G"

# =============================================================================
# STEP 1: Region clustering with GEM/RMD
# =============================================================================
# Clusters overlapping CAP binding sites into genomic regions and produces
# a region-by-factor matrix. The key output is the HDP-formatted text file
# used as input for topic modeling in Step 2.

echo "=== Step 1: GEM/RMD region clustering ==="
echo "  Peak file list: ${TF_PEAK_FILE}"
echo "  Distance: ${DISTANCE} bp"
echo "  Min sites: ${MIN_SITE}"
echo "  Output prefix: ${OUT_PREFIX}"

java -Xmx${JAVA_MEM} -jar "${GEM_JAR}" RMD \
    --g "${CHROM_SIZES}" \
    --format "${PEAK_FORMAT}" \
    --tf_peak_file "${TF_PEAK_FILE}" \
    --distance "${DISTANCE}" \
    --min_site "${MIN_SITE}" \
    --out "${OUT_PREFIX}"

echo "  Step 1 complete. Check output directory for HDP input file."
echo ""

# =============================================================================
# STEP 2: Topic modeling with HDP
# =============================================================================
# Runs Hierarchical Dirichlet Process (HDP) topic modeling on the
# region-by-factor matrix to discover co-binding modules.
#
# Reference: Guo and Gifford (2017)
#   "Modular combinatorial binding among human trans-acting factors reveals
#    direct and indirect factor binding"
#   https://github.com/gyuanfan/HDP
#
# NOTE: Set HDP_INPUT and HDP_OUT_DIR after Step 1 produces the input file.

if [ -z "${HDP_INPUT}" ] || [ -z "${HDP_OUT_DIR}" ]; then
    echo "=== Step 2: SKIPPED ==="
    echo "  Set HDP_INPUT and HDP_OUT_DIR after Step 1 completes, then re-run."
    echo "  HDP_INPUT should point to the *.HDP.txt file from Step 1."
    exit 0
fi

echo "=== Step 2: HDP topic modeling ==="
echo "  Input: ${HDP_INPUT}"
echo "  Output dir: ${HDP_OUT_DIR}"
echo "  Init topics: ${HDP_INIT_TOPICS}"
echo "  Max iterations: ${HDP_MAX_ITER}"
echo "  Eta: ${HDP_ETA}"
echo "  Random seed: ${HDP_RANDOM_SEED}"

"${HDP_BIN}" \
    --algorithm train \
    --data "${HDP_INPUT}" \
    --eta "${HDP_ETA}" \
    --directory "${HDP_OUT_DIR}" \
    --random_seed "${HDP_RANDOM_SEED}" \
    --init_topics "${HDP_INIT_TOPICS}" \
    --max_iter "${HDP_MAX_ITER}"

echo "  Step 2 complete."
echo "  Topics file: ${HDP_OUT_DIR}/$(printf '%05d' ${HDP_MAX_ITER})-topics.dat"
echo "  Word assignments: ${HDP_OUT_DIR}/$(printf '%05d' ${HDP_MAX_ITER})-word-assignments.dat"
