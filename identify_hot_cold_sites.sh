#!/bin/bash

#SBATCH --job-name=hot_cold_sites
#SBATCH --output=hot_cold_sites_%j.out
#SBATCH --error=hot_cold_sites_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --mail-type=END,FAIL

###############################################################################
# HOT and Cold Site Identification Pipeline
#
# This script identifies HOT (Highly Occupied Target) and Cold genomic sites
# by comparing ChIP-seq/CUT&RUN peak data across two conditions.
#
# Steps:
#   1. Reads lookup tables (CAP_name <tab> bed_path) for each condition
#   2. Filters CAP peaks to q-value threshold
#   3. Removes experiments with too few peaks after filtering
#   4. Identifies CAPs with quality experiments in BOTH conditions
#   5. Restricts peaks to +/- window around peak center/summit
#   6. Merges peaks across experiments into regions
#   7. Defines HOT sites as regions with >= 1/3 of shared experiments
#   8. Classifies: HOT-both, HOT-cond1-only, HOT-cond2-only, non-HOT
#   9. Defines cold sites: HOT in one condition, <= threshold CAPs in the other
#
# Input: Lookup table format (tab-delimited, no header by default):
#   CAP_name    /full/path/to/peaks.bed
#
# Peak files should be in narrowPeak or BED format with a q-value column.
#
# Usage:
#   # Option A: edit USER CONFIGURATION below, then:
#   sbatch identify_hot_cold_sites.sh
#
#   # Option B: pass arguments (overrides config):
#   sbatch identify_hot_cold_sites.sh \
#       --cond1-name HepG2 \
#       --cond1-lookup /path/to/hepg2_lookup.txt \
#       --cond2-name K562 \
#       --cond2-lookup /path/to/k562_lookup.txt \
#       --outdir /path/to/output
###############################################################################

set -euo pipefail

# =============================================================================
# USER CONFIGURATION - EDIT THESE (or override with command-line arguments)
# =============================================================================

# Condition names (used for labels and output file naming)
COND1_NAME="HepG2"
COND2_NAME="K562"

# Lookup tables: tab-delimited, columns = CAP_name <tab> path_to_peak_file
COND1_LOOKUP="/path/to/condition1_lookup.txt"
COND2_LOOKUP="/path/to/condition2_lookup.txt"
HAS_HEADER=false

# Peak file format
# narrowPeak: q-value in col 9, summit offset in col 10
QVAL_COL=9
SUMMIT_COL=10   # Set to 0 if no summit column (will use midpoint)

# Thresholds
QVAL_THRESHOLD=2        # -log10(q-value) threshold for peak filtering
MIN_PEAKS=500            # Minimum peaks after filtering to keep experiment
WINDOW=50                # +/- bp around peak center
COLD_THRESHOLD=10        # Max CAPs for a region to be "cold"

# Output directory
OUTDIR="/path/to/output"

# Existing HOT files for validation (set to "" to skip)
COND1_HOT_VALIDATE=""
COND2_HOT_VALIDATE=""

# =============================================================================
# PARSE COMMAND-LINE ARGUMENTS (override config above)
# =============================================================================

while [[ $# -gt 0 ]]; do
    case $1 in
        --cond1-name)     COND1_NAME="$2"; shift 2 ;;
        --cond2-name)     COND2_NAME="$2"; shift 2 ;;
        --cond1-lookup)   COND1_LOOKUP="$2"; shift 2 ;;
        --cond2-lookup)   COND2_LOOKUP="$2"; shift 2 ;;
        --outdir)         OUTDIR="$2"; shift 2 ;;
        --qval-col)       QVAL_COL="$2"; shift 2 ;;
        --summit-col)     SUMMIT_COL="$2"; shift 2 ;;
        --qval-threshold) QVAL_THRESHOLD="$2"; shift 2 ;;
        --min-peaks)      MIN_PEAKS="$2"; shift 2 ;;
        --window)         WINDOW="$2"; shift 2 ;;
        --cold-threshold) COLD_THRESHOLD="$2"; shift 2 ;;
        --has-header)     HAS_HEADER=true; shift ;;
        --cond1-hot)      COND1_HOT_VALIDATE="$2"; shift 2 ;;
        --cond2-hot)      COND2_HOT_VALIDATE="$2"; shift 2 ;;
        --help|-h)
            echo "Usage: $0 [options]"
            echo "  --cond1-name NAME       Condition 1 label (default: HepG2)"
            echo "  --cond2-name NAME       Condition 2 label (default: K562)"
            echo "  --cond1-lookup FILE     Condition 1 lookup table"
            echo "  --cond2-lookup FILE     Condition 2 lookup table"
            echo "  --outdir DIR            Output directory"
            echo "  --qval-col N            Q-value column in peak files (default: 9)"
            echo "  --summit-col N          Summit column (0 for midpoint, default: 10)"
            echo "  --qval-threshold N      -log10(q-value) threshold (default: 2)"
            echo "  --min-peaks N           Min peaks to keep experiment (default: 500)"
            echo "  --window N              +/- bp around center (default: 50)"
            echo "  --cold-threshold N      Max CAPs for cold sites (default: 10)"
            echo "  --has-header            Lookup tables have header row"
            echo "  --cond1-hot FILE        Existing HOT file for validation"
            echo "  --cond2-hot FILE        Existing HOT file for validation"
            exit 0 ;;
        *) echo "Unknown option: $1"; exit 1 ;;
    esac
done

# Lowercase labels for directory/file naming
COND1_LABEL=$(echo "$COND1_NAME" | tr '[:upper:]' '[:lower:]')
COND2_LABEL=$(echo "$COND2_NAME" | tr '[:upper:]' '[:lower:]')

# =============================================================================
# VALIDATE INPUTS
# =============================================================================

for f in "$COND1_LOOKUP" "$COND2_LOOKUP"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: Lookup file not found: $f"
        exit 1
    fi
done

# =============================================================================
# SETUP
# =============================================================================

mkdir -p "${OUTDIR}/filtered_peaks/${COND1_LABEL}"
mkdir -p "${OUTDIR}/filtered_peaks/${COND2_LABEL}"
mkdir -p "${OUTDIR}/centered_peaks/${COND1_LABEL}"
mkdir -p "${OUTDIR}/centered_peaks/${COND2_LABEL}"
mkdir -p "${OUTDIR}/merged"
mkdir -p "${OUTDIR}/counts"
mkdir -p "${OUTDIR}/hot_sites"
mkdir -p "${OUTDIR}/cold_sites"
mkdir -p "${OUTDIR}/logs"

LOG="${OUTDIR}/logs/pipeline.log"
echo "Pipeline started: $(date)" | tee "$LOG"
echo "${COND1_NAME} lookup: ${COND1_LOOKUP}" | tee -a "$LOG"
echo "${COND2_NAME} lookup: ${COND2_LOOKUP}" | tee -a "$LOG"

# =============================================================================
# STEP 1: Filter peaks by q-value and remove low-quality experiments
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 1: Filtering peaks (q-value >= ${QVAL_THRESHOLD}) ===" | tee -a "$LOG"

filter_from_lookup() {
    local lookup=$1
    local cond_label=$2
    local out_dir="${OUTDIR}/filtered_peaks/${cond_label}"
    local kept=0
    local removed=0
    local skip_header="$HAS_HEADER"

    while IFS=$'\t' read -r cap_name peak_path; do
        # Skip header if present
        if [ "$skip_header" = true ]; then
            skip_header=false
            continue
        fi

        # Skip empty lines or comments
        [[ -z "$cap_name" || "$cap_name" == \#* ]] && continue

        # Trim whitespace
        cap_name=$(echo "$cap_name" | xargs)
        peak_path=$(echo "$peak_path" | xargs)

        # Check file exists
        if [ ! -f "$peak_path" ]; then
            echo "  WARNING: File not found for ${cap_name}: ${peak_path}" >> "$LOG"
            continue
        fi

        # Filter by q-value
        if [[ "$peak_path" == *.gz ]]; then
            zcat "$peak_path" | awk -v col="$QVAL_COL" -v thresh="$QVAL_THRESHOLD" \
                '$col != -1 && $col >= thresh' > "${out_dir}/${cap_name}.filtered.bed"
        else
            awk -v col="$QVAL_COL" -v thresh="$QVAL_THRESHOLD" \
                '$col != -1 && $col >= thresh' "$peak_path" > "${out_dir}/${cap_name}.filtered.bed"
        fi

        local n_peaks=$(wc -l < "${out_dir}/${cap_name}.filtered.bed")

        if [ "$n_peaks" -lt "$MIN_PEAKS" ]; then
            rm "${out_dir}/${cap_name}.filtered.bed"
            ((removed++))
            echo "  REMOVED ${cond_label} ${cap_name}: ${n_peaks} peaks (< ${MIN_PEAKS})" >> "$LOG"
        else
            ((kept++))
            echo "  KEPT    ${cond_label} ${cap_name}: ${n_peaks} peaks" >> "$LOG"
        fi
    done < "$lookup"

    echo "${cond_label}: kept ${kept} experiments, removed ${removed}" | tee -a "$LOG"
    echo "$kept"
}

N_COND1=$(filter_from_lookup "$COND1_LOOKUP" "$COND1_LABEL")
N_COND2=$(filter_from_lookup "$COND2_LOOKUP" "$COND2_LABEL")

echo "${COND1_NAME} experiments passing filter: ${N_COND1}" | tee -a "$LOG"
echo "${COND2_NAME} experiments passing filter: ${N_COND2}" | tee -a "$LOG"

# =============================================================================
# STEP 2: Identify shared CAPs (quality experiment in BOTH conditions)
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 2: Identifying shared CAPs ===" | tee -a "$LOG"

ls "${OUTDIR}/filtered_peaks/${COND1_LABEL}/" | sed 's/\.filtered\.bed$//' | sort \
    > "${OUTDIR}/logs/${COND1_LABEL}_caps.txt"
ls "${OUTDIR}/filtered_peaks/${COND2_LABEL}/" | sed 's/\.filtered\.bed$//' | sort \
    > "${OUTDIR}/logs/${COND2_LABEL}_caps.txt"

comm -12 "${OUTDIR}/logs/${COND1_LABEL}_caps.txt" "${OUTDIR}/logs/${COND2_LABEL}_caps.txt" \
    > "${OUTDIR}/logs/shared_caps.txt"

N_SHARED=$(wc -l < "${OUTDIR}/logs/shared_caps.txt")
echo "Shared CAPs (quality in both conditions): ${N_SHARED}" | tee -a "$LOG"

if [ "$N_SHARED" -eq 0 ]; then
    echo "ERROR: No shared CAPs found!" | tee -a "$LOG"
    echo "${COND1_NAME} CAP names (first 10):" | tee -a "$LOG"
    head -10 "${OUTDIR}/logs/${COND1_LABEL}_caps.txt" | tee -a "$LOG"
    echo "${COND2_NAME} CAP names (first 10):" | tee -a "$LOG"
    head -10 "${OUTDIR}/logs/${COND2_LABEL}_caps.txt" | tee -a "$LOG"
    echo "Check that CAP names match between your two lookup tables." | tee -a "$LOG"
    exit 1
fi

# HOT threshold: floor(N_SHARED / 3)
HOT_THRESHOLD=$(( N_SHARED / 3 ))
echo "HOT threshold (floor(${N_SHARED}/3)): >= ${HOT_THRESHOLD} CAPs" | tee -a "$LOG"

# =============================================================================
# STEP 3: Center peaks (+/- window around summit) for shared CAPs only
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 3: Centering peaks (+/- ${WINDOW}bp) ===" | tee -a "$LOG"

center_peaks() {
    local cond_label=$1
    local in_dir="${OUTDIR}/filtered_peaks/${cond_label}"
    local out_dir="${OUTDIR}/centered_peaks/${cond_label}"

    while read cap_name; do
        local infile="${in_dir}/${cap_name}.filtered.bed"

        if [ "$SUMMIT_COL" -gt 0 ]; then
            awk -v win="$WINDOW" -v scol="$SUMMIT_COL" 'BEGIN{OFS="\t"} {
                summit = $2 + $scol
                s = summit - win
                if (s < 0) s = 0
                print $1, s, summit + win
            }' "$infile" > "${out_dir}/${cap_name}.centered.bed"
        else
            awk -v win="$WINDOW" 'BEGIN{OFS="\t"} {
                mid = int(($2 + $3) / 2)
                s = mid - win
                if (s < 0) s = 0
                print $1, s, mid + win
            }' "$infile" > "${out_dir}/${cap_name}.centered.bed"
        fi
    done < "${OUTDIR}/logs/shared_caps.txt"

    echo "  ${cond_label}: centered peaks for ${N_SHARED} shared CAPs" | tee -a "$LOG"
}

center_peaks "$COND1_LABEL"
center_peaks "$COND2_LABEL"

# =============================================================================
# STEP 4: Merge peaks across experiments into regions
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 4: Merging peaks into regions ===" | tee -a "$LOG"

for cond_label in "$COND1_LABEL" "$COND2_LABEL"; do
    cat "${OUTDIR}/centered_peaks/${cond_label}"/*.centered.bed \
        | sort -k1,1 -k2,2n \
        | bedtools merge -i - \
        > "${OUTDIR}/merged/${cond_label}_merged_regions.bed"

    n=$(wc -l < "${OUTDIR}/merged/${cond_label}_merged_regions.bed")
    echo "  ${cond_label}: ${n} merged regions" | tee -a "$LOG"
done

# =============================================================================
# STEP 5: Count unique CAPs overlapping each merged region
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 5: Counting CAP overlaps per region ===" | tee -a "$LOG"

count_overlaps() {
    local cond_label=$1
    local regions="${OUTDIR}/merged/${cond_label}_merged_regions.bed"
    local peak_dir="${OUTDIR}/centered_peaks/${cond_label}"
    local count_dir="${OUTDIR}/counts"
    local tmp_labeled="${count_dir}/${cond_label}_all_labeled.bed"

    # Build one big file: all peaks labeled by CAP name
    > "$tmp_labeled"
    while read cap_name; do
        awk -v cap="$cap_name" 'BEGIN{OFS="\t"} {print $1, $2, $3, cap}' \
            "${peak_dir}/${cap_name}.centered.bed" >> "$tmp_labeled"
    done < "${OUTDIR}/logs/shared_caps.txt"

    sort -k1,1 -k2,2n "$tmp_labeled" > "${tmp_labeled}.sorted"

    # Intersect: for each region, find overlapping peaks, count unique CAPs
    bedtools intersect \
        -a "$regions" \
        -b "${tmp_labeled}.sorted" \
        -wa -wb \
        | awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $7}' \
        | sort -k1,1 -k2,2n -k3,3n -k4,4 -u \
        | awk 'BEGIN{OFS="\t"} {
            key = $1 "\t" $2 "\t" $3
            if (key != prev_key && NR > 1) {
                print prev_key, count, caps
                count = 0
                caps = ""
            }
            prev_key = key
            count++
            if (caps == "") caps = $4; else caps = caps ";" $4
        }
        END {
            if (NR > 0) print prev_key, count, caps
        }' > "${count_dir}/${cond_label}_region_counts.bed"

    # Regions with zero overlaps (edge case)
    bedtools intersect -a "$regions" -b "${tmp_labeled}.sorted" -v \
        | awk 'BEGIN{OFS="\t"} {print $0, 0, "none"}' \
        >> "${count_dir}/${cond_label}_region_counts.bed"

    sort -k1,1 -k2,2n "${count_dir}/${cond_label}_region_counts.bed" \
        > "${count_dir}/${cond_label}_region_counts.sorted.bed"
    mv "${count_dir}/${cond_label}_region_counts.sorted.bed" \
       "${count_dir}/${cond_label}_region_counts.bed"

    local n_hot=$(awk -v t="$HOT_THRESHOLD" '$4 >= t' \
        "${count_dir}/${cond_label}_region_counts.bed" | wc -l)
    local n_total=$(wc -l < "${count_dir}/${cond_label}_region_counts.bed")

    echo "  ${cond_label}: ${n_total} regions, ${n_hot} HOT (>= ${HOT_THRESHOLD} CAPs)" | tee -a "$LOG"

    # Clean up
    rm -f "$tmp_labeled" "${tmp_labeled}.sorted"
}

count_overlaps "$COND1_LABEL"
count_overlaps "$COND2_LABEL"

# =============================================================================
# STEP 6: Define HOT and non-HOT sites
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 6: Defining HOT sites ===" | tee -a "$LOG"

for cond_label in "$COND1_LABEL" "$COND2_LABEL"; do
    counts="${OUTDIR}/counts/${cond_label}_region_counts.bed"

    awk -v t="$HOT_THRESHOLD" 'BEGIN{OFS="\t"} $4 >= t' "$counts" \
        > "${OUTDIR}/hot_sites/${cond_label}_hot.bed"

    awk -v t="$HOT_THRESHOLD" 'BEGIN{OFS="\t"} $4 < t' "$counts" \
        > "${OUTDIR}/hot_sites/${cond_label}_nonhot.bed"

    n_hot=$(wc -l < "${OUTDIR}/hot_sites/${cond_label}_hot.bed")
    n_nonhot=$(wc -l < "${OUTDIR}/hot_sites/${cond_label}_nonhot.bed")
    echo "  ${cond_label}: ${n_hot} HOT, ${n_nonhot} non-HOT" | tee -a "$LOG"
done

# =============================================================================
# STEP 7: Classify HOT regions into groups
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 7: Classifying HOT region groups ===" | tee -a "$LOG"

COND1_HOT="${OUTDIR}/hot_sites/${COND1_LABEL}_hot.bed"
COND2_HOT="${OUTDIR}/hot_sites/${COND2_LABEL}_hot.bed"

# Extract just coordinates for overlap comparisons
cut -f1-3 "$COND1_HOT" > "${OUTDIR}/hot_sites/${COND1_LABEL}_hot_coords.bed"
cut -f1-3 "$COND2_HOT" > "${OUTDIR}/hot_sites/${COND2_LABEL}_hot_coords.bed"

# HOT in both conditions
bedtools intersect -a "$COND1_HOT" -b "${OUTDIR}/hot_sites/${COND2_LABEL}_hot_coords.bed" -u \
    > "${OUTDIR}/hot_sites/hot_both_${COND1_LABEL}coords.bed"
bedtools intersect -a "$COND2_HOT" -b "${OUTDIR}/hot_sites/${COND1_LABEL}_hot_coords.bed" -u \
    > "${OUTDIR}/hot_sites/hot_both_${COND2_LABEL}coords.bed"

# HOT in condition 1 only
bedtools intersect -a "$COND1_HOT" -b "${OUTDIR}/hot_sites/${COND2_LABEL}_hot_coords.bed" -v \
    > "${OUTDIR}/hot_sites/hot_${COND1_LABEL}_only.bed"

# HOT in condition 2 only
bedtools intersect -a "$COND2_HOT" -b "${OUTDIR}/hot_sites/${COND1_LABEL}_hot_coords.bed" -v \
    > "${OUTDIR}/hot_sites/hot_${COND2_LABEL}_only.bed"

# Non-HOT in both: condition 1 non-HOT regions that don't overlap condition 2 HOT
bedtools intersect \
    -a "${OUTDIR}/hot_sites/${COND1_LABEL}_nonhot.bed" \
    -b "${OUTDIR}/hot_sites/${COND2_LABEL}_hot_coords.bed" -v \
    > "${OUTDIR}/hot_sites/nonhot_both.bed"

echo "  HOT in both (${COND1_NAME} coords): $(wc -l < "${OUTDIR}/hot_sites/hot_both_${COND1_LABEL}coords.bed")" | tee -a "$LOG"
echo "  HOT in both (${COND2_NAME} coords): $(wc -l < "${OUTDIR}/hot_sites/hot_both_${COND2_LABEL}coords.bed")" | tee -a "$LOG"
echo "  HOT ${COND1_NAME} only:             $(wc -l < "${OUTDIR}/hot_sites/hot_${COND1_LABEL}_only.bed")" | tee -a "$LOG"
echo "  HOT ${COND2_NAME} only:             $(wc -l < "${OUTDIR}/hot_sites/hot_${COND2_LABEL}_only.bed")" | tee -a "$LOG"
echo "  Non-HOT in both:                    $(wc -l < "${OUTDIR}/hot_sites/nonhot_both.bed")" | tee -a "$LOG"

# =============================================================================
# STEP 8: Define cold sites
# Cold = region is HOT in condition A, but <= COLD_THRESHOLD CAPs in condition B
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 8: Defining cold sites (<= ${COLD_THRESHOLD} CAPs in alternate condition) ===" | tee -a "$LOG"

define_cold_sites() {
    local hot_only_file=$1   # HOT-only regions (with counts + CAP names)
    local alt_cond_label=$2  # The alternate condition's label
    local label=$3           # Output label

    local peak_dir="${OUTDIR}/centered_peaks/${alt_cond_label}"
    local tmp_labeled="${OUTDIR}/cold_sites/${label}_alt_labeled.bed"

    # Build labeled peak file for the alternate condition
    > "$tmp_labeled"
    while read cap_name; do
        awk -v cap="$cap_name" 'BEGIN{OFS="\t"} {print $1, $2, $3, cap}' \
            "${peak_dir}/${cap_name}.centered.bed" >> "$tmp_labeled"
    done < "${OUTDIR}/logs/shared_caps.txt"

    sort -k1,1 -k2,2n "$tmp_labeled" > "${tmp_labeled}.sorted"

    # Extract coords from HOT-only file
    local hot_coords="${OUTDIR}/cold_sites/${label}_hot_coords.bed"
    cut -f1-3 "$hot_only_file" > "$hot_coords"

    # Count unique CAPs from alternate condition overlapping each HOT-only region
    bedtools intersect \
        -a "$hot_coords" \
        -b "${tmp_labeled}.sorted" \
        -wa -wb \
        | awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $7}' \
        | sort -k1,1 -k2,2n -k3,3n -k4,4 -u \
        | awk 'BEGIN{OFS="\t"} {
            key = $1 "\t" $2 "\t" $3
            if (key != prev_key && NR > 1) {
                print prev_key, count, caps
                count = 0
                caps = ""
            }
            prev_key = key
            count++
            if (caps == "") caps = $4; else caps = caps ";" $4
        }
        END {
            if (NR > 0) print prev_key, count, caps
        }' > "${OUTDIR}/cold_sites/${label}_alt_counts.bed"

    # Regions with 0 CAPs in alternate condition
    bedtools intersect -a "$hot_coords" -b "${tmp_labeled}.sorted" -v \
        | awk 'BEGIN{OFS="\t"} {print $0, 0, "none"}' \
        >> "${OUTDIR}/cold_sites/${label}_alt_counts.bed"

    sort -k1,1 -k2,2n "${OUTDIR}/cold_sites/${label}_alt_counts.bed" \
        > "${OUTDIR}/cold_sites/${label}_alt_counts.sorted.bed"
    mv "${OUTDIR}/cold_sites/${label}_alt_counts.sorted.bed" \
       "${OUTDIR}/cold_sites/${label}_alt_counts.bed"

    # Cold: <= threshold CAPs in alternate condition
    awk -v t="$COLD_THRESHOLD" 'BEGIN{OFS="\t"} $4 <= t' \
        "${OUTDIR}/cold_sites/${label}_alt_counts.bed" \
        > "${OUTDIR}/cold_sites/${label}_cold.bed"

    # Not cold: > threshold
    awk -v t="$COLD_THRESHOLD" 'BEGIN{OFS="\t"} $4 > t' \
        "${OUTDIR}/cold_sites/${label}_alt_counts.bed" \
        > "${OUTDIR}/cold_sites/${label}_notcold.bed"

    local n_total=$(wc -l < "${OUTDIR}/cold_sites/${label}_alt_counts.bed")
    local n_cold=$(wc -l < "${OUTDIR}/cold_sites/${label}_cold.bed")
    local n_notcold=$(wc -l < "${OUTDIR}/cold_sites/${label}_notcold.bed")

    echo "  ${label}:" | tee -a "$LOG"
    echo "    Total HOT-only regions:                           ${n_total}" | tee -a "$LOG"
    echo "    Cold (<= ${COLD_THRESHOLD} CAPs in ${alt_cond_label}): ${n_cold}" | tee -a "$LOG"
    echo "    Not cold (> ${COLD_THRESHOLD} CAPs):                   ${n_notcold}" | tee -a "$LOG"

    # Clean up
    rm -f "$tmp_labeled" "${tmp_labeled}.sorted" "$hot_coords"
}

# HOT in cond1 only -> count cond2 CAPs -> cold in cond2
define_cold_sites \
    "${OUTDIR}/hot_sites/hot_${COND1_LABEL}_only.bed" \
    "$COND2_LABEL" \
    "hot_${COND1_LABEL}_cold_${COND2_LABEL}"

# HOT in cond2 only -> count cond1 CAPs -> cold in cond1
define_cold_sites \
    "${OUTDIR}/hot_sites/hot_${COND2_LABEL}_only.bed" \
    "$COND1_LABEL" \
    "hot_${COND2_LABEL}_cold_${COND1_LABEL}"

# =============================================================================
# STEP 9 (OPTIONAL): Validate against existing HOT files
# =============================================================================

if [ -n "$COND1_HOT_VALIDATE" ] && [ -n "$COND2_HOT_VALIDATE" ]; then
    echo "" | tee -a "$LOG"
    echo "=== STEP 9: Validation against existing HOT files ===" | tee -a "$LOG"

    tail -n +2 "$COND1_HOT_VALIDATE" | cut -f1-3 | sort -k1,1 -k2,2n \
        > "${OUTDIR}/logs/existing_${COND1_LABEL}_hot.bed"
    tail -n +2 "$COND2_HOT_VALIDATE" | cut -f1-3 | sort -k1,1 -k2,2n \
        > "${OUTDIR}/logs/existing_${COND2_LABEL}_hot.bed"

    for cond_label in "$COND1_LABEL" "$COND2_LABEL"; do
        existing="${OUTDIR}/logs/existing_${cond_label}_hot.bed"
        new_coords="${OUTDIR}/logs/new_${cond_label}_hot_coords.bed"
        cut -f1-3 "${OUTDIR}/hot_sites/${cond_label}_hot.bed" > "$new_coords"

        n_exist=$(wc -l < "$existing")
        n_new=$(wc -l < "$new_coords")
        n_overlap=$(bedtools intersect -a "$existing" -b "$new_coords" -u | wc -l)
        n_recip=$(bedtools intersect -a "$existing" -b "$new_coords" -f 0.5 -r -u | wc -l)

        echo "  ${cond_label}:" | tee -a "$LOG"
        echo "    Existing HOT sites: ${n_exist}" | tee -a "$LOG"
        echo "    Newly called HOT:   ${n_new}" | tee -a "$LOG"
        echo "    Existing overlapping new (any): ${n_overlap} ($(echo "scale=1; ${n_overlap}*100/${n_exist}" | bc)%)" | tee -a "$LOG"
        echo "    Reciprocal 50% overlap:        ${n_recip}" | tee -a "$LOG"
    done
fi

# =============================================================================
# FINAL SUMMARY
# =============================================================================

echo "" | tee -a "$LOG"
echo "============================================================" | tee -a "$LOG"
echo "FINAL SUMMARY" | tee -a "$LOG"
echo "============================================================" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "Conditions:      ${COND1_NAME} vs ${COND2_NAME}" | tee -a "$LOG"
echo "Shared CAPs:     ${N_SHARED}" | tee -a "$LOG"
echo "HOT threshold:   >= ${HOT_THRESHOLD} CAPs (floor(${N_SHARED}/3))" | tee -a "$LOG"
echo "Cold threshold:  <= ${COLD_THRESHOLD} CAPs" | tee -a "$LOG"
echo "" | tee -a "$LOG"

printf "%-40s %s\n" "Category" "Count" | tee -a "$LOG"
printf "%-40s %s\n" "----------------------------------------" "-----" | tee -a "$LOG"
printf "%-40s %s\n" "${COND1_NAME} HOT" "$(wc -l < "${OUTDIR}/hot_sites/${COND1_LABEL}_hot.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "${COND2_NAME} HOT" "$(wc -l < "${OUTDIR}/hot_sites/${COND2_LABEL}_hot.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "HOT in both (${COND1_NAME} coords)" "$(wc -l < "${OUTDIR}/hot_sites/hot_both_${COND1_LABEL}coords.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "HOT in both (${COND2_NAME} coords)" "$(wc -l < "${OUTDIR}/hot_sites/hot_both_${COND2_LABEL}coords.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "HOT ${COND1_NAME} only" "$(wc -l < "${OUTDIR}/hot_sites/hot_${COND1_LABEL}_only.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "HOT ${COND2_NAME} only" "$(wc -l < "${OUTDIR}/hot_sites/hot_${COND2_LABEL}_only.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "HOT ${COND1_NAME} / Cold ${COND2_NAME}" "$(wc -l < "${OUTDIR}/cold_sites/hot_${COND1_LABEL}_cold_${COND2_LABEL}_cold.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "HOT ${COND2_NAME} / Cold ${COND1_NAME}" "$(wc -l < "${OUTDIR}/cold_sites/hot_${COND2_LABEL}_cold_${COND1_LABEL}_cold.bed")" | tee -a "$LOG"
printf "%-40s %s\n" "Non-HOT in both" "$(wc -l < "${OUTDIR}/hot_sites/nonhot_both.bed")" | tee -a "$LOG"

echo "" | tee -a "$LOG"
echo "=== Key output files ===" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "HOT both:                      ${OUTDIR}/hot_sites/hot_both_${COND1_LABEL}coords.bed" | tee -a "$LOG"
echo "                               ${OUTDIR}/hot_sites/hot_both_${COND2_LABEL}coords.bed" | tee -a "$LOG"
echo "HOT ${COND1_NAME} / Cold ${COND2_NAME}: ${OUTDIR}/cold_sites/hot_${COND1_LABEL}_cold_${COND2_LABEL}_cold.bed" | tee -a "$LOG"
echo "HOT ${COND2_NAME} / Cold ${COND1_NAME}: ${OUTDIR}/cold_sites/hot_${COND2_LABEL}_cold_${COND1_LABEL}_cold.bed" | tee -a "$LOG"
echo "Non-HOT background:            ${OUTDIR}/hot_sites/nonhot_both.bed" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "All region counts:     ${OUTDIR}/counts/{${COND1_LABEL},${COND2_LABEL}}_region_counts.bed" | tee -a "$LOG"
echo "  Format: chr  start  end  numCAPs  CAP_names" | tee -a "$LOG"
echo "Cold site counts:      ${OUTDIR}/cold_sites/*_alt_counts.bed" | tee -a "$LOG"
echo "  Format: chr  start  end  numCAPs_in_alt_condition  alt_CAP_names" | tee -a "$LOG"
echo "Shared CAP list:       ${OUTDIR}/logs/shared_caps.txt" | tee -a "$LOG"
echo "Full log:              ${LOG}" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "Pipeline completed: $(date)" | tee -a "$LOG"
