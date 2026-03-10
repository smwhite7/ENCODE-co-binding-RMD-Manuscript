#!/bin/bash

#SBATCH --account=mpsnyder
#SBATCH --partition=batch
#SBATCH --job-name=hot_cold_sites
#SBATCH --output=hot_cold_sites_%j.out
#SBATCH --error=hot_cold_sites_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=smwhite4@stanford.edu

###############################################################################
# HOT and Cold Site Identification Pipeline
#
# This script:
#   1. Reads lookup tables (CAP_name <tab> bed_path) for each cell line
#   2. Filters CAP peaks to q-value <= 0.01
#   3. Removes experiments with < 500 peaks after filtering
#   4. Identifies CAPs with quality experiments in BOTH HepG2 and K562
#   5. Restricts peaks to +/- 50bp around peak center
#   6. Merges peaks across experiments into regions
#   7. Defines HOT sites as regions with >= 1/3 of experiments (rounded down)
#   8. Classifies: HOT-both, HOT-HepG2-only, HOT-K562-only, non-HOT
#   9. Defines cold sites: HOT in one cell line, <= 10 CAPs in the other
#
# Lookup table format (tab-delimited, no header):
#   CAP_name    /full/path/to/peaks.bed
#
# Usage:
#   sbatch identify_hot_cold_sites.sh
###############################################################################

set -euo pipefail

# =============================================================================
# USER CONFIGURATION - EDIT THESE
# =============================================================================

# Lookup tables: tab-delimited, columns = CAP_name <tab> path_to_peak_file
# Set HAS_HEADER=true if your files have a header row
HEPG2_LOOKUP="/labs/mpsnyder/smwhite4/RMD/HepG2/HepG2_common/HepG2.finalcommonlist.102722.filepaths.txt"
K562_LOOKUP="/labs/mpsnyder/smwhite4/RMD/K562_mydata/K562_commonFactors_only/K562.finalcommonlist.102722.filepaths.txt"
HAS_HEADER=false

# Peak file format
# narrowPeak: q-value in col 9, summit offset in col 10
QVAL_COL=9
SUMMIT_COL=10   # Set to 0 if no summit column (will use midpoint)

# Thresholds
QVAL_THRESHOLD=2
MIN_PEAKS=500
WINDOW=50          # +/- bp around peak center
COLD_THRESHOLD=10  # Max CAPs for a region to be "cold"

# Output directory
OUTDIR="/labs/mpsnyder/smwhite4/Cell_Line_Data/HOTsites_BM"

# Existing HOT files for validation (set to "" to skip)
HEPG2_HOT_FILE=""
K562_HOT_FILE=""

# =============================================================================
# LOAD MODULES (uncomment/modify for your cluster)
# =============================================================================
# module load bedtools/2.31.0

# =============================================================================
# SETUP
# =============================================================================

mkdir -p "${OUTDIR}/filtered_peaks/hepg2"
mkdir -p "${OUTDIR}/filtered_peaks/k562"
mkdir -p "${OUTDIR}/centered_peaks/hepg2"
mkdir -p "${OUTDIR}/centered_peaks/k562"
mkdir -p "${OUTDIR}/merged"
mkdir -p "${OUTDIR}/counts"
mkdir -p "${OUTDIR}/hot_sites"
mkdir -p "${OUTDIR}/cold_sites"
mkdir -p "${OUTDIR}/logs"

LOG="${OUTDIR}/logs/pipeline.log"
echo "Pipeline started: $(date)" | tee "$LOG"
echo "HepG2 lookup: ${HEPG2_LOOKUP}" | tee -a "$LOG"
echo "K562 lookup:  ${K562_LOOKUP}" | tee -a "$LOG"

# =============================================================================
# STEP 1: Filter peaks by q-value and remove low-quality experiments
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 1: Filtering peaks (q-value <= ${QVAL_THRESHOLD}) ===" | tee -a "$LOG"

filter_from_lookup() {
    local lookup=$1
    local cell_line=$2
    local out_dir="${OUTDIR}/filtered_peaks/${cell_line}"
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
            echo "  REMOVED ${cell_line} ${cap_name}: ${n_peaks} peaks (< ${MIN_PEAKS})" >> "$LOG"
        else
            ((kept++))
            echo "  KEPT    ${cell_line} ${cap_name}: ${n_peaks} peaks" >> "$LOG"
        fi
    done < "$lookup"

    echo "${cell_line}: kept ${kept} experiments, removed ${removed}" | tee -a "$LOG"
    echo "$kept"
}

N_HEPG2=$(filter_from_lookup "$HEPG2_LOOKUP" "hepg2")
N_K562=$(filter_from_lookup "$K562_LOOKUP" "k562")

echo "HepG2 experiments passing filter: ${N_HEPG2}" | tee -a "$LOG"
echo "K562 experiments passing filter: ${N_K562}" | tee -a "$LOG"

# =============================================================================
# STEP 2: Identify shared CAPs (quality experiment in BOTH cell lines)
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 2: Identifying shared CAPs ===" | tee -a "$LOG"

ls "${OUTDIR}/filtered_peaks/hepg2/" | sed 's/\.filtered\.bed$//' | sort \
    > "${OUTDIR}/logs/hepg2_caps.txt"
ls "${OUTDIR}/filtered_peaks/k562/" | sed 's/\.filtered\.bed$//' | sort \
    > "${OUTDIR}/logs/k562_caps.txt"

comm -12 "${OUTDIR}/logs/hepg2_caps.txt" "${OUTDIR}/logs/k562_caps.txt" \
    > "${OUTDIR}/logs/shared_caps.txt"

N_SHARED=$(wc -l < "${OUTDIR}/logs/shared_caps.txt")
echo "Shared CAPs (quality in both cell lines): ${N_SHARED}" | tee -a "$LOG"

if [ "$N_SHARED" -eq 0 ]; then
    echo "ERROR: No shared CAPs found!" | tee -a "$LOG"
    echo "HepG2 CAP names (first 10):" | tee -a "$LOG"
    head -10 "${OUTDIR}/logs/hepg2_caps.txt" | tee -a "$LOG"
    echo "K562 CAP names (first 10):" | tee -a "$LOG"
    head -10 "${OUTDIR}/logs/k562_caps.txt" | tee -a "$LOG"
    echo "Check that CAP names match between your two lookup tables." | tee -a "$LOG"
    exit 1
fi

# HOT threshold: floor(N_SHARED / 3)
HOT_THRESHOLD=$(( N_SHARED / 3 ))
echo "HOT threshold (floor(${N_SHARED}/3)): >= ${HOT_THRESHOLD} CAPs" | tee -a "$LOG"

# =============================================================================
# STEP 3: Center peaks (+/- 50bp around summit) for shared CAPs only
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 3: Centering peaks (+/- ${WINDOW}bp) ===" | tee -a "$LOG"

center_peaks() {
    local cell_line=$1
    local in_dir="${OUTDIR}/filtered_peaks/${cell_line}"
    local out_dir="${OUTDIR}/centered_peaks/${cell_line}"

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

    echo "  ${cell_line}: centered peaks for ${N_SHARED} shared CAPs" | tee -a "$LOG"
}

center_peaks "hepg2"
center_peaks "k562"

# =============================================================================
# STEP 4: Merge peaks across experiments into regions
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 4: Merging peaks into regions ===" | tee -a "$LOG"

for cell_line in hepg2 k562; do
    cat "${OUTDIR}/centered_peaks/${cell_line}"/*.centered.bed \
        | sort -k1,1 -k2,2n \
        | bedtools merge -i - \
        > "${OUTDIR}/merged/${cell_line}_merged_regions.bed"

    n=$(wc -l < "${OUTDIR}/merged/${cell_line}_merged_regions.bed")
    echo "  ${cell_line}: ${n} merged regions" | tee -a "$LOG"
done

# =============================================================================
# STEP 5: Count unique CAPs overlapping each merged region
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 5: Counting CAP overlaps per region ===" | tee -a "$LOG"

count_overlaps() {
    local cell_line=$1
    local regions="${OUTDIR}/merged/${cell_line}_merged_regions.bed"
    local peak_dir="${OUTDIR}/centered_peaks/${cell_line}"
    local count_dir="${OUTDIR}/counts"
    local tmp_labeled="${count_dir}/${cell_line}_all_labeled.bed"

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
        }' > "${count_dir}/${cell_line}_region_counts.bed"

    # Regions with zero overlaps (edge case)
    bedtools intersect -a "$regions" -b "${tmp_labeled}.sorted" -v \
        | awk 'BEGIN{OFS="\t"} {print $0, 0, "none"}' \
        >> "${count_dir}/${cell_line}_region_counts.bed"

    sort -k1,1 -k2,2n "${count_dir}/${cell_line}_region_counts.bed" \
        > "${count_dir}/${cell_line}_region_counts.sorted.bed"
    mv "${count_dir}/${cell_line}_region_counts.sorted.bed" \
       "${count_dir}/${cell_line}_region_counts.bed"

    local n_hot=$(awk -v t="$HOT_THRESHOLD" '$4 >= t' \
        "${count_dir}/${cell_line}_region_counts.bed" | wc -l)
    local n_total=$(wc -l < "${count_dir}/${cell_line}_region_counts.bed")

    echo "  ${cell_line}: ${n_total} regions, ${n_hot} HOT (>= ${HOT_THRESHOLD} CAPs)" | tee -a "$LOG"

    # Clean up
    rm -f "$tmp_labeled" "${tmp_labeled}.sorted"
}

count_overlaps "hepg2"
count_overlaps "k562"

# =============================================================================
# STEP 6: Define HOT and non-HOT sites
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 6: Defining HOT sites ===" | tee -a "$LOG"

for cell_line in hepg2 k562; do
    counts="${OUTDIR}/counts/${cell_line}_region_counts.bed"

    awk -v t="$HOT_THRESHOLD" 'BEGIN{OFS="\t"} $4 >= t' "$counts" \
        > "${OUTDIR}/hot_sites/${cell_line}_hot.bed"

    awk -v t="$HOT_THRESHOLD" 'BEGIN{OFS="\t"} $4 < t' "$counts" \
        > "${OUTDIR}/hot_sites/${cell_line}_nonhot.bed"

    n_hot=$(wc -l < "${OUTDIR}/hot_sites/${cell_line}_hot.bed")
    n_nonhot=$(wc -l < "${OUTDIR}/hot_sites/${cell_line}_nonhot.bed")
    echo "  ${cell_line}: ${n_hot} HOT, ${n_nonhot} non-HOT" | tee -a "$LOG"
done

# =============================================================================
# STEP 7: Classify HOT regions into groups
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 7: Classifying HOT region groups ===" | tee -a "$LOG"

HEPG2_HOT="${OUTDIR}/hot_sites/hepg2_hot.bed"
K562_HOT="${OUTDIR}/hot_sites/k562_hot.bed"

# Extract just coordinates for overlap comparisons
cut -f1-3 "$HEPG2_HOT" > "${OUTDIR}/hot_sites/hepg2_hot_coords.bed"
cut -f1-3 "$K562_HOT" > "${OUTDIR}/hot_sites/k562_hot_coords.bed"

# HOT in both cell lines
bedtools intersect -a "$HEPG2_HOT" -b "${OUTDIR}/hot_sites/k562_hot_coords.bed" -u \
    > "${OUTDIR}/hot_sites/hot_both_hepg2coords.bed"
bedtools intersect -a "$K562_HOT" -b "${OUTDIR}/hot_sites/hepg2_hot_coords.bed" -u \
    > "${OUTDIR}/hot_sites/hot_both_k562coords.bed"

# HOT in HepG2 only
bedtools intersect -a "$HEPG2_HOT" -b "${OUTDIR}/hot_sites/k562_hot_coords.bed" -v \
    > "${OUTDIR}/hot_sites/hot_hepg2_only.bed"

# HOT in K562 only
bedtools intersect -a "$K562_HOT" -b "${OUTDIR}/hot_sites/hepg2_hot_coords.bed" -v \
    > "${OUTDIR}/hot_sites/hot_k562_only.bed"

# Non-HOT in both: HepG2 non-HOT regions that also don't overlap K562 HOT
bedtools intersect \
    -a "${OUTDIR}/hot_sites/hepg2_nonhot.bed" \
    -b "${OUTDIR}/hot_sites/k562_hot_coords.bed" -v \
    > "${OUTDIR}/hot_sites/nonhot_both.bed"

echo "  HOT in both (HepG2 coords): $(wc -l < "${OUTDIR}/hot_sites/hot_both_hepg2coords.bed")" | tee -a "$LOG"
echo "  HOT in both (K562 coords):  $(wc -l < "${OUTDIR}/hot_sites/hot_both_k562coords.bed")" | tee -a "$LOG"
echo "  HOT HepG2 only:             $(wc -l < "${OUTDIR}/hot_sites/hot_hepg2_only.bed")" | tee -a "$LOG"
echo "  HOT K562 only:              $(wc -l < "${OUTDIR}/hot_sites/hot_k562_only.bed")" | tee -a "$LOG"
echo "  Non-HOT in both:            $(wc -l < "${OUTDIR}/hot_sites/nonhot_both.bed")" | tee -a "$LOG"

# =============================================================================
# STEP 8: Define cold sites
# Cold = region is HOT in cell line A, but <= 10 CAPs bound in cell line B
# =============================================================================

echo "" | tee -a "$LOG"
echo "=== STEP 8: Defining cold sites (<= ${COLD_THRESHOLD} CAPs in alternate cell line) ===" | tee -a "$LOG"

define_cold_sites() {
    local hot_only_file=$1   # HOT-only regions (with counts + CAP names)
    local alt_cell_line=$2   # The alternate cell line
    local label=$3           # Output label

    local peak_dir="${OUTDIR}/centered_peaks/${alt_cell_line}"
    local tmp_labeled="${OUTDIR}/cold_sites/${label}_alt_labeled.bed"

    # Build labeled peak file for the alternate cell line
    > "$tmp_labeled"
    while read cap_name; do
        awk -v cap="$cap_name" 'BEGIN{OFS="\t"} {print $1, $2, $3, cap}' \
            "${peak_dir}/${cap_name}.centered.bed" >> "$tmp_labeled"
    done < "${OUTDIR}/logs/shared_caps.txt"

    sort -k1,1 -k2,2n "$tmp_labeled" > "${tmp_labeled}.sorted"

    # Extract coords from HOT-only file
    local hot_coords="${OUTDIR}/cold_sites/${label}_hot_coords.bed"
    cut -f1-3 "$hot_only_file" > "$hot_coords"

    # Count unique CAPs from alt cell line overlapping each HOT-only region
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

    # Regions with 0 CAPs in alt cell line
    bedtools intersect -a "$hot_coords" -b "${tmp_labeled}.sorted" -v \
        | awk 'BEGIN{OFS="\t"} {print $0, 0, "none"}' \
        >> "${OUTDIR}/cold_sites/${label}_alt_counts.bed"

    sort -k1,1 -k2,2n "${OUTDIR}/cold_sites/${label}_alt_counts.bed" \
        > "${OUTDIR}/cold_sites/${label}_alt_counts.sorted.bed"
    mv "${OUTDIR}/cold_sites/${label}_alt_counts.sorted.bed" \
       "${OUTDIR}/cold_sites/${label}_alt_counts.bed"

    # Cold: <= threshold CAPs in alternate cell line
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
    echo "    Total HOT-only regions:                    ${n_total}" | tee -a "$LOG"
    echo "    Cold (<= ${COLD_THRESHOLD} CAPs in ${alt_cell_line}): ${n_cold}" | tee -a "$LOG"
    echo "    Not cold (> ${COLD_THRESHOLD} CAPs):                  ${n_notcold}" | tee -a "$LOG"

    # Clean up
    rm -f "$tmp_labeled" "${tmp_labeled}.sorted" "$hot_coords"
}

# HOT in HepG2 only → count K562 CAPs → cold in K562
define_cold_sites \
    "${OUTDIR}/hot_sites/hot_hepg2_only.bed" \
    "k562" \
    "hot_hepg2_cold_k562"

# HOT in K562 only → count HepG2 CAPs → cold in HepG2
define_cold_sites \
    "${OUTDIR}/hot_sites/hot_k562_only.bed" \
    "hepg2" \
    "hot_k562_cold_hepg2"

# =============================================================================
# STEP 9 (OPTIONAL): Validate against existing HOT files
# =============================================================================

if [ -n "$HEPG2_HOT_FILE" ] && [ -n "$K562_HOT_FILE" ]; then
    echo "" | tee -a "$LOG"
    echo "=== STEP 9: Validation against existing HOT files ===" | tee -a "$LOG"

    tail -n +2 "$HEPG2_HOT_FILE" | cut -f1-3 | sort -k1,1 -k2,2n \
        > "${OUTDIR}/logs/existing_hepg2_hot.bed"
    tail -n +2 "$K562_HOT_FILE" | cut -f1-3 | sort -k1,1 -k2,2n \
        > "${OUTDIR}/logs/existing_k562_hot.bed"

    for cell_line in hepg2 k562; do
        existing="${OUTDIR}/logs/existing_${cell_line}_hot.bed"
        new_coords="${OUTDIR}/logs/new_${cell_line}_hot_coords.bed"
        cut -f1-3 "${OUTDIR}/hot_sites/${cell_line}_hot.bed" > "$new_coords"

        n_exist=$(wc -l < "$existing")
        n_new=$(wc -l < "$new_coords")
        n_overlap=$(bedtools intersect -a "$existing" -b "$new_coords" -u | wc -l)
        n_recip=$(bedtools intersect -a "$existing" -b "$new_coords" -f 0.5 -r -u | wc -l)

        echo "  ${cell_line}:" | tee -a "$LOG"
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
echo "Shared CAPs:     ${N_SHARED}" | tee -a "$LOG"
echo "HOT threshold:   >= ${HOT_THRESHOLD} CAPs (floor(${N_SHARED}/3))" | tee -a "$LOG"
echo "Cold threshold:  <= ${COLD_THRESHOLD} CAPs" | tee -a "$LOG"
echo "" | tee -a "$LOG"

printf "%-35s %s\n" "Category" "Count" | tee -a "$LOG"
printf "%-35s %s\n" "-----------------------------------" "-----" | tee -a "$LOG"
printf "%-35s %s\n" "HepG2 HOT" "$(wc -l < "${OUTDIR}/hot_sites/hepg2_hot.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "K562 HOT" "$(wc -l < "${OUTDIR}/hot_sites/k562_hot.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "HOT in both (HepG2 coords)" "$(wc -l < "${OUTDIR}/hot_sites/hot_both_hepg2coords.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "HOT in both (K562 coords)" "$(wc -l < "${OUTDIR}/hot_sites/hot_both_k562coords.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "HOT HepG2 only" "$(wc -l < "${OUTDIR}/hot_sites/hot_hepg2_only.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "HOT K562 only" "$(wc -l < "${OUTDIR}/hot_sites/hot_k562_only.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "HOT HepG2 / Cold K562" "$(wc -l < "${OUTDIR}/cold_sites/hot_hepg2_cold_k562_cold.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "HOT K562 / Cold HepG2" "$(wc -l < "${OUTDIR}/cold_sites/hot_k562_cold_hepg2_cold.bed")" | tee -a "$LOG"
printf "%-35s %s\n" "Non-HOT in both" "$(wc -l < "${OUTDIR}/hot_sites/nonhot_both.bed")" | tee -a "$LOG"

echo "" | tee -a "$LOG"
echo "=== Key output files for enrichment analysis ===" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "HOT both:              ${OUTDIR}/hot_sites/hot_both_hepg2coords.bed" | tee -a "$LOG"
echo "                       ${OUTDIR}/hot_sites/hot_both_k562coords.bed" | tee -a "$LOG"
echo "HOT HepG2 / Cold K562: ${OUTDIR}/cold_sites/hot_hepg2_cold_k562_cold.bed" | tee -a "$LOG"
echo "HOT K562 / Cold HepG2: ${OUTDIR}/cold_sites/hot_k562_cold_hepg2_cold.bed" | tee -a "$LOG"
echo "Non-HOT background:    ${OUTDIR}/hot_sites/nonhot_both.bed" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "All region counts:     ${OUTDIR}/counts/{hepg2,k562}_region_counts.bed" | tee -a "$LOG"
echo "  Format: chr  start  end  numCAPs  CAP_names" | tee -a "$LOG"
echo "Cold site counts:      ${OUTDIR}/cold_sites/*_alt_counts.bed" | tee -a "$LOG"
echo "  Format: chr  start  end  numCAPs_in_alt_cellline  alt_CAP_names" | tee -a "$LOG"
echo "Shared CAP list:       ${OUTDIR}/logs/shared_caps.txt" | tee -a "$LOG"
echo "Full log:              ${LOG}" | tee -a "$LOG"
echo "" | tee -a "$LOG"
echo "Pipeline completed: $(date)" | tee -a "$LOG"
