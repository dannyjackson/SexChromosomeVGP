#!/bin/bash
#SBATCH --job-name=move_sexchrs_haps
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/Reconstructions/move_sexchrs_haps.%A.%a.log
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/Reconstructions/move_sexchrs_haps.%A.%a.err
#SBATCH -t 00:30:00
#SBATCH -p htc
#SBATCH -q public
#SBATCH --cpus-per-task=4
#SBATCH --mem=8g
#SBATCH --array=27
##SBATCH --account=grp_mwilsons
#SBATCH --export=NONE
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu


#module load samtools-1.9-gcc-12.1.0
module load  samtools-1.17-xb

echo "HOME='$HOME'  USER='$USER'  PWD='$(pwd)'" >&2

# ==== Inputs you can tweak =====================================================
#species_list="/scratch/sgable3/VGP_Projects/VGP_freeze_v1.1_May8.25_hap1_accessions.txt"
species_list="/data/hlewin1/VGP_Projects/Phase2_VGP_squamates_accessions.tsv"
#GENOME_DIR="/data/hlewin1/VGP_Projects/genomes"
GENOME_DIR="/data/hlewin1/VGP_Projects/CEC_projects/masked_genomes"
SEQ_REPORT_DIR="/data/hlewin1/VGP_Projects/seq_report_tsv/NCBI_refs_reports/"

# Keep only chromosomes (autosomes + X/Z)? If false, keep their unlocalized too.
ONLY_KEEP_CHROMOSOMES=false

# Sex-limited label pattern (Y/W and numbered variants)
sex_pat='^(Y([0-9]+)?|W([0-9]+)?)$'
nonlim_pat='^(X([0-9]+)?|Z([0-9]+)?)$'   # for naming suffix

# ==== Helpers ================================================================
dedup_preserve() { awk 'NF && !seen[$0]++'; }

# Intersect two sorted files (print common lines)
intersect_sorted() { comm -12 "$1" "$2"; }

# Find a hap report by trying common name patterns
find_report() {
  # $1=prefix  $2=species  $3=hap(1|2)
  local pfx="$1" sp="$2" hap="$3"
  local cands=(
    "${SEQ_REPORT_DIR}/${pfx}_hap${hap}_seq_report.tsv"
    "${SEQ_REPORT_DIR}/${pfx}.hap${hap}_seq_report.tsv"
    "${SEQ_REPORT_DIR}/${sp}_hap${hap}_seq_report.tsv"
    "${SEQ_REPORT_DIR}/${sp}.hap${hap}_seq_report.tsv"
  )
  local c
  for c in "${cands[@]}"; do
    [[ -s "$c" ]] && { echo "$c"; return 0; }
  done
  return 1
}

keep_in_fasta() {  # $1=list, $2=fai  -> prints only IDs present in FASTA
  grep -F -x -f <(cut -f1 "$2") "$1" | awk 'NF && !seen[$0]++'
}

# Extract ID lists from a seq_report TSV.
ids_assembled_nonlimited () {
  awk -F'\t' -v sex="$sex_pat" '
    NR>1 && tolower($8)=="chromosome" && tolower($11)=="assembled-molecule" && $4 !~ sex {
      if($7!="") print $7
    }' "$1" | awk 'NF && !seen[$0]++'
}
ids_sexlimited_assembled () {
  awk -F'\t' -v sex="$sex_pat" '
    NR>1 && tolower($8)=="chromosome" && tolower($11)=="assembled-molecule" && $4 ~ sex {
      if($7!="") print $7
    }' "$1" | awk 'NF && !seen[$0]++'
}
ids_nonlimited_unlocalized () {
  awk -F'\t' -v sex="$sex_pat" '
    NR>1 && $4 !~ sex && (tolower($8) ~ /unlocal/ || tolower($11) ~ /unlocal/) {
      if($7!="") print $7
    }' "$1" | awk 'NF && !seen[$0]++'
}
ids_sexlimited_unlocalized () {
  awk -F'\t' -v sex="$sex_pat" '
    NR>1 && $4 ~ sex && (tolower($8) ~ /unlocal/ || tolower($11) ~ /unlocal/) {
      if($7!="") print $7
    }' "$1" | awk 'NF && !seen[$0]++'
}

# Get the non-limited sex label(s) (X/Z variants) present as assembled chromosomes.
get_nonlimited_label() {
  awk -F'\t' -v npat="$nonlim_pat" '
    NR>1 && tolower($8)=="chromosome" && tolower($11)=="assembled-molecule" && $4 ~ npat {print $4}
  ' "$1" | awk '!seen[$0]++' | paste -sd '' - 2>/dev/null
}

# ==== Start ===================================================================
cd "$GENOME_DIR"

# Read line N.
# Supports either:
#   Species<TAB>Accession
# or:
#   Species_Accession
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$species_list" || true)
line=${line%$'\r'}

[[ -n "${line:-}" ]] || {
  echo "✗ no line ${SLURM_ARRAY_TASK_ID} in $species_list" >&2
  exit 1
}

read -r col1 col2 _ <<< "$line"

if [[ -n "${extra:-}" ]]; then
  echo "✗ expected 1 or 2 columns, but got extra fields:" >&2
  echo "$line" >&2
  exit 1
fi

if [[ -n "${col2:-}" ]]; then
  species="$col1"
  accession="$col2"
  prefix="${species}_${accession}"
else
  prefix="$col1"
  species="${col1%_GCA_*}"
fi

echo "prefix=$prefix"
echo "species=$species"

# -----------------------------------------------------------------------------
# Detect available hap FASTAs and seq_reports.
# Do NOT require hap1. Either hap1, hap2, or both may exist.
# -----------------------------------------------------------------------------

declare -A hap_fa
declare -A hap_rpt
declare -a available_haps

for hap in 1 2; do
  hap_fa[$hap]="${prefix}_hap${hap}.WM_EG.fasta"
  hap_rpt[$hap]="$(find_report "$prefix" "$species" "$hap" || true)"

  if [[ -s "${hap_fa[$hap]}" && -n "${hap_rpt[$hap]}" ]]; then
    available_haps+=("$hap")
    echo "✓ found hap${hap} FASTA: ${hap_fa[$hap]}"
    echo "✓ found hap${hap} seq_report: ${hap_rpt[$hap]}"
  elif [[ -s "${hap_fa[$hap]}" && -z "${hap_rpt[$hap]}" ]]; then
    echo "⚠ found hap${hap} FASTA but no hap${hap} seq_report; skipping hap${hap}" >&2
    echo "  FASTA: ${hap_fa[$hap]}" >&2
  elif [[ ! -s "${hap_fa[$hap]}" && -n "${hap_rpt[$hap]}" ]]; then
    echo "⚠ found hap${hap} seq_report but no hap${hap} FASTA; skipping hap${hap}" >&2
    echo "  seq_report: ${hap_rpt[$hap]}" >&2
  else
    echo "ℹ no complete hap${hap} input found"
  fi
done

if (( ${#available_haps[@]} == 0 )); then
  echo "✗ no usable hap1 or hap2 input found for $prefix" >&2
  echo "Expected one or both of:" >&2
  echo "  ${prefix}_hap1.WM.fasta plus hap1 seq_report" >&2
  echo "  ${prefix}_hap2.WM.fasta plus hap2 seq_report" >&2
  exit 1
fi

# Index available FASTAs and collect all IDs.
for hap in "${available_haps[@]}"; do
  samtools faidx "${hap_fa[$hap]}"
  cut -f1 "${hap_fa[$hap]}.fai" > "tmp.${prefix}.hap${hap}.allids.txt"
done


# =============================================================================
# Single-hap mode
# This now works for either hap1-only OR hap2-only.
# =============================================================================

if (( ${#available_haps[@]} == 1 )); then
  hap="${available_haps[0]}"
  fa="${hap_fa[$hap]}"
  rpt="${hap_rpt[$hap]}"

  echo "ℹ single-hap mode for ${prefix}, using hap${hap}"

  autos="tmp.${prefix}.hap${hap}.autosomes.txt"
  sexasm="tmp.${prefix}.hap${hap}.sexasm.txt"
  nonlim_unloc="tmp.${prefix}.hap${hap}.nonlim_unloc.txt"
  sex_unloc="tmp.${prefix}.hap${hap}.sex_unloc.txt"

  ids_assembled_nonlimited "$rpt"   > "$autos"
  ids_sexlimited_assembled "$rpt"   > "$sexasm"
  ids_nonlimited_unlocalized "$rpt" > "$nonlim_unloc"
  ids_sexlimited_unlocalized "$rpt" > "$sex_unloc"

  echo "hap${hap} assembled non-sex-limited chromosomes: $(wc -l < "$autos")"
  echo "hap${hap} assembled sex-limited chromosomes to exclude: $(wc -l < "$sexasm")"
  echo "hap${hap} sex-limited unlocalized scaffolds to exclude: $(wc -l < "$sex_unloc")"

  order="order.${prefix}.hap${hap}.txt"
  : > "$order"

  # Keep assembled autosomes + X/Z.
  cat "$autos" | dedup_preserve >> "$order"

  if $ONLY_KEEP_CHROMOSOMES; then
    :
  else
    # Keep non-sex-limited unlocalized scaffolds.
    cat "$nonlim_unloc" | dedup_preserve >> "$order"

    # Exclude assembled Y/W plus their unlocalized scaffolds.
    cat "$sexasm" "$sex_unloc" | sort -u > "tmp.${prefix}.hap${hap}.exclude.txt"

    grep -F -x -v -f "tmp.${prefix}.hap${hap}.exclude.txt" "tmp.${prefix}.hap${hap}.allids.txt" \
      | grep -F -x -v -f "$order" >> "$order"
  fi

  sexlbl="$(get_nonlimited_label "$rpt")"
  [[ -z "$sexlbl" ]] && sexlbl="AUTO"

  outfa="${prefix}_hap${hap}.WM.${sexlbl}.fasta"
  translated="order.${prefix}.hap${hap}.ok.txt"

  keep_in_fasta "$order" "${fa}.fai" > "$translated"

  ok=$(wc -l < "$translated")
  tot=$(wc -l < "$order")
  echo "kept $ok / $tot hap${hap} IDs that exist in FASTA" >&2

  samtools faidx -r "$translated" "$fa" > "$outfa"
  samtools faidx "$outfa"

  echo "✓ wrote $outfa"
  exit 0
fi


# =============================================================================
# Two-hap mode
# This keeps your existing two-hap behavior, but avoids assuming hap1 must exist
# before checking hap2.
# =============================================================================

echo "ℹ two-hap mode for ${prefix}"

# Per-hap lists.
for hap in 1 2; do
  rpt="${hap_rpt[$hap]}"

  ids_assembled_nonlimited "$rpt"   > "tmp.${prefix}.hap${hap}.autosomes.txt"
  ids_sexlimited_assembled "$rpt"   > "tmp.${prefix}.hap${hap}.sexasm.txt"
  ids_sexlimited_unlocalized "$rpt" > "tmp.${prefix}.hap${hap}.sexunloc.txt"

  echo "hap${hap} assembled sex-limited chromosomes: $(wc -l < "tmp.${prefix}.hap${hap}.sexasm.txt")"
done

# Which hap has assembled sex-limited chr(s)?
# If both or neither have assembled Y/W, sex_hap stays 0 and no cross-hap move is done.
has1=$(wc -l < "tmp.${prefix}.hap1.sexasm.txt")
has2=$(wc -l < "tmp.${prefix}.hap2.sexasm.txt")

sex_hap=0
if (( has1 > 0 && has2 == 0 )); then sex_hap=1; fi
if (( has2 > 0 && has1 == 0 )); then sex_hap=2; fi

if (( sex_hap == 0 )); then
  echo "ℹ sex_hap=0 because both haps or neither hap has assembled Y/W"
  echo "ℹ no cross-hap movement of sex-limited unlocalized scaffolds will be done"
  other_hap=0
else
  other_hap=$(( sex_hap == 1 ? 2 : 1 ))
  echo "ℹ sex-limited assembled chromosome hap: hap${sex_hap}"
  echo "ℹ other hap: hap${other_hap}"
fi

# Union of sex-limited unlocalized scaffolds from both haps.
cat "tmp.${prefix}.hap1.sexunloc.txt" "tmp.${prefix}.hap2.sexunloc.txt" \
  | dedup_preserve > "tmp.${prefix}.sexunloc.ALL.txt"

# Build ordering per hap.
for hap in 1 2; do
  autos="tmp.${prefix}.hap${hap}.autosomes.txt"
  sexasm="tmp.${prefix}.hap${hap}.sexasm.txt"
  allids="tmp.${prefix}.hap${hap}.allids.txt"
  order="order.${prefix}.hap${hap}.txt"

  # Start with autosomes + X/Z.
  cat "$autos" | dedup_preserve > "$order"

  # If this is the sex-limited hap, put its assembled Y/W next.
  if [[ $hap -eq $sex_hap && $sex_hap -ne 0 ]]; then
    cat "$sexasm" | dedup_preserve >> "$order"

    # Add sex-limited unlocalized scaffolds that are already present in this hap.
    sort -u "tmp.${prefix}.sexunloc.ALL.txt" > "tmp.${prefix}.all.unloc.sorted"
    sort -u "$allids" > "tmp.${prefix}.hap${hap}.allids.sorted"

    intersect_sorted \
      "tmp.${prefix}.all.unloc.sorted" \
      "tmp.${prefix}.hap${hap}.allids.sorted" >> "$order"
  fi

  # Dedup.
  awk 'NF && !seen[$0]++' "$order" > "tmp.${prefix}.hap${hap}.order.dedup" \
    && mv "tmp.${prefix}.hap${hap}.order.dedup" "$order"

  # If we are the other hap and a sex_hap exists, exclude any sex-limited
  # unlocalized scaffolds from the other hap.
  if [[ $hap -ne $sex_hap && $sex_hap -ne 0 ]]; then
    grep -F -x -v -f "tmp.${prefix}.sexunloc.ALL.txt" "$allids" \
      | grep -F -x -v -f "$order" >> "$order"
  else
    grep -F -x -v -f "$order" "$allids" >> "$order"
  fi
done

# Sequences to move from other_hap → sex_hap.
move_list="tmp.${prefix}.move_from_other.txt"
: > "$move_list"

if [[ $sex_hap -ne 0 ]]; then
  sort -u "tmp.${prefix}.sexunloc.ALL.txt" > "tmp.${prefix}.all.unloc.sorted"
  sort -u "tmp.${prefix}.hap${other_hap}.allids.txt" > "tmp.${prefix}.other.allids.sorted"

  intersect_sorted \
    "tmp.${prefix}.all.unloc.sorted" \
    "tmp.${prefix}.other.allids.sorted" > "$move_list"

  echo "sex-limited unlocalized scaffolds to move from hap${other_hap} to hap${sex_hap}: $(wc -l < "$move_list")"
fi

# Output name suffixes.
sexlbl1="$(get_nonlimited_label "${hap_rpt[1]}")"
[[ -z "$sexlbl1" ]] && sexlbl1="AUTO"

sexlbl2="$(get_nonlimited_label "${hap_rpt[2]}")"
[[ -z "$sexlbl2" ]] && sexlbl2="AUTO"

# Write reordered FASTAs.
for hap in 1 2; do
  infa="${hap_fa[$hap]}"

  if [[ $hap -eq 1 ]]; then
    outfa="${prefix}_hap1.WM.${sexlbl1}.fasta"
  else
    outfa="${prefix}_hap2.WM.${sexlbl2}.fasta"
  fi

  mapped="order.${prefix}.hap${hap}.ok.txt"

  keep_in_fasta "order.${prefix}.hap${hap}.txt" "${infa}.fai" > "$mapped"

  ok=$(wc -l < "$mapped")
  tot=$(wc -l < "order.${prefix}.hap${hap}.txt")
  echo "kept $ok / $tot hap${hap} IDs that exist in FASTA" >&2

  samtools faidx -r "$mapped" "$infa" > "$outfa"

  if [[ $hap -eq $sex_hap && -s "$move_list" ]]; then
    other="${hap_fa[$other_hap]}"
    samtools faidx "$other"
    samtools faidx -r "$move_list" "$other" >> "$outfa"
  fi

  samtools faidx "$outfa"
  echo "✓ wrote $outfa"
done
