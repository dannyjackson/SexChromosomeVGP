#!/bin/bash
#SBATCH --job-name=minimap
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/minimap2/minimap2_sex_chrs_%A.%a.log
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/minimap2/minimap2_sex_chrs_%A.%a.err
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=60g
#SBATCH --ntasks=1
#SBATCH --array=255          # Update this to match number of lines in your accession list
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu
#SBATCH --account=grp_mwilsons
#SBATCH -p htc
#SBATCH -q public

set -euo pipefail

echo "FairShare Score before job start:"
sshare -U

module load mamba
source activate seqkit

GENOME_DIR="/data/hlewin1/VGP_Projects/genomes"
SEQ_REPORT_DIR="/data/hlewin1/VGP_Projects/seq_report_tsv"
PAF_DIR="/data/hlewin1/VGP_Projects/minimap2/PAR_analysis/"
CHR_FASTA_DIR="${PAF_DIR}/chrom_fastas"

mkdir -p "$PAF_DIR" "$CHR_FASTA_DIR"

species_list="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"

# Read the line corresponding to this SLURM array task.
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$species_list")

if [[ -z "${line}" ]]; then
  echo "ERROR: No line found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID} in ${species_list}" >&2
  exit 1
fi

# Parse TSV: species hap1_accession [optional hap2_accession]
species_name=$(awk -F'\t' '{print $1}' <<< "$line")
accession_hap1=$(awk -F'\t' '{print $2}' <<< "$line")
accession_hap2=$(awk -F'\t' '{print $3}' <<< "$line")

if [[ -z "${species_name:-}" || -z "${accession_hap1:-}" ]]; then
  echo "ERROR: Expected at least 2 columns: species_name accession_hap1 [accession_hap2]" >&2
  echo "Problem line: $line" >&2
  exit 1
fi

# Treat blank/NA/null/. as no hap2
accession_hap2_lower=$(echo "${accession_hap2:-}" | tr '[:upper:]' '[:lower:]')

if [[ -z "${accession_hap2:-}" || "$accession_hap2_lower" == "na" || "$accession_hap2_lower" == "null" || "$accession_hap2_lower" == "none" || "$accession_hap2" == "." ]]; then
  has_hap2=false
  accession_hap2=""
else
  has_hap2=true
fi

echo "Species: $species_name"
echo "Hap1 accession: $accession_hap1"

if [[ "$has_hap2" == true ]]; then
  echo "Hap2 accession: $accession_hap2"
else
  echo "Hap2 accession: none provided; will search hap1 only"
fi

# accession-aware seq report names
hap1_report="${SEQ_REPORT_DIR}/${species_name}_${accession_hap1}.hap1_seq_report.tsv"

# accession-aware genome FASTA names
hap1_fasta="${GENOME_DIR}/${species_name}_${accession_hap1}_hap1.fasta"

required_files=("$hap1_report" "$hap1_fasta")

if [[ "$has_hap2" == true ]]; then
  hap2_report="${SEQ_REPORT_DIR}/${species_name}_${accession_hap2}.hap2_seq_report.tsv"
  hap2_fasta="${GENOME_DIR}/${species_name}_${accession_hap2}_hap2.fasta"

  required_files+=("$hap2_report" "$hap2_fasta")
else
  hap2_report=""
  hap2_fasta=""
fi

for f in "${required_files[@]}"; do
  if [[ ! -s "$f" ]]; then
    echo "ERROR: Missing or empty file: $f" >&2
    exit 1
  fi
done

# List of sex chromosomes
SEX_LIMITED_CHR=("Y" "W" "Y1" "Y2" "Y3" "Y4" "Y5")
NON_LIMITED_SEX_CHR=("X" "Z" "X1" "X2" "X3" "X4" "X5" "Z1" "Z2")

# Bash associative arrays:
# chr_fasta[X]=path/to/extracted_X.fasta
# chr_hap[X]=1 or 2
# chr_seq_accession[X]=CM... or NC...
declare -A chr_fasta
declare -A chr_hap
declare -A chr_seq_accession

# Helper function to find and extract chromosome
extract_chr() {
  local chr="$1"
  local hap="$2"
  local report="$3"
  local fasta="$4"
  local assembly_accession="$5"

  local output_fasta="${CHR_FASTA_DIR}/${species_name}_${assembly_accession}.hap${hap}.${chr}chrom.fasta"
  local tmp_fasta="${output_fasta}.tmp"

  local accession=""
  local col_label=""
  local col_num=""

  # Try GenBank accession column 7 first, then RefSeq accession column 10.
  for col_info in "GenBank:7" "RefSeq:10"; do
    col_label="${col_info%%:*}"
    col_num="${col_info##*:}"

    accession=$(awk -F'\t' -v chr="$chr" -v col="$col_num" '
      NR > 1 && $4 == chr && $11 == "assembled-molecule" {
        print $col
        exit
      }
    ' "$report")

    if [[ -z "$accession" || "$accession" == "na" || "$accession" == "NA" || "$accession" == "null" ]]; then
      continue
    fi

    echo "Trying ${col_label} accession for ${species_name} hap${hap} ${chr}: ${accession}"

    seqkit grep -p "$accession" "$fasta" --threads 3 > "$tmp_fasta" || true

    if [[ -s "$tmp_fasta" ]]; then
      mv "$tmp_fasta" "$output_fasta"

      echo "Extracted ${chr} from hap${hap} for ${species_name}"
      echo "  Assembly accession: ${assembly_accession}"
      echo "  Sequence accession: ${accession}"
      echo "  Output FASTA: ${output_fasta}"

      chr_fasta["$chr"]="$output_fasta"
      chr_hap["$chr"]="$hap"
      chr_seq_accession["$chr"]="$accession"

      return 0
    else
      rm -f "$tmp_fasta"
      echo "No FASTA match for ${col_label} accession ${accession}" >&2
    fi
  done

  echo "Did not extract ${chr} from hap${hap} for ${species_name}" >&2
  return 1
}

found_chrs=()

# First check haplotype 1 for all sex chromosomes
for chr in "${SEX_LIMITED_CHR[@]}" "${NON_LIMITED_SEX_CHR[@]}"; do
  if extract_chr "$chr" 1 "$hap1_report" "$hap1_fasta" "$accession_hap1"; then
    found_chrs+=("$chr")
  fi
done

# Check hap2 only if provided and only if a chromosome was not found in hap1
if [[ "$has_hap2" == true ]]; then
  for chr in "${SEX_LIMITED_CHR[@]}" "${NON_LIMITED_SEX_CHR[@]}"; do
    if [[ ! " ${found_chrs[*]} " =~ " ${chr} " ]]; then
      if extract_chr "$chr" 2 "$hap2_report" "$hap2_fasta" "$accession_hap2"; then
        found_chrs+=("$chr")
      fi
    fi
  done
else
  echo "No hap2 provided; skipping hap2 chromosome search."
fi

echo "Found sex chromosomes for ${species_name}: ${found_chrs[*]:-none}"

# Stop if complex sex chromosome system detected
if [[ "${#found_chrs[@]}" -gt 2 ]]; then
  echo "Complex sex chromosome system (${found_chrs[*]}) detected for ${species_name}. Stopping for manual alignment."
  exit 0
fi

# Continue with minimap2 alignment if exactly two sex chromosomes found
if [[ "${#found_chrs[@]}" -eq 2 ]]; then

  big_chr=""
  small_chr=""

  for chr in "${found_chrs[@]}"; do
    if [[ " ${NON_LIMITED_SEX_CHR[*]} " =~ " ${chr} " ]]; then
      big_chr="$chr"
    elif [[ " ${SEX_LIMITED_CHR[*]} " =~ " ${chr} " ]]; then
      small_chr="$chr"
    fi
  done

  if [[ -n "$big_chr" && -n "$small_chr" ]]; then

    small_fasta="${chr_fasta[$small_chr]}"
    big_fasta="${chr_fasta[$big_chr]}"

    small_hap="${chr_hap[$small_chr]}"
    big_hap="${chr_hap[$big_chr]}"

    if [[ "$small_hap" == "1" ]]; then
      small_assembly_accession="$accession_hap1"
    else
      small_assembly_accession="$accession_hap2"
    fi

    if [[ "$big_hap" == "1" ]]; then
      big_assembly_accession="$accession_hap1"
    else
      big_assembly_accession="$accession_hap2"
    fi

    pair_id="${species_name}_${small_assembly_accession}_hap${small_hap}_${small_chr}_to_${big_assembly_accession}_hap${big_hap}_${big_chr}"
    out_paf="${PAF_DIR}/${pair_id}.aln.paf"

    echo "Running minimap2 alignment for ${species_name}: ${small_chr} vs ${big_chr}"
    echo "  ${small_chr} FASTA: ${small_fasta}"
    echo "  ${big_chr} FASTA: ${big_fasta}"
    echo "  Output PAF: ${out_paf}"

    srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 -c --eqx -t 8 \
      "$small_fasta" \
      "$big_fasta" \
      > "$out_paf"

  else
    echo "Chromosome pairing unclear for ${species_name}. Found: ${found_chrs[*]}"
  fi

else
  echo "Did not find exactly two sex chromosomes for ${species_name}. Found: ${found_chrs[*]:-none}"
fi

echo "FairShare Score after job finishes:"
sshare -U

