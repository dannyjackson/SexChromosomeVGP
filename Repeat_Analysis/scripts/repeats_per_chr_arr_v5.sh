#!/bin/bash
#SBATCH --job-name=repeats_per_chr
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/TE/repeats_per_chr_%A_%a.out
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/TE/repeats_per_chr_%A_%a.err
#SBATCH --array=19
#SBATCH --time=00:30:00
#SBATCH --mem=10G
#SBATCH --cpus-per-task=1
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu
#SBATCH -p htc
#SBATCH -q public

set -euo pipefail

#list_file="/data/hlewin1/VGP_Projects/VGP_freeze_repMasked_hap1_2_accessions.txt"
list_file="/data/hlewin1/VGP_Projects/missing_repeat_spp.txt"
#list_file="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"
bed_dir="/data/hlewin1/VGP_Projects/RepMask_out/RepMasker_BEDs"   # holds BOTH EarlGrey and RepeatMasker BEDs
seq_report_dir="/data/hlewin1/VGP_Projects/seq_report_tsv"
output_dir="/data/hlewin1/VGP_Projects/RepMask_out/repeats_per_chr/v2_summary_TSVs"
script="/data/hlewin1/VGP_Projects/scripts/repeats_calc_per_chr_v7.py"

haplotype="1"

module load mamba
#module load bedtools2-2.31.0-gw
module load bedtools2/2.31.1
# Get line from list file
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$list_file")
genSpeID=$(echo "$line" | awk '{print $1}')
acc=$(echo "$line" | awk '{print $2}')
## For haplotype 2, use the 3rd column:
#acc=$(echo "$line" | awk '{print $3}')

if [[ -z "$genSpeID" || -z "$acc" ]]; then
    echo "ERROR: empty line ${SLURM_ARRAY_TASK_ID} in $list_file" >&2
    exit 1
fi

# GCA<->GCF twin (same number + version), used only if the exact accession isn't found
case "$acc" in
    GCA_*) twin="GCF_${acc#GCA_}" ;;
    GCF_*) twin="GCA_${acc#GCF_}" ;;
    *)     twin="" ;;
esac

########################################
# 1. Find a repeat BED. Search order (first hit wins):
#    EarlGrey exact -> EarlGrey twin -> RepeatMasker exact -> RepeatMasker twin
#      EarlGrey:     <Sp>_<acc>.filteredRepeats.bed
#      RepeatMasker: <Sp>_<acc>_hap<N>.repeatMasker.out.bed
########################################
bed_file=""; bed_acc=""; bed_format=""; tried=()
for fmt in earlgrey rmsk; do
    for a in "$acc" ${twin:+"$twin"}; do
        if [[ "$fmt" == "earlgrey" ]]; then
            p="${bed_dir}/${genSpeID}_${a}.filteredRepeats.bed"
        else
            p="${bed_dir}/${genSpeID}_${a}_hap${haplotype}.repeatMasker.out.bed"
        fi
        tried+=("$p")
        if [[ -s "$p" ]]; then bed_file="$p"; bed_acc="$a"; bed_format="$fmt"; break 2; fi
    done
done

########################################
# 2. Find seq_report (exact accession, then twin)
########################################
seq_report_file=""
for a in "$acc" ${twin:+"$twin"}; do
    p="${seq_report_dir}/${genSpeID}_${a}.hap${haplotype}_seq_report.tsv"
    if [[ -s "$p" ]]; then seq_report_file="$p"; break; fi
done

if [[ -z "$bed_file" || -z "$seq_report_file" ]]; then
    echo "ERROR: Missing repeat BED or seq_report for $genSpeID $acc" >&2
    [[ -z "$bed_file" ]] && printf '  Tried BED: %s\n' "${tried[@]}" >&2
    [[ -z "$seq_report_file" ]] && echo "  Tried seq_report: ${seq_report_dir}/${genSpeID}_${acc}.hap${haplotype}_seq_report.tsv${twin:+ (and $twin)}" >&2
    exit 1
fi

########################################
# 3. Skip only if an output exists AND it came from the same annotation.
#    (A species run earlier with RepeatMasker is re-run once its EarlGrey BED appears.)
#    Annotation is column 4 of the output TSV; outputs are written .tmp -> rename.
########################################
out_tsv="${output_dir}/${genSpeID}_${bed_acc}_hap${haplotype}_perchr_repeats_bedtools.tsv"
if [[ -s "$out_tsv" ]]; then
    prev_format=$(awk -F'\t' 'NR==2{print $4; exit}' "$out_tsv")
    if [[ "$prev_format" == "$bed_format" ]]; then
        echo "SKIP: $out_tsv already exists ($bed_format)"
        exit 0
    fi
    echo "RERUN: existing output is '${prev_format:-unknown}', now using $bed_format"
fi

########################################
# 4. Run (explicit format: Python fails if the file's columns don't match it)
########################################
echo "Processing $bed_file ($bed_format) with $seq_report_file"
python3 "$script" "$bed_file" "$seq_report_file" "$output_dir" \
    --haplotype "hap${haplotype}" --include_families --bed_format "$bed_format"
