#!/usr/bin/env bash
#SBATCH --job-name=reduce_beds
#SBATCH --array=19                # keep in sync with N_TASKS below
#SBATCH --cpus-per-task=4
#SBATCH --mem=25G
#SBATCH --time=01:00:00
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/TE/reduce_beds_%A_%a.out
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/TE/reduce_beds_%A_%a.err
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu
#SBATCH -p htc
#SBATCH -q public

set -euo pipefail
cd /data/hlewin1/VGP_Projects/scripts

#SPECIES_FILE="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"
SPECIES_FILE="/data/hlewin1/VGP_Projects/missing_repeat_spp.txt"

IN_DIR="/data/hlewin1/VGP_Projects/earlGrey"
OUT_DIR="/data/hlewin1/VGP_Projects/RepMask_out/RepMasker_BEDs_compressed"

# Read the line corresponding to the SLURM_ARRAY_TASK_ID
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SPECIES_FILE" | tr -d '\r')

# Parse tab/whitespace-delimited columns:
# col1 = species ID, col2 = hap1 accession, col3 = optional hap2 accession
read -r genSpeID accession_hap1 accession_hap2 extra <<< "$line"

# same matching rule as reduce_filter_repeatBEDs.sh's species_of(): full
# pre-accession token, case-insensitive, exact match (not substring)
./reduce_earlGrey_GFFs.sh $IN_DIR/${genSpeID}_${accession_hap1}_EarlGrey/*_summaryFiles/*.gff

