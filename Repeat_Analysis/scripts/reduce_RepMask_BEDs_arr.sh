#!/usr/bin/env bash
#SBATCH --job-name=reduce_beds
#SBATCH --array=25	#282,330,218,327,214,298,299,557,371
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
IN_DIR="/data/hlewin1/VGP_Projects/RepMask_out/RepMasker_BEDs"

log(){ printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" >&2; }

# Read the line corresponding to the SLURM_ARRAY_TASK_ID
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SPECIES_FILE" | tr -d '\r')
[[ -n "$line" ]] || { log "ERROR: no line $SLURM_ARRAY_TASK_ID in $SPECIES_FILE"; exit 1; }

# Parse tab/whitespace-delimited columns:
# col1 = species ID, col2 = hap1 accession, col3 = optional hap2 accession
read -r genSpeID accession_hap1 accession_hap2 extra <<< "$line"

# ---- hap1 (required) --------------------------------------------------------
shopt -s nullglob
hap1_matches=( "${IN_DIR}/${genSpeID}_${accession_hap1}_hap1.repeatMasker"*.bed* )
shopt -u nullglob

if [[ ${#hap1_matches[@]} -eq 0 ]]; then
  log "ERROR: no hap1 BED found for ${genSpeID} (${accession_hap1})"
  exit 1
fi
if [[ ${#hap1_matches[@]} -gt 1 ]]; then
  log "WARNING: multiple hap1 BED matches for ${genSpeID}, using first:"
  printf '  %s\n' "${hap1_matches[@]}" >&2
fi

log "reducing hap1: ${hap1_matches[0]}"
./reduce_filter_repeatBEDs.sh one "${hap1_matches[0]}"

# ---- hap2 (only if an accession is listed AND a non-empty BED exists) ------
if [[ -n "${accession_hap2:-}" ]]; then
  shopt -s nullglob
  hap2_matches=( "${IN_DIR}/${genSpeID}_${accession_hap2}_hap2.repeatMasker"*.bed* )
  shopt -u nullglob

  if [[ ${#hap2_matches[@]} -eq 0 ]]; then
    log "no hap2 BED found for ${genSpeID} (${accession_hap2}) -- skipping hap2"
  else
    if [[ ${#hap2_matches[@]} -gt 1 ]]; then
      log "WARNING: multiple hap2 BED matches for ${genSpeID}, using first:"
      printf '  %s\n' "${hap2_matches[@]}" >&2
    fi
    hap2_file="${hap2_matches[0]}"
    if [[ -s "$hap2_file" ]]; then
      log "reducing hap2: $hap2_file"
      ./reduce_filter_repeatBEDs.sh one "$hap2_file"
    else
      log "hap2 BED exists but is empty -- skipping: $hap2_file"
    fi
  fi
else
  log "no hap2 accession listed for ${genSpeID} -- skipping hap2"
fi

log "done."
