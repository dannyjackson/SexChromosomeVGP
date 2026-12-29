#!/bin/bash
#SBATCH --job-name=scinkd_vgp
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/scinkd2_VGP.%A.%a.log
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/scinkd2_VGP.%A.%a.err
#SBATCH -t 04:00:00
#SBATCH -p htc
#SBATCH -q public
#SBATCH --cpus-per-task=24
#SBATCH --mem=50g
##SBATCH --ntasks=2
#SBATCH --array=594 # Update this range based on the number of species
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu


module purge
module load mamba
#source activate seqkit

#mapfile -t species_list < "/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"
list_file="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$list_file")

read -r species_name hap1_accession hap2_accession <<< "$line"

echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
echo "line=${line}"
echo "species_name=${species_name}"
echo "hap1_accession=${hap1_accession}"
echo "hap2_accession=${hap2_accession}"

GENOME_DIR="/data/hlewin1/VGP_Projects/genomes"
OUT_DIR="/data/hlewin1/VGP_Projects/SCINKD_dirs_out"
SEQ_REPORT_DIR="/data/hlewin1/VGP_Projects/seq_report_tsv"
cd "$GENOME_DIR"

# Loop over haplo values (1 and 2) for each species
#for haplo in 1 2; do
#    input_file="${species_name}.hap${haplo}.allScaffs.fasta"
#    header_file="${species_name}_hap${haplo}_headers.txt"
#    output_file="${species_name}.hap${haplo}.fasta"
#
#    if [[ -f ${input_file} && -f ${header_file} ]]; then
#        srun seqkit grep -n -f ${header_file} ${input_file} -o ${output_file} --threads 24
#    else
#        echo "Warning: Missing file(s) for haplo ${haplo} of species ${species_name}" >&2
#    fi
#done

#source deactivate

source activate scinkd2

echo ${species_name}

prefix="${species_name}"

mkdir -p $OUT_DIR/${species_name}_SCINKD
#module load samtools-1.21-gcc-12.1.0

module load samtools-1.17-xb

#bgzip -k ${species_name}_${hap1_accession}_hap1.fasta -o ${prefix}.hap1.fasta.gz && bgzip -k ${species_name}_${hap2_accession}_hap2.fasta -o ${prefix}.hap2.fasta.gz && 

#mv ${prefix}.hap1.fasta.gz  $OUT_DIR/${species_name}_SCINKD/

#mv ${prefix}.hap2.fasta.gz $OUT_DIR/${species_name}_SCINKD/

cd "$OUT_DIR/${species_name}_SCINKD"


#samtools faidx ${prefix}.hap1.fasta.gz && samtools faidx ${prefix}.hap2.fasta.gz 

# -----------------------------
# Derive SCINKD resource settings
# -----------------------------

total_cpus="${SLURM_CPUS_PER_TASK:-1}"

# SCINKD per-job threads = total CPUs / 2
per_job_threads=$(( total_cpus / 2 ))

# Memory requested in the job script, in GB.
# Set this to match: #SBATCH --mem=45g
total_mem_gb=50

# SCINKD per-job memory = (total memory - 2 GB buffer) / 2
per_job_memory_gb=$(( (total_mem_gb - 2) / 2 ))

# Create the config.json file dynamically
cat <<EOL > ~/SCINKD/config_${species_name}.json
{
    "per_job_threads": ${per_job_threads},
    "per_job_memory": ${per_job_memory_gb},
    "ChrNum": 16,
    "prefix": "${prefix}"
}
EOL

snakemake --use-conda -c 24 --rerun-incomplete --nolock -j 2 \
  -s ~/SCINKD/SCINKD.v2.2.4.BIG.snakefile \
  --configfile ~/SCINKD/config_${species_name}.json

