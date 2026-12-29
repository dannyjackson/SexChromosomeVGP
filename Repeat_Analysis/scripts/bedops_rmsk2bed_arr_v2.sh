#!/bin/bash
#SBATCH --job-name=bedops
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/TE/rmsk_to_bed_%A_%a.out
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/TE/rmsk_to_bed_%A_%a.err
#SBATCH --array=25 # 581
#SBATCH --time=00:30:00
#SBATCH --mem=25G
#SBATCH --cpus-per-task=8
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu
#SBATCH -p htc
#SBATCH -q public

module load mamba
source activate bedops

# Paths and module setup
#path_to_genomes="/data/hlewin1/VGP_Projects/genomes"
#list_file="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"
list_file="/data/hlewin1/VGP_Projects/missing_repeat_spp.txt"
rmsk_out_dir="/data/hlewin1/VGP_Projects/RepMask_out/RepeatMasker_outfiles"

rmsk_bed_out="/data/hlewin1/VGP_Projects/RepMask_out/RepMasker_BEDs"

# Read the line corresponding to the SLURM_ARRAY_TASK_ID
line=$(sed -n "${SLURM_ARRAY_TASK_ID}"p $list_file | cut -c 1-)

# Parse the genome species ID and accession number from the line
genSpeID=$(echo $line | awk '{print $1}')
accession_hap1=$(echo $line | awk '{print $2}')
accession_hap2=$(echo $line | awk '{print $3}')

cd $rmsk_out_dir

#pigz -d ${genSpeID}_${accession_hap1}_hap1.repeatModeler.out.gz &&

rmsk2bed --keep-header < "${genSpeID}_${accession_hap1}_hap1.repeatModeler.out" \
> $rmsk_bed_out/"${genSpeID}_${accession_hap1}_hap1.repeatMasker.out.bed" &&

pigz -p 4 ${genSpeID}_${accession_hap1}_hap1.repeatModeler.out &&

echo "${genSpeID}" 
echo "Converted RepMasker *.out to BED for hap 1" &&
pigz -d ${genSpeID}_${accession_hap2}_hap2.repeatModeler.out.gz &&
if [ -f "${genSpeID}_${accession_hap2}_hap2.repeatModeler.out" ]; then
    rmsk2bed --keep-header < "${genSpeID}_${accession_hap2}_hap2.repeatModeler.out" \
> $rmsk_bed_out/"${genSpeID}_${accession_hap2}_hap2.repeatMasker.out.bed"
fi &&

echo "Coverted RepMasker *.out to BED for hap 2" &&

pigz -p 4 ${genSpeID}_${accession_hap2}_hap2.repeatModeler.out
