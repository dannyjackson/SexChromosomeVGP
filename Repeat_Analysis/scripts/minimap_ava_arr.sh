#!/bin/bash
#SBATCH --job-name=minimap
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/minimap2/minimap2_VGP_ava_%A.%a.log
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/minimap2/minimap2_VGP_ava_%A.%a.err
#SBATCH --time=08:00:00
##SBATCH --chdir=/scratch/sgable3/WGA_Benchmarking/minimap2
#SBATCH --cpus-per-task=16
#SBATCH --mem=150g
#SBATCH --ntasks=1
#SBATCH --array=600
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu
#SBATCH --account=grp_mwilsons
#SBATCH -p public
#SBATCH -q public

echo "FairShare Score before job start:"
sshare -U

#species_list=("Molossus_nigricans" "Tiliqua_scincoides_GCA_035046495.1_hap2" "Desmodus_rotundus" "Epinephelus_rankini" "Mixophyes_fleayi" "Podocnemis_expansa")

#species_list="/data/hlewin1/VGP_Projects/CEC_projects/archelosaur_WGA_list.txt"
species_list="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"

# Load species list from file
#mapfile -t species_list < "/data/hlewin1/Myobatrachid_Chr_Analysis/windowmasker_arr_list.txt"

# Read the line corresponding to the SLURM_ARRAY_TASK_ID
line=$(sed -n "${SLURM_ARRAY_TASK_ID}"p $species_list | cut -c 1-)

# Parse the genome species ID and accession number from the line
species_name=$(echo $line | awk '{print $1}')
accession_hap1=$(echo $line | awk '{print $2}')
accession_hap2=$(echo $line | awk '{print $3}')
haplotype="1"

echo ${species_name}

cd /data/hlewin1/VGP_Projects/genomes
#srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 -c --eqx -D -P --dual=no ${species_name}.Ychroms.fasta ${species_name}.Xchroms.fasta \
# -t 12 > /scratch/sgable3/WGA_Benchmarking/minimap2/PAR_analysis/${species_name}_YstoXs.ava.aln.paf       # assembly to assembly/ref alignment
srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 --eqx -c --secondary=no -I 6G ${species_name}_${accession_hap2}_hap2.fasta  ${species_name}_${accession_hap1}_hap1.fasta  \
 -t 16 > /data/hlewin1/VGP_Projects/minimap2/${species_name}_hap2_${accession_hap2}_tohap1_${accession_hap1}.ava.aln.paf       # assembly to assembly/ref alignment

#srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 --eqx -c --secondary=no -I 6 ${species_name}.hap2.cur.20260203.fasta  ${species_name}.hap1.cur.20260203.fasta  \
# -t 16 > /data/hlewin1/VGP_Projects/minimap2/${species_name}_hap2tohap1.ava.aln.paf	  # assembly to assembly/ref alignment

# Tiliqua_scincoides_GCA_035046505.1_hap1.fasta
#~/minimap2-2.29_x64-linux/minimap2 -t 16 -x asm20 --eqx -c --secondary=no -I 6G ${species_name}.fasta Cryptoblepharus.dual-scaf.hap1.fasta  \
# > /data/hlewin1/VGP_Projects/minimap2/Tiliqua.hap2_to_Cryptoblepharus.hap1.ava.aln_v2.paf	  # species to different species/ref alignment

## Split by macro & microchromosomes:
#srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 --eqx -c --secondary=no -I 6 ${species_name}.macrochrs.hap2.fasta ${species_name}.macrochrs.hap1.fasta  \
# -t 20 > /scratch/sgable3/WGA_Benchmarking/minimap2/${species_name}_macrochrs_hap2tohap1.ava.aln.paf

#srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 --eqx -c --secondary=no -I 6 ${species_name}.microchrs.hap2.fasta ${species_name}.microchrs.hap1.fasta  \
# -t 20 > /scratch/sgable3/WGA_Benchmarking/minimap2/${species_name}_microchrs_hap2tohap1.ava.aln.paf
