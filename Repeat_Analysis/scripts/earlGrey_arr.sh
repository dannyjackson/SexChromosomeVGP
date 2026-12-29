#!/bin/bash
#SBATCH --job-name=earlgrey
#SBATCH --array=14-15
#SBATCH -t 07-00:00
#SBATCH --output=/data/hlewin1/VGP_Projects/logs/TE/earlgrey_%A.%a.out
#SBATCH --error=/data/hlewin1/VGP_Projects/logs/TE/earlgrey_%A.%a.err
#SBATCH --mem=250G
#SBATCH -c 24
#SBATCH -p public
#SBATCH -q public
##SBATCH --account=grp_mwilsons
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu

## Phx/Sol
#module load perl-bioperl-1.7.6-gcc-12.1.0
module load mamba
#source activate earlgrey
source activate earlgrey7
#module load perl-5.38.0-az

#species_name=$(sed -n "$SLURM_ARRAY_TASK_ID"p /scratch/sgable3/TE/aDNA_earlGrey_list.txt )
#list_file="/data/hlewin1/VGP_Projects/VGP_freeze_v1.3_hap12_accessions.txt"
#list_file="/data/hlewin1/VGP_Projects/Phase2_VGP_squamates_accessions.tsv"
list_file="/data/hlewin1/VGP_Projects/missing_repeat_spp.txt"
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$list_file")
species_name=$(echo "$line" | awk '{print $1}')
genbank_acc_hap1=$(echo "$line" | awk '{print $2}')
genbank_acc_hap2=$(echo "$line" | awk '{print $3}')
#species_name="Eudromia_elegans_GCA_047922985.1_hap1"
#species_list=("Pseudacris_triseriata_GCA_053478255.1_hap1" "Pseudacris_triseriata_hap2" "Xantusia_vigilis_GCA_051940855.1_hap1" "Anniella_stebbinsi_GCA_051312515.2_hap1" "Cryptoblepharus_egeriae_GCA_030015325.2_hap1" "Gavialis_gangeticus_GCA_030020295.1_hap1")
#species_name=${species_list[$SLURM_ARRAY_TASK_ID]}

genome_dir="/data/hlewin1/VGP_Projects/genomes"
#genome_dir="/scratch/sgable3/TE/genomes"
out_dir="/data/hlewin1/VGP_Projects/earlGrey"

echo ${species_name}
cd $out_dir

earlGrey -g $genome_dir/${species_name}_${genbank_acc_hap1}_hap1.fasta -s ${species_name}_${genbank_acc_hap1} -o $out_dir -t 24 -c yes -m yes -d yes -e yes
#earlGrey -g $genome_dir/${species_name}_${genbank_acc_hap2}_hap2.fasta -s ${species_name}_${genbank_acc_hap2} -o $out_dir -t 24 -c yes -m yes -d yes -e yes
