#!/bin/bash
#SBATCH--job-name=minimap
#SBATCH--output=/data/hlewin1/VGP_Projects/logs/minimap2/minimap2_Aliteratus_%A.log
#SBATCH--error=/data/hlewin1/VGP_Projects/logs/minimap2/minimap2_Aliteratus_%A.err
#SBATCH--time=03:00:00
##SBATCH--chdir=/scratch/sgable3/WGA_Benchmarking/minimap2
#SBATCH--cpus-per-task=8
#SBATCH--mem=100g
#SBATCH--ntasks=1
#SBATCH --account=grp_mwilsons
#SBATCH --mail-type=all
#SBATCH --mail-user=simone.gable@asu.edu
#SBATCH -p htc
#SBATCH -q public

echo "FairShare Score before job start:"
sshare -U

species_name="Artibeus_lituratus"
accession="GCA_038363095.4"
big_chr="X"
small_chr="Y"
small_chr2="Y2"
echo $species_name

cd /data/hlewin1/VGP_Projects/minimap2/PAR_analysis/chrom_fastas
#srun ~/minimap2-2.28_x64-linux/minimap2 -x asm5 -c --eqx -D -P --dual=no ${species_name}.Ychroms.fasta ${species_name}.Xchroms.fasta \
# -t 8 > /scratch/sgable3/WGA_Benchmarking/minimap2/PAR_analysis/${species_name}_YstoXs.ava.aln.paf       # assembly to assembly/ref alignment
#srun ~/minimap2-2.28_x64-linux/minimap2 -x asm5 --eqx -c --secondary=no ${species_name}.hap2.fasta ${species_name}.hap1.fasta  \
# -t 8 > /scratch/sgable3/WGA_Benchmarking/minimap2/${species_name}_hap2tohap1.ava.aln.paf       # assembly to assembly/ref alignment

srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 -c --eqx  -t 3 ${species_name}_${accession}.hap1.${small_chr}chrom.fasta \
 ${species_name}_${accession}.hap1.${big_chr}chrom.fasta \
 > /data/hlewin1/VGP_Projects/minimap2/PAR_analysis/${species_name}_${accession}_${small_chr}to${big_chr}.aln.paf

srun ~/minimap2-2.29_x64-linux/minimap2 -x asm5 -c --eqx  -t 3 ${species_name}_${accession}.hap1.${small_chr2}chrom.fasta \
${species_name}_${accession}.hap1.${big_chr}chrom.fasta \
 > /data/hlewin1/VGP_Projects/minimap2/PAR_analysis/${species_name}_${accession}_${small_chr2}to${big_chr}.aln.paf

#srun ~/minimap2-2.28_x64-linux/minimap2 -x asm5 -c --eqx  -t 3 ${species_name}.chr9.hap2.fasta ${species_name}.chr9.hap1.fasta \
# > /scratch/sgable3/WGA_Benchmarking/minimap2/${species_name}_chr9_hap2tohap1.aln.paf
echo "FairShare Score after job finishes:"
sshare -U
echo "Job efficiency stats:"

#seff $SLURM_JOB_ID

