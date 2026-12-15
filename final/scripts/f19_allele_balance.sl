#!/bin/bash -e
#SBATCH --job-name=f19_ab
#SBATCH --account=uow04177
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%A_%a.out
# allele balance per fly at sites with 6-8 reads (same depth for every fly), first 20 mb of the longest contig
# both_alleles = share of sites with reads for both alleles, minor_1read = share of those where the minor allele is one read
# a second dna source in a fly gives more both-allele sites and more single-read minors
# array index: 1 = hilli, 2 = stygia
cd "${SLURM_SUBMIT_DIR}"
set -o pipefail
E=/nesi/project/uow04177/${USER}/conda_envs/ch2_zarr/bin
[ ${SLURM_ARRAY_TASK_ID} = 1 ] && { SP=hilli; REF=01_hilli_masked; } || { SP=stygia; REF=03_stygia_masked; }
mkdir -p ab
C=$(awk '$2 > m {m = $2; c = $1} END {print c}' ref/${REF}.fa.fai)
sed "s#^#bam/${REF}/#; s#\$#.bam#" lists/${SP}.txt > ab/${SP}.bams
${E}/bcftools mpileup -f ref/${REF}.fa -r ${C}:1-20000000 -b ab/${SP}.bams -a AD -q 20 -Q 20 -d 200 -Ou 2> /dev/null \
  | ${E}/bcftools view -i 'N_ALT >= 1' -Ou | ${E}/bcftools query -f '[%AD\t]\n' \
  | awk -F'\t' -v OFS='\t' -v N=$(wc -l < lists/${SP}.txt) '{for (i = 1; i <= N; i++) {split($i, a, ","); d = a[1] + a[2];
      if (d >= 6 && d <= 8) {tot[i]++; if (a[1] > 0 && a[2] > 0) {t[i]++; if (a[1] == 1 || a[2] == 1) o[i]++}}}}
    END {for (i = 1; i <= N; i++) print i, tot[i], (tot[i] ? t[i] / tot[i] : "nan"), (t[i] ? o[i] / t[i] : "nan")}' \
  | paste lists/${SP}.txt - | awk -v OFS='\t' 'BEGIN {print "sample", "i", "sites_6_8_reads", "both_alleles", "minor_1read"} {print}' > ab/${SP}.tsv
cat ab/${SP}.tsv
