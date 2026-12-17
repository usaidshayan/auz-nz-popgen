#!/bin/bash -e
#SBATCH --job-name=f15_kestrel
#SBATCH --account=uow04177
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=logs/%x_%A_%a.out
# kinship from gls with kestrel (malariagen). snps with 0.05 <= af <= 0.95, ~100k kept at random (seed 1)
# array index = line in lists/sets.tsv
cd "${SLURM_SUBMIT_DIR}"
set -o pipefail
module purge
module load Python/3.11.6-foss-2023a
E=/nesi/project/uow04177/${USER}/conda_envs/ch2_zarr/bin
K=/nesi/project/uow04177/${USER}/tools/kestrel_env/bin/kestrel
read TAG REF LIST <<< "$(sed -n "${SLURM_ARRAY_TASK_ID}p" lists/sets.tsv)"
mkdir -p kestrel
NV=$(${E}/bcftools view -H -i 'INFO/AF >= 0.05 && INFO/AF <= 0.95' gl/${TAG}/${TAG}.bcf | wc -l)
${E}/bcftools view -i 'INFO/AF >= 0.05 && INFO/AF <= 0.95' gl/${TAG}/${TAG}.bcf \
  | awk -v p=$(awk -v n=${NV} 'BEGIN {print (n > 100000 ? 100000 / n : 1)}') 'BEGIN {srand(1)} /^#/ || rand() < p' > kestrel/${TAG}.vcf
echo "${TAG}: ${NV} snps pass af, $(grep -vc '^#' kestrel/${TAG}.vcf) kept"
${K} kestrel/${TAG}.vcf kestrel/${TAG}.tsv -t GL
rm -f kestrel/${TAG}.vcf
