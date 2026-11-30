#!/bin/bash -e
#SBATCH --job-name=f04_pca
#SBATCH --account=uow04177
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=logs/%x_%A_%a.out
# pcangsd on the full snp set and each subset, same command and filters for all (maf >= 0.05)
# array index = line in lists/sets.tsv
cd "${SLURM_SUBMIT_DIR}"
GL=/nesi/project/uow04177/${USER}/conda_envs/ch2_gl
read TAG REF LIST <<< "$(sed -n "${SLURM_ARRAY_TASK_ID}p" lists/sets.tsv)"
[ -s pca/${TAG}/subsets.tsv ] || ${GL}/bin/python scripts/f04_subsets.py ${TAG} ${REF}
for V in full rand10_r1 rand10_r2 rand10_r3 gbs18k_r1 gbs18k_r2 gbs18k_r3 norep; do
  O=pca/${TAG}/${V}
  [ -s ${O}.pcs.tsv ] && continue
  ${GL}/bin/pcangsd -b ${O}.beagle.gz -o ${O} -t ${SLURM_CPUS_PER_TASK} --maf 0.05 --admix --inbreed-samples > ${O}.pcangsd.out 2>&1
  ${GL}/bin/python scripts/f04_cov2pcs.py ${O} ${LIST} | head -1
done
