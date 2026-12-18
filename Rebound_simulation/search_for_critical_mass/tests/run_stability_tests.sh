#!/bin/bash
#SBATCH --job-name=moon_stability_test
#SBATCH --partition=compute
#SBATCH --time=14-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2gb
#SBATCH --array=0-17
#SBATCH --requeue
#SBATCH --output=logs_stab_test/test_%A_%a.out
#SBATCH --error=logs_stab_test/test_%A_%a.err
#SBATCH --mail-type=FAIL,TIME_LIMIT,REQUEUE,END
#SBATCH --mail-user=lisa-marie.imhof@student.uni-tuebingen.de

cd "$SLURM_SUBMIT_DIR"

module load devel/miniforge
conda activate main

export OMP_NUM_THREADS=1
python -u stability_test.py $SLURM_ARRAY_TASK_ID