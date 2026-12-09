#!/bin/bash
#SBATCH --job-name=toi178_moon_test
#SBATCH --partition=compute
#SBATCH --time=14-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --array=0-2
#SBATCH --requeue
#SBATCH --output=logs_planet_d/test_%A_%a.out
#SBATCH --error=logs_planet_d/test_%A_%a.err
#SBATCH --mail-type=FAIL,TIME_LIMIT,REQUEUE,END
#SBATCH --mail-user=lisa-marie.imhof@student.uni-tuebingen.de

cd "$SLURM_SUBMIT_DIR"

module load devel/miniforge
conda activate main

export OMP_NUM_THREADS=1
python -u test_planet_d.py "${SLURM_ARRAY_TASK_ID}"