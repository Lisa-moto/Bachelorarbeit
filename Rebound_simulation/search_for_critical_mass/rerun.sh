#!/bin/bash
#SBATCH --job-name=toi178_moon_rerun
#SBATCH --partition=compute
#SBATCH --time=14-00:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --requeue
#SBATCH --output=logs_rerun/rerun_%A_%a.out
#SBATCH --error=logs_rerun/rerun_%A_%a.err
#SBATCH --mail-type=FAIL,TIME_LIMIT,REQUEUE
#SBATCH --mail-user=lisa-marie.imhof@student.uni-tuebingen.de

cd "$SLURM_SUBMIT_DIR"

module load devel/miniforge
conda activate main

export OMP_NUM_THREADS=1

RERUN_FILE=/pfs/10/project/bw16g002/Lisa/Masterarbeit/critical_mass_search/rerun_indices.txt

# Task-ID -> echter a-Index (Zeile TASK_ID+1 der Datei)
A_INDEX=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$RERUN_FILE")

if [ -z "$A_INDEX" ]; then
    echo "Kein a-Index fuer Task $SLURM_ARRAY_TASK_ID gefunden" >&2
    exit 1
fi

echo "Task $SLURM_ARRAY_TASK_ID -> a_index=$A_INDEX"
python -u main_sim.py "$A_INDEX"