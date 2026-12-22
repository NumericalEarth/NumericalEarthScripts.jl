#!/bin/bash
#SBATCH --partition=mit_normal_gpu
#SBATCH --gres=gpu:h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out

# One Slurm job of the historical run `experiments/<name>.jl` (the partition and the GPU are ORCD's), submitted from its run
# directory as
#
#     REPOSITORY=<this repository> sbatch --job-name=<name> <this repository>/launch/historical.sbatch
#
# with Julia 1.12, `JULIA` (default `julia +1.12`): on 1.13 the coupler's flux kernel does not compile for the GPU. The
# run stops an hour before the job's time limit, checkpoints, and submits the next job, which picks it up.

repository=$REPOSITORY
julia=${JULIA:-julia +1.12}

export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export JULIA_NUM_PRECOMPILE_TASKS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export WALL_TIME_LIMIT=$(( 5 * 3600 ))

nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader

$julia --project=$repository -e 'using Pkg; Pkg.precompile()'
$julia --project=$repository $repository/experiments/$SLURM_JOB_NAME.jl

if grep -q "exceeds wall time limit" $SLURM_JOB_NAME-$SLURM_JOB_ID.out; then
    sbatch --job-name=$SLURM_JOB_NAME $repository/launch/historical.sbatch
fi
