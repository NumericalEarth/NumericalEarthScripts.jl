#!/bin/bash
# One run of the historical simulation `experiments/<name>.jl` on GPU <gpu> of a machine without a scheduler, started from its run
# directory as
#
#     nohup <this repository>/launch/historical.sh <name> <gpu> > <name>.out 2>&1 &
#
# with Julia 1.12, `JULIA` (default `julia +1.12`): on 1.13 the coupler's flux kernel does not compile for the GPU. Started
# again in the same directory, the run picks up its latest checkpoint. At its end, analysis/historical_render.jl draws the monthly
# means into <name>_monthly.png and <name>_monthly.mp4, and the daily snapshots into <name>_daily.mp4.

repository=$(dirname $(dirname $(realpath $0)))
julia=${JULIA:-julia +1.12}

export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=$2
export JULIA_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=8

nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader -i $2

$julia --project=$repository $repository/experiments/$1.jl
$julia --project=$repository $repository/analysis/historical_render.jl $1
