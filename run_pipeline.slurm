#!/bin/bash
#SBATCH --job-name=circadian
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=64GB
#SBATCH --time=12:00:00
set -euo pipefail
module load python/3.11.9
module load r/4.3.0
bash run_pipeline.sh "${1:-config/seaad.json}" "${2:-all}"
