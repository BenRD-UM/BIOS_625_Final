#!/bin/bash
#SBATCH --job-name=model_run
#SBATCH --mail-user=benjad@umich.edu
#SBATCH --mail-type=BEGIN,END
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --account=biostat625f26_class
#SBATCH --partition=standard
#SBATCH --output=/home/%u/.joblogs/%x-%j.log

set -euo pipefail
module load R
# may need a section here to load michele's library from
# can set .Renviron in my home directory and install packages there
# then can set the lib option in my script to use the shared folder
Rscript multi_analysis.R "$@"

