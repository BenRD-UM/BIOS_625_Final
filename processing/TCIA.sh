#!/bin/bash
#SBATCH --job-name=TCIA_Data_Retrieval
#SBATCH --mail-user=benjad@umich.edu
#SBATCH --mail-type=BEGIN,END
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=0:30:00
#SBATCH --account=biostat625f26_class
#SBATCH --partition=standard
#SBATCH --output=/home/%u/.joblogs/%x-%j.log

set -euo pipefail

SCRATCH="/scratch/biostat625f26_class_root/biostat625f26_class/benjad/"

LINK="https://faspex.cancerimagingarchive.net/aspera/faspex/public/package?context=eyJyZXNvdXJjZSI6InBhY2thZ2VzIiwidHlwZSI6ImV4dGVybmFsX2Rvd25sb2FkX3BhY2thZ2UiLCJpZCI6Ijc1MSIsInBhc3Njb2RlIjoiNWIyOGUzYWIwNDVkMTMzZDAyYzQ1ZWU1YmNmN2RhNDY1OTc0NzVlOCIsInBhY2thZ2VfaWQiOiI3NTEiLCJlbWFpbCI6ImhlbHBAY2FuY2VyaW1hZ2luZ2FyY2hpdmUubmV0In0="

module use "$HOME/Lmod"
module load aspera-cli/4.28.0

ascli faspex5 packages receive --url="$LINK" /LHCC35 --to-folder "$SCRATCH"
ls > /home/benjad/625Final/testData/order.txt
