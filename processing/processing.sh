#!/bin/bash
#SBATCH --job-name=TCIA_Data_Processing
#SBATCH --mail-user=benjad@umich.edu
#SBATCH --mail-type=BEGIN,END
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=1:30:00
#SBATCH --account=biostat625f26_class
#SBATCH --partition=standard
#SBATCH --output=/home/%u/.joblogs/%x-%j.log

set -euo pipefail

export PATH="$HOME/bftools:$PATH"
SCRATCH="/scratch/biostat625f26_class_root/biostat625f26_class/benjad/"

cd "$SCRATCH"

mkdir -p ./staging
mkdir -p ./processed
SAVE="${SCRATCH%/}/processed/processed.ome.tiff"

cd ./staging
bash /home/benjad/625Final/testData/staging/link.sh

# setup for bfconvert- combine all channels
echo 'patient_c<001-037>.tif' > patient.pattern

bfconvert -noflat -crop 9000,4525,2048,2048 -bigtiff -tilex 512 -tiley 512 -compression LZW -pyramid-resolutions 3 -pyramid-scale 2 patient.pattern -overwrite "$SAVE"
