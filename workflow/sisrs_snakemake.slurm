#!/bin/bash
#SBATCH --job-name=sisrs_snakemake
#SBATCH --output=sisrs_snakemake_%j.log
#SBATCH --mem=4G
#SBATCH --time=100:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mail-user=rsschwartz@uri.edu
#SBATCH --mail-type=ALL

module load uri/main
module load snakemake/7.22.0+py3.11.0

# Change these for your data
DATA_INPUT_DIR=~/SISRS_Small
SISRS_OUTPUT_DIR=~/SISRS_Small_results

# Run Snakemake with SLURM executor and cluster configuration
# Pass n_species to enable job arrays - need this because config read prior to Snakefile
N_SPECIES=$(python3 workflow/scripts/get_species_count.py ${DATA_DIR})
echo "Detected $N_SPECIES species"

snakemake --configfile snakemake-config.yaml --use-conda \
          --cluster-config snakemake-config.yaml --cluster "sbatch" \
          --config data_dir=$DATA_INPUT_DIR sisrs_dir=$SISRS_OUTPUT_DIR n_species=$N_SPECIES
