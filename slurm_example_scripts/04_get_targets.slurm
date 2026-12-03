#SBATCH -p uri-cpu
#SBATCH --mail-user="rsschwartz@uri.edu" #CHANGE THIS to your email address
#SBATCH --mail-type=ALL
#SBATCH --output=slurm_%x_%j.out
#SBATCH --error=slurm_%x_%j.err

cd $SLURM_SUBMIT_DIR

module purge

#CHANGE THIS IF NOT ON UNITY
module load uri/main
module load BLAST+/2.15.0-gompi-2023a
module load conda/latest
conda activate sisrs

DIR=../../Johnson_Lagomarsino.NovaSeq12

cat /project/pi_rsschwartz_uri_edu/andromeda_transfer/rachel/Campanulaceae_markers/SISRS_Run/contigs_for_probes_10_alignment_pi_locs_m10.txt_2.fa.fasta /project/pi_rsschwartz_uri_edu/cbreusing/Campanulaceae_paralog_analysis/Angiosperm353/HybPiper/All/CAMP/without_internal_stop_codons/Campanulaceae353_fixed.fasta > ${DIR}/all_contigs.fasta

python 04_get_targets.py
python generate_loclist_for_contigs.py
