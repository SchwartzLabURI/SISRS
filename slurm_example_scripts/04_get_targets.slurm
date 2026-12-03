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

DIR=../../Johnson_Lagomarsino.NovaSeq12 #CHANGE
TARGETS=      #CHANGE

mkdir -p ${DIR}/Ray_Composite_Genome
cp $TARGETS ${DIR}/Ray_Composite_Genome/Contigs.fasta

python generate_loclist_for_contigs.py ${DIR}/Ray_Composite_Genome
