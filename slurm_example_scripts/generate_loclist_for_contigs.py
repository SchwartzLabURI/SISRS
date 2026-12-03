from Bio import SeqIO
import sys

folder = sys.argv[1]
records = SeqIO.parse(folder+'/Contigs.fasta', "fasta")

with open(folder+"/ContigLengths.txt", "w") as out:
    for record in records:
        locus_name = record.id
        sequence_length = len(record.seq)
        #contig-1	485
        out.write(f"{locus_name}\t{sequence_length}\n")
