import os
from Bio import SeqIO

input_sets = {'AA': snakemake.input.AA, 'NT': snakemake.input.NT}
output_dir = snakemake.output[0]

os.makedirs(output_dir, exist_ok=True)

def as_list(obj):
    if isinstance(obj, (str, bytes)):
        return [obj]
    return list(obj)

for kind in ('AA', 'NT'):
    files = as_list(input_sets[kind])
    for infile in files:
        records = list(SeqIO.parse(infile, "fasta"))
        if len(records) > 1:
            outfile = os.path.join(output_dir, os.path.basename(infile))
            SeqIO.write(records, outfile, "fasta")
