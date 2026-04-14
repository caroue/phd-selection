This workflow applies the test for diversifying selection used in https://doi.org/10.1093/molbev/msv022 (exploratory mode) to gene families supplied by the user

version used for the Brassicaceae publication: https://doi.org/10.5281/zenodo.14540009

# phd-selection
works on snakemake version 7.0.0. The Snakemake_env.yaml specifies the dependencies for the workflow. 

# data/: 
softlink here the "Conserved_dataset_matrix.tsv", which contains the OG in the first column and the corresponding protein names in the second column

softlink here the fasta file which contains the CDS for all proteins of all species. NOTE: the fasta headers need to contain the same protein ID as the "Conserved_dataset_matrix.tsv". Must not contain ":"

softlink here a list of all OGs you want to be analyzed. e.g. "OGs_in_conserved_dataset.txt"

# config/config.yaml
write the names of and path to your input files in here

# envs/:
specifies the conda environments for each programme which is installed by conda during the run.

# software NOT installed with conda:
pre-msa.bf (and post-msa.bf in older versions) scripts (codon-msa) from hyphy developer "spond" in: https://github.com/veg/hyphy-analyses.git
need to be installed manually

# start the workflow:
1) edit config/config.yaml

2) start the workflow with as many cores as you want and use the --use-conda flag for the necessary envs to be installed on the run
e.g.:
snakemake --cores 90 --use-conda
