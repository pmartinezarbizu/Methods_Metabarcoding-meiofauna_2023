# Methods_Metabarcoding-meiofauna_2023

This repository contains the scripts used to process the MiSeq raw files using the pipeline of scripts coded by Pedro Martinez Arbizu & Sahar Khodami.

pmartinez@senckenberg.de  
skhodami@senckenberg.de

# System requirements

The scripts are written in bash and R and have only been tested on Linux computers.

For bash there are no system requirements. For R, we tested versions 3.x.x and above.

# Software dependencies

1.) NCBI BLAST+ tools

Follow instructions here: https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html

2.) A BLAST database (local copy of the NCBI nt database)

Use update_blastdb.pl from the NCBI BLAST+ suite to download and automatically decompress the current nt volumes.
Alternatively, pull nt.*.tar.gz files directly from the NCBI FTP site (ftp.ncbi.nlm.nih.gov/blast/db/).

3.) To trim adapters we use bbmap

Follow instructions here: https://jgi.doe.gov/data-and-tools/bbtools/bb-tools-user-guide/

4.) R package DADA2 and its internal dependencies

Follow instructions here: https://benjjneb.github.io/dada2/dada-installation.html

# The pipeline consists of the following steps

1.) Process the raw reads in R using the DADA2 package with the script SGN_dada2_batch_V1V2.r.
This script follows the DADA2 tutorial: https://benjjneb.github.io/dada2/tutorial.html
This script will produce 3 files:

- trackdada2.csv (exported track data)
- nonchim.dada2.txt (the DADA2 ASV sequences)
- full.nonchim.dada2.txt (the DADA2 community table)

2.) Use the script SGNpipeline_dada2_V1V2.sh to BLAST the ASVs against a local copy of GenBank.

The script will:

- a.) BLAST against a local BLAST database
- b.) retrieve a user-defined number of the best hits (default is 10)
- c.) deduplicate BLAST results
- d.) exclude hits with low taxonomic resolution
- e.) retrieve full sequences with accession numbers
- f.) create a reference library by concatenating BLAST hits with your own library
- g.) create a new BLAST database with the combined reference library
- h.) BLAST against the new database
- i.) create a community table with rows being the ASVs and columns the samples
- j.) annotate the ASVs with best BLAST hit accession number, taxonomic group, species name, query coverage, percent identity, e-value, and query length

3.) Continue analyses with the package dada2pp: https://github.com/pmartinezarbizu/dada2pp

# Instructions

1.) Create the following 5 subfolders:

- /scripts (holding the scripts; execute the master script from this directory)
- /input (save the DADA2 files here)
- /output (for holding the output files; note that they will be overwritten if present)
- /output/blast (inside the output folder, for holding the output of BLAST and the final taxon table)
- /blastdb (for holding your BLAST databases and your own library in FASTA format)

2.) Edit the header of the script to match your paths and requirements.

3.) Run masterscript.sh from the /scripts folder.
