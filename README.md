# Methods_Metabarcoding-meiofauna_2023
This repository contains the scripts used to process the MiSeq raw files using the pipeline of scripts coded by Pedro Martinez Arbizu & Sahar Khodami.
pmartinez@senckenberg.de
skhodami@senckenberg.de

# System requirements
The scripts are writen in bash and R language and have only be tested on a Linux computers.
For bash there is no system requirements for R we tested on versions R.3.x.x or above 

# Software dependencies:

1.) NCBI BLAST+ tools 

Follow instructions here: https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html

2.) A BLAST database (local copy of NCBI nt database)

Use update_blastdb.pl from the NCBI BLAST+ suite to download and automatically decompress the current nt volumes.
Alternatively, pull nt.*.tar.gz files directly from the NCBI FTP site (ftp.ncbi.nlm.nih.gov/blast/db/) 

3.) To trim adapters we use bbmap

Follow instructions here: https://jgi.doe.gov/data-and-tools/bbtools/bb-tools-user-guide/

4.) R-package DADA2 and its internal dependencies

Follow instructions here: https://benjjneb.github.io/dada2/dada-installation.html


# The pipeline consists of following steps:

1.) Process the raw reads in R using the DADA2 package using the script SGN_dada2_batch_V1V2.r
This script follows the DADA2 tutorial: https://benjjneb.github.io/dada2/tutorial.html
This script will produce 3 files:

#export the track data
trackdada2.cvs

#export the dada2 Asv sequences
nonchim.dada2.txt

#export the DADA2 community table
full.nonchim.dada2.txt

2.) Use the script SGNpipeline_dada2_V1V2.sh to blast the ASVs against a local copy of Genebank

The script will 
a.) blast agains a local Blast Database
b.) retrieve a user defined number of the best hits (default is 10)
c.) deduplicate blast results
d.) exclude hits with low taxonomic resolution
e.) retrieve full sequences with accession numbers
f.) create a reference library concatenating blast hits with your own library
g.) create a new blast database with the combined reference library
h.) blast agains the new database
i.) create a comunity table with rows being the ASVs and columns the samples
j.) annotate the ASVs with best blast hit accession number, taxonomic group, species name, query coverage, percent identity, e-value, query length

3.) continue analyses with package dada2pp https://github.com/pmartinezarbizu/dada2pp




# Instructions
1.)  create 5 subfolders
 /scripts (holding the scripts, execute the master script from this directory)
 /input (save the dada2 files here)
 /output for hoding the output files (note that they will be overwritten if present)
 /output/blast inside the output folder for holding the output of blast and the final Taxon table
 /blastdb for holding your blast databases and own library in fasta format





The scripts needs a local copy of the desidered Genbank database in blastdb format.
use:
 the R-package DADA2 
Versions the software has been tested on
Any required non-standard hardware
2.  Installation guide
Instructions
Typical install time on a "normal" desktop computer
3.  Demo
Instructions to run on data
Expected output
Expected run time for demo on a "normal" desktop computer
4.  Instructions for use
How to run the software on your data
(OPTIONAL) Reproduction instructions

We encourage you to include instructions for reproducing all the quantitative results in the manuscript.


