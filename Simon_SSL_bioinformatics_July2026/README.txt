Tref his archive contails data and scripts for analysis of CpG methylation in Steller
sea lion sites accessed via targeted PCR and amplicon sequencing.

The files and folders are:


Bioinformatics_1_ZIP_to_FASTA_vsearch.py
This is a Python 3 script for converting paired-end Illumin fastq reads in the directory 
20250515_SSL_singleplex into  merged fasta sequences. It calls vsearch to do the merging. 
The output of this script used in the paper is in the folder "Merged_fasta"

Useage:

Bioinformatics_1_ZIP_to_FASTA_vsearch.py -in /path/to/folder/containing/fastq/files -out /path/for/output -ref 

____________________

Bioinformatics_2_Methylation_analysis.py
This Python script does the CpG site analysis to determine methylation % at each 
CpG site indicated in file "Ej_reference_amplicons.fa". That file lists each CpG site
in normal, un-bisulfite converted DNA in fasta format, like this:

>FOXD3
tttttttnggtagtaggggaagCGGTTGCTAATGAACTCGCAGATGCCGCTCAGGGTCAGCTTCTTCTGCGGGCTCTGCAggatagccatagtgatgagcg

where the primer regions are in lower case, which means the script won't index
them for CpG scoring. The output of the script is two files:

Data_1_CpG_counts.csv
Data_1_CpG_scores.csv

the first of which is the absolute read counts for each CpG site per sample. The 
scores file has the read counts converted to proportions of methylation (beta 
values). It also produces an analysis of each CpG site and the k-mers used to
score it and any versions of it caused by variation caused by methylation of
adjacent CpGs, like this:

CpG sites in reference .fasta file


CpG sites in reference .fasta file

FOXD3
tttttttnggtagtaggggaagCGGTTGCTAATGAACTCGCAGATGCCGCTCAGGGTCAGCTTCTTCTGCGGGCTCTGCAggatagccatagtgatgagcg

Reference fragment 102 bases long.
4 CpG site positions:23,39,48,70,

23_gaagCGGTTG
GAAGTGGTTG,GAAGCGGTTG,

39_AACTCGCAGA
AATTTGTAGA,AATTCGTAGA,

48_ATGCCGCTCA
ATGTTGTTTA,ATGTCGTTTA,

70_TCTGCGGGCT
TTTGTGGGTT,TTTGCGGGTT,

Useage:

Python Bioinformatics_2_Methylation_analysis.py -in /path/to/folder/containing/fasta/files -out /path/for/output -ref /path/to/reference/fasta/file/for/sites.fa

____________________

Bioinformatics_3_Combine_sigleplex_CpG_scores.py
This script formats the output of Bioinformatics_2 as a multiplex with results
for each sample and CpG in a combined column. This is neccessary if the data
is created in singleplex reactions only. The output of this is "Data_2_CpG_scores.csv'

____________________

Data_2_CpG_scores_NaN_imputed_for_correlation.csv
This is the Bioinformatics_2 output with any missing data ('Nan') replaced with
the mean value of the marker across the calibration samples. This data treatment 
was used for the Pearson's r correlation analysis in the paper.
Age and sex data columns were added manually at this point from the 
metadata file "Ejubatus_ABLG_metadata.csv"

____________________

Data_3_CpG_scores.csv
This is Data_3_CpG_scores.csv with any non-scored columns removed for tidyness. 
Missing data is still there as Nan values in some cells, and this is treated by 
removal in the statstical analyses. This is the main data file used for regression
and other analyses of the clock.

____________________

Data_3_CpG_scores_dr.csv
This is Data_3_CpG_scores.csv with some duplicated samples removed.

____________________

SSL_correlations.R
This script analyses Data_3_CpG_scores_dr.csv for Pearson's r values to assess which sites to consider for the multiple linear regression model.

____________________

SSL_clock_analysis 1_Regression+LOOCV.R
This R script analyses Data_3_CpG_scores_dr.csv. It analyses 11 CpG sites from 4
amplicons identified to have an informative age relationship in this species. The
script creates a multiple linear regression first, then performs LOOCV analysis, and
produces graphical and text output for both

____________________

SSL_clock_analysis 2_Sex-specific_regression.R
This R script also analyses Data_3_CpG_scores_dr.csv and compares regressions for females
and males.

____________________

SSL_clock_analysis 3_Pop-specific_regression.R
This R script also analyses Data_3_CpG_scores_dr.csv and compares regressions for two populations.

____________________

