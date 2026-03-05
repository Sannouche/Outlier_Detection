These scripts are used to identify highly differentiated windows of 100kb using recombination informations from Rastas et al. 2016.
01_FST_by_SNP.sh estimates the FST by SNP using vcftools.

02_Outlier_detection.R use the recombination map to divide the genome in 5 categories of recombination bin and identify enriched windows in outlier based on a binomial model.
