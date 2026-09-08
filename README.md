# humansjd-microarray-pipeline
Pipeline for human SjD manuscript from the Larsen Lab.

Processes multiple human SjD and nonSjD minor salivary gland microarray datasets and performs differential expression analysis, GO ORA, GSEA, CIBERSORTx, VIPER, Cluster compare, Multimir and more. 

Uses the renv package as a dependency manager tool.

Run all scripts in succession, per the numbered naming convention. Scripts will list and load in dependencies from scripts prior using RDS files. CIBERSORTx output and dependencies require use of external CIBERSORTx tool. 
