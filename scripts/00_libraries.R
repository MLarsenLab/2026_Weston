# -------------------------------------------------------------------------
#Title: Analysis of SjD and nonSjD Microarray Data
#Author: Oliver Kim
#R version (for all scripts): 4.5.1
#Contains all libraries for all scripts in the project
#Installs are loaded into renv

#Resources consulted for drafting, testing, and debugging all scripts:
#Refine.bio (https://alexslemonade.github.io/refinebio-examples/02-microarray/differential-expression_microarray_01_2-groups.html)
#https://alexslemonade.github.io/refinebio-examples/02-microarray/pathway-analysis_microarray_02_gsea.html,
#https://www.youtube.com/watch?v=sMY3uPrppSc, https://rpubs.com/freddymm/678706, https://pubmed.ncbi.nlm.nih.gov/36033512/
#Gemini 3.1 Pro, and https://yulab-smu.top/biomedical-knowledge-mining-book/enrichplot.html

# Libraries ---------------------------------------------------------------

#Tidyverse data manipulation
library(tidyverse) 
library(rstatix)

#data visualization and plotting
library(ggrepel)
library(ggpubr)
library(ggVennDiagram)
library(pheatmap)
library(gplots)
library(RColorBrewer)
library(geneplotter)
library(igraph)
library(ggraph)
library(enrichplot)
library(ggnewscale)
library(dendextend)

#main bioinformatics tools
library(limma)
library(sva)
library(GEOquery)
library(Biobase)
library(clusterProfiler)
library(msigdbr)
library(babelgene)
library(pdInfoBuilder)
library(multiMiR)

#TF activity tools
library(decoupleR)
library(viper)
library(dorothea)
library(OmnipathR)

#microarray processing tools
library(oligo)
library(oligoClasses)
library(affy)
library(affxparser)
library(affycoretools)
library(ArrayExpress)
library(arrayQualityMetrics)
library(genefilter)

#single cell tools for signature matrix
library(Seurat)
library(anndata)

#annotation databases
library(org.Hs.eg.db)
library(org.Mm.eg.db)

#clariomd human array data
library(clariomdhumantranscriptcluster.db)
library(clariomdhumanprobeset.db)
library(pd.clariom.d.human)

#clariomd mta1.0 mouse array data
library(mta10transcriptcluster.db)
library(pd.mta.1.0)

#hgu133 human array data
library(hgu133plus2.db)
library(pd.hg.u133.plus.2)

library(hgu219.db)
library(pd.hg.u219)

library(pd.mirna.4.0)
