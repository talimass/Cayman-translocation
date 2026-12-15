### [Differential expression analysis](https://github.com/talimass/Cayman-translocation/tree/main/RNAseq_analysis/DE_analysis)
Raw counts tables produced with STAR in [mapping.sh](https://github.com/talimass/Cayman-translocation/blob/main/RNAseq_analysis/Mapping/mapping.sh) script were combined and analyzed with DESeq2 v.1.44 in R v.4.4.2 with [DESeq2.Pastreoides.R](https://github.com/talimass/Cayman-translocation/blob/main/RNAseq_analysis/DE_analysis/DESeq2.Pastreoides.R) script. The effect of depth was analyzed with an account to the site of origin and to the quality of RNA sequences. The analysis [produced](https://github.com/talimass/Cayman-translocation/tree/main/RNAseq_analysis/DE_analysis/results) PCA plots and distance heatmaps, as well as lists of significantly DE genes from each contrast. The behaviour of the known biomineralization-related genes in accordance to the condition was also analysed.  

### PCA-based analysis of transcriptomic shifts
Transcriptomic shifts for seasonal and transplantational changes were assessed with [PCA.plasticity_seasonality.R](PCA.plasticity_seasonality.R) script. 

### Sensitivity analysis on the inclusion of genet into model using limma-voom ####
As DESeq2 does not model random effects, the potential influence of clonality was additionally assessed through a sensitivity analysis using limma-voom v3.68 comparing models with the same parameters as in DESeq2, with and without accounting for genet using the `duplicateCorrelation` function. 
Scripts and results are available in the "sensitivity_limma" folder.
