### NSCLC miRNA and lncRNA Biomarker Identification Pipeline

This repository provides a detailed pipeline to identify potential miRNA and lncRNA biomarkers for non-small cell lung cancer (NSCLC). 

**Overview**

The pipeline processes gene expression data and miRNA and lncRNA interactions, filtering for strong evidence of interaction with NSCLC. This README summarizes the workflow, including gene expression analysis, miRNA and lncRNA data integration, and pathway analysis across multiple databases.

**Contents**

- `NSCLC_DataAnalysis_pipeline.Rmd`: The RMarkdown file containing the code and steps for the analysis.
- `Data/`: Folder containing the required files for the analysis.
- `Results/`: Folder where output files, including filtered data and pathway matches, are stored.

**Pipeline Summary**

1. Gene Expression Analysis
The GSE10245 dataset is processed using the GEO2R tool, dividing samples into adenocarcinoma and squamous cell carcinoma groups based on the "Disease state" annotation. Filtered results are saved for downstream analysis.

2. RStudio Analysis
The R pipeline includes:
  - Setting up the working environment and unzipping data.
  - Installing required packages automatically.
  - Loading and filtering differential gene expression data.
  - Filtering miRNA interactions for human-specific data.
  - Identifying interactions with differentially expressed genes.
  - Integrating gene regulation direction with miRNA data.

3. Pathway Analysis
Pathway analysis utilizes databases such as WikiPathways, Reactome, KEGG, and GO to investigate pathways targeted by identified miRNAs:
  - Unzipping pathway files.
  - Loading matrices containing FDR-adjusted p-values for miRNA-pathway pairs.
  - Merging results with a manually curated ranked list.

4. Exporting Results
Final outputs include preliminary miRNA and lncRNA data saved to Excel files and an integrated pathway analysis report.

**Required Files**

Ensure that the following files are in the `Data` directory before running the pipeline:
  - `GSE10245.top.table.tsv` - Differential gene expression results.
  - `lnctard2.0.txt` - lncRNA-target regulation data.
  - `miRTarBase_SE_WR.xls` - miRNA-gene interactions with strong experimental evidence.
  - `NSCLC_miRNA_Ranking_LncRNA.xlsx` - A manually curated ranked list for miRNAs.
  - `msea_qea_result_treatment.csv` - Metabolite pathway data to cross check with miRNA-pathway results.
  
**Usage**

To reproduce the analysis:

1. Clone the repository.
2. Open the `NSCLC_DataAnalysis_pipeline.Rmd` file in RStudio.
3. Execute the code chunks sequentially to perform the analysis.


**Results**
Results will be saved in the `Results` directory, including:

  - `Preliminary_miRNA.xlsx`: Preliminary miRNA interactions for NSCLC.
  - `Preliminary_lncRNA.xlsx`: Preliminary lncRNA data filtered for NSCLC.
  - `miRNA_Pathways.xlsx`: Final pathway matches for miRNAs, integrated across multiple databases.
  
**Analysis specifications**
  - RStudio Server Version 1.4.1717, "Juliet Rose" (df86b69e, 2021-05-24) for CentOS 8.
  - R version 4.1.0 (2021-05-18) -- "Camp Pontanezen".
  - Geo2R, url: http://www.ncbi.nlm.nih.gov/geo/geo2r, accessed on 28 September 2022.
  - MirTarBase, url: https://awi.cuhk.edu.cn/~miRTarBase/miRTarBase_2025/php/index.php, accessed on 23 January 2022.
  - LncTarD 2.0, url: https://lnctard.bio-database.com/, accessed on 19 October 2022.
  - miRPathDB 2.0, url: https://mpd.bioinf.uni-sb.de/, accessed on 29 November 2022.


