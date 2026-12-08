In loving memory of Sotiris Ouzounis, whose dedication and scientific contributions to this research remain a valued part of our laboratory's scientific legacy.

# NSCLC Repository

This repository contains the data, analysis scripts, computational workflows, and results associated with the study published in Cancers (DOI: 10.3390/cancers16223729), including revisions made in response to reviewers' comments.

## Directory Descriptions

1. **Data**: Contains data from differential gene expression analysis and results from database queries (miRTarBase, LncTarD 2.0) used throughout the analysis.

2. **Figures**: Contains plots with network visualizations (not uploaded - see `.gitignore` for details).

3. **Results**: Contains files produced during data processing, including all intermediate steps.

4. **Scripts**: Contains scripts for data analysis and network visualization.

5. **hsa**: Contains `.csv` files with miRNAs enriched per database. The `miRPathDB2_hsa_p_values.tar.gz` file (listed in `.gitignore`) stores these files, and `lnctard2.0.zip` (also in `.gitignore`) contains data from LncTarD 2.0. The unzipped file is stored in the `Data` directory.

6. **Cancers**: Contains scripts and data addressing comments received during the revision process.

   - **NSCLC_EVs_detection**: Contains scripts and data for EV image analysis, added in response to reviewers' comments.

   - **NSCLC_Reproducible_Environment**: Contains an R Markdown file detailing the analysis pipeline and includes all data necessary for reproducing the workflow. This was created to address reviewer requests for workflow reproducibility.

**Note**: The file `EV_img_counts.xlsx` in the `Cancers` folder was manually created by listing sample names in Excel and matching the number of EVs found in each image (`dir: NSCLC_EVs_detection/Output`) with the corresponding sample.
