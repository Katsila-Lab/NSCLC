# EVs Quantification Script for LionheartFX DiO Images

This folder contains script `image_analysis.R` for quantifying EVs in images acquired using the Lionheart FX system with the DiO marker. The script processes input images, generates EVs' masks, and outputs annotated images with the EVs count displayed. Additionally it contains the script `EVs_Analysis.R` which performs the statistical analysis of the EV counts according to samples condition and produces the boxplot plot. 

## Prerequisites

1. **Software**
    - Ensure Conda is installed on the system to manage environments for this project.
    - TensorFlow and Keras should be configured with R. An environment.yml file is provided, containing all required Python packages and Conda configurations. To set up the environment with TensorFlow and Keras, navigate to the `NSCLC_EVs_detection` directory and run the following commands in the terminal:
    ```bash
    # Navigate to the working directory (replace <path to working directory> with the actual path)
    cd <path to working directory>
    # Create a Conda environment with required packages
    conda env create -f environment.yml
    ```
    - Replace `<path to working directory>` with the project’s directory path. In RStudio, you can use `Copy Folder Path to Clipboard` to get the path.
    - If `EBImage` is not installed in the user's profile, install it in R as follows:
   ```r
    # The following commands should run in the R console 
    if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
    BiocManager::install("EBImage")
    ```
    - The installation of packages and creation of the Conda environment should only be performed once when the program is set up in a new, unconfigured location (e.g., a new server profile).
    
2. **Directory Setup**
   - The working directory contains:
     - **Input Data Folder**: Directory with the images for analysis named `Input_Data`.
     - **Model Folder**: Directory named `Model` containing the configuration and weights for the pre-trained model required for EVs annotation.
     - **environment.yml file**: This file contains all the python packages required to be installed in the python environment. 
    
3. **Model Files**
   - The `Model` folder (with model configurations and weights) is provided in the zip file available on both the server and Google Drive.

## Output Details

- **Annotated Image**: The output image includes a mask of the EVs highlighted in purple. Additionally, the EVs count is displayed in orange in the bottom-right corner. The output images are found in the folder `Output`.
- **Intermediate Data**: During execution, a folder named `Processed_Data` is created in the working directory. This folder stores data generated during intermediate steps of the script.

## To re-run the image analysis

1. Load in the RStudio the file `NSCLC_EVs_detection.zip`, located in the following path:
`Shared drives/NSCLC_SotirisOuzounis/Cancers/`
2. Open the `NSCLC.Rproj` by clicking the file.
3. Ensure that the input images are in the designated directory `Input_Data/NSCLC_Lionheart_Images`.
4. Ensure that the working directory contains the `Model` folder with the model's configuration and weights.
5. Open the `image_analysis.R` script located in `Scripts` folder and run the script to process the images by pressing the `Source` button.

## Comments
- **Image selection**: For each biological sample imaged using the Lionheart FX, a representative image capturing the distribution of EVs across the entire slide was selected.
- **Image export**: When image capturing was finished and the user moved to the image processing step in Gen5, for each selected image the user saved the image for presentation in png format without the scale bar.
- **Limitations**: The `image_analysis.R` script cannot run in the same directory if it has already produced the folders: `Processed_Data` and `Output_Data`. Thus, a second folder should be created within the project directory with all the files contained in `NSCLC_EVs_detection.zip` in order to re-run the analysis.
