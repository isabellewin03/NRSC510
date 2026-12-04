# **NRSC510 Final Project: Investigating Changes in Fetal Microglial Morphology in Response to Maternal Cold Stress**

### **Author Information**

**Name: Isabel Lewin**, position: Project Author (created analysis scripts and synthetic dataset stored in this repository), institution: University of British Columbia, email: ilewin@student.ubc.ca 

**Name: Alex Lawson**, position: Dataset Creator (created `final-dataframe.csv`), institution: University of British Columbia 

**Name: Dr. Jessica Rosin**, position: Principal Investigator, institution: University of British Columbia 

### **Borealis Dataverse for this Project**

To implement Open Science principles, the project's data files, project proposal, presentation materials, associated figures, and more are stored publicly in [Borealis Dataverse](https://demo.borealisdata.ca/dataverse/Dataverse-IL-NRSC510).

### **Overview of Project Goals and Analysis Pipeline**

The goal of this project was to analyze fetal microglial morphology data to examine the effects of cold stress treatment and sex on morphological state. To carry out this goal, I analyzed a dataset of fetal microglial morphology (full details listed in sections below) in R and created an R script to reduce data dimensionality, perform clustering and visualize my data using various plotting tools. 

**Summary of analysis pipeline and coding methodology:**
1) Data cleaning and standardization (Z-scoring)
2) Principal component analysis (PCA) to reduce dimensionality
3) K-means clustering
4) WardD2 clustering
5) Uniform manifold approximation and projection (UMAP) as a second method of dimensionality reduction
6) ADDITIONAL STEP: Creation and analysis of synthetic dataset to model microglia with separated morphological clusters

*Note: Throughout each step, I plotted data that were generated and created corresponding figures.

### **Steps For Replication**
1) To replicate this pipeline, please first read through the entire README file to obtain an understanding of the repository organization, datasets, analysis strategies and coding methodology. Please also 
2) Following this, [download R](https://muug.ca/mirror/cran/) from the CRAN website. Select R version 4.6 or higher and ensure you select the correct version of RStudio for your operating system (e.g. MacOS).
3) Next, [download RStudio](https://docs.posit.co/ide/user/download.html) and choose the correct version of R for your operating system.
4) Next, download this repository to your desktop by clicking on the green button marked '<> code' and clicking on 'download ZIP'. Then open the zip files.
5) Next, open RStudio and create a new project from an existing directory, selecting the downloaded repository folder for this project as your existing directory.
6) Now, you can start to run the main part of the analysis by opening the NRSC510.Rproj file and the script file called `NRSC510_Final_Project_Isabel_Lewin_v3.R` (found in Project_Scripts folder) and reading in the dataset `final-dataframe.csv` (found in Datasets folder).
7) Now, you can install any packages listed at the top of the script (which are commented out) that you have not previously installed. Then, load all of your packages required for this project (package loading code provided at the beginning of the `NRSC510_Final_Project_Isabel_Lewin_v3.R` script).
8) Now you can begin your analysis by following the steps outlined in the commented code. This script will take you through the steps outlined above in the **Summary of analysis pipeline and coding methodology**, from _Data cleaning and standardization_ to _UMAP as a second method of dimensionality reduction_. Commented code explains the steps taken throughout the analysis pipeline and the justification for certain steps (where appropriate). Once you have reached the last line in the `NRSC510_Final_Project_Isabel_Lewin_v3.R` script file and are satisfied with your analysis, you have finished this section of the pipeline. As an optional step, you can now move on to plotting the synthetic data as a visualization tool in step 9.
9) OPTIONAL: if you would like to plot the synthetic dataset that I created as a comparison to the `**final-dataframe.csv**` results in UMAP space, please follow this step. Open the script file `NRSC510_Final_Project_Synthetic_Data_Isabel_Lewin.R` (found in Project_Scripts folder) and read in `Synthetic_Microglia_PC1_4.csv` (found in Datasets folder) and begin your analysis. Note: if you would like to generate your own synthetic dataset, I have provided the script used to generate this dataset in this repository (`Generate_Synthetic_Microglia.py`), and it can be run using a data file with columns for four principal components and one column for k-means clusters.
10) Great! Now you're on your way to completing this analysis pipeline on your own! Please cite this work if you use it in your own analysis. Licensing information is described below in the **License Information** section.

### **Repository Organization**

**Overview of Repository Structure**
```
└── NRSC510/
    ├── README.md  # Current file
    ├── Datasets/
        ├── final-dataframe.csv
        ├── Synthetic_Microglia_PC1_4.csv
    ├── Project_Scripts/
        ├── NRSC510_Final_Project_Isabel_Lewin_v3.R
        ├── NRSC510_Final_Project_Synthetic_Data_Isabel_Lewin.R
        ├── Generate_Synthetic_Microglia.py
    ├── Old_Project_Scripts/
        ├── NRSC510_Final_Project_Isabel_Lewin_v1.R
        ├── NRSC510_Final_Project_Isabel_Lewin_v2.R
    ├── LICENSE
    ├── NRSC510.Rproj
    ├── .gitignore
    |
```

**Detailed Repository Structure and Item Descriptions**

The [Datasets folder](https://github.com/isabellewin03/NRSC510/tree/main/Datasets) contains the main dataset that I used to conduct my analysis for this project and the synthetic dataset that I generated and used in this project:
* `final-dataframe.csv` → This is the dataframe that was utilized to conduct the majority of the analysis for this project. These data are based on a mouse model of maternal cold stress, in which pregnant mice were exposed to cold stress from embryonic day 11.5-15.5 and embryonic day 15.5 brains were collected and processed by immunohistochemistry to label microglia via staining with IBA1 antibodies. A pipeline in ImageJ (using FracLac and AnalyzeSkeleton) was then carried out to extract morphological features from individual microglia within the hypothalamus. These data were generated by Alex Lawson from the Rosin Lab at UBC. I obtained permission from both Alex Lawson and Dr. Jessica Rosin (Principal Investigator) to use this dataset for this project. This data file is available publicly on [Alex Lawson's Microglia Cold Stress Project GitHub](https://github.com/RosinLabUBC/Microglia-Cold-Stress-Project-AL). _GitHub citation:_ Alexandra Lawson. Microglia-Cold-Stress-Project-AL. GitHub https://github.com/RosinLabUBC/Microglia-Cold-Stress-Project-AL (2026).
* `Synthetic_Microglia_PC1_4.csv` → This is a simulated dataset showing what microglial morphology might look like if it formed separated clusters, instead of the continuous morphology seen in `final-dataframe.csv`. I gave Claude (model: Sonnet 5.5) my first 4 PCs and K-means cluster labels from `final-dataframe.csv` and asked it to return PCs with the same number of cells per cluster, but with the clusters separated from each other. It was generated by the Python script `Generate_Synthetic_Microglia.py`. The cells are simulated, not measured, so the dataset is for illustration only.

The [Project_Scripts folder](https://github.com/isabellewin03/NRSC510/tree/main/Project_Scripts) contains the finalized scripts that were created for the NRSC510 final project. Below is a summary of individual script files: 
* `NRSC510_Final_Project_Isabel_Lewin_v3.R` → This is the FINAL VERSION of my analysis script. In this script, I perform data standardization, PCA and UMAP dimensionality reduction, and both K-means and WardD2 clustering (described above in Overview of Project). The data that I inputted into this script is "final-dataframe.csv" (details listed below in Dataset Information section).
* `NRSC510_Final_Project_Synthetic_Data_Isabel_Lewin.R` → This is a script file that I created to analyze a synthetic dataset created by the large language model Claude (data file details in Datasets folder section). This script contains code to run UMAP and plot the resulting data.
* `Generate_Synthetic_Microglia.py` → This is a **Python** script file generated by the Large Language Model (LLM) Claude to create the synthetic dataset (Synthetic_Microglia_PC1_4.csv). It reads the PC1–PC4 scores with K-means cluster labels (pc1_4_with_kmeans_clusters.csv), pushes the clusters further apart, tightens them slightly, and generates the same number of simulated cells per cluster. The seed is fixed (42), so the same input reproduces the provided file. The synthetic dataset was generated with Python 3.12.3 (numpy 2.5.4, pandas 3.0.6); the validation silhouette scores used scikit-learn 1.9.1.

The [Old_Project_Scripts folder](https://github.com/isabellewin03/NRSC510/tree/main/Old_Project_Scripts) contains old iterations of R scripts created when generating code for my final analysis pipeline. I created three iterations of this script using slightly different inputs and have kept the two OUTDATED versions here for documentation. These scripts ARE NOT the final analysis scripts. Do not use these scripts to attempt to replicate the final analysis that I performed in this project. These scripts should only be used for learning purposes or to attempt an alternate method of analysis.
* `NRSC510_Final_Project_Isabel_Lewin_v1.R` → This is the first version of my script file. Here, I ran my analysis pipeline on only the first THREE principal components (PCs) from my PCA step. After conducting this analysis, I determined that this was not enough PCs to include, so I copied the script file and updated it to create version 2 (listed below). I have kept this file in my repository for documentation, but it IS NOT the final analysis script file. 
* `NRSC510_Final_Project_Isabel_Lewin_v2.R` → This is the second version of my script file. Here, I ran my analysis pipeline on the first four principal components, however, this time I included a rare numeric variable (Quadruple points) that essentially functioned as a categorical variable, as very few fetal microglia have quadruple points. Therefore, in my final analysis script, I created a copy of version 2 and removed Quadruple points before completing my analysis.

_Other files:_ 
* `LICENSE` → This file contains the full Attribution-NonCommercial Creative Commons (CC BY-NC 4.0) license information for this project, which allows this information to be directly embedded in this GitHub repository. Justification for my choice of CC BY-NC 4.0 license is described below, in the _**License Information**_ section.
* `NRSC510.Rproj` → This is the R project file that contains the workspace that I used for my analysis in R.
* `.gitignore` → This is a plain text file used to direct Git to which files or folders to ignore in my project.

### **License Information**

With the exception of the `final-dataframe.csv` file, the scripts and data files stored in this repository are licensed under the Attribution-NonCommercial Creative Commons (CC BY-NC 4.0) license. This means that others are permitted to utilize (copy, distribute, adapt, etc.) these materials as long as they provide attribution to the creator (Isabel Lewin) and do not use the material primarily for commercial advantage or monetary compensation. I chose this license as I would like for my code and analysis pipeline to be used for educational and non-profit purposes. Throughout the process of developing my script file, I relied on other resources, including online workbooks, video tutorials, coding help forums, my TAs and Professors, LLMs, and more, to complete my analysis. In the same way that I learned from those resources, I would be very happy for my code and thought process to be used by others with the same motivation and passion to learn and try their best at coding. In contrast, I do not wish for my code and thought process to be utilized for commercial or monetary purposes.

_**Exception**_: `final-dataframe.csv` is not included under the CC BY-NC 4.0 license because it has not been licensed by Alex Lawson, the original creator. For that reason, I cannot place any license on it myself, and it will remain unlicensed.

### **Software and Tools Used**

This project was conducted using R version 4.6.1 (2026-06-24). 

<details>
<summary>Click here to view R session and package information/versions</summary>
R Session Information:

R version 4.6.1 (2026-06-24)
Platform: aarch64-apple-darwin23
Running under: macOS Tahoe 26.5.2

Matrix products: default
BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: America/Vancouver
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] ggrepel_0.9.8     lubridate_1.9.5   forcats_1.0.1     stringr_1.6.0     purrr_1.2.2       readr_2.2.0      
 [7] tibble_3.3.1      tidyverse_2.0.0   pheatmap_1.0.13   uwot_0.2.5        Matrix_1.7-5      fastcluster_1.3.0
[13] cluster_2.1.8.2   corrplot_0.95     plotly_4.12.1     MASS_7.3-66       factoextra_2.2.0  ggbiplot_0.6.5   
[19] ggplot2_4.0.3     tidyr_1.3.2       dplyr_1.2.1       vroom_1.7.1      

loaded via a namespace (and not attached):
 [1] gtable_0.3.6        htmlwidgets_1.6.4   rstatix_1.1.0       lattice_0.22-9      tzdb_0.5.0          crosstalk_1.2.2    
 [7] vctrs_0.7.3         tools_4.6.1         generics_0.1.4      parallel_4.6.1      pkgconfig_2.0.3     data.table_1.18.6.1
[13] RColorBrewer_1.1-3  S7_0.2.2            lifecycle_1.0.5     compiler_4.6.1      farver_2.1.2        textshaping_1.0.5  
[19] codetools_0.2-20    carData_3.0-6       htmltools_0.5.9     yaml_2.3.12         Formula_1.2-6       pillar_1.11.1      
[25] car_3.1-5           ggpubr_1.0.0        crayon_1.5.3        abind_1.4-8         tidyselect_1.2.1    digest_0.6.39      
[31] stringi_1.8.9       labeling_0.4.3      polyclip_1.10-7     fastmap_1.2.0       grid_4.6.1          cli_3.6.6          
[37] magrittr_2.0.5      ggarrow_0.2.0       utf8_1.2.6          broom_1.0.13        withr_3.0.3         scales_1.4.0       
[43] backports_1.5.1     bit64_4.8.6         timechange_0.4.0    httr_1.4.9          bit_4.6.0           ggsignif_0.6.4     
[49] ragg_1.5.2          hms_1.1.4           irlba_2.4.1         RcppAnnoy_0.0.23    viridisLite_0.4.3   rlang_1.3.0        
[55] Rcpp_1.1.2          glue_1.8.1          svglite_2.2.2       rstudioapi_0.19.0   jsonlite_2.0.0      R6_2.6.1           
[61] systemfonts_1.3.2  
</details>

### **File Naming Conventions**

File names were created using Snake_Case for easy machine and human readability, with the exception of `final-dataframe.csv`, which was named by Alex Lawson and remains the same as her original naming choice. Data file names are created to be as descriptive of the data as possible while remaining concise. Script files names include the version number. Please reference the _**Detailed Repository Structure and Item Descriptions**_ section of this README file for full descriptions of the contents of each folder and file in this repository and their corresponding file names.

### **Acknowledgements**

I would like to thank Alex Lawson and Dr. Jessica Rosin for generously allowing me to use the dataset `final-dataframe.csv` for this project. Additionally, I would like to thank my NRSC510 instructors, Dr. Jeffrey LeDue and Dr. Timothy Murphy, and my NRSC510 tutor, Margo Kapustina, for their exceptional guidance and support in carrying out this project.

### **Associated Publications**
A publication has been made using the dataset `final-dataframe.csv` in The Journal of Neuroinflammation, authored by Alex Lawson, Matthew Rosin and Dr. Jessica Rosin. 

Citation: 
Lawson, A., Rosin, M. & Rosin, J. M. Fetal microglia show region-specific and morphology-dependent sex differences in their responsiveness to prenatal maternal stress. J. Neuroinflammation https://doi.org/10.1186/s12974-026-04076-8 (2026) doi:10.1186/s12974-026-04076-8.


### **AI Use Disclosure**

The Large Language Model (LLM) Claude (Sonnet 5.5) was used during this project to generate the synthetic dataset (Synthetic_Microglia_PC1_4), to debug code and increase the efficiency of the coding process by generating code when the creator required assistance. All generated code was reviewed, tested, and modified by the author, who takes full responsibility for its accuracy.
