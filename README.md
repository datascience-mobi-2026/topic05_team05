# Somatic Mutations In Cancer: Pancreatic Adenocarcinoma

Pancreatic cancer is a highly lethal disease with late diagnosis and poor survival. Its development is driven by genetic alterations, including somatic mutations such as single nucleotide variants, insertions and deletions, and copy number changes. In this project, we analyzed somatic mutation data to characterize the mutational landscape of pancreatic cancer and interpreted the results in the context of existing literature.



## Contributors

This project was completed as part of the Data Analysis course in the 4th semester of the Molecular Biotechnology program at IPMB of Heidelberg University.

**Project group:** 5.5 - Somatic Mutations, PAAD

**Supervisors:** Dr. Dr. Daniel Hübschmann, Anastasia Sedlmeier  

**Members:** Maike Kohl, Lisa Knebel, Alexander Haß, Tristan Wilms  



## Project Description
Pancreatic cancer is one of the most lethal cancer types worldwide. Although its incidence is relatively low compared to other cancers, it is associated with a high mortality rate. According to global cancer statistics, only a small number of cases are diagnosed each year, yet the disease accounts for a large fraction of cancer-related deaths due to its aggressive nature and late diagnosis (Dattani et al., 2024).

The most common form of pancreatic cancer is pancreatic adenocarcinoma (PAAD), which accounts for approximately 85–90% of all pancreatic cancer cases. PAAD is characterized by a particularly poor prognosis, mainly because it often remains asymptomatic in early stages and therefore lacks reliable non-invasive diagnostic methods. As a consequence, around 50–60% of patients are already diagnosed at an advanced or metastatic stage, and the overall 5-year survival rate remains low at approximately 10% (Hariharan et al., 2008; Zhou et al., 2025).

The development of pancreatic cancer is strongly driven by genetic alterations. These can be divided into germline mutations, which are inherited and present in all cells of the body, and somatic mutations, which are acquired during a person’s lifetime and occur only in tumor cells. Somatic mutations include different types of genomic alterations such as single nucleotide variants (SNVs), small insertions and deletions (indels), copy number abberations (CNAs) and translocations. SNVs refer to single base changes in the DNA sequence, while indels describe small insertions or deletions of nucleotides that can disrupt gene function. CNAs involve gains or losses of larger genomic regions.

In this project, we focused exclusively on somatic mutations, since the available data were provided in masked format, which removed germline information to protect patient privacy and limited the analysis to tumor-specific alterations. In addition, the dataset was based on whole-exome sequencing, which restricted the analysis to coding regions of the genome and therefore did not capture potentially relevant alterations in non-coding regions. As a result, the analysis provides an incomplete but functionally relevant view of the mutational landscape (Horak et al., 2021).

We investigated pancreatic cancer using publicly available data from The Cancer Genome Atlas (TCGA) that provides multi-omics datasets across many cancer types (Aaltonen et al., 2020). Specifically, we analyzed the TCGA-PAAD cohort to characterize the mutational landscape and explore potential patterns across patients.



## Data structure
To investigate the molecular landscape of pancreatic cancer, multiple data types were integrated in this analysis, covering genomic, transcriptomic, and clinical information. These complementary data layers allowed a comprehensive characterization of tumor profiles across patients.

The TCGA-PAAD dataset consists of 183 pancreatic cancer samples and is structured as follows:

``` 
PAAD (n=183)
├── DNA                                     
│   ├── SNVs & Indels                       # Somatic mutation data
│   │   └── maf_data                        # Mutation Annotation Format file
│   └── sCNAs                               # Somatic copy number alterations
│       └── cnv_data                        # Gene-level copy number data
│           ├── gistic_allbygene            # Continuous GISTIC scores
│           └── gistic_thresholdedbygene    # Discrete GISTIC scores (-2 to +2)
└── RNA
    └── data_se                             # SummarizedExperiment object
        ├── transcriptomics
        │   └── tpm_matrix                  # Gene expression matrix
        └── clinical annotations
            └── sample_metadata             # Clinical annotations
```
Mutation annotation format (MAF) files contain SNVs and indels, which represent point mutations and short sequence alterations in tumor DNA.

CNAs were derived using GISTIC (Genomic Identification of Significant Targets in Cancer), a method that identifies genomic regions that are recurrently amplified or deleted across tumor cohorts while filtering out random background noise. GISTIC summarizes these alterations at the gene level and provides both continuous scores (gistic_allbygene) and discrete values (gistic_thresholdedbygene).
The thresholded GISTIC values range from -2 to +2, where negative values indicate deletions and positive values indicate amplifications (Mermel et al., 2011):  

```
-2 | deep deletion  
-1 | loss  
 0 | no significant change (diploid)    
+1 | gain  
+2 | amplification
```

Gene expression data are provided as TPM (transcripts per million), a normalization method that accounts for sequencing depth and gene length, allowing comparison of expression levels across samples.

Clinical annotations stored in sample_metadata include patient information and clinical features. 



## Project Structure
To systematically analyze the TCGA-PAAD data, we divided the project into five complementary analytical parts. Each part addressed a specific biological level of the cancer, ranging from individual mutations to patient-level patterns and predictive modeling.

**[Part 1:](Part%201%20-%20Somatic%20Mutation%20Landscape/) What does the somatic mutational landscape look like at the point mutation level?**  
In this part we investigated the basic genetic alterations at the DNA sequence level. We focused on identifying and characterizing somatic mutations, including their frequency, distribution, and co-occurrence patterns across patients. This provided a first overview of the mutational landscape of the tumors.

**[Part 2:](Part%202%20-%20Copy%20Number%20Alterations/) What are the recurrent sCNAs and how do they relate to part 1?**  
In this section we focused on sCNAs. We examined which genomic regions are recurrently amplified or deleted and distinguished between focal and broader chromosomal events. Additionally, we explored whether specific genes are both mutated and deleted, suggesting a possible “two-hit” mechanism.

**[Part 3:](Part%203%20-%20Expression%20Clustering/) Can patients be grouped based on gene expression profiles?**  
In this part we wanted to identify patient subgroups based on similarities in their gene expression. Highly variable genes were used to cluster patients, and the resulting groups were visualized in a low-dimensional space. The biological identity of each cluster was then investigated through differential expression and pathway enrichment analyses, while clinical annotations were used to assess whether the clusters are associated with distinct patient characteristics.

**[Part 4:](Part%204%20-%20Genotype%20Phenotype%20Links/) Do genomic alterations affect gene expression?**  
Here, we analyzed the link between DNA-level alterations and RNA expression. The goal was to determine whether mutations or copy number changes lead to altered gene expression within the same gene (cis-effects) or across many genes (trans-effects), indicating broader transcriptional changes.

**[Part 5:](Part%205%20-%20Outcome%20Prediction/) Can we use those relations to predict patients’ outcomes?**  
In the final part we explored deeper relationships that were not visible through simple comparisons. We investigated whether specific mutation types were associated with distinct expression patterns and whether machine learning approaches could predict mutation status from transcriptomic data.



## Installation Requirements
To run and reproduce our analysis, a set of software installments is required, including both entire packages for more complex analyses and smaller libraries used for standard tasks. For improved clarity and structure, all required tools are listed according to the five corresponding parts of our analysis.

**Data Download:**  
To download the data, we use functionality from the BiocManager package (version 3.22), which in turn requires at least R version 4.5.0. The open-access data derive from The Cancer Genome Atlas (TCGA) and are obtained via the Genomic Data Commons (GDC) portal. For the following cancer genomic analyses, the following packages are used:

- `TCGAbiolinks`: querying, downloading and preparing the TCGA data from the GDC Data Portal  
- `maftools`: essential for analyzing and visualizing MAF files  
- `SummarizedExperiment`: object for storing high-throughput data  
- `RTCGAToolbox`: accessing and retrieving TCGA data, including genomic and clinical datasets  

```{r}
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("TCGAbiolinks", "maftools", "SummarizedExperiment", "RTCGAToolbox"))
```

Detailed instructions on how to download and extract the required datasets can be found in the [Data Download](Data%20Download/Data%20Download.Rmd) document.

**General Libraries:**  
The following general libraries were used throughout the project and appear repeatedly across different analysis steps. These are standard packages commonly employed for data visualization and processing. Please ensure that all corresponding packages are installed prior to running any part of our workflow.

```{r}
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(survival)
```

**Part 1:**  
For further analysis in this part the following libraries and packages were used:

**Part 2:**  
For further analysis in this part no new libraries or packages were introduced.

**Part 3:**  
For further analysis in this part the following libraries and packages were used:

```{r}
# packages for 3.1:
library(cluster) # clustering methods for data grouping

# packages for 3.2: 
library(umap) # dimensionality reduction for visualization

# packages for 3.2: 
if (!require("clusterProfiler", quietly = TRUE))
  BiocManager::install("clusterProfiler")
if (!require("msigdbr", quietly = TRUE))
  BiocManager::install("msigdbr") # over-representation analysis (ORA) and pathway enrichment
if (!require("org.Hs.eg.db", quietly = TRUE))
  BiocManager::install("org.Hs.eg.db") # human gene annotation database
```

**Part 4:**  
For further analysis in this part the following libraries and packages were used:

**Part 5:**  
For further analysis in this part the following libraries and packages were used:

```{r}
# packages for 5.3:
if (!require("glmnet")) install.packages("glmnet") #builds predictive models and performs automated feature selection using lasso or elastic-net regularization

# packages for part 5.6: 
if (!require("NMF")) install.packages("NMF") #performs unsupervised "soft clustering" on bulk RNA-seq data. untangles continuous, overlapping cellular signals active inside same sample
if (!require("ggalluvial")) install.packages("ggalluvial") #extension of ggplot2 used specifically to generate multi-layer alluvial diagrams (Sankey pathing). visually maps and traces individual patient trajectories across historical subtyping frameworks
if (!require("rstatix")) install.packages("rstatix") #statistical framework to execute multi-group non-parametric tests and exact tests across independent patient cohorts

# packages for 5.7:
if (!require("utils")) install.packages("utils") #Handles basic file operations, web unzipping, and remote URL downloads for massive matrices
if (!require("remotes")) install.packages("remotes") #allows direct download and installation of packages hosted on GitHub repositories
BiocManager::install(c("sva", "preprocessCore", "genefilter"), update = FALSE, ask = FALSE) #infrastructure used internally by oncoPredict to handle batch corrections and matrix normalization
remotes::install_github("HuangLabUMN/oncoPredict", force = TRUE, upgrade = "never") #Installs the specialized machine learning tool from the creators' repository

library(oncoPredict) #The machine learning tool used to calculate patient drug sensitivities using ridge-regression modeling
```


## Code Overview
The R Markdown files for each analysis part are located in their respective folders. The repository is structured as follows:

```
main/
├── Data Download/
│   ├── Data Download.Rmd
│   └── Data Cleaning.Rmd
├── Documents/
│   ├── Paper/
│   │   ├── Comprehensive Genomic and Transcriptomic Analysis.pdf
│   │   ├── GISTIC2.0.pdf
│   │   └── Pan-Cancer analysis of whole genomes.pdf
│   ├── Project Proposal.pdf
│   ├── Project Poster.pdf
│   └── Project Results.pdf
├── Part 1 - Somatic Mutation Landscape/
│   ├── 1.2 Recurrent SNV Aberrations.Rmd
│   ├── 1.3 Variant Classification and Mutation Type Breakdown.Rmd
│   ├── 1.4 Tumor Mutational Burden.Rmd
│   ├── 1.5 Mutational Signatures.Rmd
│   ├── 1.6 Co-occurence and Mututal Exclusivity.Rmd
│   ├── 1.7 Pathway-Level Mutation Aggregation.Rmd
│   ├── 1.8 Clinical Correlations with Mutation Status.Rmd
│   ├── COSMIC_v3.3.1_SBS_GRCh38.txt
│   └── SNV (MAF_Data) Oncoprint.Rmd
├── Part 2 - Copy Number Alterations/
│   └── 2.0 sCNA Analysis.Rmd
├── Part 3 - Expression Clustering/
│   ├── 3.1 Clustering Methods.Rmd
│   ├── 3.2 Visualizing Clusters.Rmd
│   └── 3.3 Characterising the Clusters.Rmd
├── Part 4 - Genotype Phenotype Links/
│   ├── 4.5 Defining Multi-Layer Alteration Status.Rmd
│   ├── 4.6 Genome-Wide Differential Expression Between Alteration Groups.Rmd
│   └── 4.7 Comparing Perturbation Signatures Across Drivers.Rmd
├── Part 5 - Outcome Prediction/
│   ├── 5.1 KRAS Variant Level Analysis.Rmd
│   ├── 5.2 WGCNA Co-Expression Network Analysis.Rmd
│   ├── 5.3 Supervised Integration, Predicting Mutation Status from Expression.Rmd
│   ├── 5.4 Non-negative Matrix Factorisation (NMF) for Expression Programs.Rmd
│   └── 5.5 Translational Drug Discovery Pipeline.Rmd
├── .gitignore
└── README.md
```



## Results

The results of our analyses are provided in the [Project Results](Documents/Project%20Results.pdf) document, which summarizes our key biological and clinical findings. The complete analyses and corresponding figures are available in the respective markdown files.  
Our repository also includes the original [Project Proposal](Documents/Project%20Proposal.pdf) presentation as well as the final [Project Poster](Documents/Project%20Poster.pdf).



## References

1. Aaltonen, L.A., Abascal, F., Abeshouse, A., Aburatani, H., Adams, D.J., Agrawal, N., Ahn, K.S., Ahn, S.-M., Aikata, H., Akbani, R., et al. (2020). Pan-cancer analysis of whole genomes. Nature 578, 82-93.
2. Bailey, P., Chang, D.K., Nones, K., Johns, A.L., Patch, A.-M., Gingras, M.-C., Miller, D.K., Christ, A.N., Bruxner, T.J.C., Quinn, M.C., et al. (2016). Genomic analyses identify molecular subtypes of pancreatic cancer. Nature 531, 47-52.
3. Collisson, E.A., Sadanandam, A., Olson, P., Gibb, W.J., Truitt, M., Gu, S., Cooc, J., Weinkle, J., Kim, G.E., Jakkula, L., et al. (2011). Subtypes of pancreatic ductal adenocarcinoma and their differing responses to therapy. Nature Medicine 17, 500-503.
4. Dattani, S., Samborska, V., Ritchie, H., and Roser, M. (2024). Cancer deaths by type, World, 2023. https://ourworldindata.org/cancer (Accessed: 23.06.2026)
5. Dattani, S., Samborska, V., Ritchie, H., and Roser, M. (2024). Share of population with cancer by type, World, 2023. https://ourworldindata.org/cancer (Accessed: 23.06.2026)
6. Hariharan, D., Saied, A., and Kocher, H.M. (2008). Analysis of mortality rates for pancreatic cancer across the world. HPB 10, 58-62.
7. Horak, P., Heining, C., Kreutzfeldt, S., Hutter, B., Mock, A., Hüllein, J., Fröhlich, M., Uhrig, S., Jahn, A., Rump, A., et al. (2021). Comprehensive Genomic and Transcriptomic Analysis for Guiding Therapeutic Decisions in Patients with Rare Cancers. Cancer Discovery 11, 2780-2795.
8. Huang Lab (UMN). (2021). Pre-processed CTRP v2 Training Matrices for oncoPredict Pipelines. Open Science Framework (OSF). https://osf.io/download/36qg7/
9. Liberzon, A., Birger, C., Thorvaldsdóttir, H., Ghandi, M., Mesirov, Jill P., and Tamayo, P. (2015). The Molecular Signatures Database Hallmark Gene Set Collection. Cell Systems 1, 417-425.
10. Maeser, M., Gruener, R.F., and Huang, R.S. (2021). oncoPredict: an R package for predicting in vivo or cancer patient drug response and biomarkers from cell line screening data. Briefings in Bioinformatics 22, bbab260. 
11. Mermel, C.H., Schumacher, S.E., Hill, B., Meyerson, M.L., Beroukhim, R., and Getz, G. (2011). GISTIC2.0 facilitates sensitive and confident localization of the targets of focal somatic copy-number alteration in human cancers. Genome Biology 12, R41.
12. Moffitt, R.A., Marayati, R., Flate, E.L., Volmar, K.E., Loeza, S.G.H., Hoadley, K.A., Rashid, N.U., Williams, L.A., Eaton, S.C., Chung, A.H., et al. (2015). Virtual microdissection identifies distinct tumor- and stroma-specific subtypes of pancreatic ductal adenocarcinoma. Nature Genetics 47, 1168-1178.
13. Peran, I., Madhavan, S., Byers, S.W., and McCoy, M.D. (2018). Curation of the Pancreatic Ductal Adenocarcinoma Subset of the Cancer Genome Atlas Is Essential for Accurate Conclusions about Survival-Related Molecular Mechanisms. Clinical Cancer Research 24, 3813-3819.
14. Seashore-Ludlow, B., Rees, M.G., Cheah, J.H., Heidorn, M., Wong, J.A., Nguyen, M., ... and Schreiber, S.L. (2015). Harnessing connectivity in a large-scale small-molecule sensitivity dataset. Cancer Discovery 5, 1210-1223.
15. Tanaka, M., Shinozaki-Ushiku, A., Kunita, A., Yasunaga, Y., Akamatsu, N., Hasegawa, K., and Ushiku, T. (2022). High-grade transformation of pancreatic neuroendocrine tumor associated with TP53 mutations: A diagnostic pitfall mimicking neuroendocrine carcinoma. Pathology International 72, 411-418.
16. Ye, Z., Zhou, Y., Hu, Y., Li, Q., Xu, Z., Lou, X., Zhang, W., Zhu, D., Xie, C., Zhou, Q., et al. (2024). Single-cell sequencing reveals the heterogeneity of pancreatic neuroendocrine tumors under genomic instability and histological grading. iScience 27.
17. Zhou, K., Liu, Y., Tang, C., and Zhu, H. (2025). Pancreatic Cancer: Pathogenesis and Clinical Studies. MedComm 6, e70162.




## Use of AI
 

Artificial Intelligence (AI) was used selectively in this project as a technical and research assistant to support the computational and literature review phases. 

 
**R Coding & Problem Solving**

    Code Debugging: AI helped identify syntax errors in R and suggested ways to improve the efficiency of loops where needed. 

    Script Troubleshooting: Error messages were checked with AI to better understand issues encountered while cleaning the mutation dataset. 

    Algorithmic Logic: AI provided guidance on structuring R functions for the genomic analysis. 


**Literature & Validation**

    Literature Search: Used to identify keywords and locate primary research papers regarding pancreatic cancer mutations to allow comparison to own findings. 

    Terminology Support: AI helped clarify definitions and identify appropriate scientific terminology used in oncology research. 
