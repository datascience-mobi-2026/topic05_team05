Part 4 Results: Genotype Phenotype Links
================
Maike Kohl, Lisa Knebel, Alexander Haß, Tristan Wilms

## Research Question

**Do genomic alterations affect gene expression?**

## Overview

This part investigates the relationship between genomic alterations and
transcriptional phenotypes within the PAAD cohort. Somatic mutations and
copy number alterations are integrated with gene expression data to
identify associations between specific genomic events and molecular
tumor characteristics. The goal of this analysis is to understand how
genomic alterations contribute to differences in transcriptional states
and biological features observed across the cohort.

The complete analysis workflow, including all preprocessing steps,
statistical analyses and code can be found in the corresponding
[Analysis/Part4](../../Analysis/Part4_Genotype_Phenotype_Links/) folder.

------------------------------------------------------------------------

# 4.1 & 4.2 Log-transformation of TPM data, quality control and Exploratory Data Analysis

## Log-Transformation

1.  A (log2(TPM + 1)) transformation was applied to the expression
    matrix (TPM values). The pseudo count (+1) was applied in order to
    avoid log2(0) for unexpressed genes. Mathematically, this normalizes
    highly right-skewed data. Biologically, this ensures that
    e.g. extremely high-expressing housekeeping genes do not dominate
    the PCA variance.

To assess sequencing depth across individuals, the total TPM sums per
patient were computed. The data was visualised using a histogram.

![](../../Figures/Part4/Quality_Control_Sequencing_Depth.png)

## Principal Component Analysis

A PCA scatter plot was generated. This projects the patients onto the
two dimensions capturing the highest variance (PC1 and PC2). The Top 5
Genes explaining the most variance were illustrated in a Biplot.

![](../../Figures/Part4/PCA_Biplot_Top_5_Drivers.png)

In order to link the ID names to actual genes andto find out which
Pathway they are involved in the Organism Homo sapiens Gene Database
(org.Hs.eg.db) was used. Source:
<https://bioconductor.org/packages/release/data/annotation/html/org.Hs.eg.db.html>
DOI: 10.18129/B9.bioc.org.Hs.eg.db

![](../../Figures/Part4/ID_Gene_Names.png)

## Clustering Analysis

A Silhouette analysis strongly recommended the division into three
clusters. Hence, a K-Means clustering with k=3 was done.

![](../../Figures/Part4/K-Means_Clustering.png)

Cluster 3 itself however, was heterogenous with a sub cluster (A) on the
left upper side and an other cluster (B) on the right lower side of
cluster 3. This was not only visual on the PCA scatter plot but also
when put into relation with the top 5 Variance explaining genes
resulting in a bimodal distribution. Thus, subcluster 3A and subcluster
3B were analysed individually.

![](../../Figures/Part4/K-Means_Sub_Clustering.png)

Sub cluster 3 A and sub cluster 3 B show a significant difference in
transcription rates (TPM) in regards to the top 5 Genes of interest.
More precisely, over all top 5 genes sub cluster 3 B shows especilally
high values when compared to all other clusters. Over all, Sub cluster
3A shows the lowest values.

![](../../Figures/Part4/Boxplot_Including_Subclusters_3A_%26_B.png)

## Kaplan-Meier Analysis

In order to find out whether these clusters had a genuine impact on the
survival rate of tha patients a Kaplan-Meier-Plot was done, comparing
the survival rates especially of Sub clusters 3A and 3B.

![](../../Figures/Part4/Kaplan-Meier-Plot.png)

## Gene Set Enrichment Analysis (GSEA)

As the significance of sub cluster 3A & 3B for survival was clearly
shown with a 100% survival rate for sub cluster 3A and no survivors
after 500 days in sub cluster 3B the main goal was to find out what lead
to those significantly different outcomes for a patient in sub cluster
3A as opposed to a patient in sub cluster 3B.

In order to answer this question a Gene Set Enrichment Analysis (GSEA)
was done focusing on the top 10 differences in gene expression. The GSEA
shows that sub cluster 3A (survivors) had significantly higher
expression in regards to the important drivers compared to sub cluster
3B. Surprisingly, cluster 3B shows no bars leading to the conclusion
that especially the up regulation of the pathways shown in the GSEA lead
to the higher survival. Nevertheless, it remains unclear whether these
findings are in fact significant due to the small sizes of the sub
groups. Moreover, the box plots create an opposing picture to the GSEA,
as in the box plots cluster 3A shows a significant up regulation of
pathways significant to PAAD development.

![](../../Figures/Part4/GSEA.png)

# 4.3 Cis-Effects

## Does Alteration of a Gene Change Its Own Expression?

To investigate potential cis-effects, we performed a correlation
analysis between genomic alterations—identified using GISTIC—and the
corresponding transcript expression levels (TPM). Due to the fact that
the p-values were all above the limit of 5%, there was no significant
cis-effect detectable, indicating that these specific genomic
alterations do not drive the observed expression changes in a
statistically significant manner.

![](../../Figures/Part4/Cis_Effects_Analysis.png)

# 4.4 Trans-Effects

## Does Alteration of a Driver Affect Downstream Pathways?

To explore trans-effects, we analyzed the Epithelial-to-Mesenchymal
Transition (EMT) score in relation to the SMAD4 status. Despite it being
considered a tumor suppressor SMAD4 activity has previously been linked
to the progression towards the aggresssive mesenchymal cancer type. The
Idea was to analyze whether SMAD activity drives
Epithelial-to-Mesenchymal Transition (EMT) fueling the aggressive nature
of the tumor. In fact, using the Median Split method it was shown that
active SMAD4 lead to a significantly higher EMT.

![](../../Figures/Part4/EMT_SMAD4_Analysis.png)

# 4.5 Defining Multi-Layer Alteration Status

The heatmap shows that all four major PAAD driver genes are altered
across multiple patients, exclusively through single‑hit events (SNVs or
deep deletions). No double‑hit cases are observed, indicating that while
these drivers are frequently disrupted, they typically occur through a
single genomic mechanism per gene. The pattern reflects the
characteristic PAAD landscape, where KRAS activation and TP53 loss
dominate, with CDKN2A and SMAD4 contributing additional tumor‑suppressor
disruption in subsets of tumors.

# 4.6 Genome-Wide Differential Expression Between Alteration Groups

Differential expression analysis shows only modest or no expression
differences between altered and intact groups for each driver gene. As a
result, the volcano plots contain few strongly regulated genes. When
these weak DE signals are ranked for GSEA, none of the Hallmark pathways
reach significance. This is expected in PAAD, where driver mutations
such as KRAS, TP53, SMAD4, and CDKN2A typically do not produce strong
transcriptomic stratification, leading fgsea to return no enriched
pathways.

![](../../Figures/Part4/Volcano_Plot_KRAS.png)
![](../../Figures/Part4/Volcano_Plot_TP53.png)
![](../../Figures/Part4/Volcano_Plot_CDKN2A.png)
![](../../Figures/Part4/Volcano_Plot_SMAD4.png)

# 4.7 Comparing Perturbation Signatures Across Drivers

The UpSet plot shows substantial overlap among the top 200
differentially expressed genes associated with KRAS, TP53, SMAD4, and
CDKN2A alterations. The largest intersections involve genes shared
across multiple drivers, indicating that these mutations trigger broadly
similar downstream transcriptional responses. Unique gene sets exist for
each driver, but the dominant pattern is shared perturbation, reflecting
the convergent biology of PAAD where different driver mutations affect
overlapping pathways and cellular programs. Interestingly SMAD4 despite
not being the most mutated gene is the one which has the highest
overlaps with other genes, while KRAS has the most combined overlaps
with another driver mutation.

![](../../Figures/Part4/UpSet_Plot_Overlap_Genes.png)

# Detailed Analysis

The detailed analysis workflow, including preprocessing steps
statistical analyses and code can be found in the corresponding analysis
document: - [Part 4.1 & 4.2
Analysis](../../Analysis/Part4_Genotype_Phenotype_Links/4.1%20%26%204.2%20Preprocessing%20%26%20EDA.Rmd) -
[Part 4.3
Analysis](../../Analysis/Part4_Genotype_Phenotype_Links/4.3%20Cis%20Effects.Rmd) -
[Part 4.4
Analysis](../../Analysis/Part4_Genotype_Phenotype_Links/4.4%20Trans%20Effects.Rmd) -
[Part 4.5
Analysis](../../Analysis/Part4_Genotype_Phenotype_Links/4.5%20Defining%20Multi-Layer%20Alteration%20Status.Rmd) -
[Part 4.6
Analysis](../../Analysis/Part4_Genotype_Phenotype_Links/4.6%20Genome-Wide%20Differential%20Expression%20Between%20Alteration%20Groups.Rmd) -
[Part 4.7
Analysis](../../Analysis/Part4_Genotype_Phenotype_Links/4.7%20Comparing%20Perturbation%20Signatures%20Across%20Drivers.Rmd)

For an overview of all project results, return to the [Results
Overview](../README.md).

### Next Analysis Part

The results of the following analysis part are available here: [Part 5
Results](../Part5_Results/Part5_Results.md)
