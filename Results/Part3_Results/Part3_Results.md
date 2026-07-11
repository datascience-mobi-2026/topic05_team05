Part 3 Results: Expression Clustering
================
Lisa Knebel, Maike Kohl, Alexander Haß, Tristan Wilms

## Research Question

**Can patients be grouped based on gene expression profiles?**

## Overview

In this part of the project, we investigated whether the PAAD patients
can be grouped into distinct molecular subgroups based on their gene
expression profiles. After preparation of transcriptomic data, highly
variable genes were selected and used for unsupervised clustering
approaches. The resulting clusters were visualized and biologically
characterized using differential expression analysis, pathway enrichment
analysis, genomic alterations and clinical annotations.

The complete analysis workflow, including all preprocessing steps,
statistical analyses and code can be found in the corresponding
[Analysis/Part3](../../Analysis/Part3_Expression_Clustering/) folder.

------------------------------------------------------------------------

# 3.1 Clustering Methods

## Identification of patient clusters

To identify distinct patient subgroups, gene expression profiles of the
PAAD patients were analyzed using unsupervised clustering approaches.
Before clustering, expression data were log2-transformed and
standardized using Z-score scaling to reduce differences in expression
range between genes.

To focus on the most informative patterns, highly variable genes (HVGs)
were selected. Different numbers of HVGs (500, 1000, and 2000) were
evaluated to determine the optimal number for clustering.

Patient clustering was performed using k-means and hierarchical
clustering. Different numbers of clusters were tested with elbow method
based on within-cluster sum of squares and silhouette analysis. This
evaluation indicated that three clusters provided the most robust
separation of patients. The highest clustering stability was achieved
using 2000 HVGs, with an agreement of 82.5% between k-means and
hierarchical clustering.

Therefore, three clusters on 2000 HVGs were selected for all subsequent
analyses.

# 3.2 Visualizing Clusters

## Principal Component Analysis

To investigate the structure of the identified clusters, principal
component analysis (PCA) was performed.

The first two principal components explained 34.5% of the total
variance. Cluster 2 showed a clear separation along PC1, whereas Cluster
1 and Cluster 3 showed partial overlap.

![](../../Figures/Part3/PCA_Clusters.png)

## UMAP visualization

To further investigate whether the structure of the transcriptomic data
becomes more visible in a non-linear space, UMAP dimensionality
reduction was applied.

Compared to PCA, UMAP provided a clearer separation of the identified
clusters. Cluster 2 formed a distinct and compact group, supporting its
unique transcriptional profile, while Cluster 1 and Cluster 3 showed
closer similarity.

![](../../Figures/Part3/UMAP_Clusters.png)

## Expression heatmap

To visualize the expression patterns of the clusters, a heatmap based on
the 2000 HVGs was generated, where the patients were annotated according
to their assigned cluster.

The heatmap demonstrated distinct gene expression patterns across the
three clusters, further supporting the presence of patient subgroups
defined by their gene expression.

![](../../Figures/Part3/Expression_Heatmap.png)

# 3.3 Characterising the Clusters

## Differential expression analysis

To identify the genes that contribute to the differences between the
expression clusters, differential expression analysis was performed
using a Wilcoxon rank-sum test comparing each cluster against all
remaining patients. Genes were considered significant when fulfilling
the criteria of adjusted p-value \< 0.05 and \|effect size\| \> 1.

The effect size here represents the difference in Z-score transformed
expression values between the respective cluster and all other samples
and therefore provides an estimate of the strength of cluster-specific
expression changes, which helps identify biologically relevant marker
genes.

Differential expression analysis revealed distinct expression patterns
across the three clusters. Cluster 1 was predominantly characterized by
upregulated marker genes, with 326 significant genes identified. Cluster
2 showed predominantly downregulated marker genes, with 1348 significant
genes identified, whereas Cluster 3 displayed a mixed expression pattern
with 184 significant genes identified in total.

The top 10 most significant marker genes are labeled in the
corresponding volcano plots.

![](../../Figures/Part3/Volcano_Plot_Cluster1.png)
![](../../Figures/Part3/Volcano_Plot_Cluster2.png)
![](../../Figures/Part3/Volcano_Plot_Cluster3.png)

## Pathway enrichment

To investigate the biological processes underlying the identified
expression patterns, significant marker genes were analyzed using
over-representation analysis (ORA) based on gene sets from the Molecular
Signatures Database (MSigDB). This analysis was performed for each
cluster to identify pathways associated with the gene expression
patterns of the clusters.

### Cluster 1

Cluster 1 showed an immune-associated transcriptional profile compared
to the remaining patients. ORA of upregulated marker genes revealed
enrichment of immune-related pathways, including Allograft Rejection,
Inflammatory Response, Complement, Interferon Gamma Response, and
EMT-related signatures.

These results indicate increased immune-associated transcriptional
activity within Cluster 1 and suggest that this subgroup is
characterized by an inflammatory tumor microenvironment.

![](../../Figures/Part3/ORA_Cluster1_up.png)

### Cluster 2

Cluster 2 represented a distinct transcriptional subgroup with a unique
gene expression profile compared to the remaining patients.

ORA of upregulated marker genes revealed a very strong enrichment of the
pancreas beta-cell hallmark pathway (fold enrichment = 28.6, adjusted
$p = 3.9 \times 10^{-14}$), indicating a transcriptional program
associated with beta-cell-like characteristics.

![](../../Figures/Part3/ORA_Cluster2_up.png)

Additionally, ORA of downregulated marker genes identified biological
pathways with reduced expression in Cluster 2 compared to the remaining
patients, further supporting the distinct transcriptional profile of
this subgroup.

![](../../Figures/Part3/ORA_Cluster2_down.png)

### Cluster 3

Cluster 3 displayed a distinct transcriptional profile associated with a
well-differentiated epithelial phenotype.

ORA of upregulated marker genes revealed enrichment of the Estrogen
Response Early and Estrogen Response Late hallmark gene sets. Although
these pathways are named after estrogen signaling, they primarily
comprise genes involved in epithelial cell-cell junctions and cell
polarity in the context of pancreatic cancer. Their enrichment therefore
reflects a well-differentiated epithelial transcriptional program,
consistent with the classical pancreatic cancer subtype.

![](../../Figures/Part3/ORA_Cluster3_up.png)

## Histological Characteristics

The strong enrichment of the pancreas beta-cell hallmark pathway in
Cluster 2 was unexpected, since the PAAD cohort predominantly consists
of pancreatic ductal adenocarcinomas (PDAC), which are not typically
associated with beta-cell-specific transcriptional programs. To
investigate this observation further, the distribution of histological
diagnoses was compared between clusters using the sample metadata
annotations.

Cluster 2 showed a distinct histological composition compared to the
remaining clusters. 6 of the 11 patients in Cluster 2 were diagnosed
with neuroendocrine carcinoma, whereas no such cases were observed among
the remaining patients. Neuroendocrine tumors originate from
hormone-producing endocrine cells of the pancreas and therefore exhibit
transcriptional programs that differ from PDAC, providing a biological
explanation for the pronounced pancreas beta-cell signature observed in
Cluster 2.

![](../../Figures/Part3/Histological_Diagnosis.png)

## Genomic Characteristics

To investigate whether the identified clusters were associated with
distinct genomic alterations, mutation frequencies of recurrently
mutated genes and the overall copy number alteration (CNA) burden were
compared between clusters.

### Mutation Frequencies

Mutation frequencies of the 30 most frequently mutated genes were
compared between each cluster and the remaining patients using Fisher’s
Exact Test.

Among the analyzed genes, only the established pancreatic cancer driver
genes KRAS, TP53, SMAD4, and CDKN2A showed significant differences
between clusters. Cluster 1 exhibited a significantly reduced frequency
of KRAS mutations, while Cluster 2 showed significantly reduced
frequencies of both KRAS and TP53 mutations, with TP53 mutations being
completely absent from this cluster. In contrast, Cluster 3 showed
significantly increased mutation frequencies for all four driver genes,
consistent with its classical pancreatic cancer biology.

The heatmap also revealed a broader trend across the remaining genes.
Cluster 2 generally displayed lower mutation frequencies, whereas
Cluster 3 showed increased mutation frequencies across many genes,
including those that did not reach statistical significance. Cluster 1
exhibited an intermediate pattern with a tendency towards reduced
mutation frequencies.

![](../../Figures/Part3/Mutation_Enrichment_Heatmap.png)

### Copy Number Alterations Burden

To further characterize genomic instability, the overall CNA burden was
compared between clusters using the GISTIC thresholded data.

Cluster 1 showed a significantly lower CNA burden than the remaining
patients (median 1604 vs. 7913 altered genes;
$p = 2.04 \times 10^{-9}$), whereas Cluster 3 exhibited a significantly
higher burden (median 7737 vs. 1945 altered genes;
$p = 1.01 \times 10^{-7}$). Although Cluster 2 showed the highest median
CNA burden (11937 vs. ,047 altered genes), this difference was not
statistically significant (p = 0.227), likely due to the small sample
size. The elevated CNA burden despite the low frequency of classical
PAAD driver mutations is consistent with the heterogeneous genomic
landscape of pancreatic neuroendocrine tumors.

![](../../Figures/Part3/CNA_Burden.png)

## Clinical Characteristics

Finally, the identified expression-based clusters were evaluated with
respect to clinical characteristics, including tumor stage, tumor grade,
age and sex.

Significant differences were observed only for Cluster 2. Tumor stage
and grade were significantly associated with this cluster (adjusted p =
0.025 and adjusted p = 0.004), whereas no significant associations were
found for Clusters 1 or 3. Moreover, neither age nor sex differed
significantly between any of the clusters.

Compared to the remaining patients, Cluster 2 was enriched for
early-stage tumors (Stage 0a–IIB with no Stage III or IV cases) and
well-differentiated tumors (predominantly Grade 1 with no Grade 3 or 4
tumors). These findings further support the distinct molecular and
histological characteristics of Cluster 2 identified throughout the
previous analyses.

![](../../Figures/Part3/Clinical_Stage_Grade_Distribution.png)

# Summary

Unsupervised clustering of gene expression profiles identified three
distinct patient subgroups within the PAAD cohort. These clusters
differed not only in their global expression patterns but also in their
underlying biological pathways, genomic alterations, histological
composition and clinical characteristics.

Cluster 1 was characterized by immune-related transcriptional programs
and a comparatively low burden of genomic alterations. Cluster 2
represented a distinct subgroup with a pronounced pancreas
beta-cell-like expression signature that was explained by an enrichment
of neuroendocrine carcinoma cases and was further characterized by
reduced frequencies of classical PAAD driver gene mutations and earlier,
well-differentiated tumors. In contrast, Cluster 3 exhibited a
well-differentiated epithelial transcriptional profile consistent with
the classical pancreatic cancer subtype, accompanied by increased
frequencies of major driver gene mutations and a significantly higher
CNA burden.

# Detailed Analysis

The detailed analysis workflow, including preprocessing steps
statistical analyses and code can be found in the corresponding analysis
documents:

- [Part 3.1
  Analysis](../../Analysis/Part3_Expression_Clustering/3.1%20Clustering%20Methods.Rmd)
- [Part 3.2
  Analysis](../../Analysis/Part3_Expression_Clustering/3.2%20Visualizing%20Clusters.Rmd)
- [Part 3.3
  Analysis](../../Analysis/Part3_Expression_Clustering/3.3%20Characterising%20the%20Clusters.Rmd)

For an overview of all project results, return to the [Results
Overview](../README.md).

### Next Analysis Part

The results of the following analysis part are available here: [Part 4
Results](../Part4_Results/Part4_Results.md)
