Part 5 Results: Outcome Prediction
================
Maike Kohl, Lisa Knebel, Alexander Haß, Tristan Wilms

## Research Question

**Can we use those relations to predict patients’ outcomes?**

## Overview

This part focuses on the final integration and interpretation of the
molecular findings generated throughout the previous analyses. The
analysis combines relevant genomic, transcriptomic and/or clinical
features to further investigate biological relationships and identify
patterns contributing to tumor heterogeneity within the PAAD cohort. The
goal of this analysis is to provide additional insights into the
biological relevance of the identified molecular features and to further
characterize their potential impact on pancreatic cancer subgroups.

The complete analysis workflow, including all preprocessing steps,
statistical analyses and code can be found in the corresponding
[Analysis/Part5](../../Analysis/Part5_Outcome_Prediction/) folder.

------------------------------------------------------------------------

# 5.1 KRAS Variant Level Analysis

This section of the project focused on KRAS, whose mutations can appear
in form of different nucleotide substitutions. Those were identified and
their downstream pathway expression analyzed.

## Confirmation of most prominent subtypes.

In order to compare downstream expression of different subsitutions,
those had to be found first.

![](../../Figures/Part5/KRAS_Variants.png)

Analysis confirmed G12D to be the most prominent subtype, which
correlated with our prognosis based on PAAD literature.

## Comparing VAF between subgroups

Calculating and comparing (via a Kruskal-Wallis test) the Variant Allele
Frequency between the three subgroups did not result in any significant
differences, indicating that no variant is under stronger clononal
selection than others based on VAF.

VAF for each subgroup (excluding G12C which is not a characteristic PAAD
substitution) exhibited a median below the 0.5 heterozygous threshold,
which reflects how the wildtype allele is usually retained.

![](../../Figures/Part5/KRAS_VAF.png)

### Comparing downstream expression

A second Kruskal-Wallis test then confirmed the known biological
differences in Kras variants to not have any significant difference in
RAS pathway gene expression. This lets us conclude that on a
transcriptional level, variants probably share a similar downstream
pathway.

# 5.2 WGCNA - Co-Expression Network Analysis

# 5.3 Supervised Integration, Predicting Mutation Status from Expression

Now taking a different approach, this part will focus on whether or not
it is possible to predict a patients specific mutation from their gene
expression profile alone. Instead of looking at mutations first and then
the changed expression, we ask if expression can lead to mutational
cause.

For this, the top 2000 most variable genes were used for Elastic Net
Logistic Regression, which allowed further comparison between our four
main driver genes.

![](../../Figures/Part5/Elastic_Net_Regression.png)

All four driver mutations showed consistently high AUC (Area under the
Roc Curve) values. Biologically, each result is consistent with driver
characteristics; CDKN2A had the best prediction values, easlily
explained by its reoccurent homozygous deletion and following lack of
expression. This lack can direclty lead to prediction of mutation. Both
KRAS and TP53 target a multitude of known target genes, producing a very
strong and consistent transcriptional signature, which makes their
strong prediction values expected. Only SMAD4 fell below the 0.75
threshold (which is commonly used for good prediction), indicating its
characteristic transcriptomic signal to be quieter.

Taking into account each result, accurate predictions of underlying
mutations based on gene expression proved to be successful.

# 5.4 Non-negative Matrix Factorisation (NMF)

The main question asked in this part will be whether we can predict cell
states, so distinct transcriptional programs currently active in PAAD
patients. Instead of taking a hard clustering approach (as done in Part
3, see k-means) which assigns patients to single, isolated clusters,
this following soft clustering will capture the true cellular
heterogeneity of cancer tumors.

## Decomposition into cellular programs

NMF will offer the multi-component framework needed to deconstruct the
global expression matrix into additive biological programs, allowing us
to look at the fractional blend of multiple cellular profiles active in
each patient. The unsupervised clustering with k = 5 (decided on the
results of Cophenetic Correlation Plots) revealed 5 distinct components
each identifying with a different cellular program.

![](../../Figures/Part5/NMF_Components.png)

##### Identifying and characterizing the top 20 mutated genes inside of each component revealed the following subtypes:

Component 1 - Neuroendocrine: representing pancreatic neuroendocrine
tumor (PanNET) profiles. Its cohort was small and embodied an unexpected
cell program, identifying this component as a rare PAAD subtype, which
was further proved by its lack of KRAS mutations and little expression
of the other driver mutations.

Component 2 - Classical / Ductal Epithelial: representing classic
epithelial malignant tumor cells. This component was characterized by
high TP53 and CDKN2A mutations, which explained its aggression and
malignancy.

Component 3 - Exocrine / Acinar: representing healthy parenchymal tissue
contamination captured during resection.

Component 4 - Immune: representing B-cell and plasma cell infiltration
within the tumor microenvironment.

Component 5 - Basal-like: represening an aggressive,
poorly-differentiated squamous phenotype with desmoplastic stroma. Given
the dominant nature of both KRAS and TP53 mutations within this subtype,
this malignancy could be explained.

## Connection of components to survival

To further analyze the found components, a Kaplan-Meier plot was used to
visualize survival probability, giving further insights into each
components traits.

![](../../Figures/Part5/Kaplan_Meier_Plot.png)

C2 (classical epithelial subtype) and C5 (basal-like subtype) proved to
be of malignant nature while C1 (neuroendocrine) yet again stood out for
having a good survival prognosis, confirming it as a non-standard PAAD
subtype.

## Cross-Validation with clinical data

To validate our categorizations with previously published PAAD
literature, the found components were compared to those of Moffitt et
at. (which proposed a 2-component framework) and Bailey et
al. (5-component framework), respectively.

![](../../Figures/Part5/Alluvial_Plot.png)

This multi-layer alluvial pathing traced individual patient trajectories
across all three classification systems, revealing flawless structural
consensus. Thus, we considered our 5 component framework and its
respective cellular programs to be confirmed and applicable for
following analyses.

# 5.5 Translational Drug Discovery Pipeline

Transcriptomic classification using Non-Negative Matrix Factorization
provided valuable insight into the biological heterogeneity of
pancreatic cancer which opened the path to translating these expression
patterns into viable clinical options. To bridge this gap, this section
deploys the “oncoPredict” machine learning pipeline by using drug
screening data from the Cancer Therapeutics Response Portal (CTRP).

The primary objectives were the prediction of drug sensitivity of each
component just as identification of the drug to which they were most
sensitive to.

## Drug Sensitivity Prediction

![](../../Figures/Part5/Drug_Sensitivity_Prediction.png)

Global cross-cohort screening initially revealed an absolute segregation
between a hyper-sensitive microenvironment cluster (notably C4 and C1)
and a highly chemoresistant malignant block consisting of C2 (Classical)
and C5 (Basal-like) tumors.

## Drug per Component

While the previous analysis looked at which drugs would be the best fit
for all 5 components together, the next step was to focus on each
subtype respectively, identifying which drug was predicted to work best
for each. This time, Component 1 (neuroendocrine subtype) was excluded
for its unusual PAAD nature.

The first run chose Leptomycin B (an inhibitor of nuclear export) as the
best drug for each of the 4 remaining subtypes. Since Leptomycin B
triggers apoptosis in not only tumor cells but also healthy ones, it is
historically limited in clinic due to systemic toxicity.

In a next step, Leptomycin B was therefore excluded. This changed the
best fit to LBH-589, known as Panobinostat (an Histone-Deacetylase
inhibitor) for the components C2, C3 and C4. Most notably, the
universally chemoresistant C5 (Basal-like) phenotype demonstrated an
isolated, acute reliance on the second-generation Hsp90 chaperone
inhibitor AT13387, known as Onalespib.

### The Undruggable Genomic Layer

Since KRAS and TP53 were identified to be defining the malignant nature
of C2 and C5, the next drug prediction focused on those respectively.  
Screening for individual KRAS and TP53 targeted drugs yielded zero
single-agent hits, mathematically confirming the notoriously
“undruggable” and complex nature of these core alterations when targeted
in isolation.

# Detailed Analysis

The detailed analysis workflow, including preprocessing steps
statistical analyses and code can be found in the corresponding analysis
document:

- [Part 5.1
  Analysis](../../Analysis/Part5_Outcome_Prediction/5.1%20KRAS%20Variant%20Level%20Analysis.Rmd)
- [Part 5.2
  Analysis](../../Analysis/Part5_Outcome_Prediction/5.2%20WGCNA%20-%20Co-Expression%20Network%20Analysis.Rmd)
- [Part 5.3
  Analysis](../../Analysis/Part5_Outcome_Prediction/5.3%20Supervised%20Integration%20Mutation%20Prediction.Rmd)
- [Part 5.4
  Analysis](../../Analysis/Part5_Outcome_Prediction/5.4%20Non-negative%20Matrix%20Factorisation%20.Rmd)
- [Part 5.5
  Analysis](../../Analysis/Part5_Outcome_Prediction/5.5%20Translational%20Drug%20Discovery%20Pipeline.Rmd)

For an overview of all project results, return to the [Results
Overview](../README.md).
