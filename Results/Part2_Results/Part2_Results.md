Part 2 Results: Copy Number Alterations
================
Maike Kohl, Lisa Knebel, Alexander Haß, Tristan Wilms

## Research Question

**What are the recurrent sCNAs and how do they relate to part 1?**

## Overview

This part characterizes somatic copy number alterations (sCNAs) within
the PAAD cohort using GISTIC derived copy number data. The analysis
investigates recurrent amplification and deletion events, identifies
significantly altered genomic regions,and evaluates the overall burden
of copy number alterations across patients. The goal of this analysis is
to assess genomic instability patterns within PAAD and identify
large-scale genomic alterations that may contribute to tumor
heterogeneity.

The complete analysis workflow, including all preprocessing steps,
statistical analyses and code can be found in the corresponding
[Analysis/Part2](../../Analysis/Part2_Copy_Number_Alterations/) folder.

------------------------------------------------------------------------

# 2.0 sCNA Analysis

### 2.2 Genome-Wide CNA Landscape

To gain an understanding of the found drivers in PAAD, the first
analysis of this part focused on their distinct profiles, which followed
the expected oncogenic and tumor-suppressor patterns:

SMAD4, TP53 and CDKN2A showed the highest rate of copy number loss,
indicating those to be tumor-supressor genes. KRAS was found to be the
only oncogene out of the four drivers and proved to have characteristic
gene gains.

### 2.4 Dual-Activation in KRAS

![](../../Figures/Part2/KRAS_Dual_Activation.png)

The mosaic plot demonstrates a statistically significant association
between KRAS somatic nucleotide variants (SNV Status) and copy number
alterations (CNA Status). Tumors harboring a KRAS mutation are nearly
2.5x more likely to have an additional KRAS gene amplification compared
to wild-type tumors. This co-occurence indicates the simultaneous
presence of both mechanisms to maximize oncogenic signaling output.

### 2.5 Extended Oncoprint

The sCNA Data this part focuses on was then added onto the Oncoprint
from Part 1, which captures the full cooperative picture of multi-layer
analyses.

![](../../Figures/Part2/Extended_Oncoprint.png)

### 2.6 Two-Hit Mechanism

The Knudson two-hit mechanism of tumor formation predicts that the
development of a tumor is triggered by the loss of function of a
tumor-suppressor gene due to mutations in both alleles of the gen or a
mutation on one allele and the loss of the other allele.

![](../../Figures/Part2/Two_Hit_Mechanism.png)

All three major tumor-supressor genes (TP53,CDNK2A, SMAD4) showed
significant biallelic inactivation consistent with the two-hit model.

### 2.7 Clinical Correlations

Based on the calculation of distinct oncology markers in prior steps,
the following analyses evaluated the correlations between CIN
(chromosomal instability), TMB (Tumor mutation burden), aneuploidy
(abnormal number of chromosomes), FGA (Fraction of genome altered) and
survival probability to establish a comprehensive profile of genomic
instability.

#### Correlation of FGA and Aneuploidy score/ TMB

![](../../Figures/Part2/FGA_TMB.png)

![](../../Figures/Part2/FGA_Aneuploidy.png)

The strong correlations of FGA with both aneuploidy and TMB reveal a
highly synchronized landscape of genomic instability, consistent with
underlying genome maintenance defects.

#### Kaplan-Meier Plot

To conclude, CIN was then compared to survival probability of patients.
Usually, lower CIN values are expected to have a slower tumor
progression and better prognosis while higher CIN indicates aggressive
growth, therapy resistance and an overall lower survival.

![](../../Figures/Part2/Kaplan_Meier_CIN.png)

Unexpectedly, in this cohort higher CIN patients seemed to have better
overall survival than lower CIN patients. This phenomenon is known as
the CIN-Paradox, in which highly unstable tumors have a negative impact
on their fitness and may trigger an immune recognition or mitotic
catastrophe.

## Summary

Path 2 focused on the analysis of somatic copy number aberrations,
revealing recurrent focal deletions at key tumor-suppressor sites (TP53,
CDKN2A, SMAD4) and copy number gains at major oncogenes (KRAS). The
integration of CNA and SNV data through an extended oncoprint confirmed
that the dominant tumor-suppressors in PAAD undergo biallelic
inactivation, consistent with the classical two-hit model. Notably, KRAS
showed significant co-occurrence of point mutation and copy number gain,
suggesting that a subset of tumors make use of both mechanisms
simultaneously to maximize oncogenic signalling. Furthermore,
correlation analysises validated how active chromosomal segregation
errors (CIN) translate into structural copy-number alterations (FGA) and
overall numerical imbalances (aneuploidy) and showed a paradoxical
association of higher CIN with improved survival, a reflection of immune
recognition or mitotic catastrophe in highly unstable tumors.

# Detailed Analysis

The detailed analysis workflow, including preprocessing steps
statistical analyses and code can be found in the corresponding analysis
document:

- [Part 2.0
  Analysis](../../Analysis/Part2_Copy_Number_Alterations/2.0%20sCNA%20Analysis.Rmd)

For an overview of all project results, return to the [Results
Overview](../README.md).

### Next Analysis Part

The results of the following analysis part are available here: [Part 3
Results](../Part3_Results/Part3_Results.md)
