Part 1 Results: Copy Number Alterations
================
Maike Kohl, Lisa Knebel, Alexander Haß, Tristan Wilms

## Research Question

**What does the somatic mutational landscape look like at the point
mutation level?**

## Overview

This part investigates the somatic mutational landscape of the PAAD
cohort using masked somatic mutation data. The analysis focuses on
identifying frequently mutated genes, characterizing mutation patterns
and determining major driver genes contributing to pancreatic cancer
development. The goal of this analysis is to provide an overview of the
genomic alterations underlying the PAAD cohort and establish the
foundation for subsequent integration with other molecular data types.

The complete analysis workflow, including all preprocessing steps,
statistical analyses and code can be found in the corresponding
[Analysis/Part1](../../Analysis/Part1_Somatic_Mutation_Landscape/)
folder.

------------------------------------------------------------------------

# 1.1 Oncoprint

In this section an oncoprint of the PAAD mutational landscape was
created. This is dominated by alterations in KRAS, TP53, SMAD4 and
CDKN2A, which also function as our driver mutations, but also lets us
know about the rest of our most occurring mutations. The oncoprint
furthermore suggested high co-occurrence between KRAS and TP53, which is
confirmed later on as well.

![](../../Figures/Part1/Oncoprint.png)

# 1.2 Recurrent SNV Aberrations

The recurrently mutated genes were identified as KRAS, TP53, SMAD4,
CDKN2A and TTN.

# 1.3 Variant Classification and Mutation Type Breakdown

It was identified that the most occurring mutation type are missense
mutations, while having a lot more SNV mutations than indels. The indels
were mostly consisting of Frameshift mutations, with In-frame mutations
having the second most type of mutations.

# 1.4 Tumor Mutational Burden

It was identified that most patients have a mutational burden between 1
and 2 TMB (mutations per Mb), while we have one patient who has more
than 300 TMB, being a hypermutator.

# 1.6 Co-occurrence and Mutual Exclusivity

It was identified that the only co-occurring genes with the driver
mutations were TP53 and KRAS, with no genes showing mutual exclusivity.

# 1.7 Pathway-Level Mutation Aggregation

The most altered Pathways have been identified based on the MAF data
utilizing the external database KEGG.This shows high overlaps with other
cancers and also with different pathways such as the MAPK signaling
pathway, being for example affected by the KRAS.

![](../../Figures/Part1/Most_Altered_Pathways.png)

# 1.8 Clinical Correlations with Mutation Status

# Summary

# Detailed Analysis

The detailed analysis workflow, including preprocessing steps
statistical analyses and code can be found in the corresponding analysis
document:

- [Part 1.1
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.1%20SNV%20(MAF_Data)%20Oncoprint.Rmd)
- [Part 1.2
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.2%20Recurrent%20SNV%20Aberrations.Rmd)
- [Part 1.3
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.3%20Variant%20Classification%20and%20Mutation%20Type%20Breakdown.Rmd)
- [Part 1.4
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.4%20Tumor%20Mutational%20Burden.Rmd)
- [Part 1.5
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.5%20Mutational%20Signatures.Rmd)
- [Part 1.6
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/Co-occurence%20and%20Mututal%20Exclusivity.Rmd)
- [Part 1.7
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.7%20Pathway-Level%20Mutation%20Aggregation.Rmd)
- [Part 1.8
  Analysis](../../Analysis/Part1_Somatic_Mutation_Landscape/1.8%20Clinical%20Correlations%20with%20Mutation%20Status.Rmd)

For an overview of all project results, return to the [Results
Overview](../README.md).

### Next Analysis Part

The results of the following analysis part are available here: [Part 2
Results](../Part2_Results/Part2_Results.md)
