Non-negative Matrix Factorisation (NFM) for Expression Programs 

#Can we predict cell states, so distinct transcriptional programs currently active in PAAD patients? 

NMF takes the input (genes and patients) and then matches genes with so called programs (Biological programs), then telling which program(s) are how active in each patient 
unlike PCA, NFM components are non-negative and additive (allowing heterogeneity in each patient) 

Main aspect here in comparison to path 4 is the so called 'soft clustering' aspect. we are looking at MULTIPLE cell states simultaneously, giving each patient a percentage of programs their mutational signature is made of. 


Installing/Loading of needed package 
```{r}
if (!require("NMF")) install.packages("NMF")
library(NMF)
```

Preparation of the expression matrix
NMF needs a non-negative matrix: log2(TPM+1) is already non-negative.
In order to keep trace of our computations, we also need to filter for variance.This chunk will be identical to the one in 5.3 
```{r}
# Calculate variance per gene across all tumor patients
gene_vars <- apply(tpm_tumor, 1, var)

# Top 2000 most variable genes
top_var_genes <- names(sort(gene_vars, decreasing = TRUE))[1:2000]

# Subset TPM of those genes
tpm_filtered <- tpm_tumor[top_var_genes, ]

# NMF needs genes as rows, samples as columns (already correct)
# Converting to plain matrix
nmf_input <- as.matrix(tpm_filtered)

# Verify no negative values
min(nmf_input)
dim(nmf_input)
```


#choosing the number of components 
We do not know in advance how many programs make up the tumors, so we will run NMF across a range, creating Cophenetic Correlation Plots. 
The point where this metric drops sharply—that is considered the mathematically "optimal" number of programs.
The higher the cophenetic correlation, the more stable and more reproducible are the components:
```{r}
# Testing ranks 2 to 6 (range taken from literature, seem sto be considered typical)
set.seed(42) #for reproducibility 
nmf_rank_survey <- nmf(nmf_input,
                        rank = 2:6,
                        nrun = 10,        # 10 random initialisations per rank since NMF is sensitive to it, running 10 times per rank and testing gives the best and most stable results. 
                        method = "brunet", # standard NMF algorithm
                        .options = "p")    # parallel processing if available

# Plot cophenetic correlation and other quality metrics
plot(nmf_rank_survey)
```
#Explaination of plots: 

Cophenetic: 
measures how robustly sample clusters are preserved across multiple NMF runs. A value close to 1.0 means patients always cluster with the exact same peers
Here: Rank 2 or Rank 5 are close to 1.0 

Dipersion: 
looks at the consensus matrix (heatmap of how often patients cluster together) High dispersion close to 1.0 means the blocks of the heatmap are perfectly differenciated and black-and-white (distinct clusters)
Here: Rank 2 or Rank 5 are close to 1.0 

Evar: 
Explained variance. Explains what percentage of the total biological variation in dataset is captured by the model.
Higher is better
Here: Rank 5 (after that is starts to plateau)

Residuals and RSS: 
residual=difference between an observed value and the value predicted by a regression model
RSS (Residual Sum of Squares)= a single number that quantifies the overall discrepancy between the data and the model predictions = mathematical error (calculated as the sum of the squares of all residuals)
Graph goes down with increasing ranks, which is always the case (since we are giving the model more flexability)
We have to look for an 'elbow'
Here: Rank 4 and Rank 5

Silhouette: 
measures how close a patient is to their own cluster compared to other clusters. It has different lines for the "Basis" (genes), "Coefficients" (patients), and "Consensus".
High = close to 1.0 means patients are perfectly assigned.

Sparseness: 
measures how "clean" the matrix weights are. High sparseness means genes belong specifically to one program rather than being weakly shared across all programs.
Here: It rises steadily and plateaus around ranks 4 and 5.


#Final verdict: 
Looking at the seven plots together, 2 and 5 stand out. 
2 is too simplistic for complex cancer biology (usually only differenciates between tumor vs wildtype)
Rank 5 will thus be chosen 


NFM 
```{r}
# Rank 5 was chosen as the optimal one 
optimal_rank <- 5

set.seed(42)
nmf_result <- nmf(nmf_input,
                   rank = optimal_rank,
                   nrun = 30,           # more runs for final stable solution, gives more stable results than the rank survey dor which a lower number was enough 
                   method = "brunet",
                   .options = "p")

# Check result
nmf_result
```



How does NMF work on a matrices level? 
        V = W*H 
V = expression matrix (input) 
W = (genes × components)
H = (components × patients) 

```{r}
# W matrix: how much each gene contributes to each component
W <- basis(nmf_result)
dim(W)

# H matrix: how active each component is in each patient
H <- coef(nmf_result)
dim(H)

# Assigning each patient to their dominant component
patient_groups <- apply(H, 2, which.max) # which.max assigns each patient to the component they score highest on
table(patient_groups)
```


#Top genes per component 
The genes with the highest W values for each component are the defining genes of that transcriptional program. 
```{r}
# Top 20 genes per component
for (comp in 1:optimal_rank) {
  cat("\nComponent", comp, "— top genes:\n")
  top_genes_nmf <- rownames(W)[order(W[, comp], decreasing = TRUE)][1:20]
  print(top_genes_nmf)
}
```

Visualizing patient assignments, so matrix H:
```{r}
# we eill use a pheatmap instead of a heatmap for better results (Z-row scaling legend with standard deviation etc.)
library(pheatmap)

 # labeling the rows corresponding to their components
rownames(H) <- c("1", "2", "3", "4", "5") 

pheatmap(H, 
         cluster_rows = TRUE,   # Clusters the 5 programs
         cluster_cols = TRUE,   # gropus all 185 patients into clear metagenomic profiles 
         scale = "row",         # Normalizes values across the rows
        
         show_rownames = TRUE,  # FIXED: This forces the numbers 1-5 to print next to their rows!
         show_colnames = FALSE, # hiding of patient names since cluster of them would make everything unreadable + it is not useful in this case 
         color = colorRampPalette(c("white", "#FDDBC7", "#D6604D", "#B2182B"))(100), # creates multi-shade red palette
         main = "NMF Component Activity per Patient (PAAD)")
```

Color represents Z-scores (red is high activity relative to average, white is low), the hierarchical tree at the top has automatically grouped patients who share the same tumor-makeup together

Component 1 - Neuroendocrine Program 
shows a highly isolated but intense group. Comparing this with the top 20 genes we see that this group is a distinct subpopulation with Neuroendocrine Differentiation. This is a rare tumor type (PanNETs) expressing definitive endocrine markers like CHGA (chromograins), Insulin (INS), and Glucagon (GCG). 

Component 2 - Classical/Ductal Epithelial Program (core malignant)
Top genes include Trefoil Factors (TFF1/2/3) which are  expressed in gastric and intestinal epithelium and strongly associated with the classical PAAD subtype
This finding directly correlates to the literature of Moffit et al. and Collisson et al.

Component 3 - Exocrine/Acinar Contamination Program
Every  gene here is a pancreatic exocrine enzyme (for breaking down fats and proteins). 
This represents normal cell "contamination" or infiltration caught in the tumor biopsy. Tumor resection often captures adjacent, healthy exocrine tissue since they are embedded in normal pancreatic parenchyma. yet it proves that our model can isolate standard healthy tissue background noise from the true cancer signal.

Component 4 - Immune/B-cell Program
Every single one of the found genes (IGKC, IGHG1, IGKV3-20, IGHA1, etc.) is an Immunoglobulin heavy or light chain variable/constant region transcript.
This is a highly robust Immune Signature, specifically reflecting a dense infiltration of Plasma Cells and B-Lymphocytes within the tumor stroma (a usual hotspot of immune cells)

Component 5 - Basal-like / Aggressive Squamous + Active Desmoplastic Stroma (core malignant)
Top genes are Cytokeratins (KR..), structural Collagens (COL..), Fibronectin (FN1) and Metalloproteinases (MMP..), indicating a highly aggressive, poorly-differentiated Basal-like cancer state.
COL and MMP prpresent the Desmoplasia, a dense scar tissue shield that pancreatic tumors build to protect themselves


Without being told anything about known subtypes, the unsupervised NMF analysis recovered the same biological groupings as literature (moffit et al., Bailey et al., etc.)



IMPORTANT: Running 2.0 sCNA Analysis previously is necessary for the following steps. Since it is pretty much the whole document we will need, running it is easier than copying the whole code in here. 


#Connecting NMF groups to clinical data 
We used NMF (RNA layer) to untangle our data  into 5 distinct biological programs
Now, we include DNA layer with TMB and FGA (how much of the chromosomal structure is broken/altered)
We try to prove that RNA groups are completely tied to the underlying DNA damage

#The Big Picture 
is there ANY difference? looking at all 5 groups simultaneously as a single collective system
```{r}
# Getting short barcodes for TPM tumor samples
tpm_barcodes_nmf <- substr(colnames(nmf_input), 1, 12)

# Creating NMF group data frame
nmf_df <- data.frame(
  short_barcode = tpm_barcodes_nmf,
  nmf_group = as.factor(patient_groups)
)

# Merging with combined_df for clinical and mutation data
nmf_clinical <- merge(nmf_df, combined_df, by = "short_barcode")

# Comparing FGA between NMF groups (2.0 needed here)
kruskal.test(FGA ~ nmf_group, data = nmf_clinical)

# Comparing TMB between NMF groups (done in 2.0)
# kruskal Wallis test chosen since there are more than two groups and it is a non-normal distribution
kruskal.test(TMB ~ nmf_group, data = nmf_clinical)

# Comparing survival between NMF groups via a kaplan meier plot
km_nmf <- survfit(Surv(survival_time, event) ~ nmf_group,
                   data = nmf_clinical)
#log-rank test standard for comparing survival curves 
# no BH corecction needed since we do not repeat tests of the same hypothesis 
log_rank_nmf <- survdiff(Surv(survival_time, event) ~ nmf_group,
                          data = nmf_clinical)
print(log_rank_nmf)

plot(km_nmf,
     col = c("#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#984EA3" ),
     lwd = 2,
     main = "Survival by NMF Transcriptional Group (PAAD)",
     xlab = "Days",
     ylab = "Survival probability")

legend(x=1700,y=1.1, #positions legend at the top right 
       legend = c("C1: Neuroendocrine", 

                  "C2: Classical / Ductal Epithelial", 

                  "C3: Healthy Exocrine / Acinar",  

                  "C4: Immune / B-Cell Infiltration", 

                  "C5: Aggressive Basal-like / Stroma"),
       col = c("#E41A1C", "#377EB8", "#4DAF4A",  "#FF7F00", "#984EA3"),
       lwd = 2,
       bty = "n",
       y.intersp = 0.7,   # Squeezes rows vertically, narrowing space between text lines 
       seg.len = 1.0,     # Shortens the colored lines horizontally
       cex = 0.8)         # shrinks text size

p_nmf <- 1 - pchisq(log_rank_nmf$chisq, df = optimal_rank - 1)
legend("bottomleft",
       legend = paste0("Log-rank p = ", round(p_nmf, 4)),
       bty = "n")
```

TMB by NMF component: 
kruskal-Wallis checks whether the amount of genetic mutations is significantly different across all 5 NMF components 
!Highly significant! 
This makes biological sense, for example, Component 1 (panNET) is known  to have very low TMB and Component 3 shows diluted samples with healthy tissue. Component 5 on the other hand normally has a much higher TMB reflecting greater genomic instability and agrgessiveness


Surdiff: 
Statistical summary of Kaplan-Meier plot, comparing how many patients actually passed away (Observed) versus how many would be expected to pass away if all groups were completely identical (Expected).
The most extreme groups are the first and last one. 

Component 1 (PanNET): Far fewer deaths than expected, explaining why the Curve in the plot stays high and with a high survival probability. Then again, PanNETs are known to have a drastically slower progression rate compared to classic ductal adenocarcinomas and a better prognosis overall.

Component 5 (basal-like etc.): More observed than expected deaths, since its a highly agressive cancer type and chemoresistant, it reflects tumor progression in patients perfectly. 

Component 2 (clasical/epithelial): a core malignant type, yet it responds better to chemotherapy than component 5 

Component 3: since it also includes healthy tissue and diluted samples, the survival and plateau makes sense 

Component 4 (Immune-/B-cell signature): it stays high at first but then plunges. This is rather explained by only a few  patients remaining at that timepoint rather than a true biological cliff.

with p = 0.0244 (<0,05), our results are statstically significant 



#The Details 
The previous test looked at TMB and FGA overall, not for specific components.
Now we look at the individual matchups, comparing each component with each other. 

#TMB and FGA Summary statistics per component
Just to have an overview 
```{r}
# Median TMB and FGA per component
cat("Median TMB per component:\n")
tapply(nmf_clinical$TMB, nmf_clinical$nmf_group, median, na.rm = TRUE)

cat("\nMedian FGA per component:\n")
tapply(nmf_clinical$FGA, nmf_clinical$nmf_group, median, na.rm = TRUE)
```
Those results make sense: TMB for 1 and 3 are low, characteristic for PanNET and healthy tissue mix 
FGA high for 5, alogns with aggressive nature 


This package is not needed, but allows a neat and easy read of analysis. It is widely used. instead of printing static text blocks into the console, it automatically outputs data as standard data tables. It also seamlessly integrates visualizations frameworks. 
```{r}
if (!require("rstatix")) install.packages("rstatix")
library(rstatix)
```


#Dunn's post-hoc test for TMB and FGA
The Kruskal-Wallis test was a global test, so after this = 'post hoc'. 
Dunns test will 
rank the data (clustering patients together)
pairwise compare each component with the others (1 vs. 2/3/4/5 etc.)
correct results with Benjamini Hochberg correctin (BH)
```{r}
# Dunn's test for TMB
dunn_tmb <- dunn_test(nmf_clinical, 
                       TMB ~ nmf_group,
                       p.adjust.method = "BH")
print(dunn_tmb)

# Dunn's test for FGA
dunn_fga <- dunn_test(nmf_clinical,
                       FGA ~ nmf_group,
                       p.adjust.method = "BH")
print(dunn_fga)
```


#Vizualisation of TMB analsysis 
```{r}
component_colors <- c("#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#984EA3")

# Removing hypermutator for cleaner visualization, always done in all of our other analysis 
tmb_plot_df <- nmf_clinical[nmf_clinical$TMB <= 10, ]

boxplot(TMB ~ nmf_group,
        data = tmb_plot_df,
        col = component_colors,
        main = "TMB by NMF Transcriptional Component (PAAD)",
        xlab = "NMF Component",
        ylab = "TMB (mutations per Mb)",
        names = c("C1-Neuroendocrine", "C2-Classical", "C3-Acinar", "C4-Immune", "C5-Basal"),
        las = 1,
        outline = FALSE)

# Overlay of individual data points
for (i in 1:5) {
  group_data <- tmb_plot_df$TMB[tmb_plot_df$nmf_group == i]
  points(jitter(rep(i, length(group_data)), amount = 0.15),
         group_data,
         pch = 16,
         cex = 0.6,
         col = "#00000060")
}

# Adding overall Kruskal-Wallis p-value for comparing 
legend("topright",
       legend = paste0("Kruskal-Wallis p = 1.19e-07"),
       bty = "n",
       cex = 0.9)
```
C2 and C5 yet again prove to to malignant subtypes, having a higher TMB. 

#Visualzation of FGA analysis 
```{r}
boxplot(FGA ~ nmf_group,
        data = nmf_clinical,
        col = component_colors,
        main = "FGA by NMF Transcriptional Component (PAAD)",
        xlab = "NMF Component",
        ylab = "Fraction of Genome Altered (FGA)",
        names = c("C1-Neuroendocrine", "C2-Classical", "C3-Acinar", "C4-Immune", "C5-Basal"),
        las = 1,
        outline = FALSE)

# Overlay of  individual data points
for (i in 1:5) {
  group_data <- nmf_clinical$FGA[nmf_clinical$nmf_group == i]
  points(jitter(rep(i, length(group_data)), amount = 0.15),
         group_data,
         pch = 16,
         cex = 0.6,
         col = "#00000060")
}

# Adding  Kruskal-Wallis p-value for FGA as comparison
kw_fga <- kruskal.test(FGA ~ nmf_group, data = nmf_clinical)
legend("topright",
       legend = paste0("Kruskal-Wallis p = ", 
                       round(kw_fga$p.value, 4)),
       bty = "n",
       cex = 0.9)
```
C1 is highly spread, matching the high survival plateau of PanNet and its known wildly variable structural chromosome copy number changes
C3 again is a mix with healthy cells, explaining the low FGA and C4 shows healthy infiltrating immune B-cells





#Driver mutation per NFM component 
We now want to connect the NMF components with our Driver genes
```{r}
# For each driver gene, we test whether a mutation is enriched in any NMF component group 
for (gene in c("KRAS", "TP53", "CDKN2A", "SMAD4")) {
  
  mut_col <- paste0(gene, "_mut")
  
  nmf_clinical[[mut_col]] <- as.numeric(
    nmf_clinical$short_barcode %in% 
    unique(substr(maf_data$Tumor_Sample_Barcode[maf_data$Hugo_Symbol == gene], 1, 12))
  )
  
  cat("\n", gene, "mutation by NMF group:\n")
  print(table(nmf_clinical$nmf_group, nmf_clinical[[mut_col]]))
  
  fisher_nmf <- fisher.test(table(nmf_clinical$nmf_group, 
                                   nmf_clinical[[mut_col]]),
                              simulate.p.value = TRUE)
  # simulate.p.value = TRUE more reliable than fishers test since we we have a small number of groups 
  cat("Fisher p =", round(fisher_nmf$p.value, 4), "\n")
}
```
Interpretation: 
column 1 = component 
column 2= wildtype
Column 3= mutated


Interpretation by Mutation: 

KRAS: 
Component 1 has no KRAS mutations, aligning with PanNet 
Component 5 and 2 are majorily mutated, consistent with aggressive ductual adenocarcinoma

TP53: 
Component 1 has little mutations, again aligning with PanNET
Component 5 strongly mutated, consistent with basal subtype being defined by co-occurrence of KRAS and TP53 mutations driving aggressive disease

CDKN2A:
Component 1 again no mutations 


SMAD4: 
Component 1 again no mutations 
overall little mutated rate across components, consistent with SMAD4 being distributed relatively evenly across PAAD subtypes and not defining a specific transcriptional program. Consistent with SMAD4 being a late event in PAAD progression that occurs across all molecular subtypes rather than driving subtype identity.
Additionally, p is high, so not significant 



Interpretation by Component: 

Component 1 - Neuroendocrine 
NO driver mutations overall. Since those are a characteristic for pancreatic ductal adenocarcinoma, it strenghtens the hypothesis of it being PanNET 

Component 2 - Classical/Ductal malignant
High KRAS mutation rate and balanced TP53/CDKN2A, explaining aggression but overall okay survival (plateau). It also explains the high TMB (rapid devision and proliferation, accumulationg mutations)

Component 3 - Exocrine/Acinar 
Sample captured a large amount of normal, healthy background tissue mixed in with the cancer which dilutes the core tumor mutation signals.

Component 4 - Immune cell signature 
Overall low mutation rate since it is characterized by Immunoglobulin genes. The signatires match with a highly responsive, immune-dense tumor site.

Component 5: 
Extraordinarily high concentration of both KRAS and TP53 co-mutations, explaining aggression and bad survival (same as in Component 2 for TMB explaination)










#Connecting NMF components to PAAD molecular subtypes from clinical data
We now compare our findings with the categorization of published literature 
Namely Moffit/Bailey et al.

Starting with unerstanding the column names and output 
```{r}
# First check exact column names in clinical object
colnames(clinical)[grepl("Moffitt|Bailey", colnames(clinical))]

table(clinical$paper_mRNA.Moffitt.clusters..All.150.Samples..1basal..2classical, useNA = "always")
table(clinical$paper_mRNA.Bailey.Clusters..All.150.Samples..1squamous.2immunogenic.3progenitor.4ADEX, useNA = "always")
```
Moffit: 1 = Basal, 2 = Classical 
Bailey: 1 = Squamous, 2 = immunogenic, 3 = progenitor, 4 = ADEX


#Merging of Moffit and Bailey 
```{r}
# Extracting only the two relevant subtype columns plus short barcode
moffitt_bailey <- clinical[, c("short_barcode",
  "paper_mRNA.Moffitt.clusters..All.150.Samples..1basal..2classical",
  "paper_mRNA.Bailey.Clusters..All.150.Samples..1squamous.2immunogenic.3progenitor.4ADEX")]

#shorter names for simplicity 
colnames(moffitt_bailey) <- c("short_barcode", "moffitt", "bailey")

# Converting of factors to meaningful, easy to understand labels, so the categorisation in words 
moffitt_bailey$moffitt <- factor(moffitt_bailey$moffitt,
                                  levels = c(1, 2),
                                  labels = c("Basal", "Classical"))

moffitt_bailey$bailey <- factor(moffitt_bailey$bailey,
                                 levels = c(1, 2, 3, 4),
                                 labels = c("Squamous", "Immunogenic", 
                                            "Progenitor", "ADEX"))

# Mergeing that into nmf_clinical
nmf_clinical <- merge(nmf_clinical, moffitt_bailey, 
                      by = "short_barcode", all.x = TRUE)#keeps all NMF patients even if they have no subtype annotation

# Checking how many patients have subtype data
table(nmf_clinical$moffitt, useNA = "always")
table(nmf_clinical$bailey, useNA = "always")
```


Contingency tables 
to show how two categorical variables relate. Each cell shows how many patients fall into that combination of NMF component and published subtype
```{r}
# Moffitt vs NMF component
moffitt_table <- table(NMF = nmf_clinical$nmf_group, 
                        Moffitt = nmf_clinical$moffitt)
print(moffitt_table)

# Bailey vs NMF component
bailey_table <- table(NMF = nmf_clinical$nmf_group,
                       Bailey = nmf_clinical$bailey)
print(bailey_table)
```

Fisher Test 
```{r}
# Fisher test for Moffitt vs NMF
fisher_moffitt <- fisher.test(moffitt_table, simulate.p.value = TRUE)
print(fisher_moffitt)

# Fisher test for Bailey vs NMF
fisher_bailey <- fisher.test(bailey_table, simulate.p.value = TRUE)
print(fisher_bailey)
```


Visualizing Moffitt 
```{r}
# stacked bar chart
moffitt_prop <- prop.table(moffitt_table, margin = 1)

par(mar = c(6, 5, 5, 10))
barplot(t(moffitt_prop),
        col = c("#D6604D", "#4393C3"),
        main = "Moffitt Subtype Distribution by NMF Component",
        xlab = "NMF Component",
        ylab = "Proportion of patients",
        names.arg = c("C1-Neuroendocrine", "C2-Classical", "C3-Acinar",
                      "C4-Immune", "C5-Basal"),
        legend.text = c("Basal", "Classical"),
        args.legend = list(x = "topright",
                           inset = c(-0.35, 0),
                           bty = "n",
                           xpd = TRUE),
        las = 1)

mtext(paste0("Fisher p = ", round(fisher_moffitt$p.value, 4)),
      side = 1, line = 4, cex = 0.9)
```
Interpretation:
significant 
C2 exclusively Classical, aligning with the calssical/ ductal epithelial subgroup 
Component 5 mororily basal, just as NMF grouping predicted 
Moffitt et al mentioned the bad prognosis and aggressiveness of basal subtypes, corresponding with the findings we had with Component 5 
Component 3 mixed, confirming mix of healthy and tumor tissue 
Component 4 mixed, immune programm overlaps both 



Visualizing Bailey 
```{r}
# stacked bar chart
bailey_prop <- prop.table(bailey_table, margin = 1)

par(mar = c(6, 5, 5, 10))
barplot(t(bailey_prop),
        col = c("#D6604D", "#4DAF4A", "#377EB8", "#FF7F00"),
        main = "Bailey Subtype Distribution by NMF Component",
        xlab = "NMF Component",
        ylab = "Proportion of patients",
        names.arg = c("C1-Neuroendocrine", "C2-Classical", "C3-Acinar",
                      "C4-Immune", "C5-Basal"),
        legend.text = c("Squamous", "Immunogenic", "Progenitor", "ADEX"),
        args.legend = list(x = "topright",
                           inset = c(-0.35, 0),
                           bty = "n",
                           xpd = TRUE),
        las = 1)

mtext(paste0("Fisher p = ", round(fisher_bailey$p.value, 4)),
      side = 1, line = 4, cex = 0.9)
```
Interpretation: 
significant 
Component 1 mostly ADEX; makes sense since it stands for Aberrantly Differentiated Endocrine eXocrine and Immunogenic 
Component 2 majorely progenitor 
Component 3 ADEX
Component 4 immunogenic, alignin with immune/B-cell program 
Component 5 basal/Squamous like, aligning with NMF grouping 



#comparing NMF and Moffit and Bailey 

Both heatmap and mosiaic plot gave lacking results, so we will include yet agother package. This one will allow a sankey diagram using the alluvia style layout, tracing how each patient fits into all three categories 
```{r}
install.packages("ggalluvial")
install.packages("ggplot2")
library(ggalluvial)
library(ggplot2)
```


#Sankey Diagram 
Band width = proportional to the number of patients 
pathing: shows conservation. 
```{r}
# Prepareing data
alluvial_df <- data.frame(
  NMF = paste0("C", nmf_clinical$nmf_group),
  Moffitt = nmf_clinical$moffitt,
  Bailey = nmf_clinical$bailey
)

# Removing NAs
alluvial_df <- alluvial_df[!is.na(alluvial_df$Moffitt) & 
                            !is.na(alluvial_df$Bailey), ]

# Count combinations
alluvial_counts <- as.data.frame(table(alluvial_df))
alluvial_counts <- alluvial_counts[alluvial_counts$Freq > 0, ]

# Plot in Sankey/alluvia style
ggplot(alluvial_counts,
       aes(axis1 = NMF, axis2 = Moffitt, axis3 = Bailey, y = Freq)) +
  geom_alluvium(aes(fill = NMF), width = 0.3, alpha = 0.7) +
  geom_stratum(width = 0.3, fill = "grey90", color = "grey40") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_fill_manual(values = c("C1" = "#E41A1C",
                                "C2" = "#377EB8",
                                "C3" = "#4DAF4A",
                                "C4" = "#FF7F00",
                                "C5" = "#984EA3")) +
  theme_minimal() +
  labs(title = "NMF Components → Moffitt → Bailey Subtypes (PAAD)",
       y = "Number of patients",
       fill = "NMF Component") +
  theme(axis.text.x = element_text(size = 11, face = "bold"),
        plot.title = element_text(hjust = 0.5))
```
Interpretation: 

Component 5 - basallike/ squamous 
it majorily shoots to basal and then squamous category. This shows absolute molecular consensus. The unsupervised code caught the exact same biological signal that Moffitt called "Basal" and Bailey called "Squamous." Aligns with high-TMB, high-FGA, poor-survival group. 

Component 2 - Classical/Ductal Epithelial 
also almost no branching, flowing straight across the classical into the progenitor block. 
It acts less chaotically than Component 5, an indicator to its better survival rate. 

Component 3 - Acinar 
flows through both basal and classical category but meets again in Adex - it being conncted to exocrines etc, this also makes perfect sense. 

Component 4 - Immune
flows through both basal and classical category but meets again in immunugenic - makes sense since it affects the immune and b cells 

Component 1 is rather invisible which makes sense, it being an uncommon type and only a few patients being affected


Moffits two subtype system seems less informative than Baileys, looking at how the rivers flow into distinct subgroups in the end 






#Component 1 Sensitivity Analysis 
Component 1 (PanNET) is highly unusual for PAAD - no KRAS mutations, overall low TMB and a highly favorable survival curve 
We will therefore exclude Component 1 from the TMB/FGA and Kaplan Meier plot analysis, looking at whether or not the results will change

The same code is used again with exclusion of Component 1 
```{r}
# Getting short barcodes for TPM tumor samples
tpm_barcodes_nmf <- substr(colnames(nmf_input), 1, 12)

# Creating NMF group data frame
nmf_df <- data.frame(
  short_barcode = tpm_barcodes_nmf,
  nmf_group = as.factor(patient_groups)
)

# Merging with combined_df for clinical and mutation data
nmf_clinical <- merge(nmf_df, combined_df, by = "short_barcode")

# Added Aspect: Excluding Component 1 
nmf_clinical_filtered <- subset(nmf_clinical, nmf_group != 1)

# Comparing FGA between NMF groups (2.0 needed here)
kruskal.test(FGA ~ nmf_group, data = nmf_clinical_filtered)

# Comparing TMB between NMF groups (done in 2.0)
# kruskal Wallis test chosen since there are more than two groups and it is a non-normal distribution
kruskal.test(TMB ~ nmf_group, data = nmf_clinical_filtered)

# Comparing survival between NMF groups via a kaplan meier plot
km_nmf <- survfit(Surv(survival_time, event) ~ nmf_group,
                   data = nmf_clinical_filtered)
#log-rank test standard for comparing survival curves 
# no BH corecction needed since we do not repeat tests of the same hypothesis 
log_rank_nmf <- survdiff(Surv(survival_time, event) ~ nmf_group,
                          data = nmf_clinical_filtered)
print(log_rank_nmf)

plot(km_nmf,
     col = c("#377EB8", "#4DAF4A", "#FF7F00", "#984EA3" ), #removed red for component 1 
     lwd = 2,
     main = "Survival by NMF Transcriptional Group (PAAD)",
     xlab = "Days",
     ylab = "Survival probability")

legend(x=1700,y=1.1, #positions legend at the top right 
       legend = c("C2: Classical / Ductal Epithelial", 

                  "C3: Healthy Exocrine / Acinar",  

                  "C4: Immune / B-Cell Infiltration", 

                  "C5: Aggressive Basal-like / Stroma"),
       #removed Component 1 from legend 
       col = c("#377EB8", "#4DAF4A",  "#FF7F00", "#984EA3"),
       lwd = 2,
       bty = "n",
       y.intersp = 0.7,   # Squeezes rows vertically, narrowing space between text lines 
       seg.len = 1.0,     # Shortens the colored lines horizontally
       cex = 0.8)         # shrinks text size

p_nmf <- 1 - pchisq(log_rank_nmf$chisq, df =3)# new df since we now only compare 4 groups (4-1=3)
legend("bottomleft",
       legend = paste0("Log-rank p = ", round(p_nmf, 4)),
       bty = "n")
```

Both FGA and TMB are highly significant 
Since TMB and FGA are highly significant both with and without Component 1 proves that the differences in DNA damage are massive across all the remaining groups, the finding of the other components do not rely on C1.

the p value changes massively, with p=0.3 not being significant in comparison to previous (wit C1) p=0.02
The chi-sqare dropped to 4 (previously 11)
This tells us that the remaining true pancreatic cancer groups do not actually have a statistically different overall survival timeline in this specific data set. The original significant result was entirely driven by Component 1 doing incredibly well in the survival aspect.




#Results

#1. Unsupervised Deconvolution of PAAD Expression Profiles Identifies Five Cellular Programs
To untangle the complex cellular heterogeneity of pancreatic adenocarcinoma (PAAD) tissue, we applied Non-negative Matrix Factorization (NMF) to the top 2000 most variable genes across 185 tumor samples. Cophenetic correlation, dispersion, and residual sum of squares (RSS) metrics across ranks 2–6 identified an optimal rank of k = 5 components. Analysis of the top 20 defining genes for each component revealed distinct cell states and tissue tracking signatures:

Component 1 (C1: Neuroendocrine): representing pancreatic neuroendocrine tumor (PanNET) profiles.

Component 2 (C2: Classical / Ductal Epithelial): representing classic epithelial malignant tumor cells.

Component 3 (C3: Exocrine / Acinar): representing healthy parenchymal tissue contamination captured during resection.

Component 4 (C4: Immune): representing B-cell and plasma cell infiltration within the tumor microenvironment.

Component 5 (C5: Basal-like / Stroma): represening an aggressive, poorly-differentiated squamous phenotype with desmoplastic stroma.



#2. Transcriptional Components Mirror Distinct Global and Local Genomic Profiles
We next integrated the DNA-level mutation layer to evaluate if these transcriptomic groups track with distinct profiles of genomic instability. Global multi-group testing revealed highly significant differences across all five components for both TMB (Tumor Mutational Burden) and FGA (Fraction of Genome Altered).
The core malignant subtypes, C2 (Classical) and C5 (Basal-like), displayed the highest mutation distributions, reflecting rapid proliferation. However, structural copy number changes clearly isolated the C5 (Basal) program, which demonstrated severe chromosomal alterations (high FGA). On the other hand, tissue contamination controls (C3-Acinar) and normal microenvironments (C4-Immune) exhibited low, near-zero baseline distributions for structural chromosomal damage.



#3. Divergent Enrichment of Core Pancreatic Cancer Driver Mutations
To determine the genetic triggers underlying these components, we examined mutations within the classic four pancreatic driver genes. Fisher’s exact tests revealed a strong enrichment of key somatic drivers matching our group definitions


#4. Direct Cross-Validation 
To validate the clinical utility of our 5-component framework in a real-world setting, we cross-referenced our sample assignments against the literature of Moffit (2-subtype) and Bailey (4-subtype) historical classifications. 
Fisher's Exact Tests confirmed an extraordinary consensus across both systems. Multi-layer alluvial pathing (Sankey diagram) traced individual patient trajectories across classification systems, revealing flawless structural consensus. 


#5. Sensitivity Analysis Uncovers Outlier-Driven Clinical Outcomes
In our initial global survival modeling, our 5-component structure yielded a highly significant clinical survival benefit separating the cohorts, characterized by a long-term plateau for C1 and a rapid survival collapse for C5. To evaluate the robustness of these findings, we performed a clinical sensitivity stress test by completely dropping the C1 population. Following this removal, the distinctions between the remaining four components remained profoundly significant, confirming that distinct genomic profiles are a distinct feature of these groups.

However, the statistical significance of the clinical survival differences completely collapsed. This indicates that the macro-level clinical survival significance identified in the full cohort was entirely driven by the favorable prognosis of the neuroendocrine outgroup (C1). 

