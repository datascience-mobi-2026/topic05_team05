#Path 5.1 KRAS Variant-level Analysis

Do different KRAS amino acid substitutions produce different downstream transcriptional outputs?
KRAS is mutated in around 90% of PAAD patients, but what are its specific substitutions? Those matter greatly. 

The expected and known ones would be 
- G12D (glycine to aspertate, MAPK activator)
- G12V (glycine to valine)
- G12R (glycine to arginine (notably less common in other cancers, and relatively resistant to some KRAS inhibitors))
- G12C is also clinically relevant to KRAS (especially lung cancer) but rather uncommon in PAAD, we will still include it 
Can we see a similar output with our data? 


```{r}
# firstly, we take a look at the KRAS mutation information we have available 

# Filtering of MAF to KRAS only
kras_mutations <- maf_data[maf_data$Hugo_Symbol == "KRAS", ]

# Available columns?
colnames(kras_mutations)

# How many KRAS mutations in total?
nrow(kras_mutations)
```
We have 109 KRAS Mutations across our 185 pateints - not unlikely, some patienst may also have multiple KRAS mutations at once. 
The Colums relevant to us now are HGVSp_Short (shows KRAS Subtype) and t_alt_count / t_depth (needed to calculate VAF)

```{r}
# we look at the amino acid changes
table(kras_mutations$HGVSp_Short)
```
confirms G12D, G12R and G12V as most prominent subtypes 


#Calculation of VAF= Variant Allele Frequency
general, applied on all KRAS mutations/subtypes
```{r}
# VAF = alternative allele reads / total depth
#tells us what fraction of sequencing reads carry the mutation
kras_mutations$VAF <- kras_mutations$t_alt_count / kras_mutations$t_depth

summary(kras_mutations$VAF)
```
VAF of 0.5 means around half the reads show the mutation (= consistent with a heterozygous mutation)
Higher VAF indicates either loss of the wildtype allele or high tumour cellularity 

Here: Both Median and mean way below 


Now we assign each Patient a KRAS subgroup 
```{r}
# Shortening of barcodes (just more structured/easier to follow)
kras_mutations$short_barcode <- substr(kras_mutations$Tumor_Sample_Barcode, 1, 12)

# Classification into variant groups
kras_mutations$variant_group <- ifelse(
  grepl("G12D", kras_mutations$HGVSp_Short), "G12D",
  ifelse(grepl("G12V", kras_mutations$HGVSp_Short), "G12V",
  ifelse(grepl("G12R", kras_mutations$HGVSp_Short), "G12R",
  ifelse(grepl("G12C", kras_mutations$HGVSp_Short), "G12C",
  "Other"))))

# Distribution
table(kras_mutations$variant_group)
```
G12D : 41% 
G12V : 27% 
G12R : 22% 


#Now, we look at VAF per subgroup 
```{r}
# Summary of VAF per subgroup
tapply(kras_mutations$VAF, kras_mutations$variant_group, summary)

# Visualization as boxplot
boxplot(VAF ~ variant_group,
        data = kras_mutations,
        col = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"),
        main = "KRAS VAF by Variant Group in PAAD",
        xlab = "KRAS Variant",
        ylab = "Variant Allele Fraction (VAF)",
        outline = TRUE)

#abline 0,5 added, since patients above this line could have lost their wildtype allele (LOH). This leaves only one mutant copy. 
#See 2.6 for further two hit analysis 
abline(h = 0.5, col = "black", lty = 2, lwd = 1)
legend("topright",
       legend = "VAF = 0.5 (heterozygous threshold)",
       lty = 2,
       bty = "n",
       cex = 0.8)
```
VAF from G12C is statistically meaningless since it references only one patient 
For G12D/V/R, the distributions are rather similar, having a median well below 0.5 (so most patients still have their wildtype allele)
There is still a wide spread in all groups, suggesting variable tumor cellularity across patients 


#The Kruskal-Wallis test 
is a non-parametric statistical test used to determine whether there is a statistically significant difference between the medians of three or more independent groups
further, it is robust to outliers and in compariso to the Mann-Whitney U test which we already know, it can compare more than two groups at once 
```{r}
#we will only work with the three prominent subgroups since the other two are to small for a meaningful comparison
kras_test <- kras_mutations[kras_mutations$variant_group != "G12C" & 
                             kras_mutations$variant_group != "Other", ]

kruskal_vaf <- kruskal.test(VAF ~ variant_group, data = kras_test)
print(kruskal_vaf)
```
p-value of 0.465 is not significant. The three main groups do not show meaningful differences in VAF. this means: 
- G12D/V/R are present in similar allelic fractions across patients 
- equaly dominant in respective tumor, no variant is under stronger clonal selection than others based on VAF


#Comparison between variant groups 
```{r}
#we need to prepare the TMP Matrix and define thne RAS pathway genes 
# Log2 transform TPM for better distribution (standard)
# Adding 1 avoids log(0)
tpm_log <- log2(tpm_matrix + 1)

# Defining canonical RAS/MAPK effector pathway genes which are usually mutated in KRAS in general 
ras_genes <- c("KRAS", "HRAS", "NRAS", "BRAF", "RAF1", 
               "MAP2K1", "MAP2K2", "MAPK1", "MAPK3",
               "PIK3CA", "AKT1", "MTOR", "EGFR", "ERBB2")

# which ones of those are in our matrix?
# Rows are ENSEMBL IDs (found out after checking)
head(rownames(tpm_log))
```


```{r}
# we want to change ENSEMBL ID, conversion information is stored in data_se 
# Extracting gene annotation from data_se
gene_annotation <- as.data.frame(rowData(data_se))

# what columns are available?
colnames(gene_annotation)
head(gene_annotation)
```

Now we convert: 
```{r}
# Mapping from ENSEMBL ID to gene symbol
ensembl_to_symbol <- setNames(gene_annotation$gene_name, rownames(gene_annotation))

# Replacing row names in TPM matrix with gene symbols
rownames(tpm_log) <- ensembl_to_symbol[rownames(tpm_log)]

# Verifying that we can now find our key genes 
ras_genes %in% rownames(tpm_log)
head(rownames(tpm_log))
```

Matching of patients between TPM and Kras Variants 
```{r}
# Shortening of TPM column barcodes to 12 characters (cleaner and better overview)
tpm_barcodes <- substr(colnames(tpm_log), 1, 12)

# Creating a variant group lookup from kras_mutations
# We choose one entry per patient
kras_variant_df <- kras_mutations[!duplicated(kras_mutations$short_barcode), 
 #!duplicated helps us avoid duplicating some patients in the analysis since some may have multiple KRAS mutations. We only keep the first entry  
                                   c("short_barcode", "variant_group", "VAF")]

# We need to find patients with both TPM and KRAS variant information
shared_tpm_kras <- intersect(tpm_barcodes, kras_variant_df$short_barcode)
cat("Patients with both TPM and KRAS variant data:", length(shared_tpm_kras), "\n")

# Subset TPM to those patients and RAS genes only
tpm_ras <- tpm_log[ras_genes, tpm_barcodes %in% shared_tpm_kras]

# Renaming columns to short barcodes
colnames(tpm_ras) <- tpm_barcodes[tpm_barcodes %in% shared_tpm_kras]

dim(tpm_ras)
```


#Kruskal-Wallis test per RAS gene across variant groups
```{r}
# Matching of variant groups to TPM patient order
variant_labels <- kras_variant_df$variant_group[
  match(colnames(tpm_ras), kras_variant_df$short_barcode)]

# As determined,we remove G12C and Other due to too small sample size
keep_patients <- variant_labels %in% c("G12D", "G12V", "G12R")
tpm_ras_filtered <- tpm_ras[, keep_patients]
variant_labels_filtered <- variant_labels[keep_patients]

cat("Patients per group:\n")
table(variant_labels_filtered)

# Kruskal-Wallis test for each RAS gene
kw_results <- lapply(ras_genes, function(gene) {
  expr <- as.numeric(tpm_ras_filtered[gene, ])
  test <- kruskal.test(expr ~ variant_labels_filtered)
  data.frame(
    Gene = gene,
    Chi_squared = round(test$statistic, 3),
    P_value = round(test$p.value, 4)
  )
})

kw_df <- do.call(rbind, kw_results)

# Benjamini-Hochberg correction (we are running 14 tests simultaneously (one per Kras gene), false discovery rate control needed)
kw_df$P_adjusted <- p.adjust(kw_df$P_value, method = "BH")
kw_df$P_adjusted <- round(kw_df$P_adjusted, 4)

print(kw_df)
```
Significance if adjusted p-values are below 0.05 
No significant differences in RAS pathway gene expression between G12D, G12V and G12R variant groups 
meaning: 
Known biological differences in Kras variants show no significant difference in RAS pathway gene expression. This lets us conclude that on a transcriptional level, variants probably share a similar downstream pathway. This is consistent with previously published literature (no strong found transkriptional differences between KRAS variants)



#VAF vs RAS pathway expression correlation
Does a higher VAF correlate with stronger pathway activation?
```{r}
# Matching of VAF to TPM patients
vaf_values <- kras_variant_df$VAF[
  match(colnames(tpm_ras_filtered), kras_variant_df$short_barcode)]

# Spearman correlation between VAF and each RAS gene
vaf_cor_results <- lapply(ras_genes, function(gene) {
  expr <- as.numeric(tpm_ras_filtered[gene, ])
  test <- cor.test(vaf_values, expr, method = "spearman")
  data.frame(
    Gene = gene,
    Spearman_r = round(test$estimate, 3),
    P_value = round(test$p.value, 4)
  )
})

vaf_cor_df <- do.call(rbind, vaf_cor_results)
vaf_cor_df$P_adjusted <- round(p.adjust(vaf_cor_df$P_value, method = "BH"), 4)

print(vaf_cor_df)
```
VAF does not significantly correlate with RAS pathway gene expression, indicating  that mutant KRAS allele fraction alone does not linearly predict transcriptional pathway output in our samples


#Visualization of KRAS Findings 

KRAS variant frequency as a bar chart
```{r}
variant_counts <- table(kras_mutations$variant_group)
variant_counts <- sort(variant_counts, decreasing = TRUE)

barplot(variant_counts,
        col = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"),
        main = "KRAS Variant Distribution in PAAD (n=185)",
        xlab = "KRAS Variant",
        ylab = "Number of patients",
        las = 1)

# Adding percentage labels on top of bars
text(x = barplot(variant_counts, plot = FALSE),
     y = variant_counts + 1,
     labels = paste0(round(variant_counts/sum(variant_counts)*100, 1), "%"),
     cex = 0.9)
```



Heatmap of RAS gene expression by variant group
```{r}
# Mean expression per variant group per gene
group_means <- sapply(c("G12D", "G12V", "G12R"), function(group) {
  patients <- colnames(tpm_ras_filtered)[variant_labels_filtered == group]
  rowMeans(tpm_ras_filtered[, patients])
})

# Heatmap
heatmap(group_means,
        Colv = NA,
        scale = "row",
        col = colorRampPalette(c("#2166AC", "white", "#D6604D"))(50),
        main = "Mean RAS Pathway Expression by KRAS Variant Group",
        margins = c(8, 8))

# Adding color legend
legend(x = "right",
       legend = c("High", "", "Low"),
       fill = c("#D6604D", "white", "#2166AC"),
       border = NA,
       bty = "n",
       title = "Expression",
       cex = 0.9)
```




```{r}

# Mean expression per variant group per gene
group_means <- sapply(c("G12D", "G12V", "G12R"), function(group) {
  patients <- colnames(tpm_ras_filtered)[variant_labels_filtered == group]
  rowMeans(tpm_ras_filtered[, patients])
})

# Heatmap
heatmap(group_means,
        Colv = NA,
        scale = "row",
        col = colorRampPalette(c("#2166AC", "white", "#D6604D"))(50),
        main = "Mean RAS Pathway Expression by KRAS Variant Group",
        margins = c(8, 8))

# color legend
par(mar = c(8, 1, 4, 4))
legend_vals <- seq(-2, 2, length.out = 10)
image(matrix(legend_vals, nrow = 1),
      col = col_palette,
      axes = FALSE)
axis(4,
     at = seq(0, 1, length.out = 5),
     labels = round(seq(-2, 2, length.out = 5), 1),
     las = 2,
     cex.axis = 0.9)
mtext("Z-score", side = 4, line = 3, cex = 0.9)
#z score is usual heatmap score representing 2 standard deviations below/above mean value 
```

#Summary: 

We wanted to analyze: 

- Which KRAS variants are present in PAAD and at what frequency?
- Do those variants/ subgroups show different RAS/MAPK pathway gene expression?
- Does higher VAF correlate with stronger pathway gene expression?


What we found:

Main Variants are G12D (41%), G12V (27%) and G12R (22%)

All three main variants show similar VAF distributions, no significant difference between groups 
value below 0.5, meaning the wildtype allele is usually retained 

There were no significant differences in the expression of selected RAS pathway genes between the subgroups 

No significant correlation between VAF and RAS pathway expression 


all of those results make sense based on published literature. 
to note: only 99 of our patients had both TPM and KRAS variant data - slimming down our statistical power 


