


################################### MODEL ################################################
library(dplyr)
library(ggplot2)
library(tidyr)
library(viridis)
library(lme4)
library(nnet)
library(ggeffects)
library(performance)
library(glmmTMB)
library(ggpubr)
library(patchwork)
library(ggridges)

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

### a) Define ref annotation failure - make variable binary

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

## Subset

modfile <- CNV_file[CNV_file$Species=="AW" & CNV_file$Pangene_individual_count==0,] %>% subset(select=c(Gene, Ind, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length,P_AC_AW_annotation, P_TG_AW_annotation)) %>% unique()

### Inds where I suspect BLAST didn't work:

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

#### b) Classify genes as true positives only if not present in BLAST reads or RNAseq

modfile$FP_gene_loss <- "Potentially_true_positive"
modfile[!is.na(modfile$RNAseq_data) & modfile$RNAseq_data=="PRESENT",]$FP_gene_loss <- "False_positive"
modfile[!is.na(modfile$Assembly_blast_hit) & modfile$Assembly_blast_hit=="TRUE" ,]$FP_gene_loss <- "False_positive"
modfile[!is.na(modfile$Raw_reads_blast_hit) & modfile$Raw_reads_blast_hit=="TRUE",]$FP_gene_loss <- "False_positive"

modfile <- modfile %>% mutate(FP_gene_loss = factor(FP_gene_loss, levels = c("Potentially_true_positive", "False_positive")))      #### This way it''s already done for all plots later on

#### c) Subset dataframe and format it

CNV_model_df <- modfile %>% subset(select=c(Gene, Ind, Neighbor_annotated, Both_neighbours_same_contig, Ref_annotation_failure, Gene_body_GC_pct, Gene_length, TE_content, Ref_scf_category, Ref_scf_length, FP_gene_loss)) %>%
                  mutate(
    # Put False_positive LAST so it is the modelled "event": # coefficients then describe the probability of False_positive
    FP_gene_loss = factor(FP_gene_loss, levels = c("Potentially_true_positive", "False_positive")),
    Ref_scf_category = factor(Ref_scf_category),
    Both_neighbours_same_contig = factor(Both_neighbours_same_contig),
    Neighbor_annotated = factor(Neighbor_annotated),
    Ref_annotation_failure = factor(Ref_annotation_failure),
    # Gene length is skewed and on a very different scale from GC%: log-transform and standardize both (this also avoids "rescale variables" warnings)
    logLen_z = as.numeric(scale(log10(Gene_length))),
    logScfLen_z = as.numeric(scale(log10(Ref_scf_length))),
    GC_z     = as.numeric(scale(Gene_body_GC_pct)),
    )

CNV_model_df <- CNV_model_df %>% filter(!is.na(FP_gene_loss), !is.na(Ref_scf_category),
         !is.na(Neighbor_annotated), !is.na(Ref_annotation_failure),
         !is.na(logLen_z), !is.na(GC_z))


##### d) Check collinearity

check_collinearity(glm(FP_gene_loss ~ Ref_scf_category + Neighbor_annotated +
                         Ref_annotation_failure + GC_z + logLen_z,
                       data = CNV_model_df, family = binomial))

##### d) Model here

m_full <- glmmTMB(FP_gene_loss ~ Ref_scf_category + Both_neighbours_same_contig + Neighbor_annotated + Ref_annotation_failure + GC_z + logLen_z + logScfLen_z + TE_content+ (1 | Ind) + (1 | Gene),
  family = binomial, data = CNV_model_df)

m_fullb <- glmmTMB(FP_gene_loss ~ Ref_scf_category + Neighbor_annotated + Ref_annotation_failure + GC_z + logLen_z,
  family = binomial, data = CNV_model_df)

summary(m_full)

plot(ggpredict(m_full, terms = c("Ref_scf_category", "logScfLen_z", "TE_content")))

################### This is not giving the results I expected, so let's make some quick boxplots just in case

### A) Categorical variables

plotfile <- CNV_model_df %>%
  select(
    Gene, Ind, FP_gene_loss,
    Ref_scf_category,
    Both_neighbours_same_contig,
    Neighbor_annotated,
    Ref_annotation_failure
  ) %>%
  distinct() %>%
  group_by(Ind, FP_gene_loss) %>%
  summarize(
    Chromosome_vs_unplaced =
      sum(Ref_scf_category == "Unplaced_scaffold", na.rm = TRUE) /
      sum(!is.na(Ref_scf_category)),

    Same_vs_different_contig =
      sum(Both_neighbours_same_contig == "False", na.rm = TRUE) /
      sum(!is.na(Both_neighbours_same_contig)),

    Annotated_vs_not_annotated =
      sum(Neighbor_annotated == "Neighbor_not_annotated", na.rm = TRUE) /
      sum(!is.na(Neighbor_annotated)),

    Annotation_failure_vs_no_failure =
      sum(Ref_annotation_failure == TRUE, na.rm = TRUE) /
      sum(!is.na(Ref_annotation_failure)),

    .groups = "drop"
  )

a <- ggplot(plotfile, aes(x = FP_gene_loss, y = Chromosome_vs_unplaced, fill = FP_gene_loss)) + geom_boxplot(outlier.shape = NA) + #geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Proportion of lost genes placed in unplaced reference scaffolds") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format")

b <- ggplot(plotfile, aes(x = FP_gene_loss, y = Annotated_vs_not_annotated, fill = FP_gene_loss)) + geom_boxplot(outlier.shape = NA) +# geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Proportion of lost genes lost as blocks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format")


c <- ggplot(plotfile, aes(x = FP_gene_loss, y = Same_vs_different_contig, fill = FP_gene_loss)) + geom_boxplot(outlier.shape = NA) + # geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Proportion of lost genes in fragmented gene walks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format")


### B) Quantitative variables

d <- ggplot(modfile, aes(x = FP_gene_loss, y = Gene_body_GC_pct, fill = FP_gene_loss)) + geom_boxplot() +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "GC content") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format")

e <- ggplot(modfile[!is.na(modfile$TE_content) & modfile$TE_content<1,], aes(x = FP_gene_loss, y = TE_content, fill = FP_gene_loss)) + geom_boxplot() + 
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "TE content") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format", p.adjust.method = "BH")

f <- ggplot(modfile, aes(x = FP_gene_loss, y = Gene_length, fill = FP_gene_loss)) + geom_boxplot() + 
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Gene length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format", p.adjust.method = "BH") + scale_y_continuous(trans="log10")


g <- ggplot(modfile, aes(x = FP_gene_loss, y = Ref_scf_length, fill = FP_gene_loss)) + geom_boxplot() + 
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B"))+
  labs( x = "Gene loss category",
    y = "Reference scaffold length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Potentially_true_positive", "False_positive")), method = "wilcox.test", label = "p.format", p.adjust.method = "BH") + scale_y_continuous(trans="log10")


### c) Finally comparison between the two ref annotations compared

modfile_long <- pivot_longer(modfile, cols=c(P_AC_AW_annotation, P_TG_AW_annotation), values_to="P_ref_annot", names_to="Ref_annot_species")

h <- ggplot(modfile_long, aes(x = FP_gene_loss, y = P_ref_annot, fill = FP_gene_loss, alpha= Ref_annot_species)) + geom_boxplot() + 
  theme_bw() +  scale_fill_manual(values=c("#4078B0","#F2737B"))+
  labs( x = "Gene loss category",
    y = "Proportion of exons annotated in other species") +  theme(legend.position = "none")


a + e + f + b + g + d + h + c +plot_layout(ncol=4)




#####################################################################################################################################
############################# Repeat model but with gene losses vs no gene losses ###################################################


library(lme4)
library(nnet)
library(ggeffects)
library(performance)
library(glmmTMB)

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

### a) Define ref annotation failure - make variable binary

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

## Subset

modfile <- CNV_file[CNV_file$Species=="AW" & CNV_file$Pangene_individual_count!=1,] %>% subset(select=c(Gene, Ind, Pangene_individual_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation)) %>% unique()

### Inds where I suspect BLAST didn't work:

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

#### b) Classify genes as true positives only if not present in BLAST reads or RNAseq

modfile$Gene_loss <- "Gene_presence"
modfile[!is.na(modfile$Pangene_individual_count) & modfile$Pangene_individual_count==0,]$Gene_loss <- "Gene_absence"

modfile <- modfile %>% mutate(Gene_loss = factor(Gene_loss, levels = c("Gene_presence", "Gene_absence")))    #### so that all plots are the same

#### c) Subset dataframe and format it

CNV_model_df <- modfile %>% subset(select=c(Gene, Ind, Neighbor_annotated, Both_neighbours_same_contig, Ref_annotation_failure, Gene_body_GC_pct, Gene_length, TE_content, Ref_scf_category, Ref_scf_length, Gene_loss)) %>%
                  mutate(
    # Put False_positive LAST so it is the modelled "event": # coefficients then describe the probability of False_positive
    Gene_loss = factor(Gene_loss, levels = c("Gene_presence", "Gene_absence")),
    Ref_scf_category = factor(Ref_scf_category),
    Both_neighbours_same_contig = factor(Both_neighbours_same_contig),
    Neighbor_annotated = factor(Neighbor_annotated),
    Ref_annotation_failure = factor(Ref_annotation_failure),
    # Gene length is skewed and on a very different scale from GC%: log-transform and standardize both (this also avoids "rescale variables" warnings)
    logLen_z = as.numeric(scale(log10(Gene_length))),
    logScfLen_z = as.numeric(scale(log10(Ref_scf_length))),
    GC_z     = as.numeric(scale(Gene_body_GC_pct)),
    )

CNV_model_df <- CNV_model_df %>% filter(!is.na(Gene_loss), !is.na(Ref_scf_category),
         !is.na(Neighbor_annotated), !is.na(Ref_annotation_failure),
         !is.na(logLen_z), !is.na(GC_z))


##### d) Check collinearity

check_collinearity(glm(Gene_loss ~ Ref_scf_category + Neighbor_annotated +
                         Ref_annotation_failure + GC_z + logLen_z,
                       data = CNV_model_df, family = binomial))

##### d) Model here

m_full <- glmmTMB(Gene_loss ~ Ref_scf_category + Both_neighbours_same_contig + Neighbor_annotated + Ref_annotation_failure + GC_z + logLen_z + logScfLen_z + TE_content+ (1 | Ind) + (1 | Gene),
  family = binomial, data = CNV_model_df)

m_fullb <- glmmTMB(Gene_loss ~ Ref_scf_category + Neighbor_annotated + Ref_annotation_failure + GC_z + logLen_z,
  family = binomial, data = CNV_model_df)

summary(m_full)

plot(ggpredict(m_full, terms = c("Ref_scf_category", "logScfLen_z", "TE_content")))


################################### NOW BOXPLOTS ###########################################################

plotfile <- CNV_model_df %>%
  select(
    Gene, Ind, Gene_loss,
    Ref_scf_category,
    Both_neighbours_same_contig,
    Neighbor_annotated,
    Ref_annotation_failure
  ) %>%
  distinct() %>%
  group_by(Ind, Gene_loss) %>%
  summarize(
    Chromosome_vs_unplaced =
      sum(Ref_scf_category == "Unplaced_scaffold", na.rm = TRUE) /
      sum(!is.na(Ref_scf_category)),

    Same_vs_different_contig =
      sum(Both_neighbours_same_contig == "False", na.rm = TRUE) /
      sum(!is.na(Both_neighbours_same_contig)),

    Annotated_vs_not_annotated =
      sum(Neighbor_annotated == "Neighbor_not_annotated", na.rm = TRUE) /
      sum(!is.na(Neighbor_annotated)),

    Annotation_failure_vs_no_failure =
      sum(Ref_annotation_failure == TRUE, na.rm = TRUE) /
      sum(!is.na(Ref_annotation_failure)),

    .groups = "drop"
  )

a <- ggplot(plotfile, aes(x = Gene_loss, y = Chromosome_vs_unplaced, fill = Gene_loss)) + geom_boxplot(outlier.shape = NA) + #geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Proportion of lost genes placed in unplaced reference scaffolds") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format")

b <- ggplot(plotfile, aes(x = Gene_loss, y = Annotated_vs_not_annotated, fill = Gene_loss)) + geom_boxplot(outlier.shape = NA) +# geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Proportion of lost genes lost as blocks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format")


c <- ggplot(plotfile, aes(x = Gene_loss, y = Same_vs_different_contig, fill = Gene_loss)) + geom_boxplot(outlier.shape = NA) + # geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Proportion of lost genes in fragmented gene walks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format")


### B) Quantitative variables

d <- ggplot(modfile, aes(x = Gene_loss, y = Gene_body_GC_pct, fill = Gene_loss)) + geom_boxplot() +
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "GC content") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format")

e <- ggplot(modfile[!is.na(modfile$TE_content) & modfile$TE_content<1,], aes(x = Gene_loss, y = TE_content, fill = Gene_loss)) + geom_boxplot() + 
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "TE content") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format", p.adjust.method = "BH")

f <- ggplot(modfile, aes(x = Gene_loss, y = Gene_length, fill = Gene_loss)) + geom_boxplot() + 
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B")) +
  labs( x = "Gene loss category",
    y = "Gene length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format", p.adjust.method = "BH") + scale_y_continuous(trans="log10")


g <- ggplot(modfile, aes(x = Gene_loss, y = Ref_scf_length, fill = Gene_loss)) + geom_boxplot() + 
  theme_bw() + scale_fill_manual(values=c("#4078B0","#F2737B"))+
  labs( x = "Gene loss category",
    y = "Reference scaffold length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = list(c("Gene_presence", "Gene_absence")), method = "wilcox.test", label = "p.format", p.adjust.method = "BH") + scale_y_continuous(trans="log10")


### c) Finally comparison between the two ref annotations compared

modfile_long <- pivot_longer(modfile, cols=c(P_AC_AW_annotation, P_TG_AW_annotation), values_to="P_ref_annot", names_to="Ref_annot_species")

h <- ggplot(modfile_long, aes(x = Gene_loss, y = P_ref_annot, fill = Gene_loss, alpha= Ref_annot_species)) + geom_boxplot() + 
  theme_bw() +  scale_fill_manual(values=c("#4078B0","#F2737B"))+
  labs( x = "Gene loss category",
    y = "Proportion of exons annotated in other species") +  theme(legend.position = "none")


a + e + f + b + g + d + h + c +plot_layout(ncol=4)


###############################################################



#####################################################################################################################################
############################# Repeat model but with gene losses vs no gene losses ###################################################

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

### a) Define ref annotation failure - make variable binary

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

## Subset

modfile <- CNV_file[CNV_file$Species%in%c("AW") & CNV_file$Pangene_individual_count!=1,] %>% subset(select=c(Gene, Ind, Pangene_individual_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation, Species)) %>% unique()

### Inds where I suspect BLAST didn't work:

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

#### b) Classify genes as true positives only if not present in BLAST reads or RNAseq

modfile$Gene_loss <- "Gene_presence"
modfile[!is.na(modfile$Pangene_individual_count) & modfile$Pangene_individual_count==0,]$Gene_loss <- "Potentially_true_gene_loss"
modfile[!is.na(modfile$RNAseq_data) & modfile$Pangene_individual_count==0 & modfile$RNAseq_data=="PRESENT",]$Gene_loss <- "False_positive_gene_loss"
modfile[!is.na(modfile$Assembly_blast_hit) & modfile$Pangene_individual_count==0 & modfile$Assembly_blast_hit=="TRUE" ,]$Gene_loss <- "False_positive_gene_loss"
modfile[!is.na(modfile$Raw_reads_blast_hit) & modfile$Pangene_individual_count==0 & modfile$Raw_reads_blast_hit=="TRUE",]$Gene_loss <- "False_positive_gene_loss"

modfile <- modfile %>% mutate(Gene_loss = factor(Gene_loss, levels = c("Gene_presence", "False_positive_gene_loss", "Potentially_true_gene_loss")))    #### so that all plots are the same

#### c) Subset dataframe and format it

CNV_model_df <- modfile %>% subset(select=c(Gene, Ind, Neighbor_annotated, Both_neighbours_same_contig, Ref_annotation_failure, Gene_body_GC_pct, Gene_length, TE_content, Ref_scf_category, Ref_scf_length, Gene_loss, Species)) %>%
                  mutate(
    # Put False_positive LAST so it is the modelled "event": # coefficients then describe the probability of False_positive
    Gene_loss = factor(Gene_loss, levels = c("Gene_presence", "False_positive_gene_loss", "Potentially_true_gene_loss")),
    Ref_scf_category = factor(Ref_scf_category),
    Both_neighbours_same_contig = factor(Both_neighbours_same_contig),
    Neighbor_annotated = factor(Neighbor_annotated),
    Ref_annotation_failure = factor(Ref_annotation_failure),
    # Gene length is skewed and on a very different scale from GC%: log-transform and standardize both (this also avoids "rescale variables" warnings)
    logLen_z = as.numeric(scale(log10(Gene_length))),
    logScfLen_z = as.numeric(scale(log10(Ref_scf_length))),
    GC_z     = as.numeric(scale(Gene_body_GC_pct)),
    )

CNV_model_df <- CNV_model_df %>% filter(!is.na(Gene_loss), !is.na(Ref_scf_category),
         !is.na(Neighbor_annotated), !is.na(Ref_annotation_failure),
         !is.na(logLen_z), !is.na(GC_z))



################################### NOW BOXPLOTS ###########################################################

plotfile <- CNV_model_df %>%
  select(
    Gene, Ind, Gene_loss,
    Ref_scf_category,
    Both_neighbours_same_contig,
    Neighbor_annotated,
    Ref_annotation_failure,Species
  ) %>%
  distinct() %>%
  group_by(Ind, Gene_loss, Species) %>%
  summarize(
    Chromosome_vs_unplaced =
      sum(Ref_scf_category == "Unplaced_scaffold", na.rm = TRUE) /
      sum(!is.na(Ref_scf_category)),

    Same_vs_different_contig =
      sum(Both_neighbours_same_contig == "False", na.rm = TRUE) /
      sum(!is.na(Both_neighbours_same_contig)),

    Annotated_vs_not_annotated =
      sum(Neighbor_annotated == "Neighbor_not_annotated", na.rm = TRUE) /
      sum(!is.na(Neighbor_annotated)),

    Annotation_failure_vs_no_failure =
      sum(Ref_annotation_failure == TRUE, na.rm = TRUE) /
      sum(!is.na(Ref_annotation_failure)),

    .groups = "drop"
  )


comparison_list <- list(
  c("Gene_presence", "Potentially_true_gene_loss"),
  c("Gene_presence", "False_positive_gene_loss"),
  c("Potentially_true_gene_loss", "False_positive_gene_loss")
)

complist2 <- list(
  c("Gene_presence", "Potentially_true_gene_loss"),
  c("Gene_presence", "False_positive_gene_loss")
)

complist3 <- list(
  c("Gene_presence", "Potentially_true_gene_loss"),
  c("Potentially_true_gene_loss", "False_positive_gene_loss")
)


plotfile1 <- plotfile      ## For AW
modfile1 <- modfile

a <- ggplot(plotfile1, aes(x = Chromosome_vs_unplaced, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of genes placed in unplaced reference scaffolds") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.15, 1.10, 1.05))


b <- ggplot(plotfile1, aes(x = Annotated_vs_not_annotated, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of lost genes lost as blocks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.15, 1.10, 1.05))


c <- ggplot(plotfile1, aes(x = Same_vs_different_contig, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of lost genes in fragmented gene walks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(0.89, 0.85, 0.81))

### B) Quantitative variables

d <- ggplot(modfile1, aes(x = Gene_body_GC_pct, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "GC content") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = complist2, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.09, 1.05)) 

f <- ggplot(modfile1, aes(x = Gene_length, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Gene length") +  theme(legend.position = "none") + scale_x_continuous(trans="log10")

g <- ggplot(modfile1, aes(x = Ref_scf_length, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Reference scaffold length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif") + scale_x_continuous(trans="sqrt")

h <- ggplot(modfile1, aes(x = P_AC_AW_annotation, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of CDS recovered in the\n Florida Srub-Jay reference annotation") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = complist2, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.21, 1.15))

i <- ggplot(modfile1, aes(x = P_TG_AW_annotation, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#8AA5EE")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of CDS recovered in the\n Zebra Finch reference annotation") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = complist2, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.21, 1.15))





#### For AC


CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

### a) Define ref annotation failure - make variable binary

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

## Subset

modfile <- CNV_file[CNV_file$Species%in%c("AC") & CNV_file$Pangene_individual_count!=1,] %>% subset(select=c(Gene, Ind, Pangene_individual_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation, Species)) %>% unique()

### Inds where I suspect BLAST didn't work:

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

#### b) Classify genes as true positives only if not present in BLAST reads or RNAseq

modfile$Gene_loss <- "Gene_presence"
modfile[!is.na(modfile$Pangene_individual_count) & modfile$Pangene_individual_count==0,]$Gene_loss <- "Potentially_true_gene_loss"
modfile[!is.na(modfile$RNAseq_data) & modfile$Pangene_individual_count==0 & modfile$RNAseq_data=="PRESENT",]$Gene_loss <- "False_positive_gene_loss"
modfile[!is.na(modfile$Assembly_blast_hit) & modfile$Pangene_individual_count==0 & modfile$Assembly_blast_hit=="TRUE" ,]$Gene_loss <- "False_positive_gene_loss"
modfile[!is.na(modfile$Raw_reads_blast_hit) & modfile$Pangene_individual_count==0 & modfile$Raw_reads_blast_hit=="TRUE",]$Gene_loss <- "False_positive_gene_loss"

modfile <- modfile %>% mutate(Gene_loss = factor(Gene_loss, levels = c("Gene_presence", "False_positive_gene_loss", "Potentially_true_gene_loss")))    #### so that all plots are the same

#### c) Subset dataframe and format it

CNV_model_df <- modfile %>% subset(select=c(Gene, Ind, Neighbor_annotated, Both_neighbours_same_contig, Ref_annotation_failure, Gene_body_GC_pct, Gene_length, TE_content, Ref_scf_category, Ref_scf_length, Gene_loss, Species)) %>%
                  mutate(
    # Put False_positive LAST so it is the modelled "event": # coefficients then describe the probability of False_positive
    Gene_loss = factor(Gene_loss, levels = c("Gene_presence", "False_positive_gene_loss", "Potentially_true_gene_loss")),
    Ref_scf_category = factor(Ref_scf_category),
    Both_neighbours_same_contig = factor(Both_neighbours_same_contig),
    Neighbor_annotated = factor(Neighbor_annotated),
    Ref_annotation_failure = factor(Ref_annotation_failure),
    # Gene length is skewed and on a very different scale from GC%: log-transform and standardize both (this also avoids "rescale variables" warnings)
    logLen_z = as.numeric(scale(log10(Gene_length))),
    logScfLen_z = as.numeric(scale(log10(Ref_scf_length))),
    GC_z     = as.numeric(scale(Gene_body_GC_pct)),
    )

CNV_model_df <- CNV_model_df %>% filter(!is.na(Gene_loss), !is.na(Ref_scf_category),
         !is.na(Neighbor_annotated), !is.na(Ref_annotation_failure),
         !is.na(logLen_z), !is.na(GC_z))



################################### NOW BOXPLOTS ###########################################################

plotfile <- CNV_model_df %>%
  select(
    Gene, Ind, Gene_loss,
    Ref_scf_category,
    Both_neighbours_same_contig,
    Neighbor_annotated,
    Ref_annotation_failure,Species
  ) %>%
  distinct() %>%
  group_by(Ind, Gene_loss, Species) %>%
  summarize(
    Chromosome_vs_unplaced =
      sum(Ref_scf_category == "Unplaced_scaffold", na.rm = TRUE) /
      sum(!is.na(Ref_scf_category)),

    Same_vs_different_contig =
      sum(Both_neighbours_same_contig == "False", na.rm = TRUE) /
      sum(!is.na(Both_neighbours_same_contig)),

    Annotated_vs_not_annotated =
      sum(Neighbor_annotated == "Neighbor_not_annotated", na.rm = TRUE) /
      sum(!is.na(Neighbor_annotated)),

    Annotation_failure_vs_no_failure =
      sum(Ref_annotation_failure == TRUE, na.rm = TRUE) /
      sum(!is.na(Ref_annotation_failure)),

    .groups = "drop"
  )


comparison_list <- list(
  c("Gene_presence", "Potentially_true_gene_loss"),
  c("Gene_presence", "False_positive_gene_loss"),
  c("Potentially_true_gene_loss", "False_positive_gene_loss")
)

complist2 <- list(
  c("Gene_presence", "Potentially_true_gene_loss"),
  c("Gene_presence", "False_positive_gene_loss")
)

complist3 <- list(
  c("Gene_presence", "Potentially_true_gene_loss"),
  c("Potentially_true_gene_loss", "False_positive_gene_loss")
)

plotfile2 <- plotfile     ### For AC
modfile2 <- modfile

a2 <- ggplot(plotfile2, aes(x = Chromosome_vs_unplaced, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of genes placed in unplaced reference scaffolds") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.15, 1.10, 1.05))


b2 <- ggplot(plotfile2, aes(x = Annotated_vs_not_annotated, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of lost genes lost as blocks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.15, 1.10, 1.05))


c2 <- ggplot(plotfile2, aes(x = Same_vs_different_contig, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of lost genes in fragmented gene walks") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(0.89, 0.85, 0.81))

### B) Quantitative variables

d2 <- ggplot(modfile2, aes(x = Gene_body_GC_pct, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "GC content") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.13, 1.09, 1.05)) 

f2 <- ggplot(modfile2, aes(x = Gene_length, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Gene length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = complist3, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif") + scale_x_continuous(trans="log10")

g2 <- ggplot(modfile2, aes(x = Ref_scf_length, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Reference scaffold length") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = comparison_list, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif") + scale_x_continuous(trans="sqrt")

h2 <- ggplot(modfile2, aes(x = P_AC_AW_annotation, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of CDS recovered in the\n Florida Srub-Jay reference annotation") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = complist2, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.21, 1.15))

i2 <- ggplot(modfile2, aes(x = P_TG_AW_annotation, y = as.factor(Gene_loss), alpha = Gene_loss, fill=Species)) + geom_density_ridges() +
  theme_classic() + scale_fill_manual(values = c("#A9ADB8")) +
  scale_alpha_manual(values = c(0.5, 0.7, 0.9)) +
  labs( y = "Gene loss category",
    x = "Proportion of CDS recovered in the\n Zebra Finch reference annotation") +  theme(legend.position = "none") +
  stat_compare_means(comparisons = complist2, method = "wilcox.test", p.adjust.method = "BH", label = "p.signif", label.y = c(1.21, 1.15))


a + a2 + g + g2 + d + d2 + f + f2 + h + h2 + i + i2 + b + b2 + c + c2 + plot_layout(ncol=2, guides="collect")

ggsave("Fig2.prov.pdf", width=17, height=15)
