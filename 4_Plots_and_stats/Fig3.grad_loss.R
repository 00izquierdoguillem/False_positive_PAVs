
################################################################################################################
################### GRADUAL LOSS FILTERING STEPS PLOT ##########################################################
################################################################################################################

library(dplyr)
library(ggplot2)
library(tidyr)
library(viridis)

# From strictest criteria to less strict criteria:

## a) Presence in RNAseq
## b) Presence in RNAseq + BLAST reads/assemblies
## c) Presence in RNAseq + BLAST reads/assemblies + block deletions
## d) Presence in RNAseq + BLAST reads/assemblies + block deletions + fragmented contigs
## e) Presence in RNAseq + BLAST reads/assemblies + block deletions + fragmented contigs + unreliable reference annotations
## f) Presence in RNAseq + BLAST reads/assemblies + block deletions + fragmented contigs + unreliable reference annotations + no unassembled scaffolds

## Not only does it go from less strict to more strict in theory, but also empirically_ more genes are lost after applying RNA+BLAST+fragmented than with RNA+BLAST+BLOCKs for instance

## 1. Read file and define REF annotation failure

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

### 2. Define which individuals and genes you keep

modfile <- CNV_file[CNV_file$Species %in% c("AW", "AC") & CNV_file$Pangene_individual_count==0,] %>% subset(select=c(Species, Gene, Ind, Pangene_individual_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation)) %>% unique()

### 2b. Remove inds where I think BLAST did not work

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

### 3. Get summary table

modfile_sum <- modfile %>% group_by(Ind, Species) %>% summarize(

  RAW = n(),
  RNA = n() - sum(RNAseq_data!="PRESENT", na.rm = TRUE),
  RNA_BLAST = n() - sum(RNAseq_data!="PRESENT" | Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE, na.rm = TRUE),
  RNA_BLAST_BLOCKS = n() - sum(RNAseq_data!="PRESENT" | Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE | Neighbor_annotated == "Neighbor_annotated", na.rm = TRUE),
  RNA_BLAST_BLOCKS_FRAGMENTED = n() - sum(RNAseq_data!="PRESENT" | Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE | Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True", na.rm = TRUE),
  RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT = n() - sum(RNAseq_data!="PRESENT" | Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE", na.rm = TRUE),
  RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR = n() - sum(RNAseq_data!="PRESENT" | Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE" | Ref_scf_category == "Chromosome", na.rm = TRUE)

  )

#prova <- modfile_sum %>% mutate(P_loss=1-(RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR/RAW)) %>% group_by(Species) %>% summarize(max_Ploss=max(P_loss), min_Ploss=min(P_loss), mean_Ploss=mean(P_loss), median_Ploss=median(P_loss))
#prova <- modfile_sum %>% group_by(Species) %>% summarize(mean_N = mean(RNA_BLAST_BLOCKS_FRAGMENTED), sd_N=sd(RNA_BLAST_BLOCKS_FRAGMENTED)) 


### 4. Pivot longer to get format for plotting

modfile_long <- modfile_sum %>% pivot_longer(cols=-c(Ind, Species), names_to="FILTER", values_to="GENE_NUMBER")

### 5. Plot

modfile_summary <- modfile_long %>%
  group_by(FILTER, Species) %>%
  summarise(
    median = median(GENE_NUMBER, na.rm = TRUE),
    q25 = quantile(GENE_NUMBER, 0.25, na.rm = TRUE),
    q75 = quantile(GENE_NUMBER, 0.75, na.rm = TRUE)
  )

## Position dodge so that species don't overlap
pd <- position_dodge(width = 0.4)

## Order species positions

modfile_summary <- modfile_summary %>% mutate(Species = factor(Species, levels = c("AW", "AC"))) 

ggplot(modfile_summary, aes(x = FILTER, y = median, col=Species, group=Species)) +      # Group needed to plot

 # Connect median points
  geom_line(linewidth = 0.8, alpha=0.5, linetype="dashed", position=pd) +

  # Vertical lines representing IQR
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.8, position=pd) +

  # Median points
  geom_point(size = 4, position=pd) + theme_bw() +

  labs(x = "Filtering options", y = "Gene losses per individual") + scale_y_continuous(trans="log2", breaks=c(1,2,5,10,25,50,100,250)) + scale_colour_manual(values=c("#8AA5EE","#A9ADB8"))

ggsave("Fig3.RNA.pdf", width=12, height=4.5)


##################################### REPEAT WITHOUT RNA AND ALL SPECIES #############################################


## 1. Read file and define REF annotation failure

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

### 2. Define which individuals and genes you keep

modfile <- CNV_file[CNV_file$Species %in% c("AW", "AC", "AI") & CNV_file$Pangene_individual_count==0,] %>% subset(select=c(Species, Gene, Ind, Pangene_individual_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation)) %>% unique()

### 2b. Remove inds where I think BLAST did not work

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

### 3. Get summary table

modfile_sum2 <- modfile %>% group_by(Ind, Species) %>% summarize(

  RAW = n(),
  BLAST = n() - sum(Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE, na.rm = TRUE),
  BLAST_BLOCKS = n() - sum(Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE | Neighbor_annotated == "Neighbor_annotated", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED = n() - sum(Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE | Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED_ANNOT = n() - sum(Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR = n() - sum(Assembly_blast_hit == FALSE | Raw_reads_blast_hit == FALSE |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE" | Ref_scf_category == "Chromosome", na.rm = TRUE)

  )

#prova <- modfile_sum2 %>% mutate(P_loss=1-(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR/RAW)) %>% group_by(Species) %>% summarize(max_Ploss=max(P_loss), min_Ploss=min(P_loss), mean_Ploss=mean(P_loss), median_Ploss=median(P_loss))
#prova <- modfile_sum2 %>% group_by(Species) %>% summarize(mean_N = mean(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR), sd_N=sd(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR)) 

### 4. Pivot longer to get format for plotting

modfile_long <- modfile_sum2 %>% pivot_longer(cols=-c(Ind, Species), names_to="FILTER", values_to="GENE_NUMBER")

### 5. Plot

modfile_summary <- modfile_long %>%
  group_by(FILTER, Species) %>%
  summarise(
    median = median(GENE_NUMBER, na.rm = TRUE),
    q25 = quantile(GENE_NUMBER, 0.25, na.rm = TRUE),
    q75 = quantile(GENE_NUMBER, 0.75, na.rm = TRUE)
  )

## Position dodge so that species don't overlap
pd <- position_dodge(width = 0.4)

## Order species positions

modfile_summary <- modfile_summary %>% mutate(Species = factor(Species, levels = c("AI","AW", "AC"))) 
modfile_summary <- modfile_summary %>% mutate(FILTER = factor(FILTER, levels = c("RAW","BLAST", "BLAST_BLOCKS", "BLAST_BLOCKS_FRAGMENTED", "BLAST_BLOCKS_FRAGMENTED_ANNOT", "BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR"))) 

ggplot(modfile_summary, aes(x = FILTER, y = median, col=Species, group=Species)) +      # Group needed to plot

 # Connect median points
  geom_line(linewidth = 0.8, alpha=0.5, linetype="dashed", position=pd) +

  # Vertical lines representing IQR
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.8, position=pd) +

  # Median points
  geom_point(size = 4, position=pd) + theme_bw() +

  labs(x = "Filtering options", y = "Gene losses per individual") + scale_y_continuous(trans="log2", breaks=c(1,2,5,10,25,50,100,250)) + scale_colour_manual(values=c("#114EF2","#8AA5EE","#A9ADB8"))

ggsave("Fig3.noRNA.pdf", width=12, height=4.5)


###################################################### COMPARING BOTH DATASETS ##################################################################################

### 0. Merge

modfile_sum_merged <- merge(modfile_sum, modfile_sum2, by=c("Species", "Ind", "RAW"))
modfile_sum_merged <- modfile_sum_merged[modfile_sum_merged$Species %in% c("AC", "AW"),]

### 1. Create new variables

modfile_sum_merged$DIFF_BLAST <- modfile_sum_merged$BLAST - modfile_sum_merged$RNA_BLAST 
modfile_sum_merged$DIFF_BLAST_BLOCKS <- modfile_sum_merged$BLAST_BLOCKS - modfile_sum_merged$RNA_BLAST_BLOCKS 
modfile_sum_merged$DIFF_BLAST_BLOCKS_FRAGMENTED <- modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED - modfile_sum_merged$RNA_BLAST_BLOCKS_FRAGMENTED
modfile_sum_merged$DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT <- modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED_ANNOT - modfile_sum_merged$RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT
modfile_sum_merged$DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR <- modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR - modfile_sum_merged$RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR

## 2. Pivot longer

modfile_sum_merged_long <- modfile_sum_merged %>% pivot_longer(cols=c(DIFF_BLAST, DIFF_BLAST_BLOCKS, DIFF_BLAST_BLOCKS_FRAGMENTED, DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT, DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR), names_to="FILTER", values_to="GENE_DIFFERENCE")

## 3. Summarize

modfile_summary <- modfile_sum_merged_long %>%
  group_by(FILTER, Species) %>%
  summarise(
    median = median(GENE_DIFFERENCE, na.rm = TRUE),
    q25 = quantile(GENE_DIFFERENCE, 0.25, na.rm = TRUE),
    q75 = quantile(GENE_DIFFERENCE, 0.75, na.rm = TRUE)
  )

## Position dodge so that species don't overlap
pd <- position_dodge(width = 0.9)

## Order species positions

modfile_summary <- modfile_summary %>% mutate(Species = factor(Species, levels = c("AW", "AC"))) 

## 4. Plot

ggplot(modfile_summary, aes(x = FILTER, y = median, fill=Species, group=Species)) +      # Group needed to plot

  # Vertical lines representing IQR
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.8, position=pd) +

  # Median points
  geom_col(position=pd) + theme_bw() +

  labs(x = "Filtering options", y = "Difference in lost gene number between datasets") + scale_fill_manual(values=c("#8AA5EE","#A9ADB8"))

ggsave("Fig3.diff_n.pdf", width=12, height=4.5)


############################## COMPARING BOTH DATASETS BY PROPORTION INSTEAD OF BY GENE NUMBER ###################################

# 0. Merge

modfile_sum_merged <- merge(modfile_sum, modfile_sum2, by=c("Species", "Ind", "RAW"))
modfile_sum_merged <- modfile_sum_merged[modfile_sum_merged$Species %in% c("AC", "AW"),]

### 1. Create new variables

modfile_sum_merged$DIFF_BLAST <- (modfile_sum_merged$BLAST - modfile_sum_merged$RNA_BLAST)/modfile_sum_merged$BLAST 
modfile_sum_merged$DIFF_BLAST_BLOCKS <- (modfile_sum_merged$BLAST_BLOCKS - modfile_sum_merged$RNA_BLAST_BLOCKS)/modfile_sum_merged$BLAST_BLOCKS 
modfile_sum_merged$DIFF_BLAST_BLOCKS_FRAGMENTED <- (modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED - modfile_sum_merged$RNA_BLAST_BLOCKS_FRAGMENTED)/modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED
modfile_sum_merged$DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT <- (modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED_ANNOT - modfile_sum_merged$RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT)/modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED_ANNOT
modfile_sum_merged$DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR <- (modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR - modfile_sum_merged$RNA_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR)/modfile_sum_merged$BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR

## 2. Pivot longer

modfile_sum_merged_long <- modfile_sum_merged %>% pivot_longer(cols=c(DIFF_BLAST, DIFF_BLAST_BLOCKS, DIFF_BLAST_BLOCKS_FRAGMENTED, DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT, DIFF_BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR), names_to="FILTER", values_to="GENE_DIFFERENCE")

## 3. Summarize

modfile_summary <- modfile_sum_merged_long %>%
  group_by(FILTER, Species) %>%
  summarise(
    median = median(GENE_DIFFERENCE, na.rm = TRUE),
    q25 = quantile(GENE_DIFFERENCE, 0.25, na.rm = TRUE),
    q75 = quantile(GENE_DIFFERENCE, 0.75, na.rm = TRUE)
  )

## Position dodge so that species don't overlap
pd <- position_dodge(width = 0.9)

## Order species positions

modfile_summary <- modfile_summary %>% mutate(Species = factor(Species, levels = c("AW", "AC"))) 

## 4. Plot

ggplot(modfile_summary, aes(x = FILTER, y = median, fill=Species, group=Species)) +      # Group needed to plot

  # Vertical lines representing IQR
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.8, position=pd) +

  # Median points
  geom_col(position=pd) + theme_bw() +

  labs(x = "Filtering options", y = "Proportion of potentially true gene losses with RNAseq data") + scale_fill_manual(values=c("#8AA5EE","#A9ADB8"))

ggsave("Fig3.diff_prop.pdf", width=12, height=4.5)



##################################### REPEAT FOR HETEROZYGOUS GENE LOSSES PER HAPLOTYPE #############################################


## 1. Read file and define REF annotation failure

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

### 2. Define which individuals and genes you keep

modfile <- CNV_file[CNV_file$Species %in% c("AW", "AC", "AI") & CNV_file$Pangene_individual_count==1 & CNV_file$Pangene_haplotype_count==0,] %>% subset(select=c(Species, Gene, Ind, Hap, Pangene_haplotype_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation)) %>% unique()

### 2b. Remove inds where I think BLAST did not work

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

### 3. Get summary table

modfile_sum2 <- modfile %>% group_by(Hap, Species) %>% summarize(

  RAW = n(),
  BLAST = n() - sum(Assembly_blast_hit == FALSE , na.rm = TRUE),
  BLAST_BLOCKS = n() - sum(Assembly_blast_hit == FALSE  | Neighbor_annotated == "Neighbor_annotated", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED = n() - sum(Assembly_blast_hit == FALSE  | Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED_ANNOT = n() - sum(Assembly_blast_hit == FALSE  |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR = n() - sum(Assembly_blast_hit == FALSE  |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE" | Ref_scf_category == "Chromosome", na.rm = TRUE)

  )

#prova <- modfile_sum2 %>% mutate(P_loss=1-(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR/RAW)) %>% group_by(Species) %>% summarize(max_Ploss=max(P_loss), min_Ploss=min(P_loss), mean_Ploss=mean(P_loss), median_Ploss=median(P_loss))
#prova <- modfile_sum2 %>% group_by(Species) %>% summarize(mean_N = mean(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR), sd_N=sd(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR)) 

### 4. Pivot longer to get format for plotting

modfile_long <- modfile_sum2 %>% pivot_longer(cols=-c(Hap, Species), names_to="FILTER", values_to="GENE_NUMBER")

### 5. Plot

modfile_summary <- modfile_long %>%
  group_by(FILTER, Species) %>%
  summarise(
    median = median(GENE_NUMBER, na.rm = TRUE),
    q25 = quantile(GENE_NUMBER, 0.25, na.rm = TRUE),
    q75 = quantile(GENE_NUMBER, 0.75, na.rm = TRUE)
  )

## Position dodge so that species don't overlap
pd <- position_dodge(width = 0.4)

## Order species positions

modfile_summary <- modfile_summary %>% mutate(Species = factor(Species, levels = c("AI","AW", "AC"))) 
modfile_summary <- modfile_summary %>% mutate(FILTER = factor(FILTER, levels = c("RAW","BLAST", "BLAST_BLOCKS", "BLAST_BLOCKS_FRAGMENTED", "BLAST_BLOCKS_FRAGMENTED_ANNOT", "BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR"))) 

ggplot(modfile_summary, aes(x = FILTER, y = median, col=Species, group=Species)) +      # Group needed to plot

 # Connect median points
  geom_line(linewidth = 0.8, alpha=0.5, linetype="dashed", position=pd) +

  # Vertical lines representing IQR
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.8, position=pd) +

  # Median points
  geom_point(size = 4, position=pd) + theme_bw() +

  labs(x = "Filtering options", y = "Gene losses per haplotype") + scale_y_continuous(trans="log2", breaks=c(1,2,5,10,25,50,100,250,500,1000)) + scale_colour_manual(values=c("#114EF2","#8AA5EE","#A9ADB8"))

ggsave("Fig3.heterozygous_hap.pdf", width=12, height=4.5)




##################################### REPEAT FOR HETEROZYGOUS GENE LOSSES PER INDIVIDUAL #############################################


## 1. Read file and define REF annotation failure

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.def.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

### 2. Define which individuals and genes you keep

modfile <- CNV_file[CNV_file$Species %in% c("AW", "AC", "AI") & CNV_file$Pangene_individual_count==1 & CNV_file$Pangene_haplotype_count==0,] %>% subset(select=c(Species, Gene, Ind, Hap, Pangene_haplotype_count, Neighbor_annotated, Both_neighbours_same_contig, RNAseq_data, Assembly_blast_hit, Raw_reads_blast_hit, Ref_annotation_failure, Gene_length, Gene_body_GC_pct, TE_content, Ref_scf_category, Ref_scf_length, P_AC_AW_annotation, P_TG_AW_annotation)) %>% unique()

### 2b. Remove inds where I think BLAST did not work

no_read_inds <- c("AC_1873_10831", "AC_1873_20946", "AI_1363_74565", "AI_1603_79174", "AW_365326", "AW_365337", "AW_365338", "AW_366497", "AW_366499", "CY_8788")
'%ni%' <- function(x,y)!('%in%'(x,y))
modfile <- modfile[modfile$Ind %ni% no_read_inds,]

### 3. Get summary table

modfile_sum2 <- modfile %>% group_by(Ind, Species) %>% summarize(

  RAW = n(),
  BLAST = n() - sum(Assembly_blast_hit == FALSE , na.rm = TRUE),
  BLAST_BLOCKS = n() - sum(Assembly_blast_hit == FALSE  | Neighbor_annotated == "Neighbor_annotated", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED = n() - sum(Assembly_blast_hit == FALSE  | Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED_ANNOT = n() - sum(Assembly_blast_hit == FALSE  |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE", na.rm = TRUE),
  BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR = n() - sum(Assembly_blast_hit == FALSE  |  Neighbor_annotated == "Neighbor_annotated" | Both_neighbours_same_contig == "True" | Ref_annotation_failure == "FALSE" | Ref_scf_category == "Chromosome", na.rm = TRUE)

  )

#prova <- modfile_sum2 %>% mutate(P_loss=1-(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR/RAW)) %>% group_by(Species) %>% summarize(max_Ploss=max(P_loss), min_Ploss=min(P_loss), mean_Ploss=mean(P_loss), median_Ploss=median(P_loss))
#prova <- modfile_sum2 %>% group_by(Species) %>% summarize(mean_N = mean(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR), sd_N=sd(BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR)) 

### 4. Pivot longer to get format for plotting

modfile_long <- modfile_sum2 %>% pivot_longer(cols=-c(Ind, Species), names_to="FILTER", values_to="GENE_NUMBER")

### 5. Plot

modfile_summary <- modfile_long %>%
  group_by(FILTER, Species) %>%
  summarise(
    median = median(GENE_NUMBER, na.rm = TRUE),
    q25 = quantile(GENE_NUMBER, 0.25, na.rm = TRUE),
    q75 = quantile(GENE_NUMBER, 0.75, na.rm = TRUE)
  )

## Position dodge so that species don't overlap
pd <- position_dodge(width = 0.4)

## Order species positions

modfile_summary <- modfile_summary %>% mutate(Species = factor(Species, levels = c("AI","AW", "AC"))) 
modfile_summary <- modfile_summary %>% mutate(FILTER = factor(FILTER, levels = c("RAW","BLAST", "BLAST_BLOCKS", "BLAST_BLOCKS_FRAGMENTED", "BLAST_BLOCKS_FRAGMENTED_ANNOT", "BLAST_BLOCKS_FRAGMENTED_ANNOT_CHR"))) 

ggplot(modfile_summary, aes(x = FILTER, y = median, col=Species, group=Species)) +      # Group needed to plot

 # Connect median points
  geom_line(linewidth = 0.8, alpha=0.5, linetype="dashed", position=pd) +

  # Vertical lines representing IQR
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.8, position=pd) +

  # Median points
  geom_point(size = 4, position=pd) + theme_bw() +

  labs(x = "Filtering options", y = "Gene losses per individual") + scale_y_continuous(trans="log2", breaks=c(1,2,5,10,25,50,100,250,500,1000)) + scale_colour_manual(values=c("#114EF2","#8AA5EE","#A9ADB8"))

ggsave("Fig3.heterozygous_ind.pdf", width=12, height=4.5)
