library(dplyr)
library(ggplot2)
library(tidyr)
library(viridis)
library(ggupset)

infile <- read.table(paste0("allinds.pangene_miniprot_summary.csv"), header=FALSE, fill = TRUE,
    quote = "",
    comment.char = "", sep="\t",
    col.names = c("Gene", "Ind", "Pangene_count", "Miniprot_presence", "Contig", "Start", "Stop", "AS", "Query_coverage", "Frameshifts", "In_frame_stops", "TOGA_transcript", "Neighbor_contig_check", "NA_neighbor_check", "Genes_per_walk", "Lone_gene_check", "Same_contig_check", "Max_TOGA_transcript", "Transcript_check"))

  infile$Hap <- infile$Ind
  infile$Ind <- gsub("\\.[12]$", "", infile$Ind)

infile$Species <- substr(infile$Ind, start = 1, stop = 2)                       #### Define species

infile <- infile[infile$Species!="In",]                                         #### Remove header lines

#####################################################################################

## Read the pangene CNV Rtable

CNV_file <- read.table("sj-94-a2.pg.CNV.Rtable", header=TRUE, sep="\t",fill = TRUE,
  quote = "",
  comment.char = "")

CNV_file <- pivot_longer(CNV_file, cols = -c(Gene), names_to="Hap", values_to="Gene_count_hap")
CNV_file$Ind <- gsub("\\.[12]$", "", CNV_file$Hap)
CNV_file <- CNV_file %>% group_by(Gene,Ind) %>% mutate(Gene_count_ind = sum(Gene_count_hap)) %>% ungroup()

## Get only single copy genes

CNV_file <- CNV_file[CNV_file$Gene_count_ind%in%c(0,1,2),]
CNV_file$Deletion_genotype_pangene <- ""
CNV_file[CNV_file$Gene_count_ind==0,]$Deletion_genotype_pangene <- "1/1"
CNV_file[CNV_file$Gene_count_ind==1,]$Deletion_genotype_pangene <- "0/1"
CNV_file[CNV_file$Gene_count_ind==2,]$Deletion_genotype_pangene <- "0/0"

####################################################################################

## Merge files

CNV_merged <- merge(CNV_file, infile, by=c("Gene", "Ind", "Hap"))

###############################################################################

### Read Pegah's file

pegah_file <- read.table("all_samples_lost_gene_validation.tsv", header=TRUE, comment.char="", fill=TRUE, na.strings = c("", "NA"), sep="\t", quote="")

## a) Merge raw_read BLAST

pegah_reads <- pegah_file %>% subset(select=c(sample, gene, raw_reads_5_recovered))

CNV_merged <- merge(CNV_merged, pegah_reads, by.x=c("Ind", "Gene"), by.y=c("sample", "gene"), all.x=TRUE)

colnames(CNV_merged)[colnames(CNV_merged) == "raw_reads_5_recovered"] <- "Raw_reads_blast_hit"

### b) Merge assembly BLAST for haplotype 1

pegah_assembly_1 <- pegah_file %>% subset(select=c(sample, gene, assembly_hap1_recovered))

CNV_hap1 <- CNV_merged[grepl("\\.1$", CNV_merged$Hap),]         # Keep only rows for Hap1 in the CNV merged file

CNV_hap1 <- merge(CNV_hap1, pegah_assembly_1, by.x=c("Ind", "Gene"), by.y=c("sample", "gene"), all.x=TRUE)


### c) Merge assembly BLAST for haplotype 2

pegah_assembly_2 <- pegah_file %>% subset(select=c(sample, gene, assembly_hap2_recovered))

CNV_hap2 <- CNV_merged[grepl("\\.2$", CNV_merged$Hap),]         # Keep only rows for Hap1 in the CNV merged file

CNV_hap2 <- merge(CNV_hap2, pegah_assembly_2, by.x=c("Ind", "Gene"), by.y=c("sample", "gene"), all.x=TRUE)


#### d) Concatenate both files

colnames(CNV_hap1)[colnames(CNV_hap1) == "assembly_hap1_recovered"] <- "Assembly_blast_hit"
colnames(CNV_hap2)[colnames(CNV_hap2) == "assembly_hap2_recovered"] <- "Assembly_blast_hit"

CNV_final <- rbind(CNV_hap1, CNV_hap2)


##########################################################################

###### Add contig length ##################3

ubi <- read.table("TOGA_locations.aphWoo1.csv", header = TRUE, sep = ",", stringsAsFactors = FALSE,comment.char = "")
lengths <- read.table("aphWoo.v1.chr_lengths", header = TRUE, sep = ",", stringsAsFactors = FALSE,comment.char = "")

ubi_lengths <- merge(ubi, lengths)

ubi_lengths<-ubi_lengths[ubi_lengths$Chr!="aphWoo1#REF#SUPER_W_RagTag.trimmed",]                             ####HERE WE EXCLUDE CHRZ and CHRW because of funky stuff going on with their SFS
ubi_lengths<-ubi_lengths[ubi_lengths$Chr!="aphWoo1#REF#ScYP8k310HRSCAF43chZ_RagTag",]

### Keep only 1 hit by gene - the one belonging to the longest reference scaffold

ubi_lengths <- ubi_lengths %>% group_by(Gene) %>%
  arrange(desc(Length)) %>% slice(1) %>% ungroup()

#### Discretize data

ubi_lengths <- ubi_lengths %>%
  group_by(Gene) %>%
  mutate(
    Length_category = case_when(
      Length < 200000 ~ "<200Kb",
      Length >= 200000  & Length < 2000000 ~ "200Kb-2Mb",
      Length >= 2000000  & Length < 20000000 ~ "2Mb-20Mb",
      Length >= 20000000   ~ ">20Mb"
    )
  ) %>%
  ungroup()

ubi_lengths <- ubi_lengths %>% subset(select=c(Gene, Length_category))                                                                 ### Keep columns of interest
colnames(ubi_lengths)[colnames(ubi_lengths) == "Length_category"] <- "Reference_scaffold_length"                         ##### Change colname for clarity

### Merge

CNV_final <- merge(CNV_final, ubi_lengths, by="Gene", all.x=TRUE)

################################################################################################
#################### WORK ON TAEGUT FILE  ######################################################
################################################################################################

tgfile <- read.table("taeGut_aphWoo.overlapping_blast.bed", header=FALSE, fill = TRUE,
    quote = "",
    comment.char = "", sep="\t",
    col.names = c("contig_ref", "start_ref", "stop_ref", "Gene", "contig_match", "start_match", "stop_match", "length_match"))


### Split rows with multiple matches:

tgfile <- tgfile %>%
  separate_rows(Gene, sep = ",gene-") %>%
  mutate(
    Gene = ifelse(
      row_number() > 1 & !startsWith(Gene, "gene-"),
      paste0("gene-", Gene),
      Gene
    ),
    Gene = gsub("gene-", "", Gene)
  )

tgfile <- tgfile %>%                      ## aLSO SOME GENES SEPARATED BY LONE COMMAS
  separate_rows(Gene, sep = ",")

### Get length of each interval

tgfile$exon_length <- abs(tgfile$stop_ref - tgfile$start_ref)

### Get total length mer gene and matched length per gene

tg_summary <- tgfile %>% group_by(Gene) %>% summarize(total_exon_length=sum(exon_length), total_match_length=sum(length_match))

### Get proportion

tg_summary$tg_prop <- tg_summary$total_match_length/tg_summary$total_exon_length

### Merge with main file

tg_summary <- tg_summary %>% subset(select=c(Gene, tg_prop))

CNV_final <- merge(CNV_final, tg_summary, all.x=TRUE, by="Gene")


################################################################################################
#################### WORK ON APHCOE FILE  ######################################################
################################################################################################

acfile <- read.table("aphCoe_aphWoo.overlapping_blast.bed", header=FALSE, fill = TRUE,
    quote = "",
    comment.char = "", sep="\t",
    col.names = c("contig_ref", "start_ref", "stop_ref", "Gene", "contig_match", "start_match", "stop_match", "length_match"))


### Split rows with multiple matches:

acfile <- acfile %>%
  separate_rows(Gene, sep = ",gene-") %>%
  mutate(
    Gene = ifelse(
      row_number() > 1 & !startsWith(Gene, "gene-"),
      paste0("gene-", Gene),
      Gene
    ),
    Gene = gsub("gene-", "", Gene)
  )

acfile <- acfile %>%                      ## aLSO SOME GENES SEPARATED BY LONE COMMAS
  separate_rows(Gene, sep = ",")

### Get length of each interval

acfile$exon_length <- abs(acfile$stop_ref - acfile$start_ref)

### Get total length mer gene and matched length per gene

ac_summary <- acfile %>% group_by(Gene) %>% summarize(total_exon_length=sum(exon_length), total_match_length=sum(length_match))

### Get proportion

ac_summary$ac_prop <- ac_summary$total_match_length/ac_summary$total_exon_length

### Merge with main file

ac_summary <- ac_summary %>% subset(select=c(Gene, ac_prop))

CNV_final <- merge(CNV_final, ac_summary, all.x=TRUE, by="Gene")

########################################################################################

### Now add RNAseq data

RNAseq_file <- read.table("rnaseq.summarized.csv", header=TRUE, comment.char="", fill=TRUE, na.strings = c("", "NA"), sep="\t", quote="")

RNAseq_file <- RNAseq_file %>% subset(select=c(individual, gene, rnaseq_recovered))
colnames(RNAseq_file) <- c("sample", "gene", "RNAseq_data")

CNV_final <- merge(CNV_final, RNAseq_file, by.x=c("Ind", "Gene"), by.y=c("sample", "gene"), all.x=TRUE)



########################################################################################

### Rename columns

colnames(CNV_final) <- c("Ind", "Gene", "Hap", "Pangene_haplotype_count", "Pangene_individual_count", "Deletion_genotype_pangene", "Pangene_count", "Miniprot_haplotype_count", "Contig", "Start", "Stop", "AS", "Query_coverage", "Frameshifts", "In_frame_stops", "TOGA_transcript", "Both_neighbours_same_contig", "Neighbor_annotated", "Genes_per_walk", "Lone_gene_check", "Miniprot_annotation_with_neighbor", "Max_TOGA_transcript", "Transcript_check", "Species", "Raw_reads_blast_hit", "Assembly_blast_hit", "Reference_scaffold_length", "P_TG_AW_annotation", "P_AC_AW_annotation","RNAseq_data")

CNV_final <- subset(CNV_final, select=c(Gene, Ind, Hap, Pangene_haplotype_count, Pangene_individual_count, Miniprot_haplotype_count, Contig, Start, Stop, Both_neighbours_same_contig, Neighbor_annotated, Miniprot_annotation_with_neighbor, Species, Raw_reads_blast_hit, Assembly_blast_hit, Reference_scaffold_length, P_TG_AW_annotation, P_AC_AW_annotation, RNAseq_data))

write.table(CNV_final, "SJ.pangene_analysis_summary.Nov26.csv",, col.names=TRUE, quote = FALSE, row.names=FALSE, sep="\t")



########################### PLOTTING ################################################

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

### A) Inspecting patterns

CNV_file <- CNV_file[CNV_file$Species=="AW",]
CNV_file_long <- pivot_longer(CNV_file, cols=c(P_AC_AW_annotation, P_TG_AW_annotation), names_to="REF_annotations_species", values_to="P_other_annotations")

ggplot(CNV_file_long, aes(x=as.factor(Pangene_individual_count), y=P_other_annotations, fill= as.factor(REF_annotations_species))) + geom_boxplot() + theme_bw() + scale_fill_viridis_d()

### B) SET UP THRESHOLDS FOR REF ANNOTATION QUALITY: at least 75% match in AC and 50% match in TG

### prova <- CNV_final %>% subset(select=c(Gene, P_TG_AW_annotation, P_AC_AW_annotation)) %>% summarize(Q90_TG = quantile(P_TG_AW_annotation, probs=0.1, na.rm=TRUE), Q90_AC = quantile(P_AC_AW_annotation, probs=0.1, na.rm=TRUE))## To get quantiles of BLAST hit distribution

CNV_file$Ref_annotation_failure <- "TRUE"
CNV_file[!is.na(CNV_file$P_AC_AW_annotation) & CNV_file$P_AC_AW_annotation > 0.5,]$Ref_annotation_failure <- "FALSE"
CNV_file[!is.na(CNV_file$P_TG_AW_annotation) & CNV_file$P_TG_AW_annotation > 0.3,]$Ref_annotation_failure <- "FALSE"

##### Plot

plotfile <- CNV_file %>% subset(select=c(Pangene_individual_count, Gene, Ind, Ref_annotation_failure, RNAseq_data)) %>% unique() %>% group_by(Pangene_individual_count, Ref_annotation_failure, RNAseq_data, Ind) %>% summarize(Gene_number=n())

ggplot(plotfile[plotfile$Pangene_individual_count==2,], aes(x=as.factor(Pangene_individual_count), y=Gene_number, fill= as.factor(Ref_annotation_failure), col=RNAseq_data)) + geom_boxplot() + theme_bw() + scale_fill_viridis_d() + scale_y_continuous(limits=c(0,150))




### C) To relate to RNAseq: calculate the number of NO-LOSS individuals with RNA_seq/total number of NO-LOSS individuals --- is not really useful

CNV_file_noloss <- CNV_file[CNV_file$Pangene_individual_count==2,] %>% group_by(Gene) %>% mutate(P_NOLOSSind_wRNAseq=1-(sum(RNAseq_data %in% c("PARTIAL","ABSENT"),  na.rm = TRUE) /n()))

CNV_file_noloss <- CNV_file_noloss %>% subset(select=c(Gene, Ref_annotation_failure, P_NOLOSSind_wRNAseq)) %>% unique()

ggplot(CNV_file_noloss, aes(x=as.factor(Ref_annotation_failure), y=P_NOLOSSind_wRNAseq, fill= as.factor(Ref_annotation_failure))) + geom_violin() + theme_bw() + scale_fill_viridis_d() + scale_y_continuous(limits=c(0,1))











################# INCLUDE GC CONTENT and CHANGE REF SCF LENGTH ######################################

CNV_file <- read.table("SJ.pangene_analysis_summary.Nov26.csv", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

GC_content <- read.table("merged_gc_rep.txt", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=TRUE, na.strings = c("", "NA"))

# a) Get overall repeat pct - by summing all repeat proportions

TE_content <- GC_content %>% mutate(TE_content=(LINE_gene+SINE_gene+Satellite_gene+Simple_repeat_gene)/gene_length)

TE_content <- TE_content %>% subset(select=c(gene, TE_content))
colnames(TE_content) <- c("Gene", "TE_content")

### Filter to get only the lowest TE content per gene - thus keeping the ones that should be easiest to assemble

TE_content_filtered <- TE_content %>%  group_by(Gene) %>% slice_min(order_by = TE_content, n = 1, with_ties = FALSE) %>% ungroup()

## Merge

CNV_file <- merge(CNV_file, TE_content_filtered, all.x=TRUE)




# b) Also get GC content

GC_content <- GC_content %>% subset(select=c(gene, GC_gene_body))
colnames(GC_content) <- c("Gene", "GC_gene_body")

### Filter to get only the GC content closest to the overall median GC over all the genes (51.89) - thus keeping the ones that should be more normal and easier to assemble

GC_content_filtered <- GC_content %>%  group_by(Gene) %>% mutate(GC_diff=abs(GC_gene_body-51.89)) %>% 
                           slice_min(order_by = GC_diff, n = 1, with_ties = FALSE) %>% ungroup()

## Transform GC_content to pct and keep only 2 columns

GC_content_filtered <- GC_content_filtered %>%  mutate(Gene_body_GC_pct = GC_gene_body / 100) %>% select(Gene, Gene_body_GC_pct)

## Merge

CNV_file <- merge(CNV_file, GC_content_filtered, all.x=TRUE)




#### c) Ref scf length modifications

ubi <- read.table("TOGA_locations.aphWoo1.csv", header = TRUE, sep = ",", stringsAsFactors = FALSE,comment.char = "")
lengths <- read.table("aphWoo.v1.chr_lengths", header = TRUE, sep = ",", stringsAsFactors = FALSE,comment.char = "")

ubi_lengths <- merge(ubi, lengths)

### Keep only 1 hit by gene - the one belonging to the longest reference scaffold

ubi_lengths <- ubi_lengths %>% group_by(Gene) %>%
  arrange(desc(Length)) %>% slice(1) %>% ungroup()

#### Add name of reference scaffold and subset to just keep the category and gene length

ubi_lengths <- ubi_lengths %>%
  mutate(Ref_scf_category = ifelse(
      grepl("ch|SUPER", Chr, ignore.case = TRUE),
      "Chromosome",
      "Unplaced_scaffold")) %>% ungroup()

ubi_lengths <- ubi_lengths %>% subset(select=c(Gene, Ref_scf_category, Length))                                                                 ### Keep columns of interest
colnames(ubi_lengths)[colnames(ubi_lengths) == "Length"] <- "Ref_scf_length"                         ##### Change colname for clarity

### Merge

CNV_file <- merge(CNV_file, ubi_lengths, by="Gene", all.x=TRUE)



#### d) Add gene length

gene_length <- read.table("aphWoo.ref_genes.bed", fill = TRUE,
    quote = "",
    comment.char = "", sep="\t", header=FALSE, na.strings = c("", "NA"))

colnames(gene_length) <- c("Chr", "Start", "End", "Gene")
gene_length$Gene_length <- gene_length$End - gene_length$Start

gene_length <- subset(gene_length, select=c(Gene, Gene_length))

### Filter to get only the largest gene legnth per gene

genelength_filtered <- gene_length %>%  group_by(Gene) %>% slice_max(order_by = Gene_length, n = 1, with_ties = FALSE) %>% ungroup()

## Merge adn write

CNV_file <- merge(CNV_file, genelength_filtered, all.x=TRUE)

write.table(CNV_file, "SJ.pangene_analysis_summary.Nov26.def.csv", col.names=TRUE, quote = FALSE, row.names=FALSE, sep="\t")

