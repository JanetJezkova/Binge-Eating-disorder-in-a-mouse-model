library(phyloseq)
library(ShortRead)
library(ggplot2)
library(metamisc)
library(vegan)
library(cluster)
library(pairwiseAdonis)
library(ggplot2)
set.seed(123)

small_fig<-function(GG){
  GG+theme(axis.title = element_text(size=8),
           axis.text = element_text(size=6),
           plot.title=element_text(size=8),
           legend.text = element_text(size=8),
           legend.key.size = unit(0.5,"line"))
}

phyloseq_2_GG<-function(which.taxa,which.phyloseq,manage.ussigned=NULL,unassign.string=NULL){  
  RESULT<-data.frame(stringsAsFactors = F)
  subset_phylos<-prune_taxa(taxa_names(which.phyloseq)%in%which.taxa,which.phyloseq)
  SSUMS<-sample_sums(which.phyloseq)
  for(i in 1: length(which.taxa))
  {
    actual.phylos<-prune_taxa(taxa_names(which.phyloseq)%in%which.taxa[i],which.phyloseq)
    Abundance<-as.numeric(otu_table(actual.phylos))  
    OTU<-rep(which.taxa[i],length(Abundance))
    Seq.tot<-rep(SSUMS[i],length(Abundance))
    Seq.tot<-SSUMS
    Taxo.actual<-as.character(tax_table(actual.phylos))
    if(manage.ussigned==T){
      for(j in 2: length(Taxo.actual)){
        if(is.na(Taxo.actual[j])){Taxo.actual[j]<-ifelse(regexpr(unassign.string,Taxo.actual[j-1])>0,
                                                         Taxo.actual[j-1],paste(Taxo.actual[j-1],unassign.string,sep=""))}
      }
    }
    
    Taxo.actual.rbind<-do.call("rbind", replicate(length(sample_sums(actual.phylos)), Taxo.actual, simplify = FALSE))
    colnames(Taxo.actual.rbind)<-colnames(tax_table(which.phyloseq))
    Sd<-sample_data(actual.phylos)
    TEMP<-data.frame(Abundance,OTU,Seq.tot,Taxo.actual.rbind,Sd,stringsAsFactors = F)
    RESULT<-rbind(RESULT,TEMP)
  }
  RESULT
}

small.fig2b<-function(x){x+
    theme(plot.title = element_text(size = 8, margin=margin(b = 0, unit = "pt")),
          panel.spacing = unit(0, "lines"),
          panel.background = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          strip.text.x = element_text(size=8,margin = margin(0.05,0.05,0.05,0.05, "cm")),
          strip.text.y = element_text(size=8,margin = margin(0.05,0.05,0.05,0.05, "cm")),
          axis.title.x  = element_blank(),
          axis.title.y  = element_text(size = 8),
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 8,angle = 90, hjust = 1),
          legend.text = element_text(size = 8),
          legend.position = "bottom",
          legend.title = element_blank(),
          legend.key.size = unit(0.3, "cm"),
          legend.key.width = unit(0.3,"cm"),
          legend.spacing.y = unit(0.0, 'cm'),
          legend.spacing.x = unit(0.0, 'cm'),
          legend.box.spacing = unit(0.0, 'cm'),
          legend.margin=margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"))}

PAIRWISE.TAB<-function(x){
  LIST<-list()
  for(i in 2:length(x)){
    act<-x[[i]]
    LIST[[i-1]]<-act[1,]
  }
  DF<-do.call("rbind",LIST)
  DF<-data.frame(Contrast=names(x)[2:length(x)],
                 DF)
  DF
}
#################################################
#1. Prepare filies for picrust2 and run pipeline#
#################################################

#load phyloseq object with 16S rRNA data
load("D:/SEQ/BED/SEQ BED MICE/PHYLOSEQ_noATB_mouseID.R")
PHYLOSEQ_both_noATB

#save ASVs sequences as fasta
REFS<-refseq(PHYLOSEQ_both_noATB)
# writeFasta(REFS,file = "D:/SEQ/BED/SEQ BED MICE/Pictrust2/REF.fasta")

#save ASVs abundance matrix as a tab delim file
OTU_TAB<-t(otu_table(PHYLOSEQ_both_noATB))
OTU_TAB<-data.frame("#OTU ID"=taxa_names(PHYLOSEQ_both_noATB),OTU_TAB)
write.table(OTU_TAB,file =  "D:/SEQ/BED/SEQ BED MICE/Pictrust2/OTU_tab.txt",row.names = F,quote = F,sep="\t")

#run picrust2 pipeline a add descriptions to resulting feature abundance matrix
#!!!must be run in terminal!!!#### 
# picrust2_pipeline.py -s REF.fasta -i OTU_tab.txt -o picrust2_out_pipeline -p 6
# # vlést do složky picrust2_out_pipeline a najít pred_metagenome_unstrat.tsv.gz
# add_descriptions.py -i pred_metagenome_unstrat.tsv.gz -o pred_metagenome_with_descriptions.tsv -m EC
# # zpátky do picrust2_out_pipeline
# add_descriptions.py -i pathways_out/path_abun_unstrat.tsv.gz -m METACYC \
# -o pathways_out/path_abun_unstrat_descrip.tsv.gz


EC<-read.delim("D:/SEQ/BED/SEQ BED MICE/Pictrust2/picrust2_out_pipeline/EC_metagenome_out/pred_metagenome_with_descriptions.tsv")
dim(EC)

PATH<-read.delim("D:/SEQ/BED/SEQ BED MICE/Pictrust2/picrust2_out_pipeline/pathways_out/path_abun_unstrat_descrip.tsv.gz")

PATH[1:10,1:10]
EC[1:10,1:10]

dim(EC)
dim(PATH)

#phyloseq for EC
EC.tax<-EC[,1:2]
EC.tax<-tax_table(EC.tax)
EC.names<-EC[,1]
taxa_names(EC.tax)<-EC.names

EC.otu<-EC[,3:dim(EC)[2]]
EC.otu<-round(EC.otu,0)
EC.otu<-otu_table(EC.otu,taxa_are_rows = T)
taxa_names(EC.otu)<-EC.names

#phyloseq for PATH
PATH.tax<-PATH[,1:2]
PATH.tax<-tax_table(PATH.tax)
PATH.names<-PATH[,1]
taxa_names(PATH.tax)<-PATH.names

PATH.otu<-PATH[,3:dim(PATH)[2]]
PATH.otu<-round(PATH.otu,0)
PATH.otu<-otu_table(PATH.otu,taxa_are_rows = T)
taxa_names(PATH.otu)<-PATH.names


sample_names(PHYLOSEQ_both_noATB) <- gsub("/", "-", sample_names(PHYLOSEQ_both_noATB))
sample_names(PHYLOSEQ_both_noATB) <- gsub("_", "-", sample_names(PHYLOSEQ_both_noATB))
sample_names(PHYLOSEQ_both_noATB)

# If PATH.otu is an otu_table object
# Get current column names
colnames(PATH.otu)

# Replace "." with "-" in column names
colnames(PATH.otu) <- gsub("\\.", "-", colnames(PATH.otu))
colnames(PATH.otu) <- gsub("_", "-", colnames(PATH.otu))
# Check result
colnames(PATH.otu)

colnames(EC.otu) <- gsub("\\.", "-", colnames(EC.otu))
colnames(EC.otu) <- gsub("_", "-", colnames(EC.otu))
# Check result
colnames(EC.otu)

PHYLOSEQ.PATH<-merge_phyloseq(PATH.otu,PATH.tax,sample_data(PHYLOSEQ_both_noATB))
PHYLOSEQ.EC<-merge_phyloseq(EC.otu,EC.tax,sample_data(PHYLOSEQ_both_noATB))


#################################
#POROVNANI nsti MEZI SKUPINAMI###
#################################

NSTI<-read.delim("D:/SEQ/BED/SEQ BED MICE/Pictrust2/picrust2_out_pipeline/EC_metagenome_out/weighted_nsti.tsv.gz")
head(NSTI)
SD<-sample_data(PHYLOSEQ_both_noATB)

#stejne poradi vzorku jako u phyloseq:
# data.frame(sample_names(PHYLOSEQ.final),NSTI)

NSTI$group<-sample_data(PHYLOSEQ_both_noATB)$group

tapply(NSTI$weighted_NSTI,NSTI$group,mean)

ggplot(NSTI,aes(x=group,y=weighted_NSTI))+geom_boxplot()+geom_jitter()

m<-aov(weighted_NSTI~group,data=NSTI)  
summary(m)
plot(m)
# anova p = 0.556, F = 0.591
nsti_values <- read.table("D:/SEQ/BED/SEQ BED MICE/Pictrust2/picrust2_out_pipeline/EC_metagenome_out/weighted_nsti.tsv.gz", header = TRUE, row.names = 1)
summary(nsti_values)

###################################
#PERMANOVA ETC#####################
##################################
sample_data(PHYLOSEQ.PATH)$mouse_ID
sample_data(PHYLOSEQ.PATH)$sampling
sample_data(PHYLOSEQ.PATH)$group

# PATHWAYS
PHYLOSEQ.PATH.trans<-transform_sample_counts(PHYLOSEQ.PATH,function(x) x/sum(x))
BCcl<-vegdist(t(otu_table(PHYLOSEQ.PATH.trans)))
DF<-data.frame(sample_data(PHYLOSEQ.PATH.trans))
DF$sampling<-as.factor(DF$sampling)

adonis2(BCcl~sampling,data=DF,strata = DF$EXP)
# adonis results = p = 0.205, F = 1.275

BC.adonis<-pairwise.adonis2(BCcl~sampling,data=DF)
BC.adonis<-PAIRWISE.TAB(BC.adonis)
BC.adonis2<-BC.adonis[,c(1,5,6,4)]
names(BC.adonis2)<-c("Contrast","F","p","R2")  
BC.adonis2

###############################
#DESEQ PTWS####################
###############################
######################################
#1 - Porovnani 1st vs2nd sampling#####
######################################
library(DESeq2)
sample_data(PHYLOSEQ.PATH)$sampling<-as.factor(sample_data(PHYLOSEQ.PATH)$sampling)
DSQ <- phyloseq_to_deseq2(PHYLOSEQ.PATH, ~ mouse_ID + sampling)
DSQ <- estimateSizeFactors(DSQ, type = "poscounts")
DSQ <- DESeq(DSQ, test = "Wald", fitType = "local")
res <- results(DSQ, contrast = c("sampling", "2", "1"))  # 2 vs 1

alpha <- 0.05
# Convert DESeq2 results to a data frame
res_df <- as.data.frame(res)
# Keep only significant ones
res_sig <- res_df[which(res_df$padj < alpha), ]
# Optional: focus on pathways with meaningful fold change
res_sig <- res_sig[abs(res_sig$log2FoldChange) > 1, ]
# Pathway names
sig_paths <- rownames(res_sig)
sig_paths

#############################
#VYSLEDNE OBRAZKY############
#############################
library(dplyr)
library(ggplot2)

# Assuming you already have filtered significant pathways
res_sig$pathway <- rownames(res_sig)

# Add direction column
res_sig <- res_sig %>%
  mutate(
    direction = ifelse(log2FoldChange > 0, "Increase (1 → 2)", "Decrease (1 → 2)")
  )

# Optional: reorder pathways by effect size for plotting
res_sig <- res_sig %>%
  arrange(log2FoldChange) %>%
  mutate(pathway = factor(pathway, levels = pathway))

effect_plot <- ggplot(res_sig, aes(x = log2FoldChange, y = pathway, fill = direction)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_fill_manual(
    values = c("Decrease (1 → 2)" = "#d73027",
               "Increase (1 → 2)" = "#1a9850")
  ) +
  labs(
    title = "Differentially abundant pathways between sampling 1 and 2",
    x = "log2 fold change (sampling 2 vs 1)",
    y = "Pathway"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 12)
  )

effect_plot

ggsave("D:/SEQ/BED/SEQ BED MICE/Picrtust_stress_foldchange1.png", plot = effect_plot, dpi = 300, width = 35, height = 45, units = "cm")
