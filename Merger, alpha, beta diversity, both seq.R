library(Rcpp)
library(dada2)
library(ggplot2)
library(ShortRead)
library(Biostrings)
library(vegan)
library(ape)
library(dplyr)
library(phyloseq)
library(car)
library(multcomp)
library(gridExtra)

load("D:/SEQ/BED/SEQ BED 2024/Výslekdy/PHYLOSEQ.final.R")
PHYLOSEQ.final
load("D:/SEQ/BED/SEQ BED 2025/Výsledky/PHYLOSEQ_final_2025.R")
PHYLOSEQ_final_2025
PHYLOSEQ_both <- merge_phyloseq(PHYLOSEQ.final, PHYLOSEQ_final_2025)
# save(PHYLOSEQ_both,file="D:/SEQ/BED/SEQ BED MICE/PHYLOSEQ_both.R.R")

load("D:/SEQ/BED/SEQ BED MICE/PHYLOSEQ_both.R")
PHYLOSEQ_both
sort(sample_sums(PHYLOSEQ_both))
# min 3204, max 86224
# average sequencing depth
otu_table <- otu_table(PHYLOSEQ_both)
sample_sums <- rowSums(otu_table(otu_table))
mean(sample_sums)
# 32576.4

# number of all reads
total_reads <- sum(sample_sums(PHYLOSEQ_both))
total_reads
# 10359295

# number of ASVs: 318 samples, 17136 taxa
PHYLOSEQ_both

#####################################################################################################
# Kontrolní otázky###################################################################################

# 1) liší se mikrobiom na začátku experimentů?
View(sample_data(PHYLOSEQ_both))
sampling1<-subset_samples(PHYLOSEQ_both, sampling == "1")
sampling1 <- subset_samples(sampling1, EXP %in% c("1", "2", "4", "5"))
View(sample_data(sampling1))

PHYLOSEQ.final.rare<-rarefy_even_depth(sampling1)
PHYLOSEQ.final.prop<-transform_sample_counts(sampling1,function(x) x/sum(x))
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(sampling1))

RICH$EXP<-as.factor(RICH$EXP)

plot<-ggplot(RICH,aes(x=EXP,y=Shannon))+geom_boxplot(outlier.shape = NA)+geom_jitter()
# ggsave(plot, file="D:/SEQ/BED/SEQ BED MICE/začátek_experiemntu.jpg")
kruskal.test(Shannon~EXP,data=RICH)
pairwise.wilcox.test(RICH$Shannon, RICH$EXP,
                     p.adjust.method = "BH")

BC<-vegdist(otu_table(PHYLOSEQ.final.prop))
ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = BC)
plot_data <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "EXP")
ordination_df <- plot_data$data
plot_BC <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = EXP)) +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = EXP, fill = EXP), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1) +
  ggtitle("Bray-Curtis") +
  theme_minimal()
plot_BC
# ggsave(plot_BC, file="D:/SEQ/BED/SEQ BED MICE/Beta_začátek_experiemntu.jpg")
SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
adonis2(BC~EXP,data=SD)

library(cluster)
library(pairwiseAdonis)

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

pp<-pairwise.adonis2(BC~EXP,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2

# 2) snižuje se diverzita po podání ATB?
View(sample_data(PHYLOSEQ_both))
PHYLOSEQ_both_ATB <- subset_samples(PHYLOSEQ_both, EXP %in% c("3", "6"))
table(sample_data(PHYLOSEQ_both_ATB)$EXP)


sample_data(PHYLOSEQ_both)$sampling <- ifelse(sample_data(PHYLOSEQ_both)$sampling == "1", "1 sampling",
                                                    ifelse(sample_data(PHYLOSEQ_both)$sampling == "2", "2 sampling",
                                                           ifelse(sample_data(PHYLOSEQ_both)$sampling == "3", "3 sampling",
                                                                  ifelse(sample_data(PHYLOSEQ_both)$sampling == "4", "4 sampling",
                                                                         sample_data(PHYLOSEQ_both)$sampling))))

PHYLOSEQ.final.rare<-rarefy_even_depth(PHYLOSEQ_both_ATB)
PHYLOSEQ.final.prop<-transform_sample_counts(PHYLOSEQ_both_ATB,function(x) x/sum(x))
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(PHYLOSEQ_both_ATB))

RICH$EXP<-as.factor(RICH$EXP)
RICH$sampling<-as.factor(RICH$sampling)

plot<-ggplot(RICH,aes(x=sampling,y=Shannon))+geom_boxplot(outlier.shape = NA)+geom_jitter()


custom_colors <- c(
  "1" = "#2171B5",
  "2" = "#238B45",
  "3" = "#E6550D",
  "4" = "#222"
)

plot1 <- ggplot(RICH, aes(x = sampling, y = Observed)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = sampling),
              width = 0.3, size = 2.7, shape = 16) +
  scale_color_manual(values = custom_colors) +
  scale_x_discrete(labels = c("1" = "1 sampling",
                              "2" = "2 sampling",
                              "3" = "3 sampling",
                              "4" = "4 sampling")) +
  theme(
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size = 14, face = "bold", angle = 45, hjust = 1),
    legend.position = "none",   # Completely removes legend
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.title.y = element_text(margin = margin(r = 20))
  ) +
  xlab(NULL)

plot1

# plot1 <- plot1 + annotate("text", x = 0.7, y =325, label = "A", col = "black", size = 14)
# plot1
# ggsave(plot1, file="D:/SEQ/BED/SEQ BED MICE/ATB_alfa_supplemet.jpg", width = 15, height = 15, units = "cm", dpi = 300)

kruskal.test(Observed~sampling,data=RICH)
pairwise.wilcox.test(RICH$Observed, RICH$sampling,
                     p.adjust.method = "BH")

BC<-vegdist(otu_table(PHYLOSEQ.final.prop))
ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = BC)
plot_data <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "sampling")
ordination_df <- plot_data$data
plot_BC <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = sampling)) +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1) +
  ggtitle("Bray-Curtis") +
  theme_minimal()
plot_BC
# ggsave(plot_BC, file="D:/SEQ/BED/SEQ BED MICE/ATB_beta.jpg", width = 20, height = 20, units = "cm")

sample_data(PHYLOSEQ.final.prop)$sampling
sample_data(PHYLOSEQ.final.prop)$sampling <- factor(
  sample_data(PHYLOSEQ.final.prop)$sampling,
  levels = c("1 sampling", "2 sampling", "3 sampling", "4 sampling")
)
ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = "bray")
plot_BC <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "sampling") +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.3, linetype = 1, size = 1.8) +
  ggtitle("Bray-Curtis") +
  scale_color_manual(values = c("1 sampling" = "#2171B5", "2 sampling" = "#238B45", "3 sampling" = "#E6550D","4 sampling" = "#222"), limits = c("1 sampling", "2 sampling", "3 sampling", "4 sampling")) +
  scale_fill_manual(values = c("1 sampling" = "#2171B5", "2 sampling" = "#238B45", "3 sampling" = "#E6550D", "4 sampling" = "#222"), limits = c("1 sampling", "2 sampling", "3 sampling", "4 sampling")) +
  labs(color = "group", fill = "group") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14, face = "bold"),  # <- This line sets Axis1/Axis2 title size
    legend.title = element_blank(),
    legend.text = element_text(size = 14, face = "bold"),
    plot.title = element_blank()
  ) +
  theme(plot.title = element_blank())
plot_BC
# ggsave("Beta_ATB_BC_supplement_2.png", plot = plot_BC, dpi = 300, width = 20, height = 20, units = "cm")

SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
adonis2(BC~sampling,data=SD)

library(cluster)
library(pairwiseAdonis)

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

pp<-pairwise.adonis2(BC~sampling,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2


# 1)	Ovlivňuje čokoláda složení mikrobiomu? 
# A pokud ano, jaké bakterie se po požívání čokolády v mikrobiomu vyskytují více?
PHYLOSEQ_both
PHYLOSEQ_both_noATB <- subset_samples(PHYLOSEQ_both, !EXP %in% c("3", "6"))
table(sample_data(PHYLOSEQ_both_noATB)$EXP)

sample_data(PHYLOSEQ_both_noATB)$type <- ifelse(
  sample_data(PHYLOSEQ_both_noATB)$EXP %in% c(1, 4),
  "food",
  ifelse(sample_data(PHYLOSEQ_both_noATB)$EXP %in% c(2, 5),
         "choc",
         NA)
)
table(sample_data(PHYLOSEQ_both_noATB)$type)
PHYLO_choc<-PHYLOSEQ_both_noATB
sample_data(PHYLO_choc)$sampling
PHYLO_choc<-subset_samples(PHYLO_choc, sampling == "3")
table(sample_data(PHYLO_choc)$type)
View(sample_data(PHYLO_choc))

sample_data(PHYLO_choc)$food_restriction <- as.factor(sample_data(PHYLO_choc)$food_restriction)
sample_data(PHYLO_choc)$restrain <- as.factor(sample_data(PHYLO_choc)$restrain)
sample_data(PHYLO_choc)$type <- as.factor(sample_data(PHYLO_choc)$type)
sample_data(PHYLO_choc)$EXP <- as.factor(sample_data(PHYLO_choc)$EXP)

PHYLOSEQ.final.prop<-transform_sample_counts(PHYLO_choc,function(x) x/sum(x))
sample_data(PHYLOSEQ.final.prop)$type

BC<-vegdist(otu_table(PHYLOSEQ.final.prop))

ord<-ordinate(PHYLOSEQ.final.prop,method = "PCoA", BC)
plot_ordination(PHYLOSEQ.final.prop,ord,color="type")
plot_ordination(PHYLOSEQ.final.prop,ord,color="type")+facet_wrap(.~type)

ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = BC)

# Use plot_ordination to get the ordination plot object with sample data
plot_data <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "type")

# Convert the plot_data to a data frame to extract coordinates and sample IDs
ordination_df <- plot_data$data

# Plot PCA with sample labels
plot_BC <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = type)) +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = type, fill = type), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1) +
  ggtitle("Bray-Curtis") +
  theme_minimal()
plot_BC

SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
# adonis2(formula = BC ~ EXP + type + food_restriction + restrain + type:restrain + type:food_restriction,
#         data=SD, by = "term")
# table(SD$type, SD$food_restriction)
# nezáleží na tom jestli koukám na restrain nebo food_restriction je to stejný
table(sample_data(PHYLOSEQ.final.prop)$type)
table(sample_data(PHYLOSEQ.final.prop)$EXP)
table(sample_data(PHYLOSEQ.final.prop)$restrain)
table(sample_data(PHYLOSEQ.final.prop)$food_restriction)
table(SD$type, SD$food_restriction)

adonis2(BC ~ type + food_restriction + type:food_restriction,
        data = SD, strata = SD$EXP, by = "term")
adonis2(BC ~ type + food_restriction,
        data = SD, strata = SD$EXP, by = "margin")

# You want to plot microbial composition: colored by diet type (food vs choc), after adjusting for:
# experiment batch effect (EXP), stressors (food_restriction or restrain)
# So conceptually, you’re visualizing the residual composition after removing variation due to EXP and stress.
# Your OTU table (otu_table(PHYLOSEQ.final.prop)) has ASVs as rows (or columns) and samples as the other dimension.
# We’ll fit a linear model per ASV to remove effects of unwanted covariates.
# Extract metadata
meta <- as.data.frame(sample_data(PHYLOSEQ.final.prop))

# Extract OTU (ASV abundance) matrix
meta <- as(sample_data(PHYLOSEQ.final.prop), "data.frame")
str(meta)
dat <- as.data.frame(otu_table(PHYLOSEQ.final.prop))
# Check if taxa (ASVs) are rows — flip if necessary
if (taxa_are_rows(PHYLOSEQ.final.prop)) {
  dat <- t(dat)
}

dat <- as.data.frame(apply(dat, 2, as.numeric))
rownames(dat) <- rownames(sample_data(PHYLOSEQ.final.prop))

all(rownames(dat) == rownames(meta))  # must be TRUE
head(rownames(dat))
head(colnames(dat))
str(dat[1:5, 1:5])

# Build design matrix
X <- model.matrix(~ EXP + food_restriction, data = meta)

# Residualize all ASVs
resid_mat <- apply(dat, 2, function(y) residuals(lm.fit(X, y)))

resid_mat <- as.data.frame(resid_mat)
rownames(resid_mat) <- rownames(meta)


View(sample_data(PHYLOSEQ_both_noATB))
meta <- sample_data(PHYLOSEQ_both_noATB)
meta$group <- with(meta, ifelse(type == "food" & restrain == 0, "FR_food",
                                ifelse(type == "food" & restrain == 1, "R_food",
                                       ifelse(type == "choc" & restrain == 0, "FR_choc",
                                              ifelse(type == "choc" & restrain == 1, "R_choc", NA)))))
meta$group <- factor(meta$group, levels = c("FR_food", "R_food", "FR_choc", "R_choc"))
sample_data(PHYLOSEQ_both_noATB) <- meta
sample_data(PHYLOSEQ_both_noATB)$group


PHYLO_3<-PHYLOSEQ_both_noATB
sample_data(PHYLO_3)$sampling
PHYLO_3<-subset_samples(PHYLO_3, sampling == "3")
table(sample_data(PHYLO_3)$group)
table(sample_data(PHYLO_3)$sampling)


PHYLOSEQ.final.prop<-transform_sample_counts(PHYLO_3,function(x) x/sum(x))
sample_data(PHYLOSEQ.final.prop)$group

BC<-vegdist(otu_table(PHYLOSEQ.final.prop))

ord<-ordinate(PHYLOSEQ.final.prop,method = "PCoA", BC)
plot_ordination(PHYLOSEQ.final.prop,ord,color="group")
plot_ordination(PHYLOSEQ.final.prop,ord,color="group")+facet_wrap(.~group)

ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = BC)

# Use plot_ordination to get the ordination plot object with sample data
plot_data <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "group")

# Convert the plot_data to a data frame to extract coordinates and sample IDs
ordination_df <- plot_data$data

# Plot PCA with sample labels
plot_BC <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = group)) +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = group, fill = group), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1) +
  ggtitle("Bray-Curtis") +
  theme_minimal()
plot_BC
# ggsave("Beta_by_group_with_batcheffect.png", plot = plot_BC, dpi = 300, width = 20, height = 20, units = "cm")

SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
# adonis2(formula = BC ~ EXP + type + food_restriction + restrain + type:restrain + type:food_restriction,
#         data=SD, by = "term")
# table(SD$type, SD$food_restriction)
# nezáleží na tom jestli koukám na restrain nebo food_restriction je to stejný
table(sample_data(PHYLOSEQ.final.prop)$type)
table(sample_data(PHYLOSEQ.final.prop)$EXP)
table(sample_data(PHYLOSEQ.final.prop)$restrain)
table(sample_data(PHYLOSEQ.final.prop)$food_restriction)
table(SD$type, SD$food_restriction)

adonis2(BC ~ group,
        data = SD, strata = SD$EXP, by = "term")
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

pp<-pairwise.adonis2(BC~group,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2

# Remove batch effect from graphs
# Bray-Curtis distance
BC_dist <- vegdist(otu_table(PHYLO_3), method = "bray")

# Remove batch effect using constrained PCoA (CAP)
cap <- capscale(BC_dist ~ 1 + Condition(EXP), data = as(sample_data(PHYLO_3), "data.frame"))

# Extract the adjusted coordinates
ordination_df_adj <- as.data.frame(scores(cap, display = "sites"))
ordination_df_adj$group <- sample_data(PHYLO_3)$group

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("limma")

library(limma)
library(phyloseq)
library(vegan)
library(ggplot2)

# Bray-Curtis distance
bc_dist <- phyloseq::distance(PHYLO_3, method = "bray")
# Extract sample data
meta <- data.frame(sample_data(PHYLO_3))

# Constrained PCoA removing batch effect
cap <- capscale(bc_dist ~ group + Condition(EXP), data = meta)

# Extract PCoA coordinates
pcoa_df <- as.data.frame(scores(cap, display = "sites"))
pcoa_df$group <- meta$group

cap <- capscale(bc_dist ~ group + Condition(EXP), data = meta)
# All eigenvalues (constrained + unconstrained)
eig_total <- c(cap$CCA$eig, cap$CA$eig)

# Percent variance for the first two axes relative to total
var_perc <- round(eig_total[1:2] / sum(eig_total) * 100, 1)
x_label <- paste0("PCoA1 (", var_perc[1], "%)")
y_label <- paste0("PCoA2 (", var_perc[2], "%)")

custom_colors <- c(
  "FR_food" = "#276221",
  "R_food" = "#72bf6a",
  "FR_choc" = "#B11226",
  "R_choc" = "#f94449"
)
# Define shapes: 16 = circle, 17 = triangle
custom_shapes <- c(
  "FR_food" = 16,  # circle
  "R_food"  = 17,  # triangle
  "FR_choc" = 16,  # circle
  "R_choc"  = 17   # triangle
)

plot <- ggplot(pcoa_df, aes(x = CAP1, y = CAP2, color = group, fill = group, shape = group)) +
  geom_point(size = 3) +  
  stat_ellipse(geom = "polygon", alpha = 0.3, color = NA, size = 1.8) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  scale_shape_manual(values = custom_shapes) +
  theme_minimal() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  ) +
  guides(fill = "none") +  # removes duplicate fill legend
  labs(x = x_label,
       y = y_label)

plot

# ggsave("Beta_wo_batcheffect_clanek.png", plot = plot, dpi = 300, width = 20, height = 20, units = "cm")

adonis2(bc_dist ~ group, data = meta)
adonis2(bc_dist ~ EXP+group, data = meta, by = "margin")

# Alfa diversity wo batch_effect
PHYLOSEQ.final.rare<-rarefy_even_depth(PHYLO_3)
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(PHYLO_3))

RICH$EXP<-as.factor(RICH$EXP)
RICH$group<-as.factor(RICH$group)

# Remove batch effect (EXP) from Observed richness
model <- lm(Observed ~ EXP, data = RICH)

# Extract residuals (batch-corrected richness)
RICH$Observed_corrected <- resid(model)


# wo correcting for batch effect
# ggplot(RICH, aes(x = group, y = Observed)) +
#   geom_boxplot(outlier.shape = NA) +
#   geom_jitter(width = 0.1, alpha = 0.7) +
#   theme_minimal() +
#   ylab("Observed richness (batch-corrected)")


ggplot(RICH, aes(x = group, y = Shannon)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.7) +
  theme_minimal() +
  ylab("Shannon richness (batch-corrected)")


kruskal.test(Shannon~group,data=RICH)
pairwise.wilcox.test(RICH$Shannon, RICH$group,
                     p.adjust.method = "BH")


custom_colors <- c(
  "FR_food" = "#276221",
  "R_food" = "#72bf6a",
  "FR_choc" = "#B11226",
  "R_choc" = "#f94449"
)

# Define shapes: 16 = circle, 17 = triangle
custom_shapes <- c(
  "FR_food" = 16,  # circle
  "R_food"  = 17,  # triangle
  "FR_choc" = 16,  # circle
  "R_choc"  = 17   # triangle
)

plot1 <- ggplot(RICH, aes(x = group, y = Shannon)) +
  geom_boxplot(aes(fill = group), alpha = 0.5, outlier.shape = NA, size = 1.) +
  geom_jitter(aes(color = group, shape = group),
              width = 0.3, size = 2.8) +
  scale_fill_manual(values = custom_colors) +   # boxplot fill
  scale_color_manual(values = custom_colors) +  # jitter points
  scale_shape_manual(values = custom_shapes) +  # custom shapes
  theme(
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size = 14, face = "bold", angle = 45, hjust = 1),
    legend.position = "none",   # remove legend
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.title.y = element_text(margin = margin(r = 20))
  ) +
  xlab(NULL)

plot1

# plot1 <- plot1 + annotate("text", x = 0.7, y =420, label = "A", col = "black", size = 14)
# plot1
# ggsave(plot1, file="D:/SEQ/BED/SEQ BED MICE/Alfa_diversity_groups_clanek_Shannon.jpg", width = 15, height = 15, units = "cm", dpi = 300)

View(sample_data(PHYLOSEQ_both))
PHYLOSEQ_choc <- subset_samples(PHYLOSEQ_both, EXP %in% c("2", "5"))
table(sample_data(PHYLOSEQ_choc)$EXP)
table(sample_data(PHYLOSEQ_choc)$food_restriction)

sample_data(PHYLOSEQ_both)$sampling <- ifelse(sample_data(PHYLOSEQ_both)$sampling == "1", "1 sampling",
                                              ifelse(sample_data(PHYLOSEQ_both)$sampling == "2", "2 sampling",
                                                     ifelse(sample_data(PHYLOSEQ_both)$sampling == "3", "3 sampling",
                                                            ifelse(sample_data(PHYLOSEQ_both)$sampling == "4", "4 sampling",
                                                                   sample_data(PHYLOSEQ_both)$sampling))))

PHYLOSEQ.final.rare<-rarefy_even_depth(PHYLOSEQ_choc)
PHYLOSEQ.final.prop<-transform_sample_counts(PHYLOSEQ_choc,function(x) x/sum(x))
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(PHYLOSEQ_choc))

RICH$EXP<-as.factor(RICH$EXP)
RICH$sampling<-as.factor(RICH$sampling)

plot<-ggplot(RICH,aes(x=sampling,y=Shannon))+geom_boxplot(outlier.shape = NA)+geom_jitter()


custom_colors <- c(
  "1" = "#2171B5",
  "2" = "#238B45",
  "3" = "#E6550D",
  "4" = "#222"
)

plot1 <- ggplot(RICH, aes(x = sampling, y = Observed)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = sampling),
              width = 0.3, size = 2.7, shape = 16) +
  scale_color_manual(values = custom_colors) +
  scale_x_discrete(labels = c("1" = "1 sampling",
                              "2" = "2 sampling",
                              "3" = "3 sampling",
                              "4" = "4 sampling")) +
  theme(
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size = 14, face = "bold", angle = 45, hjust = 1),
    legend.position = "none",   # Completely removes legend
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.title.y = element_text(margin = margin(r = 20))
  ) +
  xlab(NULL)

plot1

# plot1 <- plot1 + annotate("text", x = 0.7, y =325, label = "A", col = "black", size = 14)
# plot1
# ggsave(plot1, file="D:/SEQ/BED/SEQ BED MICE/alfa_choc.jpg", width = 15, height = 15, units = "cm", dpi = 300)

kruskal.test(Observed~sampling,data=RICH)
pairwise.wilcox.test(RICH$Observed, RICH$sampling,
                     p.adjust.method = "BH")

#####################################################################
##ALPHA DIVERSITY IN TIME############################################
##Sampling alpha diversity by group##################################
sample_data(PHYLOSEQ_both_noATB)$sampling
sample_data(PHYLOSEQ_both_noATB)$EXP
sample_data(PHYLOSEQ_both_noATB)$type
sample_data(PHYLOSEQ_both_noATB)$group
PHYLOSEQ.final.rare<-rarefy_even_depth(PHYLOSEQ_both_noATB)
PHYLOSEQ.final.prop<-transform_sample_counts(PHYLOSEQ_both_noATB,function(x) x/sum(x))
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(PHYLOSEQ_both_noATB))

RICH$EXP<-as.factor(RICH$EXP)
RICH$sampling<-as.factor(RICH$sampling)
RICH$group<-as.factor(RICH$group)




alpha_food <- RICH %>%
  filter(group %in% c("FR_food", "R_food"))

alpha_choc <- RICH %>%
  filter(group %in% c("FR_choc", "R_choc"))

plot<-ggplot(alpha_choc, aes(x = sampling, y = Observed)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "blue",
    aes(group = 1)
  ) +
  scale_x_discrete() +
  labs(
    title = "Alpha Diversity in time - CHOCOLATE groups",
    x = "Sampling",
    y = "Observed ASVs"
  ) +
  theme(plot.title = element_text(size = 14, face ="bold"),
         axis.text = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(size = 14, face = "bold",margin = margin(r = 20)),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA),
        axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 15)),
        axis.title.x = element_text(size = 14, face = "bold"))

ggsave(plot, file="D:/SEQ/BED/SEQ BED MICE/Alfa_in_time_CHOC_Observed_clanek.jpg", width = 15, height = 15, units = "cm", dpi = 300)

kruskal.test(Shannon~sampling,data=alpha_food)
pairwise.wilcox.test(alpha_food$Shannon, alpha_food$sampling,
                     p.adjust.method = "BH")
############################################
##BETA DIVERZITA V ČASE#####################
############################################
sample_data(PHYLOSEQ_both_noATB)$group
table(sample_data(PHYLOSEQ_both_noATB)$EXP)

#mouse ID
sample_data(PHYLOSEQ_both_noATB)$ID<-(as.factor(sample_data(PHYLOSEQ_both_noATB)$ID))
metadata<-data.frame(sample_data(PHYLOSEQ_both_noATB))
class(metadata)<-"data.frame"
metadata$ID

# View(sample_data(PHYLOSEQ_noATB))
metadata$mouse_ID <- sub(
  "^(Exp[15]+)[-_]([0-9]+).*[0-9](FR|R)$",
  "\\1_\\2_\\3",
  metadata$ID
)
metadata$mouse_ID <- factor(metadata$mouse_ID)
View(metadata)

sample_data(PHYLOSEQ_both_noATB)$mouse_ID
sample_data(PHYLOSEQ_both_noATB) <- sample_data(metadata)
sample_data(PHYLOSEQ_both_noATB)$mouse_ID

PHYLOSEQ_choc <- subset_samples(PHYLOSEQ_both_noATB, group %in% c("FR_choc", "R_choc"))
PHYLOSEQ_food <- subset_samples(PHYLOSEQ_both_noATB, group %in% c("FR_food", "R_food"))
sample_data(PHYLOSEQ_choc)$group
sample_data(PHYLOSEQ_food)$group
sample_data(PHYLOSEQ_choc)$mouse_ID
sample_data(PHYLOSEQ_food)$mouse_ID

custom_colors <- c(
  "1" = "#CD661D",
  "2" = "#EEA90F",
  "3" = "#8B8878"
)
PHYLOSEQ.final.prop.choc<-transform_sample_counts(PHYLOSEQ_choc,function(x) x/sum(x))
sample_data(PHYLOSEQ.final.prop.choc)$group<-as.factor(sample_data(PHYLOSEQ.final.prop.choc)$group)
sample_data(PHYLOSEQ.final.prop.choc)$sampling<-as.factor(sample_data(PHYLOSEQ.final.prop.choc)$sampling)
BC<-vegdist(otu_table(PHYLOSEQ.final.prop.choc))
ord_BC <- ordinate(PHYLOSEQ.final.prop.choc, method = "PCoA", distance = BC)
plot_data <- plot_ordination(PHYLOSEQ.final.prop.choc, ord_BC, color = "sampling")
ordination_df <- plot_data$data
plot_choc <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = sampling)) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors)  +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.425, linetype = 1, size = 1.1) +
  ggtitle("Beta diversity in time - CHOCOLATE groups") +
  theme (plot.title = element_text(size = 14, face ="bold"),
                axis.text = element_text(size = 12, face = "bold"),
                axis.text.x = element_text(size = 12, face = "bold",margin = margin(r = 20)),
                panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                panel.background = element_rect(fill = "white", colour = NA),
                plot.background = element_rect(fill = "white", colour = NA),
                axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 15)),
                axis.title.x = element_text(size = 12, face = "bold"),
         legend.title = element_text(size = 14),
         legend.text = element_text(size = 12, face = "bold"))
plot_choc

# ggsave(plot_choc, file="D:/SEQ/BED/SEQ BED MICE/beta_in_time_choc.jpg", width = 20, height = 20, units = "cm")

SD<-data.frame(sample_data(PHYLOSEQ.final.prop.choc))
BC<-vegdist(otu_table(PHYLOSEQ.final.prop.choc))
table(sample_data(PHYLOSEQ.final.prop.choc)$type)
table(sample_data(PHYLOSEQ.final.prop.choc)$EXP)
table(sample_data(PHYLOSEQ.final.prop.choc)$restrain)
table(sample_data(PHYLOSEQ.final.prop.choc)$food_restriction)
table(SD$type, SD$food_restriction)

adonis2(BC ~ sampling,
        data = SD, by = "term")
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

pp<-pairwise.adonis2(BC~sampling,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2

PHYLOSEQ_food <- subset_samples(PHYLOSEQ_both_noATB, group %in% c("FR_food", "R_food"))

custom_colors <- c(
  "1" = "#CD661D",
  "2" = "#EEA90F",
  "3" = "#8B8878"
)
PHYLOSEQ.final.prop.food<-transform_sample_counts(PHYLOSEQ_food,function(x) x/sum(x))
sample_data(PHYLOSEQ.final.prop.food)$group<-as.factor(sample_data(PHYLOSEQ.final.prop.food)$group)
sample_data(PHYLOSEQ.final.prop.food)$sampling<-as.factor(sample_data(PHYLOSEQ.final.prop.food)$sampling)
BC<-vegdist(otu_table(PHYLOSEQ.final.prop.food))
ord_BC <- ordinate(PHYLOSEQ.final.prop.food, method = "PCoA", distance = BC)
plot_data <- plot_ordination(PHYLOSEQ.final.prop.food, ord_BC, color = "sampling")
ordination_df <- plot_data$data
plot_food <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = sampling)) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors)  +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.425, linetype = 1, size = 1.1) +
  ggtitle("Beta diversity in time - FOOD groups") +
  theme (plot.title = element_text(size = 14, face ="bold"),
         axis.text = element_text(size = 12, face = "bold"),
         axis.text.x = element_text(size = 12, face = "bold",margin = margin(r = 20)),
         panel.grid.major = element_blank(),
         panel.grid.minor = element_blank(),
         panel.background = element_rect(fill = "white", colour = NA),
         plot.background = element_rect(fill = "white", colour = NA),
         axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 15)),
         axis.title.x = element_text(size = 12, face = "bold"),
         legend.title = element_text(size = 14),
         legend.text = element_text(size = 12, face = "bold"))
plot_food

# ggsave(plot_food, file="D:/SEQ/BED/SEQ BED MICE/beta_in_time_food.jpg", width = 20, height = 20, units = "cm")

View(sample_data(PHYLOSEQ.final.prop.food))

SD<-data.frame(sample_data(PHYLOSEQ.final.prop.food))
BC_food<-vegdist(otu_table(PHYLOSEQ.final.prop.food),method = "bray")
table(sample_data(PHYLOSEQ.final.prop.food)$type)
table(sample_data(PHYLOSEQ.final.prop.food)$EXP)
table(sample_data(PHYLOSEQ.final.prop.food)$restrain)
table(sample_data(PHYLOSEQ.final.prop.food)$food_restriction)
table(SD$type, SD$food_restriction)

adonis2(
  BC_food ~ sampling,
  data   = SD,
  strata = SD$mouse_ID,   # 👈 this is the fix
  by     = "term"
)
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

pp<-pairwise.adonis2(BC_food~sampling,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2


# ALL GROUPS - CLANEK
PHYLOSEQ_both_noATB
PHYLOSEQ.final.prop.all<-transform_sample_counts(PHYLOSEQ_both_noATB,function(x) x/sum(x))
sample_data(PHYLOSEQ.final.prop.all)$group<-as.factor(sample_data(PHYLOSEQ.final.prop.all)$group)
sample_data(PHYLOSEQ.final.prop.all)$sampling<-as.factor(sample_data(PHYLOSEQ.final.prop.all)$sampling)
BC<-vegdist(otu_table(PHYLOSEQ.final.prop.all))
ord_BC <- ordinate(PHYLOSEQ.final.prop.all, method = "PCoA", distance = BC)
plot_data <- plot_ordination(PHYLOSEQ.final.prop.all, ord_BC, color = "sampling")
ordination_df <- plot_data$data
plot_all <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = sampling)) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors)  +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.425, linetype = 1, size = 1.1) +
  ggtitle("Beta diversity in time - all groups") +
  theme (plot.title = element_text(size = 14, face ="bold"),
         axis.text = element_text(size = 12, face = "bold"),
         axis.text.x = element_text(size = 12, face = "bold",margin = margin(r = 20)),
         panel.grid.major = element_blank(),
         panel.grid.minor = element_blank(),
         panel.background = element_rect(fill = "white", colour = NA),
         plot.background = element_rect(fill = "white", colour = NA),
         axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 15)),
         axis.title.x = element_text(size = 12, face = "bold"),
         legend.title = element_text(size = 14),
         legend.text = element_text(size = 12, face = "bold"))
plot_all

ggsave(plot_all, file="D:/SEQ/BED/SEQ BED MICE/beta_in_time_all_groups_clanek.jpg", width = 20, height = 20, units = "cm")

table(sample_data(PHYLOSEQ_both_noATB)$sampling)


SD<-data.frame(sample_data(PHYLOSEQ.final.prop.all))
BC_all<-vegdist(otu_table(PHYLOSEQ.final.prop.all),method = "bray")
table(sample_data(PHYLOSEQ.final.prop.all)$type)
table(sample_data(PHYLOSEQ.final.prop.all)$EXP)

table(SD$sampling, SD$group)

adonis2(
  BC_all ~ sampling,
  data   = SD,
  strata = SD$EXP,   # 👈 this is the fix
  by     = "term"
)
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

pp<-pairwise.adonis2(BC_all~sampling,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2






custom_colors <- c(
  "FR_food" = "#276221",
  "R_food" = "#72bf6a",
  "FR_choc" = "#B11226",
  "R_choc" = "#f94449"
)


plot <- ggplot(pcoa_df, aes(x = CAP1, y = CAP2, color = sampling, fill = sampling, shape = sampling)) +
  geom_point(size = 3) +  
  stat_ellipse(geom = "polygon", alpha = 0.3, color = NA, size = 1.8) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  theme_minimal() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  ) +
  guides(fill = "none") +  # removes duplicate fill legend
  labs(x = x_label,
       y = y_label)

plot


sample_data(PHYLOSEQ.final.prop)$sampling
sample_data(PHYLOSEQ.final.prop)$sampling <- factor(
  sample_data(PHYLOSEQ.final.prop)$sampling,
  levels = c("1 sampling", "2 sampling", "3 sampling", "4 sampling")
)
ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = "bray")
plot_BC <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "sampling") +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.3, linetype = 1, size = 1.8) +
  ggtitle("Bray-Curtis") +
  scale_color_manual(values = c("1 sampling" = "#2171B5", "2 sampling" = "#238B45", "3 sampling" = "#E6550D","4 sampling" = "#222"), limits = c("1 sampling", "2 sampling", "3 sampling", "4 sampling")) +
  scale_fill_manual(values = c("1 sampling" = "#2171B5", "2 sampling" = "#238B45", "3 sampling" = "#E6550D", "4 sampling" = "#222"), limits = c("1 sampling", "2 sampling", "3 sampling", "4 sampling")) +
  labs(color = "group", fill = "group") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14, face = "bold"),  # <- This line sets Axis1/Axis2 title size
    legend.title = element_blank(),
    legend.text = element_text(size = 14, face = "bold"),
    plot.title = element_blank()
  ) +
  theme(plot.title = element_blank())
plot_BC
# ggsave("Beta_ATB_BC_supplement_2.png", plot = plot_BC, dpi = 300, width = 20, height = 20, units = "cm")

SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
adonis2(BC~sampling,data=SD)

library(cluster)
library(pairwiseAdonis)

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

pp<-pairwise.adonis2(BC~sampling,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2

