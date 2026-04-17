Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_phy.cl.rarefied.rds"))
OTU_indicator_phyla <- otu_table(sponge_phy.cl.rar)
META_indicator <- sample_data(sponge_phy.cl.rar)


library(vegan)
nmds_indicator <- metaMDS(OTU_indicator_phyla, distance = "bray", k = 2, trymax = 100)

mds.vectors_phylum <- as.data.frame(scores(nmds_indicator, display = "species")) %>% 
  rownames_to_column(var = "OTU")
#mds.vectors_phylum$Phylum <- rownames(mds.vectors_phylum)  # These should now be actual phylum names


library(ggplot2)
mds_scores <- as.data.frame(scores(nmds_indicator, display = "sites"))
mds_scores$SampleType <- META_indicator$SampleType  # keep site info

ISA_nmds <- ggplot(mds_scores, aes(x = NMDS1, y = NMDS2, colour = SampleType)) +
  ggforce::geom_mark_ellipse(data = mds_scores, 
                             aes(fill = SampleType, colour = SampleType),
                             expand = 0, 
                             alpha = 0.7, 
                             size = 0.3, 
                             colour = "black") +
  geom_point(aes(color = SampleType), size = 1.5) +
  scale_color_manual(values = c(
    "Vent" = "#E46E63",     
    "Non-vent" = "#7EB0B0",     
    "Vent Edge" = "#A9A0B3",     
    "Non-Vent-west" = "#CCB94D"
  )) +
  scale_fill_manual(values = c(
    "Vent" = "#FB8072",     
    "Non-vent" = "#8DD3C7",     
    "Vent Edge" = "#BEBADA",     
    "Non-Vent-west" = "#FFDB4D"
  )) +
  geom_hline(yintercept = 0, linetype = 'dotted') +
  geom_vline(xintercept = 0, linetype = 'dotted') +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank(),
        legend.position = "right",
        legend.title = element_text(face = "bold", size = 14)) +
  labs(x = "NMDS1", y = "NMDS2") +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  scale_x_continuous(expand = expansion(mult = c(0.25, 0.2)))

ISA_nmds

#permanova and pairwise 

library(vegan)

# Calculate Bray-Curtis distance
bray_dist_indicator <- vegdist(OTU_indicator_phyla, method = "bray")

# Extract grouping variable from your metadata (make sure it matches the samples)
grouping_factor <- META_indicator$SampleType
grouping_factor <- factor(grouping_factor)


# Run PERMANOVA
permanova_result <- adonis2(bray_dist_indicator ~ grouping_factor, permutations = 999)

# View results
print(permanova_result)


dispersion <- betadisper(bray_dist_indicator, META_indicator$SampleType)  
anova(dispersion)
plot(dispersion)
TukeyHSD(dispersion)

library(pairwiseAdonis)
# Ensure Site is a factor
META_indicator$SampleType <- as.factor(META_indicator$SampleType)


# Run pairwise PERMANOVA
pairwise_results <- pairwise.adonis(
  x = as.matrix(bray_dist_indicator),
  factors = META_indicator$SampleType,
  p.adjust.m = "fdr"  # or "fdr" for false discovery rate
)

print(pairwise_results)
