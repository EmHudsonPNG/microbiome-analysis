#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
library(phyloseq)
library(tidyverse)
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))
water_phy <- readRDS(file.path(Final_path, "narage_phyloseq_rare (1).rds"))
set.seed(1)
rare_depth <- 16000
water_phy = rarefy_even_depth(water_phy, sample.size = rare_depth, replace=FALSE)
ps_sponges_only <- subset_samples(sponge_phy.cl.rar, SampleType != "Sponge inner")
merged_ps <- merge_phyloseq(ps_sponges_only, water_phy)
ps_cl <- subset_samples(merged_ps, SubjectID != "NN55W")
ps_clean <- subset_samples(ps_cl, SampleType != "S")
otu <- otu_table(ps_clean)
taxa <- tax_table(ps_clean)
meta <- sample_data(ps_clean)
meta$Site[is.na(meta$Site)] <- "Water"
sample_data(ps_clean) <- meta
meta <- sample_data(ps_clean)

# Subset water samples
ps_water <- subset_samples(ps_clean, Site == "Water")

# Subset sponge samples
ps_sponge <- subset_samples(ps_clean, Site %in% c("Vent", "Non-vent", "Non-Vent-west"))

# Identify OTUs present in water
otus_in_water <- taxa_sums(ps_water) > 0

# Identify OTUs present in sponges
otus_in_sponges <- taxa_sums(ps_sponge) > 0

# Keep only OTUs that are in sponges but NOT in water
otus_to_keep <- otus_in_sponges & !otus_in_water

# Prune the phyloseq object to keep only these OTUs
ps_sponges_only <- prune_taxa(otus_to_keep, ps_clean)

# Check the result
ps_sponges_only

ps_sponges_only <- prune_samples(sample_sums(ps_sponges_only) > 0, ps_sponges_only)












phy_phylum <- tax_glom(ps_sponges_only, taxrank = "Phylum")

# Step 2: Transform to relative abundance
phy_phylum_rel <- transform_sample_counts(phy_phylum, function(x) x / sum(x))

library(dplyr)
library(stringr)

# Step 3 (modified): Melt phyloseq object to long dataframe
phy_df <- psmelt(phy_phylum_rel)

# Create a new column 'Sponge' that extracts the part before the dot in Sample
phy_df <- phy_df %>%
  mutate(Sponge = str_extract(Sample, "^[^.]+"))  # extract substring before first dot

site_colors <- c(
  "Vent" = "#FB8072",
  "Vent Edge" = "#BEBADA",
  "Non-vent" = "#8DD3C7",    
  "Non-Vent-west" = "#FFFFB3"
)
phy_df$Site <- factor(phy_df$Site, levels = names(site_colors)) 
phy_df <- phy_df  

library(ggplot2)
library(RColorBrewer)
library(viridis)
library(scales)

phylum_colors <- readRDS("/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R/phylum_colors.rds")


library(ggplot2)
library(ggh4x)
# Step 5 (modified): Plot relative abundance grouped by Sponge instead of Sample
all_phylum_bar_plot <- ggplot(phy_df, aes(x = Sponge, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack") +
  ggh4x::facet_wrap2(~ Site, scales = "free_x", nrow = 1, 
                     strip = ggh4x::strip_themed(
                       background_x = ggh4x::elem_list_rect(fill = site_colors)
                     )) +
  theme_minimal() +
  labs(
    x = "Sponge Number",
    y = "Relative Abundance",
  ) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank(),
        legend.position = "right",
        legend.title = element_text( size = 14),
        legend.text = element_text(face = "plain"),
        strip.background = ,
        strip.text = element_text(size = 14),
  ) +
  scale_fill_manual(values = phylum_colors)




rm(Final_path, sponge_phy.cl.rar, water_phy, 
   rare_depth, ps_sponges_only, merged_ps, 
   ps_cl, ps_clean, otu, taxa, meta, ps_water, 
   ps_sponge, otus_in_water, phy_df, phy_phylum, phy_phylum_rel, otus_in_sponges, otus_to_keep)
