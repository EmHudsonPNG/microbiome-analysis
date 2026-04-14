#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
library(phyloseq)
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_phy.cl.rarefied.rds"))


#Remove inner sponge + edit metadata 
sponge_phy_filtered <- subset_samples(sponge_phy.cl.rar, SampleType != "Sponge inner")

library(phyloseq)
library(tidyverse)

# Step 1: Agglomerate to Phylum level
phy_phylum <- tax_glom(sponge_phy_filtered, taxrank = "Phylum")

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
        legend.text = element_text(face = "italic"),
        strip.background = ,
        strip.text = element_text(size = 14),
       ) +
  scale_fill_manual(values = phylum_colors)

rm(Final_path, sponge_phy.cl.rar, sponge_phy_filtered, 
  phy_phylum, phy_phylum_rel, phy_df, site_colors, phylum_colors)
