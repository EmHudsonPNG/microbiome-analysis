
#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
sponge_phy_filtered <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))
water_phy <- readRDS(file.path(Final_path, "narage_phyloseq_rare (1).rds"))
set.seed(1)
rare_depth <- 16000
water_phy = rarefy_even_depth(water_phy, sample.size = rare_depth, replace=FALSE)
ps_sponges_only <- subset_samples(sponge_phy_filtered, SampleType != "Sponge inner")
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

# Agglomerate to Phylum level
phy_phylum <- tax_glom(ps_sponges_only, taxrank = "Phylum")

# Transform to relative abundance
phy_phylum_rel <- transform_sample_counts(phy_phylum, function(x) x / sum(x))

# Melt to long format
phy_df <- psmelt(phy_phylum_rel)

# Extract Sponge ID (same as your previous workflow)
library(stringr)
# Extract Sponge ID (same as your previous workflow)
library(stringr)
phy_df <- phy_df %>%
  mutate(Sponge = str_extract(Sample, "^[^.]+"),
         SpongeNumber = str_extract(Sponge, "\\d+"))  # Extract the sponge number

# Site colours (same as your NMDS + sponge plot)
site_colors <- c(
  "Vent" = "#FB8072",     
  "Non-vent" = "#8DD3C7",     
  "Vent Edge" = "#BEBADA",     
  "Non-Vent-west" = "#FFDB4D"
)

phy_df$Site <- factor(phy_df$Site, levels = names(site_colors))

# Load phylum colours
phylum_colors <- readRDS("/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R/phylum_colors.rds")

# Plot
library(ggh4x)
phylum_bar_plot <- ggplot(phy_df, aes(x = SpongeNumber, y = Abundance, fill = Phylum)) +  # Use SpongeNumber here
  geom_bar(stat = "identity", position = "stack") +
  ggh4x::facet_wrap2(~ Site, scales = "free_x", nrow = 1, 
                     strip = ggh4x::strip_themed(
                       background_x = ggh4x::elem_list_rect(fill = site_colors)
                     )) +
  labs(
    x = "Sponge Number",  # Update label to reflect changes
    y = "Relative Abundance"
  ) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5),
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14),
        legend.text = element_text(face = "italic"),
        strip.text = element_text(size = 14)
  ) +
  scale_fill_manual(values = phylum_colors)

phylum_bar_plot

library(microbiome)
library(tidyverse)

taxa_names <- taxa_names(ps_sponges_only)

# Subset your phyloseq object to only the core microbiome
microbiome <- prune_taxa(taxa_names, ps_sponges_only)

#microbiome <- tax_glom(microbiome, taxrank = "Phylum")

taxa <- tax_table(microbiome) %>% 
  as.data.frame()
mds.info <- sample_data(microbiome) %>% data.frame() 

library(vegan)
nmds.core <- ordinate(
  physeq = microbiome, 
  method = "NMDS", 
  distance = "bray")
head(nmds.core)

veganifyOTU <- function(microbiome){
  if(taxa_are_rows(microbiome)){microbiome <- t(microbiome)}
  return(as(otu_table(microbiome), "matrix"))
}
dist <- wisconsin(sqrt(veganifyOTU(microbiome)))
set.seed(123)
m <- metaMDS(dist, distance = "bray", k = 3)

# Extract NMDS coordinates from the metaMDS object
nmds_coordinates <- as.data.frame(m$points)

# Add metadata (e.g., Site) from the phyloseq object to the coordinates
# Assuming 'Site' is a variable in the metadata
nmds_coordinates$Site <- sample_data(microbiome)$Site  # Replace 'Site' with the correct column name

# Check the first few rows of the data
head(nmds_coordinates)

# Plot the NMDS result using ggplot2
library(ggplot2)
ggplot(nmds_coordinates, aes(x = MDS1, y = MDS2, color = Site)) +
  geom_point(size = 3) +  # Adjust the size of points
  theme_minimal() +
  labs(title = "NMDS Plot (Bray-Curtis)", x = "NMDS1", y = "NMDS2") +
  scale_color_manual(values = c("red", "blue", "green", "pink", "purple", "yellow"))  # Customize colors if needed

m$stress


library(ggplot2)
library(ggforce)



# Create plot
nmds <- ggplot(nmds_coordinates, aes(x = MDS1, y = MDS2)) +
  ggforce::geom_mark_ellipse(data = nmds_coordinates, 
                             aes(fill = Site, colour = Site),
                             expand = 0, 
                             alpha = 0.7, 
                             size = 0.3, 
                             colour = "black") +
  geom_point(aes(color = Site), size = 1.5) +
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
        legend.title = element_text(face = "bold", size = 14))+
  labs(x = "NMDS1", y = "NMDS2") +
  scale_y_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)))
nmds


#permanova and pairwise 
library(phyloseq)
OTU <- otu_table(microbiome)
TAXA <- tax_table(microbiome)
META <- sample_data(microbiome)


metadata <- sample_data(microbiome)

# Step 2: Extract the part before the underscore in the SubjectID
#metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)

colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(microbiome) <- metadata
META <- sample_data(microbiome)



library(vegan)

bray_dist <- phyloseq::distance(microbiome, method = "bray")



META <- META %>% as.tibble()
# Run PERMANOVA
set.seed(123)
permanova_result <- adonis2(bray_dist ~ Site, data = META, permutations = 999)
print(permanova_result)

dispersion <- betadisper(bray_dist, META$Site)  
anova(dispersion)
plot(dispersion)
TukeyHSD(dispersion)


library(pairwiseAdonis)
# Ensure Site is a factor
META$Site <- as.factor(META$Site)

# Run pairwise PERMANOVA
set.seed(123)
pairwise_results <- pairwise.adonis(
  x = as.matrix(bray_dist),
  factors = META$Site,
  p.adjust.m = "fdr"  # or "fdr" for false discovery rate
)

print(pairwise_results)
#indicators of core 
ps_sponges_only
OTU_tab <- otu_table(ps_sponges_only)
META <- sample_data(ps_sponges_only)
TAXA <- tax_table(ps_sponges_only) %>% 
  as.data.frame()

OTU.matrix <- as.matrix(OTU_tab)
site_grouping <- META$Site 

library(indicspecies)
indicator_result <- multipatt(OTU.matrix, site_grouping, control = how(nperm = 999))
summary(indicator_result)

sig.species <- indicator_result$sign %>%
  rownames_to_column("ASV") %>%
  filter(p.value <= 0.05)


library(ggplot2)
library(dplyr)

# Convert NMDS points to a data frame and add group info
META <- mds.info %>% 
  rownames_to_column(var = "SampleID")
scores_df <- as.data.frame(nmds.core$points)%>% 
  rownames_to_column(var = "SampleID")
scores_df <- scores_df %>% 
  left_join(META, by = "SampleID")
Site <- scores_df$Site  # Your grouping factor


mds.vectors<- as.data.frame(scores(nmds.core, display = "species"))
mds.vectors$ASV <- rownames(mds.vectors)
mds.vectors <- mds.vectors %>%
  left_join(TAXA %>% 
              as.data.frame() %>% 
              rownames_to_column("ASV"), 
            by = "ASV") %>%
  mutate(Association = ifelse(ASV %in% sig.species$ASV, "significant", "non-significant"))



sig.vectors <- mds.vectors %>%
  filter(ASV %in% sig.species$ASV)

sig.vectors %>%
  select(ASV, Phylum, Class, Order, Family, Genus, Species, NMDS1, NMDS2)

all_spider <- ggplot() +
  # Plot NMDS site scores (already in scores_df)
  geom_point(data = scores_df, aes(x = MDS1, y = MDS2), color = "white") +
  
  # Reference lines
  geom_hline(yintercept = 0, linetype = 'dotted') +
  geom_vline(xintercept = 0, linetype = 'dotted') +
  
  # Non-significant vectors
  geom_segment(
    data = mds.vectors %>% filter(Association == "non-significant"),
    aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
    color = "lightgrey", size = 0.3, alpha = 0.3
  ) +
  
  # Significant vectors
  geom_segment(
    data = mds.vectors %>% filter(Association == "significant"),
    aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
    color = "#E41A1C", size = 0.3, alpha = 0.9
  ) +
  
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5),
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = 0.4), 
        axis.line = element_blank())

all_spider

rm(Final_path, sponge_phy_filtered, water_phy, rare_depth, ps_sponges_only, merged_ps, ps_cl, ps_clean, otu, taxa, meta, ps_water, ps_sponge, otus_in_water, otus_in_sponges, otus_to_keep, phy_phylum, phy_phylum_rel, phy_df, site_colors, phylum_colors,  taxa_names, microbiome, nmds.core, m, nmds_coordinates, mds.info, permanova_result, scores_df, Site, mds.vectors, sig.vectors, OTU_tab, META, TAXA, OTU.matrix, site_grouping, indicator_result, sig.species
   
   
)
