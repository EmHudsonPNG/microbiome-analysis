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
ps_sponge <- subset_samples(ps_clean, Site %in% c("Vent", "Vent edge", "Non-vent", "Non-Vent-west"))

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


library(microbiome)
core_physeq <- core(ps_sponges_only, detection = 0.001, prevalence = 0.8)


#Prune core from main

# Get ASV (taxa) names of the core microbiome
core_asvs <- taxa_names(core_physeq)

# Get ASVs in the full dataset
all_asvs <- taxa_names(ps_sponges_only)

# Identify non-core ASVs
non_core_asvs <- setdiff(all_asvs, core_asvs)

# Prune the main phyloseq to keep only non-core ASVs
non_core_physeq <- prune_taxa(non_core_asvs, ps_sponges_only)
#non_core_physeq <- tax_glom(non_core_physeq, taxrank = "Phylum")

non_core_asvs <- colnames(otu_table(non_core_physeq))
non_core_asv_map <- data.frame(
  OriginalID = non_core_asvs,
  ASV = paste0("ASV", seq_along(non_core_asvs)),
  stringsAsFactors = FALSE
)

non_core_TAXA <- as.data.frame(tax_table(non_core_physeq)) %>% 
  rownames_to_column(var = "OriginalID") %>%
  left_join(non_core_asv_map, by = "OriginalID") %>%
  select(-OriginalID) 

non_core_OTU <- as.data.frame(otu_table(non_core_physeq)) %>% 
  rownames_to_column(var = "SampleID")
non_core_OTU$SampleID <- gsub("\\.", "_", non_core_OTU$SampleID)

non_core_OTU_long <- non_core_OTU %>% 
  pivot_longer(
    cols = -SampleID,         # All columns except SampleID will be gathered
    names_to = "OriginalID",        # Name of new column for former column names
    values_to = "Abundance"   # Name of new column for values
  ) %>% 
  left_join(non_core_asv_map, by = "OriginalID") %>%
  select(-OriginalID)

non_core_META <- as.data.frame(sample_data(non_core_physeq)) 
colnames(non_core_META)[colnames(non_core_META) == "SubjectID"] <- "SampleID"

non_core_tax_otu <- non_core_TAXA %>% 
  left_join(non_core_OTU_long, by = "ASV")

non_core_all <- non_core_tax_otu %>% 
  left_join(non_core_META, by = "SampleID")


non_core_all

non_core_summary_phylum <- non_core_all %>%
  group_by(SampleID, Site, Phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

non_core_phylum_relabund <- non_core_summary_phylum %>%
  group_by(SampleID) %>%
  mutate(RelAbundance = Abundance / sum(Abundance)) %>%
  ungroup()

non_core_phylum_relabund <- non_core_phylum_relabund %>%
  mutate(SpongeID = sub("_.*", "", SampleID))

non_core_sponge_relabund <- non_core_phylum_relabund %>%
  group_by(SpongeID, Site, Phylum) %>%
  summarise(MeanRelAbund = mean(RelAbundance), .groups = "drop")

site_colors <- c(
  "Vent" = "#FB8072",        
  "Non-vent" = "#8DD3C7",      
  "Vent Edge" = "#BEBADA",    
  "Non-Vent-west" = "#FFFFB3"
)
non_core_sponge_relabund$Site <- factor(non_core_sponge_relabund$Site, levels = names(site_colors))

phylum_colors <- readRDS("/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R/phylum_colors.rds")


Non_core_Phylum_bar_plot <- ggplot(non_core_sponge_relabund, aes(x = SpongeID, y = MeanRelAbund, fill = Phylum)) +
  geom_bar(stat = "identity") +
  ggh4x::facet_wrap2(~ Site, scales = "free_x", nrow = 1, 
                     strip = ggh4x::strip_themed(
                       background_x = ggh4x::elem_list_rect(fill = site_colors)
                     )) +
  labs(x = "Sponge Number", y = "Mean Relative Abundance") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank(),
        legend.position = "right",
        legend.title = element_text(face = "bold", size = 14),
        legend.text = element_text(face = "italic"),
        strip.background = ,
        strip.text = element_text(face = "bold", size = 14),
  ) +
  scale_fill_manual(values = phylum_colors)
Non_core_Phylum_bar_plot




















#NMDS plot 
mds.info <- sample_data(non_core_physeq) %>% data.frame() 
taxa <- tax_table(non_core_physeq) %>% 
  as.data.frame()

library(vegan)
nmds.non.core <- ordinate(
  physeq = non_core_physeq, 
  method = "NMDS", 
  distance = "bray")
head(nmds.non.core)
veganifyOTU <- function(non_core_physeq){
  if(taxa_are_rows(non_core_physeq)){non_core_physeq <- t(non_core_physeq)}
  return(as(otu_table(non_core_physeq), "matrix"))
}
dist <- wisconsin(sqrt(veganifyOTU(non_core_physeq)))
m <- metaMDS(dist, distance = "bray", k = 3)

# Extract NMDS coordinates from the metaMDS object
non_core_nmds_coordinates <- as.data.frame(m$points)

# Add metadata (e.g., Site) from the phyloseq object to the coordinates
# Assuming 'Site' is a variable in the metadata
non_core_nmds_coordinates$Site <- sample_data(non_core_physeq)$Site  # Replace 'Site' with the correct column name

# Check the first few rows of the data
head(non_core_nmds_coordinates)

# Plot the NMDS result using ggplot2
library(ggplot2)
ggplot(non_core_nmds_coordinates, aes(x = MDS1, y = MDS2, color = Site)) +
  geom_point(size = 3) +  # Adjust the size of points
  theme_minimal() +
  labs(title = "NMDS Plot (Bray-Curtis)", x = "NMDS1", y = "NMDS2") +
  scale_color_manual(values = c("red", "blue", "green", "pink", "purple", "yellow"))  # Customize colors if needed

m$stress



library(ggplot2)
library(ggforce)


# Define custom colors

# Create plot
non_core_nmds <- ggplot(non_core_nmds_coordinates, aes(x = MDS1, y = MDS2)) +
  ggforce::geom_mark_ellipse(data = non_core_nmds_coordinates, 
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
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.05))) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2)))

non_core_nmds

#permanova and pairwise 
library(phyloseq)
OTU_core <- otu_table(non_core_physeq)
TAXA_core <- tax_table(non_core_physeq)
META_core <- sample_data(non_core_physeq)


metadata <- sample_data(non_core_physeq)

# Step 2: Extract the part before the underscore in the SubjectID
#metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)

colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(non_core_physeq) <- metadata
META_core <- sample_data(non_core_physeq)

library(vegan)

bray_dist <- phyloseq::distance(non_core_physeq, method = "bray")


META_core <- META_core %>% as.tibble()
# Run PERMANOVA
permanova_result <- adonis2(bray_dist ~ Site, data = META_core, permutations = 999)
print(permanova_result)

dispersion <- betadisper(bray_dist, META_core$Site)  
anova(dispersion)
plot(dispersion)
TukeyHSD(dispersion)

library(pairwiseAdonis)
# Ensure Site is a factor
META_core$Site <- as.factor(META_core$Site)

# Run pairwise PERMANOVA
pairwise_results <- pairwise.adonis(
  x = as.matrix(bray_dist),
  factors = META_core$Site,
  p.adjust.m = "fdr"  # or "fdr" for false discovery rate
)

print(pairwise_results)

#indicators of non core 
non_core_physeq
OTU_tab <- otu_table(non_core_physeq)
META <- sample_data(non_core_physeq)
TAXA <- tax_table(non_core_physeq) %>% 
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

scores_df <- as.data.frame(nmds.non.core$points)%>% 
  rownames_to_column(var = "SampleID")
scores_df <- scores_df %>% 
  left_join(META, by = "SampleID")
Site <- scores_df$Site  # Your grouping factor


mds.vectors<- as.data.frame(scores(nmds.non.core, display = "species"))
mds.vectors$ASV <- rownames(mds.vectors)
mds.vectors <- mds.vectors %>%
  left_join(TAXA %>% 
              as.data.frame() %>% 
              rownames_to_column("ASV"), 
            by = "ASV") %>%
  mutate(Association = ifelse(ASV %in% sig.species$ASV, "significant", "non-significant"))



sig.vectors <- mds.vectors %>%
  filter(ASV %in% sig.species$ASV)


non_core_spider <- ggplot() +
  # Plot NMDS site scores (already in scores_df)
  geom_point(data = scores_df, aes(x = MDS1, y = MDS2), color = "white") +
  
  # Reference lines
  geom_hline(yintercept = 0, linetype = 'dotted') +
  geom_vline(xintercept = 0, linetype = 'dotted') +
  
  # Non-significant vectors
  geom_segment(
    data = mds.vectors %>% filter(Association == "non-significant"),
    aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
    color = "lightgrey", size = 0.1, alpha = 0.1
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

non_core_spider


rm(Final_path, sponge_phy.cl.rar, water_phy, rare_depth, 
   ps_sponges_only, merged_ps, ps_cl, ps_clean, otu, taxa, 
   meta, ps_water, ps_sponge, otus_in_water, otus_in_sponges, 
   otus_to_keep, core_physeq, core_asvs, all_asvs, 
   non_core_asvs, non_core_physeq, non_core_asv_map, 
   non_core_TAXA, non_core_OTU, non_core_OTU_long, 
   non_core_META, non_core_tax_otu, non_core_all, 
   non_core_summary_phylum, non_core_phylum_relabund, 
   non_core_sponge_relabund, site_colors, phylum_colors, 
   mds.info, nmds.non.core, 
   veganifyOTU, dist, m, non_core_nmds_coordinates, 
   OTU_core, TAXA_core, META_core, 
   metadata, bray_dist, permanova_result, dispersion, 
   pairwise_results, OTU_tab, META, TAXA, OTU.matrix, 
   site_grouping, indicator_result, sig.species, 
   scores_df, Site, mds.vectors, sig.vectors)
