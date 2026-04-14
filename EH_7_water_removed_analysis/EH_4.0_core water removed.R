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


library(microbiome)
core_taxa <- core(ps_sponges_only, detection = 0.001, prevalence = 0.8)

core_taxa_names <- taxa_names(core_taxa)


core_microbiome <- prune_taxa(core_taxa_names, core_taxa)

# You can check how many ASVs remain
ntaxa(core_microbiome)

library(tibble)
taxonomy_df <- as.data.frame(tax_table(core_microbiome)) %>%
  rownames_to_column("ASV")

core_taxonomy <- taxonomy_df %>%
  filter(ASV %in% core_taxa_names)

core_taxonomy_family_genus <- core_taxonomy %>%
  dplyr::select(Family, Genus)

library(phyloseq)
library(dplyr)

# Prune to core ASVs
core_physeq <- prune_taxa(core_taxa_names, core_microbiome)

sample_metadata <- as.data.frame(sample_data(core_microbiome)) %>% 
  rownames_to_column(var = "SampleID")

# Check the result
head(sample_metadata)

otu_tran <- t(otu_table(core_microbiome))

core_otu <- as.data.frame(otu_tran) %>%
  rownames_to_column("ASV")

library(tidyr)


# Join taxonomy
core_otu_tax <- core_otu %>%
  left_join(core_taxonomy %>% dplyr::select(ASV, Family, Genus), by = "ASV")


core_otu_tax_long <- core_otu_tax %>%
  pivot_longer(
    cols = matches("^(NV|WV|VS)"),   # All columns that start with WV (your samples)
    names_to = "SampleID", 
    values_to = "Abundance"
  )

# Join sample metadata
core_otu_tax_meta <- core_otu_tax_long %>%
  left_join(sample_metadata, by = "SampleID")

library(dplyr)
core_otu_tax_meta <- core_otu_tax_meta %>%
  mutate(SampleID = gsub("\\.", "_", SampleID))


original_asvs <- colnames(otu_table(core_microbiome))
asv_map <- data.frame(
  OriginalID = original_asvs,
  ASV = paste0("ASV", seq_along(original_asvs)),
  stringsAsFactors = FALSE
)

core_TAXA <- as.data.frame(tax_table(core_microbiome)) %>% 
  rownames_to_column(var = "OriginalID") %>%
  left_join(asv_map, by = "OriginalID") %>%
  select(-OriginalID) 

core_OTU <- as.data.frame(otu_table(core_microbiome)) %>% 
  rownames_to_column(var = "SampleID")
core_OTU$SampleID <- gsub("\\.", "_", core_OTU$SampleID)

core_OTU_long <- core_OTU %>% 
  pivot_longer(
    cols = -SampleID,         # All columns except SampleID will be gathered
    names_to = "OriginalID",        # Name of new column for former column names
    values_to = "Abundance"   # Name of new column for values
  ) %>% 
  left_join(asv_map, by = "OriginalID") %>%
  select(-OriginalID)

core_META <- as.data.frame(sample_data(core_microbiome)) 
colnames(core_META)[colnames(core_META) == "SubjectID"] <- "SampleID"

core_tax_otu <- core_TAXA %>% 
  left_join(core_OTU_long, by = "ASV")

core_all <- core_tax_otu %>% 
  left_join(core_META, by = "SampleID")


core_all

core_summary_phylum <- core_all %>%
  group_by(SampleID, Site, Phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

core_phylum_relabund <- core_summary_phylum %>%
  group_by(SampleID) %>%
  mutate(RelAbundance = Abundance / sum(Abundance)) %>%
  ungroup()

core_phylum_relabund <- core_phylum_relabund %>%
  mutate(SpongeID = sub("_.*", "", SampleID))

core_sponge_relabund <- core_phylum_relabund %>%
  group_by(SpongeID, Site, Phylum) %>%
  summarise(MeanRelAbund = mean(RelAbundance), .groups = "drop")

site_colors <- c(
  "Vent" = "#FB8072",        
  "Non-vent" = "#8DD3C7",      
  "Vent Edge" = "#BEBADA",    
  "Non-Vent-west" = "#FFFFB3"
)
core_sponge_relabund$Site <- factor(core_sponge_relabund$Site, levels = names(site_colors))

phylum_colors <- readRDS("/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R/phylum_colors.rds")


Core_Phylum_bar_plot <- ggplot(core_sponge_relabund, aes(x = SpongeID, y = MeanRelAbund, fill = Phylum)) +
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




















# Subset your phyloseq object to only the core microbiome
core_microbiome <- prune_taxa(core_taxa_names, ps_sponges_only)

#core_microbiome <- tax_glom(core_microbiome, taxrank = "Phylum")

taxa <- tax_table(core_microbiome) %>% 
  as.data.frame()
mds.info <- sample_data(core_microbiome) %>% data.frame() 

library(vegan)
nmds.core <- ordinate(
  physeq = core_microbiome, 
  method = "NMDS", 
  distance = "bray")
head(nmds.core)

veganifyOTU <- function(core_microbiome){
  if(taxa_are_rows(core_microbiome)){core_microbiome <- t(core_microbiome)}
  return(as(otu_table(core_microbiome), "matrix"))
}
dist <- wisconsin(sqrt(veganifyOTU(core_microbiome)))
m <- metaMDS(dist, distance = "bray", k = 3)

# Extract NMDS coordinates from the metaMDS object
nmds_coordinates <- as.data.frame(m$points)

# Add metadata (e.g., Site) from the phyloseq object to the coordinates
# Assuming 'Site' is a variable in the metadata
nmds_coordinates$Site <- sample_data(core_microbiome)$Site  # Replace 'Site' with the correct column name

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
core_nmds <- ggplot(nmds_coordinates, aes(x = MDS1, y = MDS2)) +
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
core_nmds


#permanova and pairwise 
library(phyloseq)
OTU_core <- otu_table(core_microbiome)
TAXA_core <- tax_table(core_microbiome)
META_core <- sample_data(core_microbiome)


metadata <- sample_data(core_microbiome)

# Step 2: Extract the part before the underscore in the SubjectID
#metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)

colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(core_microbiome) <- metadata
META_core <- sample_data(core_microbiome)



library(vegan)

bray_dist <- phyloseq::distance(core_microbiome, method = "bray")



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

#indicators of core 
core_microbiome
OTU_tab <- otu_table(core_microbiome)
META <- sample_data(core_microbiome)
TAXA <- tax_table(core_microbiome) %>% 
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

core_spider <- ggplot() +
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

core_spider

rm(Final_path, sponge_phy.cl.rar, water_phy, 
   rare_depth, ps_sponges_only, merged_ps, ps_cl, 
   ps_clean, otu, taxa, meta, ps_water, ps_sponge, 
   otus_in_water, otus_in_sponges, otus_to_keep,
   core_taxa, core_taxa_names, core_microbiome, 
   taxonomy_df, core_taxonomy, core_taxonomy_family_genus, 
   core_physeq, sample_metadata, otu_tran, core_otu, 
   core_otu_tax, core_otu_tax_long, core_otu_tax_meta, 
   original_asvs, asv_map, core_TAXA, core_OTU, 
   core_OTU_long, core_META, core_tax_otu, core_all, 
   core_summary_phylum, core_phylum_relabund, 
   core_sponge_relabund, site_colors, phylum_colors, 
    taxa, mds.info, nmds.core, 
   veganifyOTU, dist, m, nmds_coordinates, 
   OTU_core, TAXA_core, META_core, metadata, bray_dist, 
   permanova_result, dispersion, pairwise_results, 
   OTU_tab, META, TAXA, OTU.matrix, site_grouping, 
   indicator_result, sig.species, scores_df, Site, 
   mds.vectors, sig.vectors
)
