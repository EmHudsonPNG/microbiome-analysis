#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
sponge_phy_filtered <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))

#Main phyloseq 

library(phyloseq)

#Core phyloseq

library(microbiome)
core_physeq <- core(sponge_phy_filtered, detection = 0.001, prevalence = 0.8)


#Prune core from main

# Get ASV (taxa) names of the core microbiome
core_asvs <- taxa_names(core_physeq)

# Get ASVs in the full dataset
all_asvs <- taxa_names(sponge_phy_filtered)

# Identify non-core ASVs
non_core_asvs <- setdiff(all_asvs, core_asvs)

# Prune the main phyloseq to keep only non-core ASVs
non_core_physeq <- prune_taxa(non_core_asvs, sponge_phy_filtered)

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
detach("package:microbiome", unload=TRUE)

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


rm(Final_path, sponge_phy.cl.rar, sponge_phy_filtered, core_physeq, 
   core_asvs, all_asvs, non_core_asvs, non_core_physeq, non_core_asv_map, 
   non_core_TAXA, non_core_OTU, non_core_OTU_long, non_core_META, 
   non_core_tax_otu, non_core_all, non_core_summary_phylum, 
   non_core_phylum_relabund, non_core_sponge_relabund, site_colors, 
   phylum_colors
)
