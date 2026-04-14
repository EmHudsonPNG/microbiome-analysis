
#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
sponge_phy_filtered <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))

library(phyloseq)

library(microbiome)
core_taxa <- core(sponge_phy_filtered, detection = 0.001, prevalence = 0.8)

install.packages("dplyr")
library(dplyr)
core_taxa_names <- taxa_names(core_taxa) 

# Subset your phyloseq object to only the core microbiome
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
detach("package:microbiome", unload=TRUE)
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
        legend.title = element_text(size = 14),
        legend.text = element_text(face = "italic"),
        strip.background = ,
        strip.text = element_text( size = 12),
        ) +
  scale_fill_manual(values = phylum_colors)



rm(Final_path, sponge_phy.cl.rar, sponge_phy_filtered, core_taxa, core_taxa_names, 
   core_microbiome, taxonomy_df, core_taxonomy, core_taxonomy_family_genus, core_physeq, 
   sample_metadata, otu_tran, core_otu, core_otu_tax, core_otu_tax_long, core_otu_tax_meta, 
   original_asvs, asv_map, core_TAXA, core_OTU, core_OTU_long, core_META, core_tax_otu, 
   core_all, core_summary_phylum, core_phylum_relabund, core_sponge_relabund, site_colors, phylum_colors
)
