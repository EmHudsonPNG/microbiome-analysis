
#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
coral_phy.cl.rar <- readRDS(file.path(Final_path, "coral_phy.cl.rarefied.rds"))

library(phyloseq)
library(dplyr)
library(microbiome)
library(tibble)
core_taxa <- core(coral_phy.cl.rar, detection = 0.001, prevalence = 0.8)
# Agglomerate to Phylum level
phy_phylum <- tax_glom(core_taxa, taxrank = "Phylum")

# Transform to relative abundance
phy_phylum_rel <- transform_sample_counts(phy_phylum, function(x) x / sum(x))

# Melt to long format
phy_df <- psmelt(phy_phylum_rel)

# Extract Sponge ID (same as your previous workflow)
library(stringr)
phy_df <- phy_df %>%
  mutate(Sponge = str_extract(Sample, "^[^.]+"))

# Site colours (same as your NMDS + sponge plot)
site_colors <- c(
  "Vent" = "#FB8072",
  "Non-vent" = "#8DD3C7"
)

phy_df$Site <- factor(phy_df$Site, levels = names(site_colors))

# Load phylum colours
phylum_colors <- readRDS("/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R/phylum_colors.rds")

# Plot
library(ggh4x)
core_phylum_bar_plot <- ggplot(phy_df, aes(x = SubjectID, y = Abundance, fill = Phylum)) +
  geom_bar(stat = "identity", position = "stack") +
  ggh4x::facet_wrap2(~ Site, scales = "free_x", nrow = 1, 
                     strip = ggh4x::strip_themed(
                       background_x = ggh4x::elem_list_rect(fill = site_colors)
                     )) +
  labs(
    x = "Coral ID",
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

core_phylum_bar_plot

taxa <- tax_table(core_taxa) %>% 
  as.data.frame()
mds.info <- sample_data(core_taxa) %>% data.frame() 

library(vegan)
nmds.core <- ordinate(
  physeq = core_taxa, 
  method = "NMDS", 
  distance = "bray")
head(nmds.core)

veganifyOTU <- function(core_taxa){
  if(taxa_are_rows(core_taxa)){core_taxa <- t(core_taxa)}
  return(as(otu_table(core_taxa), "matrix"))
}
dist <- wisconsin(sqrt(veganifyOTU(core_taxa)))
m <- metaMDS(dist, distance = "bray", k = 3)

# Extract NMDS coordinates from the metaMDS object
nmds_coordinates <- as.data.frame(m$points)

# Add metadata (e.g., Site) from the phyloseq object to the coordinates
# Assuming 'Site' is a variable in the metadata
nmds_coordinates$Site <- sample_data(core_taxa)$Site  # Replace 'Site' with the correct column name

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
OTU_core <- otu_table(core_taxa)
TAXA_core <- tax_table(core_taxa)
META_core <- sample_data(core_taxa)


metadata <- sample_data(core_taxa)

# Step 2: Extract the part before the underscore in the SubjectID
#metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)

colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(core_taxa) <- metadata
META_core <- sample_data(core_taxa)



library(vegan)

bray_dist <- phyloseq::distance(core_taxa, method = "bray")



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
core_taxa
OTU_tab <- otu_table(core_taxa)
META <- sample_data(core_taxa)
TAXA <- tax_table(core_taxa) %>% 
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

rm(Final_path, sponge_phy.cl.rar, sponge_phy_filtered, core_taxa, 
   core_taxa_names, coral_phy.cl.rar, coral_phy.cl.rar, taxa, 
   mds.info, nmds.core, veganifyOTU, dist, m, nmds_coordinates
   , OTU_tab, META, TAXA, OTU.matrix, site_grouping, 
   indicator_result, sig.species, scores_df, Site, mds.vectors, 
   sig.vectors, META_core, metadata, pairwise_results, permanova_result, bray_dist,
   OTU_core, TAXA_core, phylum_colors, site_colors, phy_phylum_rel, phy_phylum, phy_df, dispersion
)
