#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
coral_phy.cl.rar <- readRDS(file.path(Final_path, "coral_phy.cl.rarefied.rds"))

library(phyloseq)


taxa <- tax_table(coral_phy.cl.rar) %>% 
  as.data.frame()
mds.info <- sample_data(coral_phy.cl.rar) %>% data.frame() 

library(vegan)
nmds.core <- ordinate(
  physeq = coral_phy.cl.rar, 
  method = "NMDS", 
  distance = "bray")
head(nmds.core)

veganifyOTU <- function(coral_phy.cl.rar){
  if(taxa_are_rows(coral_phy.cl.rar)){coral_phy.cl.rar <- t(coral_phy.cl.rar)}
  return(as(otu_table(coral_phy.cl.rar), "matrix"))
}
dist <- wisconsin(sqrt(veganifyOTU(coral_phy.cl.rar)))
m <- metaMDS(dist, distance = "bray", k = 3)

# Extract NMDS coordinates from the metaMDS object
nmds_coordinates <- as.data.frame(m$points)

# Add metadata (e.g., Site) from the phyloseq object to the coordinates
# Assuming 'Site' is a variable in the metadata
nmds_coordinates$Site <- sample_data(coral_phy.cl.rar)$Site  # Replace 'Site' with the correct column name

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
OTU_core <- otu_table(coral_phy.cl.rar)
TAXA_core <- tax_table(coral_phy.cl.rar)
META_core <- sample_data(coral_phy.cl.rar)


metadata <- sample_data(coral_phy.cl.rar)

# Step 2: Extract the part before the underscore in the SubjectID
#metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)

colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(coral_phy.cl.rar) <- metadata
META_core <- sample_data(coral_phy.cl.rar)



library(vegan)

bray_dist <- phyloseq::distance(coral_phy.cl.rar, method = "bray")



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
coral_phy.cl.rar
OTU_tab <- otu_table(coral_phy.cl.rar)
META <- sample_data(coral_phy.cl.rar)
TAXA <- tax_table(coral_phy.cl.rar) %>% 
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

spider <- ggplot() +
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

spider

rm(Final_path, coral_phy.cl.rar, taxa, mds.info, nmds.core, veganifyOTU, dist, m, nmds_coordinates, OTU_core, TAXA_core, META_core, metadata, bray_dist, permanova_result, dispersion, pairwise_results, OTU_tab, META, TAXA, OTU.matrix, site_grouping, indicator_result, sig.species, scores_df, Site, mds.vectors, sig.vectors)
