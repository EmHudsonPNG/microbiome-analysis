Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
library(phyloseq)
library(tidyverse)
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))
water_phy <- readRDS(file.path(Final_path, "narage_phyloseq_rare (1).rds"))
coral_phy <- readRDS(file.path(Final_path, "coral_phy.cl.rarefied.rds"))
set.seed(1)
rare_depth <- 16000
sponge_phy = rarefy_even_depth(sponge_phy.cl.rar, sample.size = rare_depth, replace=FALSE)
water_phy = rarefy_even_depth(water_phy, sample.size = rare_depth, replace=FALSE)
coral_phy = rarefy_even_depth(coral_phy, sample.size = rare_depth, replace=FALSE)

sample_data(water_phy)$Site <- sample_data(water_phy)$Location
merged_ps <- merge_phyloseq(sponge_phy, water_phy, coral_phy)
ps_cl <- subset_samples(merged_ps, SubjectID != "NN55W") 
ps_cl <- subset_samples(ps_cl, SampleType != "S")
ps_cl <- tax_glom(ps_cl, taxrank = "Genus")
### --- NMDS WORKFLOW (clean, stable, no vertical-line artifact) --- ###

library(phyloseq)
library(vegan)
library(tidyverse)
library(ggforce)
library(ggplot2)

### 1. Extract OTU matrix from phyloseq object
otu_matrix <- as(otu_table(ps_cl), "matrix")

# Ensure taxa are columns
if (taxa_are_rows(ps_cl)) {
  otu_matrix <- t(otu_matrix)
}

### 2. Apply Hellinger transformation (prevents NMDS collapse)
otu_hell <- decostand(otu_matrix, method = "hellinger")

### 3. Run NMDS with stable settings
set.seed(1)
nmds_dist <- metaMDS(
  otu_hell,
  distance = "bray",
  k = 2,
  trymax = 200,
  autotransform = FALSE
)

### 4. Extract site scores and merge metadata
sample_data(ps_cl)$SampleType <- recode(
  sample_data(ps_cl)$SampleType,
  "W" = "Water"
)
META_df <- as(sample_data(ps_cl), "data.frame")

mds_scores <- as.data.frame(scores(nmds_dist, display = "sites"))
mds_scores <- cbind(mds_scores, META_df)

# Create grouping variable
mds_scores$Combined_Group <- paste(mds_scores$SampleType,
                                   mds_scores$Site,
                                   sep = " ")
mds_scores$Combined_Group <- as.factor(mds_scores$Combined_Group)

### 5. Extract species scores (optional)
mds_species <- as.data.frame(scores(nmds_dist, display = "species"))
mds_species$OTU <- rownames(mds_species)

### 6. Plot NMDS
ALL_nmds <- ggplot(mds_scores,
                   aes(x = NMDS1, y = NMDS2,
                       colour = Combined_Group,
                       shape = SampleType)) +
  
  ggforce::geom_mark_ellipse(aes(fill = Combined_Group),
                             expand = 0,
                             alpha = 0.2,
                             size = 0.3,
                             show.legend = FALSE) +
  
  geom_point(size = 2.5) +
  geom_hline(yintercept = 0, linetype = 'dotted') +
  geom_vline(xintercept = 0, linetype = 'dotted') +
  
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16),
        panel.border = element_rect(fill = "transparent", linewidth = .4),
        axis.line = element_blank(),
        legend.position = "right",
        legend.title = element_text(face = "bold", size = 14)) +
  
  labs(x = "NMDS1", y = "NMDS2",
       shape = "Sample Type",
       colour = "Group") +
  
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  scale_x_continuous(expand = expansion(mult = c(0.25, 0.2)))

ALL_nmds

ord <- ordinate(ps_cl, method = "PCoA", distance = "bray")
plot_ordination(ps_cl, ord, color = "SampleType")


dist_matrix <- vegdist(otu_matrix, method = "bray")
META <- sample_data(ps_cl)
permanova_result <- adonis2(dist_matrix ~ SampleType * Site, 
                            data = as(META, "data.frame"), 
                            permutations = 999)

# View the results
print(permanova_result)
library(pairwiseAdonis)
pairwise_results <- pairwise.adonis(
  x = as.matrix(dist_matrix),
  factors = META$SampleType,
  p.adjust.m = "fdr"  # or "fdr" for false discovery rate
)

print(pairwise_results)

ps_pa <- transform_sample_counts(ps_cl, function(x) ifelse(x > 0, 1, 0))

# 2. Get unique sample types
types <- unique(sample_data(ps_pa)$SampleType)

# 3. Build taxa list automatically
taxa_list <- lapply(types, function(tp) {
  ps_sub <- prune_samples(sample_data(ps_pa)$SampleType == tp, ps_pa)
  taxa_names(ps_sub)[taxa_sums(ps_sub) > 0]
})

# Name the list
names(taxa_list) <- types

# 4. Plot Venn
library(ggVennDiagram)
sample_type_venn <- ggVennDiagram(taxa_list, label_alpha = 0) +
  
  # Gradient inspired by your NMDS fill palette
  scale_fill_gradientn(
    colours = c(
      "#8DD3C7",  # Non-vent teal
      "#FB8072",  # Vent coral
      "#BEBADA"   # Non-vent fill (teal)
    )
  ) +
  
  # Clean, modern theme matching your NMDS plot
  theme_void() +
  theme(
    text = element_text(family = "Helvetica", size = 14),
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10),
    panel.border = element_rect(fill = "transparent", linewidth = .4, colour = "black")
  ) + 
  labs(tag = "a)")

library(phyloseq)
library(ggVennDiagram)
library(tidyverse)

# ---- 0. Subset to sponge only ----
ps_sponge <- subset_samples(ps_cl, SampleType == "Sponge" & Site != "Non-Vent-west")

# ---- 1. Collapse to Genus level ----
ps_sponge_genus <- tax_glom(ps_sponge, taxrank = "Genus")

# ---- 2. Convert to presence/absence ----
ps_sponge_pa <- transform_sample_counts(ps_sponge_genus, function(x) ifelse(x > 0, 1, 0))

# ---- 3. Get unique Sites ----
sites <- unique(sample_data(ps_sponge_pa)$Site)

# ---- 4. Build taxa list for each Site ----
taxa_list_sponge <- lapply(sites, function(st) {
  ps_sub <- prune_samples(sample_data(ps_sponge_pa)$Site == st, ps_sponge_pa)
  taxa_names(ps_sub)[taxa_sums(ps_sub) > 0]
})

names(taxa_list_sponge) <- sites

# ---- 5. Plot Venn (styled like your NMDS) ----
sponge_site_venn <- ggVennDiagram(taxa_list_sponge, label_alpha = 0) +
  
  scale_fill_gradientn(
    colours = c(
      "#8DD3C7",  # Non-vent teal
      "#FB8072",  # Vent coral
      "#BEBADA"   # Vent Edge lavender
    )
  ) +
  
  theme_void() +
  theme(
    text = element_text(family = "Helvetica", size = 14),
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10),
    panel.border = element_rect(fill = "transparent", linewidth = .4, colour = "black")
  )+
  labs(tag = "b)")


library(cowplot)

legend_gradient <- ggplot(
  data.frame(x = 1, y = 1, z = c(0, 1)),
  aes(x, y, fill = z)
) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("#8DD3C7", "#FB8072", "#BEBADA"),
    name = "Taxa Presence",
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("Low", "High")
  ) +
  theme_void() +
  theme(
    legend.title = element_text(size = 12),
    legend.text  = element_text(size = 10),
    legend.position = "right"
  )

# sanity check: this should show a legend
legend_gradient
legend_only <- cowplot::get_legend(legend_gradient)
library(patchwork)

combined_venn <- sample_type_venn + sponge_site_venn +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = NULL)

final_plot <- cowplot::plot_grid(
  combined_venn,
  legend_only,
  ncol = 2,
  rel_widths = c(1, 0.12)
)

final_plot
ggsave(
  filename = "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/03_25_Final R Figures/6.4.25_Venn.png",
  plot = final_plot,
  width = 12,       # set width in inches
  height = 8,       # set height in inches
  dpi = 300         # resolution
)

