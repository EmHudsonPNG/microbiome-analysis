#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))

library(phyloseq)
core_microbiome <- subset_samples(
  sponge_phy.cl.rar,
  Site != "Non-Vent-west"
)

library(microbiome)
core_taxa <- core(core_microbiome, detection = 0.001, prevalence = 0.8)

core_taxa_names <- taxa_names(core_taxa)

# Subset your phyloseq object to only the core microbiome
core_microbiome <- prune_taxa(core_taxa_names, core_microbiome)

OTU_tab <- otu_table(core_microbiome)
META <- sample_data(core_microbiome)
TAXA <- tax_table(core_microbiome)
TAXA_data <- as.data.frame(TAXA)

OTU.matrix <- as.matrix(OTU_tab)
site_grouping <- META$Site 

#run indicator species on all ASVs 
library(indicspecies)
indicator_result <- multipatt(OTU.matrix, site_grouping, control = how(nperm = 999))


#Prepping for heatmap 
library(ggplot2)
library(dplyr)
library(tidyverse)

#1 extracting significant indicator ASVs
ISA_sponge_results <- indicator_result$sign
ISA_sponge_results$OTU <- rownames(ISA_sponge_results)

ISA_sig_sponge_results <- ISA_sponge_results %>% 
  filter(p.value <0.05)

ISA_sig_sponge_long <- ISA_sig_sponge_results %>% 
  pivot_longer(cols = starts_with("s."),
               names_to = "Site",
               values_to = "Present") %>% 
  filter(Present == 1) %>% 
  mutate(Site = str_remove(Site, "^s\\."))

ISA_sig_sponge_long$IndicatorValue <- ISA_sig_sponge_long$stat

#2 Assign phylum to ASVs 
library(tibble)
TAXA_data_sponge <- TAXA_data %>% 
  as.data.frame() %>% 
  tibble::rownames_to_column(var = "OTU") %>% 
  dplyr::select(OTU, Phylum)

merged_taxa_indicator <- ISA_sig_sponge_long %>%
  left_join(TAXA_data_sponge, by ="OTU") %>% 
  filter(!is.na(Phylum))

#get data to plot heatmap -> to be plotted after enriched plots 
ISA_heatmap_data <- merged_taxa_indicator %>% 
  group_by(Phylum, Site) %>% 
  summarise(MeanIndicator = mean(IndicatorValue, na.rm = TRUE)) %>% 
  ungroup()
ISA_heatmap_data %>%
  arrange(Site, desc(MeanIndicator))


#ENRICHED PLOTS 

#1 Vent vs Non vent 

library(phyloseq)
library(tidyverse)

Vent_Non <- subset_samples(core_microbiome, Site %in% c("Vent", "Non-vent"))

Vent_Non_Phylum <- tax_glom(Vent_Non, taxrank = "Phylum")

Vent_Non_Rel <- transform_sample_counts(Vent_Non_Phylum, function(x)x / sum(x))

Vent_Non_abund <- psmelt(Vent_Non_Rel) %>% 
  dplyr::select(SubjectID,Site, OTU, Abundance, Phylum) %>% 
  filter(!is.na(Phylum))

Vent_Non_mean <- Vent_Non_abund %>% 
  group_by(Phylum, Site) %>% 
  summarise(mean_abund = mean(Abundance), .groups = "drop") %>% 
  pivot_wider(names_from = Site, values_from = mean_abund, values_fill = 0)

Vent_Non_mean <- Vent_Non_mean %>% 
  mutate(log2FC = log2((Vent + 1e-6)/ (`Non-vent` + 1e-6)))

Vent_Non_sig_sponge_results <- ISA_sponge_results %>% 
  filter(p.value <0.05) %>% 
  mutate(OTU = rownames(.))

library(tibble)
TAXA_data_sponge_phylum <- TAXA_data %>% 
  as.data.frame() %>% 
  tibble::rownames_to_column(var = "OTU") %>% 
  dplyr::select(OTU, Phylum)

merged_taxa_indicator_phylum <- ISA_sig_sponge_long %>%
  left_join(TAXA_data_sponge_phylum, by ="OTU") %>% 
  filter(!is.na(Phylum))

sig_sponge_results_taxa_Phylum <- Vent_Non_sig_sponge_results %>% 
  pivot_longer(cols = starts_with("s."), names_to = "Site", values_to = "Present") %>% 
  filter(Present == 1, Site %in% c("s.Vent", "s.Non-vent")) %>% 
  left_join(TAXA_data_sponge_phylum, by = "OTU") %>% 
  filter(!is.na(Phylum)) %>% 
  distinct(Phylum)


plot_Vent_Non_data_phylum <- Vent_Non_mean %>% 
  filter(Phylum %in% sig_sponge_results_taxa_Phylum$Phylum) %>% 
  mutate(Direction = ifelse(log2FC >0, "Vent", "Non_vent")) %>% 
  arrange(desc(abs(log2FC))) %>% 
  slice(1:30)
phylum_order <- plot_Vent_Non_data_phylum  %>% arrange(-log2FC) %>% pull(Phylum)

plot_Vent_Non_data_phylum_full <- tibble(Phylum = phylum_order) %>%
  left_join(plot_Vent_Non_data_phylum, by = "Phylum") %>%
  mutate(
    log2FC = replace_na(log2FC, 0),
    Direction = replace_na(Direction, "Missing")  # Optional: handle missing fill
  )






Vent_Non_Log2Fold_phylum_Core <- ggplot(plot_Vent_Non_data_phylum_full %>% 
                                     mutate(Phylum = factor(Phylum, levels = phylum_order)), 
                                   aes(x = Phylum, y = log2FC, fill = Direction)) +
  geom_col() +
  geom_hline(aes(yintercept = 0), linewidth = .2, linetype = "dashed") +
  coord_flip() +
  scale_fill_manual(values = c("Vent" = "#FB8072", "Non_vent" = "#8DD3C7")) +
  labs(
    x = "Phyla",
    y = "log2 Fold Change",
    fill = "Higher in"
  ) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 14),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank()) 

Vent_Non_Log2Fold_phylum_Core




#Vent vs Vent Edge 

library(phyloseq)
library(tidyverse)

Vent_Edge <- subset_samples(core_microbiome, Site %in% c("Vent", "Vent Edge"))

Vent_Edge_Phylum <- tax_glom(Vent_Edge, taxrank = "Phylum")

Vent_Edge_Rel <- transform_sample_counts(Vent_Edge_Phylum, function(x)x / sum(x))

Vent_Edge_abund <- psmelt(Vent_Edge_Rel) %>% 
  dplyr::select(SubjectID,Site, OTU, Abundance, Phylum) %>% 
  filter(!is.na(Phylum))

Vent_Edge_mean <- Vent_Edge_abund %>% 
  group_by(Phylum, Site) %>% 
  summarise(mean_abund = mean(Abundance), .groups = "drop") %>% 
  pivot_wider(names_from = Site, values_from = mean_abund, values_fill = 0)

Vent_Edge_mean <- Vent_Edge_mean %>% 
  mutate(log2FC = log2((Vent + 1e-6)/ (`Vent Edge` + 1e-6)))

Vent_Edge_sig_sponge_results <- ISA_sponge_results %>% 
  filter(p.value <0.05) %>% 
  mutate(OTU = rownames(.))

library(tibble)
TAXA_data_sponge_phylum <- TAXA_data %>% 
  as.data.frame() %>% 
  tibble::rownames_to_column(var = "OTU") %>% 
  dplyr::select(OTU, Phylum)

merged_taxa_indicator_phylum <- ISA_sig_sponge_long %>%
  left_join(TAXA_data_sponge_phylum, by ="OTU") %>% 
  filter(!is.na(Phylum))

sig_sponge_results_taxa_Phylum <- Vent_Edge_sig_sponge_results %>% 
  pivot_longer(cols = starts_with("s."), names_to = "Site", values_to = "Present") %>% 
  filter(Present == 1, Site %in% c("s.Vent", "s.Vent Edge")) %>% 
  left_join(TAXA_data_sponge_phylum, by = "OTU") %>% 
  filter(!is.na(Phylum)) %>% 
  distinct(Phylum)


plot_Vent_Edge_data_phylum <- Vent_Edge_mean %>% 
  filter(Phylum %in% sig_sponge_results_taxa_Phylum$Phylum) %>% 
  mutate(Direction = ifelse(log2FC >0, "Vent", "Vent Edge")) %>% 
  arrange(desc(abs(log2FC))) %>% 
  slice(1:30)

plot_Vent_Edge_data_phylum_full <- tibble(Phylum = phylum_order) %>%
  left_join(plot_Vent_Edge_data_phylum, by = "Phylum") %>%
  mutate(
    log2FC = replace_na(log2FC, 0),
    Direction = replace_na(Direction, "Missing")
  )


Vent_Edge_Log2Fold_phylum_Core <- ggplot(plot_Vent_Edge_data_phylum_full %>% 
                                      mutate(Phylum = factor(Phylum, levels = phylum_order)), 
                                    aes(x = Phylum, y = log2FC, fill = Direction)) +
  geom_col() +
  geom_hline(aes(yintercept = 0), linewidth = .2, linetype = "dashed") +
  coord_flip() +
  scale_fill_manual(values = c("Vent" = "#FB8072", "Vent Edge" = "#BEBADA")) +
  labs(
    x = "Phyla",
    y = "log2 Fold Change",
    fill = "Higher in"
  ) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 14),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank()) 

Vent_Edge_Log2Fold_phylum_Core




#Non vent  vs Vent Edge 

library(phyloseq)
library(tidyverse)

Non_Edge <- subset_samples(core_microbiome, Site %in% c("Non-vent", "Vent Edge"))

Non_Edge_Phylum <- tax_glom(Non_Edge, taxrank = "Phylum")

Non_Edge_Rel <- transform_sample_counts(Non_Edge_Phylum, function(x)x / sum(x))

Non_Edge_abund <- psmelt(Non_Edge_Rel) %>% 
  dplyr::select(SubjectID,Site, OTU, Abundance, Phylum) %>% 
  filter(!is.na(Phylum))

Non_Edge_mean <- Non_Edge_abund %>% 
  group_by(Phylum, Site) %>% 
  summarise(mean_abund = mean(Abundance), .groups = "drop") %>% 
  pivot_wider(names_from = Site, values_from = mean_abund, values_fill = 0)

Non_Edge_mean <- Non_Edge_mean %>% 
  mutate(log2FC = log2((`Non-vent` + 1e-6)/ (`Vent Edge` + 1e-6)))

Non_Edge_sig_sponge_results <- ISA_sponge_results %>% 
  filter(p.value <0.05) %>% 
  mutate(OTU = rownames(.))

library(tibble)
TAXA_data_sponge_phylum <- TAXA_data %>% 
  as.data.frame() %>% 
  tibble::rownames_to_column(var = "OTU") %>% 
  dplyr::select(OTU, Phylum)

merged_taxa_indicator_phylum <- ISA_sig_sponge_long %>%
  left_join(TAXA_data_sponge_phylum, by ="OTU") %>% 
  filter(!is.na(Phylum))

sig_sponge_results_taxa_Phylum <- Non_Edge_sig_sponge_results %>% 
  pivot_longer(cols = starts_with("s."), names_to = "Site", values_to = "Present") %>% 
  filter(Present == 1, Site %in% c("s.Non-vent", "s.Vent Edge")) %>% 
  left_join(TAXA_data_sponge_phylum, by = "OTU") %>% 
  filter(!is.na(Phylum)) %>% 
  distinct(Phylum)


plot_Non_Edge_data_phylum <- Non_Edge_mean %>% 
  filter(Phylum %in% sig_sponge_results_taxa_Phylum$Phylum) %>% 
  mutate(Direction = ifelse(log2FC >0, "Non-vent", "Vent Edge")) %>% 
  arrange(desc(abs(log2FC))) %>% 
  slice(1:30)

plot_Non_Edge_data_phylum_full <- tibble(Phylum = phylum_order) %>%
  left_join(plot_Non_Edge_data_phylum, by = "Phylum") %>%
  mutate(
    log2FC = replace_na(log2FC, 0),
    Direction = replace_na(Direction, "Missing")
  )


Non_Edge_Log2Fold_phylum_Core <- ggplot(plot_Non_Edge_data_phylum_full %>% 
                                     mutate(Phylum = factor(Phylum, levels = phylum_order)), 
                                   aes(x = Phylum, y = log2FC, fill = Direction)) +
  geom_col() +
  geom_hline(aes(yintercept = 0), linewidth = .2, linetype = "dashed") +
  coord_flip() +
  scale_fill_manual(values = c("Non-vent" = "#8DD3C7", "Vent Edge" = "#BEBADA")) +
  labs(
    x = "Phyla",
    y = "log2 Fold Change",
    fill = "Higher in"
  ) +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 14),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank()) 

Non_Edge_Log2Fold_phylum_Core



#Heatmap 

ISA_heatmap_data_phylum <- ISA_heatmap_data %>%
  mutate(Phylum = factor(Phylum, levels = phylum_order))

ISA_heatmap_data_phylum <- ISA_heatmap_data_phylum %>%
  filter(Site != "Non-Vent-west") %>%
  mutate(Phylum = factor(Phylum, levels = phylum_order)) # removing non vet west 

ISA_heatmap_data_phylum$Site <- factor(ISA_heatmap_data_phylum$Site, levels = c("Vent", "Vent Edge", "Non-vent"))


# Get list of unique phyla
phylum_list <- unique(ISA_heatmap_data_phylum$Phylum)

# Create blank column data (Non-vent)
blank_column <- data.frame(
  Site = "Non-vent",
  Phylum = phylum_list,
  MeanIndicator = NA
)

# Bind to original data
ISA_heatmap_data_phylum_blank <- rbind(ISA_heatmap_data_phylum, blank_column)

# Make sure Site is a factor with the right order (to control column placement)
ISA_heatmap_data_phylum_blank$Site <- factor(
  ISA_heatmap_data_phylum_blank$Site,
  levels = c("Vent", "Vent Edge", "Non-vent")  # Adjust order as needed
)

Sponge_heatmap_phylum_Core <- ggplot(ISA_heatmap_data_phylum_blank, aes(x = Site, y = Phylum, fill = MeanIndicator)) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "#F0FFFF",     # Changed from "white"
    high = "#80B1D3",
    name = "Indicator Value",
    limits = c(0, 1),
    na.value = "white"
  ) +
  labs(x = "Site", y = "Phylum") +
 theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        axis.text.x = element_text(size = 14),  # makes x-axis text bigger
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank())
Sponge_heatmap_phylum_Core
library(ggh4x)  # enhanced facet strip control
site_colors <- c("Vent" = "#FB8072", "Vent Edge" = "#BEBADA", "Non-vent" = "#8DD3C7")

Sponge_heatmap_phylum_Core <- Sponge_heatmap_phylum_Core + 
  facet_wrap2(~Site, scales = "free_x",
              strip = strip_themed(
                background_x = elem_list_rect(
                  fill = site_colors, 
                  color = "black", linewidth = 0.7
                )
              )) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  theme(
    strip.text = element_text(size = 12),
    panel.spacing = unit(0.2, "lines"),
    axis.text.x = element_blank(),
    panel.border = element_rect(fill = "transparent", linewidth = .4)
  )
Sponge_heatmap_phylum_Core


rm(Final_path, sponge_phy.cl.rar, core_microbiome, core_taxa, 
   core_taxa_names, OTU_tab, META, TAXA, TAXA_data, OTU.matrix, 
   site_grouping, indicator_result, ISA_sponge_results, 
   ISA_sig_sponge_results, ISA_sig_sponge_long, TAXA_data_sponge, 
   merged_taxa_indicator, ISA_heatmap_data, Vent_Non, Vent_Non_Phylum, 
   Vent_Non_Rel, Vent_Non_abund, Vent_Non_mean, Vent_Non_sig_sponge_results, 
   TAXA_data_sponge_phylum, merged_taxa_indicator_phylum, sig_sponge_results_taxa_Phylum, 
   plot_Vent_Non_data_phylum, phylum_order, plot_Vent_Non_data_phylum_full, 
   Vent_Edge, Vent_Edge_Phylum, Vent_Edge_Rel, Vent_Edge_abund, Vent_Edge_mean, 
   Vent_Edge_sig_sponge_results, plot_Vent_Edge_data_phylum, plot_Vent_Edge_data_phylum_full, 
    Non_Edge, Non_Edge_Phylum, Non_Edge_Rel, Non_Edge_abund, 
   Non_Edge_mean, Non_Edge_sig_sponge_results, plot_Non_Edge_data_phylum, plot_Non_Edge_data_phylum_full,
   ISA_heatmap_data_phylum

   
)