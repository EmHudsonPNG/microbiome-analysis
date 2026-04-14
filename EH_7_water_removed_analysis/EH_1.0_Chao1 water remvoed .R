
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


metadata <- sample_data(ps_sponges_only)

# Step 2: Extract the part before the underscore in the SubjectID
metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)

colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(ps_sponges_only) <- metadata


#Objects for code 

OTU <- otu_table(ps_sponges_only)
TAXA <- tax_table(ps_sponges_only)
META <- sample_data(ps_sponges_only)


#OTU data to long format 

library(tidyr)
library(dplyr)
library(tibble)
OTU <- as.data.frame(OTU) %>%
  rownames_to_column() %>%
  rename(SampleID = rowname)

OTU <- OTU %>%
  mutate(SampleID = gsub("\\.", "_", SampleID))


head(OTU)




library(dplyr)
otu_counts <- OTU %>% dplyr::select(-SampleID)


# Calculate chao1 using vegan
library(vegan)
chao1_matrix <- estimateR(otu_counts)

# Grab chao1 values (2nd row of result)
chao1_values <- chao1_matrix["S.chao1", ]

# Create a dataframe
chao1_df <- data.frame(
  SampleID = OTU$SampleID,
  chao1 = chao1_values
)



#merge 

chao1_data <- left_join(chao1_df, META, by = "SampleID")  %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))

chao1_data <- chao1_data %>%
  filter(!is.na(Site))
# Optional: factor conversions
chao1_data$SampleID <- as.factor(chao1_data$SampleID)
chao1_data$Site <- as.factor(chao1_data$Site)
chao1_data$sponge_number <- as.factor(chao1_data$sponge_number)


#visualise 

library(ggplot2)


ggplot(chao1_data, aes(x = Site, y = chao1)) +
  geom_boxplot() +
  geom_point(aes(col = Site), position = position_jitter(width = .1), alpha = .5)



# checking normality 

hist(chao1_data$chao1, 
     main = "Histogram of Chao1 Diversity", 
     xlab = "Choa1 Index", 
     col = "skyblue", 
     border = "white")

library(ggplot2)

ggplot(chao1_data, aes(x = chao1, fill = Site)) +
  geom_histogram(alpha = 0.6, position = "identity") +
  #facet_wrap(~ Site) +
  theme_minimal() +
  labs(title = "Chao1 Diversity Distribution by Site")

qqnorm(chao1_data$chao1)

by(chao1_data$chao1, chao1_data$Site, shapiro.test) #normal at all sites for chao1 




#ANOVA - for normally dostributted 
anova_model <- aov(chao1 ~ Site, data = chao1_data)
summary(anova_model)


TukeyHSD(anova_model)



#fit model

library(glmmTMB)
chao1_data$Site <- as.factor(chao1_data$Site)

glm_chao1 <- glmmTMB(
  round(chao1) ~ Site + (1|sponge_number/SampleID),
  data = chao1_data,
  family = gaussian(link = "log")
)

glm_chao2 <- glmmTMB(
  round(chao1) ~ Site + (1|Site/sponge_number) + (1 |sponge_number/SampleID),
  data = chao1_data,
  family = gaussian(link = "log")
)

summary(glm_chao1)
summary(glm_chao2)
AIC(glm_chao1, glm_chao2)
BIC(glm_chao1, glm_chao2)



library(DHARMa)

simulateResiduals(glm_chao1) %>% plot()

sim_res <- simulateResiduals(fittedModel = glm_chao1)

# Test for overdispersion
testDispersion(sim_res) # not overdsipersed 



library(DHARMa)

sim_res <- simulateResiduals(fittedModel = glm_chao2)

#check residuals 
plot(sim_res)

# Test for overdispersion
testDispersion(sim_res) #no overdisperison

#uniformity 
testUniformity(sim_res) #no major deviations 

#zero inflation 
testZeroInflation(sim_res) #no zero inflation 
library(car)
Anova(glm_chao1, type = "II")



library(emmeans)

em_site_chao1 <- emmeans(glm_chao1, ~ Site) #backtransform from log

pairs(em_site_chao1, adjust = "tukey")




em_site_chao2 <- emmeans(glm_chao2, pairwise ~ Site, regrid = "response") #backtransform from log
em_site_chao2$emmeans     # Back-transformed means for each Site
em_site_chao2$contrasts   # Pairwise comparisons between Sites

#differences between vent and vent edge, non vent 
#diffference between vent edge and non vent, non vent west




library(ggeffects)

ggeffect(glm_chao2, ~Site) %>% plot(show_data = TRUE)





library(ggplot2)
gge <- ggeffect(glm_chao2, terms = "Site") %>% 
  as_tibble() %>% 
  rename(Site = x) %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))


# Generate predicted values
ggplot(gge, aes(x = Site, y = predicted)) +
  # Raw data points colored by Site
  geom_jitter(data = chao1_data, aes(x = Site, y = chao1, color = Site), 
              width = 0.1, alpha = 0.6) +
  
  # Error bars
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.2, color = "black") +
  
  # Predicted points
  geom_point(size = 3, color = "black") +
  
  # Manual color mapping for Sites
  scale_color_manual(values = c(
    "Vent" = "#FB8072",     
    "Non-vent" = "#8DD3C7",     
    "Vent Edge" = "#BEBADA",     
    "Non-Vent-west" = "#FFEE80"
  )) +
  
  # Labels and theme
  labs(y = "Predicted Chao1", x = "Site", color = "Site", 
       title = "Chao1 Predictions by Site with Raw Data Points") +
  theme_minimal()





violin_chao <- ggplot(gge, aes(x = Site, y = predicted)) +
  # Violin plot for raw data
  geom_violin(data = chao1_data, aes(x = Site, y = chao1, fill = Site), 
              alpha = 0.5, width = 0.8, color = NA, inherit.aes = FALSE) +
  
  # Error bars for predicted values
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), size = 0.5)+
  geom_jitter(data = chao1_data, aes(x = Site, y = chao1, color = Site), 
              width = 0.1, alpha = 0.6, inherit.aes = FALSE) +
  
  # Predicted mean points
  geom_point(size = 3, color = "black") +
  
  # Manual fill colors
  scale_fill_manual(values = c(
    "Vent" = "#FB8072",     
    "Non-vent" = "#8DD3C7",     
    "Vent Edge" = "#BEBADA",     
    "Non-Vent-west" = "#FFDB4D"
  )) +
  scale_color_manual(values = c(
    "Vent" = "#E46E63",     
    "Non-vent" = "#7EB0B0",     
    "Vent Edge" = "#A9A0B3",     
    "Non-Vent-west" = "#CCB94D"
  )) +
  
  # Labels and theme
  labs(y = "Chao1 diversity", x = "Site", fill = "Site") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, face = "italic"),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(size = 12, angle = 45, hjust = 1),  
        axis.title.y = element_text(size = 16),
        axis.title.x = element_text(size = 16), 
        panel.border = element_rect(fill = "transparent", linewidth = .4), 
        axis.line = element_blank(),
        legend.position = "right",
        legend.title = element_text(face = "bold", size = 14),
  )


violin_chao

rm(Final_path, sponge_phy.cl.rar, ps_sponges_only, metadata, 
   OTU, TAXA, META, otu_counts, chao1_matrix, chao1_values, chao1_df, 
   chao1_data, anova_model, glm_chao1, glm_chao2, sim_res, em_site_chao1, 
   em_site_chao2, gge
)
