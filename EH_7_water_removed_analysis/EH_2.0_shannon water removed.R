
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





library(vegan)

shannon_div <- estimate_richness(ps_sponges_only, measures = "Shannon")
# Turn into a dataframe
shannon_df <- data.frame(
  SampleID = OTU$SampleID,
  Shannon = shannon_div
)




#merge 

shannon_data <- left_join(shannon_df, META, by = "SampleID")  %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))
shannon_data <- shannon_data %>%
  filter(!is.na(Site))
# Optional: factor conversions
shannon_data$SampleID <- as.factor(shannon_data$SampleID)
shannon_data$Site <- as.factor(shannon_data$Site)
shannon_data$sponge_number <- as.factor(shannon_data$sponge_number)


#visualise 

library(ggplot2)

ggplot(shannon_data, aes(x = Site, y = Shannon)) +
  geom_boxplot() +
  geom_point(aes(col = Site), position = position_jitter(width = .1), alpha = .5)



# checking normality 

hist(shannon_data$Shannon, 
     main = "Histogram of Shannon Diversity", 
     xlab = "Shannon Index", 
     col = "skyblue", 
     border = "white")

library(ggplot2)

ggplot(shannon_data, aes(x = Shannon, fill = Site)) +
  geom_histogram(alpha = 0.6, position = "identity") +
  facet_wrap(~ Site) +
  theme_minimal() +
  labs(title = "Shannon Diversity Distribution by Site")

qqnorm(shannon_data$Shannon)
by(shannon_data$Shannon, shannon_data$Site, shapiro.test) #normal at all sites for shnanon 


#ANOVA - for normally dostributted 
anova_model <- aov(Shannon ~ Site, data = shannon_data)
summary(anova_model)


TukeyHSD(anova_model)





#fit model

library(glmmTMB)

#glm_shannon <- glmmTMB(
#  Shannon ~ Site + (1|sponge_number),
#  data = shannon_data,
#  family = gaussian()
#)

#library(DHARMa)
#simulateResiduals(glm_shannon)%>% plot()

#these are the models hugo wants me to try out 
#glm_shannon2 <- glmmTMB(
# Shannon ~ Site + sponge_number + (1|SampleID),
# data = shannon_data,
# family = gaussian()
#)

glm_shannon3 <- glmmTMB(
  Shannon ~ Site + (1|Site/sponge_number),# nested 
  data = shannon_data,
  family = gaussian(link = "log")
)

#glm_shannon4 <- glmmTMB(
# Shannon ~ Site + (1|sponge_number:SampleID),#interacting random effects 
# data = shannon_data,
# family = gaussian()
#)


#glm_shannon5 <- glmmTMB(
# Shannon ~ Site + (sponge_number/SampleID),
# data = shannon_data,
# family = gaussian()
#)

#library(MuMIn)
#AIC(glm_shannon, glm_shannon2, )

#emmeans(glm_shannon, pairwise~Site)
#emmeans(glm_shannon2, pairwise~Site)

#install.packages("ggeffects")
#library(ggeffects)

#ggpredict(glm_shannon2, ~Site) %>% plot
#ggeffects(glm_shannon2, ~Site) %>% plot




#checking assumptions - normality
qqnorm(residuals(glm_shannon3)) 

hist(residuals(glm_shannon3))

shapiro.test(residuals(glm_shannon3)) # normal

#checking model fit  
library(DHARMa)

sim_res <- simulateResiduals(fittedModel = glm_shannon3)

#check residuals 
plot(sim_res)

# Test for overdispersion
testDispersion(sim_res) #no overdisperison

#uniformity 
testUniformity(sim_res) #no major deviations 

#zero inflation 
testZeroInflation(sim_res) #no zero inflation 

library(car)
Anova(glm_shannon3, type = "II")

#post hoc 

library(emmeans)

em_site_shannon <- emmeans(glm_shannon3, pairwise ~ Site)
em_site_shannon$contrasts   # Pairwise comparisons between Sites






library(ggeffects)
ggeffect(glm_shannon3, ~Site) %>% plot()



library(ggplot2)
library(ggeffects)
gge_shan <- ggeffect(glm_shannon3, terms = "Site")%>% 
  as_tibble() %>% 
  rename(Site = x) %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))

violin_shannon <- ggplot(gge_shan, aes(x = Site, y = predicted)) +
  # Violin plot for raw data
  geom_violin(data = shannon_data, aes(x = Site, y = Shannon, fill = Site), 
              alpha = 0.5, width = 0.8, color = NA, inherit.aes = FALSE) +
  
  # Error bars for predicted values
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), size = 0.5)+
  geom_jitter(data = shannon_data, aes(x = Site, y = Shannon, color = Site), 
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
  labs(y = "Shannon diversity", x = "Site", fill = "Site") +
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
violin_shannon

rm(Final_path, sponge_phy.cl.rar, water_phy, rare_depth, 
   ps_sponges_only, merged_ps, ps_cl, ps_clean, otu, taxa, 
   meta, ps_water, ps_sponge, otus_in_water, 
   otus_in_sponges, otus_to_keep, metadata, 
   OTU, TAXA, META, shannon_div, shannon_df, shannon_data, anova_model, 
   glm_shannon3, sim_res, em_site_shannon, gge_shan)
