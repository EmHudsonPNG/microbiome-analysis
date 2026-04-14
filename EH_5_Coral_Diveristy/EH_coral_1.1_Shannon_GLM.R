
library(ggplot2)
library(tidyverse )
library(microbiome)
library(ape)
library(decontam)
library(vegan)




#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
library(phyloseq)
coral_phy.cl.rar <- readRDS(file.path(Final_path, "coral_phy.cl.rarefied.rds"))


#get metadata structured correctly 

metadata <- sample_data(coral_phy.cl.rar)


colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(coral_phy.cl.rar) <- metadata


#Objects for code 

OTU <- otu_table(coral_phy.cl.rar)
TAXA <- tax_table(coral_phy.cl.rar)
META <- sample_data(coral_phy.cl.rar)


#OTU data to long format 

library(tidyr)
library(dplyr)
library(tibble)

OTU <- as.data.frame(OTU) %>%
  rownames_to_column() %>%
  rename(SampleID = rowname)


head(OTU)





library(vegan)

shannon_div <- estimate_richness(coral_phy.cl.rar, measures = "Shannon")
# Turn into a dataframe
shannon_df <- data.frame(
  SampleID = OTU$SampleID,
  Shannon = shannon_div
)




#merge 

shannon_data <- left_join(shannon_df, META, by = "SampleID")  %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Non-vent")))

# Optional: factor conversions
shannon_data$SampleID <- as.factor(shannon_data$SampleID)
shannon_data$Site <- as.factor(shannon_data$Site)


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




kruskal.test(Shannon ~ Site, data = shannon_data)









#fit model

library(glmmTMB)

glm_shannon <- glmmTMB(
  Shannon ~ Site,
  data = shannon_data,
  family = Gamma(link = "log")
)
summary(glm_shannon)




#checking assumptions - normality
qqnorm(residuals(glm_shannon)) 

hist(residuals(glm_shannon))

shapiro.test(residuals(glm_shannon)) # normal

#checking model fit  
library(DHARMa)

sim_res <- simulateResiduals(fittedModel = glm_shannon)

#check residuals 
plot(sim_res)

# Test for overdispersion
testDispersion(sim_res) #no overdisperison

#uniformity 
testUniformity(sim_res) #no major deviations 

#zero inflation 
testZeroInflation(sim_res) #no zero inflation 


#post hoc 

library(emmeans)

em_site_shannon <- emmeans(glm_shannon, pairwise ~ Site)
em_site_shannon$contrasts   # Pairwise comparisons between Sites


# Vent - Vent Edge approching significance  p=0.07




library(ggeffects)
ggeffect(glm_shannon, ~Site) %>% plot()



library(ggplot2)
library(ggeffects)
gge_shan <- ggeffect(glm_shannon, terms = "Site")%>% 
  as_tibble() %>% 
  rename(Site = x) %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Non-vent")))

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


vent_data <- subset(shannon_data, Site == "Vent")
vent_data




# 1. Remove the outlier sample VCS3
shannon_noVCS3 <- subset(shannon_data, SampleID != "VCS3")

# 2. Re-run GLM (Gamma with log link is appropriate for Shannon)
library(glmmTMB)
glm_shannon_noVCS3 <- glmmTMB(
  Shannon ~ Site,
  data = shannon_noVCS3,
  family = Gamma(link = "log")
)

# 3. Summary of the model
summary(glm_shannon_noVCS3)

# 4. Check DHARMa residuals (optional, to ensure no issues)
library(DHARMa)
sim_res <- simulateResiduals(glm_shannon_noVCS3)
plot(sim_res)
testDispersion(sim_res)

# 5. Estimated marginal means (back-transformed to Shannon scale)
library(emmeans)
em_shannon_noVCS3 <- emmeans(glm_shannon_noVCS3, ~ Site, type = "response")
em_shannon_noVCS3

# 6. Pairwise comparisons
pairs(em_shannon_noVCS3, adjust = "tukey")















rm(Final_path, coral_phy.cl.rar, coral_phy.cl.rar, metadata, OTU, 
   TAXA, META, shannon_div, shannon_df, shannon_data, anova_model, 
   glm_shannon3, sim_res, em_site_shannon, gge_shan)