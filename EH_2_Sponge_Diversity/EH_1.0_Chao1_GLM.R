
#Load path and data 
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))


#Remove inner sponge + edit metadata 
library(phyloseq)
sponge_phy_filtered <- subset_samples(sponge_phy.cl.rar, SampleType != "Sponge inner")

#get metadata structured correctly 
metadata <- sample_data(sponge_phy_filtered)

# Extract the part before the underscore in the SubjectID
metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)
colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Update the phyloseq object with the modified metadata
sample_data(sponge_phy_filtered) <- metadata


#Objects for code 
OTU <- otu_table(sponge_phy_filtered)
TAXA <- tax_table(sponge_phy_filtered)
META <- sample_data(sponge_phy_filtered)


#OTU data to long format 
library(tidyr)
library(dplyr)
library(tibble)
#detach("package:plyr", unload = TRUE)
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
     border = "white") #normal 

qqnorm(chao1_data$chao1)

by(chao1_data$chao1, chao1_data$Site, shapiro.test) #normal 




#fit model
library(glmmTMB)


glm_chao1_final <- glmmTMB(
  chao1 ~ Site + (1|sponge_number/SampleID),
  data = chao1_data,
  family = gaussian(link = "identity") # This is the default
)

glm_chao2_final <- glmmTMB(
  chao1 ~ Site + (1 |sponge_number/SampleID),
  data = chao1_data,
  family = gaussian(link = "log")
)
summary(glm_chao1_final)
summary(glm_chao2_final)
AIC(glm_chao1_final, glm_chao2_final)



library(DHARMa)
simulateResiduals(glm_chao1_final) %>% plot()
sim_res <- simulateResiduals(fittedModel = glm_chao1_final)

# Test for overdispersion
testDispersion(sim_res) # not overdsipersed 

#uniformity 
testUniformity(sim_res) #no major deviations 

#zero inflation 
testZeroInflation(sim_res) #no zero inflation 


#ANOVA - for normally dostributted 
library(car)
Anova(glm_chao2_final, type = "II")


library(emmeans)
#em_site_chao1 <- emmeans(glm_chao1_final, ~ Site) 
#pairs(em_site_chao1, adjust = "tukey")

em_site_chao2 <- emmeans(glm_chao2_final, ~ Site) 
pairs(em_site_chao2, adjust = "tukey", type = 'response')

library(ggeffects)
ggeffect(glm_chao2_final, ~Site) %>% plot(show_data = TRUE)


library(ggplot2)
gge <- ggeffect(glm_chao2_final, terms = "Site") %>% 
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
  geom_violin(data = chao1_data , aes(x = Site, y = chao1, fill = Site), 
              alpha = 0.5, width = 0.8, color = NA, inherit.aes = FALSE) +

  geom_jitter(data = chao1_data, aes(x = Site, y = chao1, color = Site), 
              width = 0.1, alpha = 0.6, inherit.aes = FALSE) +
  
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), size = 0.5)+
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
            axis.text.x = element_text(size = 12, angle = 45, hjust = 1),  # makes x-axis text bigger
            axis.title.y = element_text(size = 16),
            axis.title.x = element_text(size = 16), 
            panel.border = element_rect(fill = "transparent", linewidth = .4), 
            axis.line = element_blank(),
            legend.position = "right",
            legend.title = element_text(face = "bold", size = 14),
  )
violin_chao

rm(Final_path, sponge_phy.cl.rar, sponge_phy_filtered, metadata, 
   OTU, TAXA, META, otu_counts, chao1_matrix, chao1_values, chao1_df, 
   chao1_data, anova_model, glm_chao1, glm_chao2, sim_res, em_site_chao1, 
   em_site_chao2, gge
)
