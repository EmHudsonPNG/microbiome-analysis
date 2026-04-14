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
sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))


#get metadata structured correctly
metadata <- sample_data(sponge_phy.cl.rar)

# Step 2: Extract the part before the underscore in the SubjectID
metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)
colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Step 3: Update the phyloseq object with the modified metadata
sample_data(sponge_phy.cl.rar) <- metadata

#Objects for code
OTU <- otu_table(sponge_phy.cl.rar)
TAXA <- tax_table(sponge_phy.cl.rar)
META <- sample_data(sponge_phy.cl.rar)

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
shannon_div <- estimate_richness(sponge_phy.cl.rar, measures = "Shannon")

# Turn into a dataframe
shannon_df <- data.frame(
  SampleID = OTU$SampleID,
  Shannon = shannon_div
)

#merge
shannon_data <- left_join(shannon_df, META, by = "SampleID")

# factor conversions
shannon_data$SampleID <- as.factor(shannon_data$SampleID)
shannon_data$Site <- as.factor(shannon_data$Site)
shannon_data$sponge_number <- as.factor(shannon_data$sponge_number)

#visualise
library(ggplot2)
ggplot(shannon_data, aes(x = Site, y = Shannon)) +
  geom_boxplot() +
  geom_point(aes(col = Site), position = position_jitter(width = .1), alpha = .5)

# checking normality
hist(shannon_data$Shannon, main = "Histogram of Shannon Diversity", xlab = "Shannon Index", col = "skyblue", border = "white")

library(ggplot2)
ggplot(shannon_data, aes(x = Shannon, fill = Site)) +
  geom_histogram(alpha = 0.6, position = "identity") +
  facet_wrap(~ Site) +
  theme_minimal() +
  labs(title = "Shannon Diversity Distribution by Site")

qqnorm(shannon_data$Shannon)
by(shannon_data$Shannon, shannon_data$Site, shapiro.test)

#normal at all sites for shnanon


#fit model
library(glmmTMB)

#glm_shannon <- glmmTMB(
#  Shannon ~ Site + (1|sponge_number),
#  data = shannon_data,
#  family = gaussian()
glm_shan_final <- glmmTMB(
  Shannon ~ Site + (1|sponge_number/SampleID),
  data = shannon_data,
  family = gaussian(link = "identity") # This is the default
)
#)

#library(DHARMa)
#simulateResiduals(glm_shannon)%>% plot()

#these are the models hugo wants me to try out

#glm_shannon2 <- glmmTMB(
#  Shannon ~ Site + sponge_number + (1|SampleID),
#  data = shannon_data,
#  family = gaussian()
#)

#glm_shannon3 <- glmmTMB(
 # round(Shannon) ~ Site + (1|Site/sponge_number) + (1|sponge_number/SampleID),# nested
# # data = shannon_data,
#  family = gaussian(link = "log")
#)

#glm_shannon4 <- glmmTMB(
#  Shannon ~ Site + (1|sponge_number:SampleID),#interacting random effects
#  data = shannon_data,
#  family = gaussian()
#)

#glm_shannon5 <- glmmTMB(
#  Shannon ~ Site + (sponge_number/SampleID),
#  data = shannon_data,
#  family = gaussian()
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
qqnorm(residuals(glm_shan_final))
hist(residuals(glm_shan_final))
shapiro.test(residuals(glm_shan_final)) # normal

#checking model fit
library(DHARMa)
sim_res <- simulateResiduals(fittedModel = glm_shan_final)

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

em_site_shannon <- emmeans(glm_shan_final, pairwise ~ Site)
em_site_shannon$contrasts

# Pairwise comparisons between Sites
# Vent - Vent Edge approching significance p=0.07

library(ggeffects)
ggeffect(glm_shan_final, ~Site) %>% plot()

library(ggplot2)
library(ggeffects)

gge_shan <- ggeffect(glm_shan_final, terms = "Site")%>% 
  as_tibble() %>% 
  rename(Site = x) %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))

violin_shannon <- # Prepare predicted values for Shannon
  gge_shan <- ggeffect(glm_shan_final, terms = "Site") %>% 
  as_tibble() %>% 
  rename(Site = x) %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))

# Ensure raw data Site ordering matches
shannon_data$Site <- factor(shannon_data$Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west"))

# Shannon violin plot matching Chao1 style
violin_shannon <- # Prepare predicted values for Shannon
  gge_shan <- ggeffect(glm_shan_final, terms = "Site") %>% 
  as_tibble() %>% 
  rename(Site = x) %>% 
  mutate(Site = factor(Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))

# Ensure raw data Site ordering matches
shannon_data$Site <- factor(shannon_data$Site, levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west"))

# Shannon violin plot matching Chao1 style
violin_shannon <- ggplot(gge_shan, aes(x = Site, y = predicted)) +
  # Violin plot for raw Shannon data
  geom_violin(data = shannon_data, aes(x = Site, y = Shannon, fill = Site), 
              alpha = 0.5, width = 0.8, color = NA, inherit.aes = FALSE) +
  
  # Jittered points for raw data
  geom_jitter(data = shannon_data, aes(x = Site, y = Shannon, color = Site), 
              width = 0.1, alpha = 0.6, inherit.aes = FALSE) +
  
  # Error bars for predicted values
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), size = 0.5) +
  
  # Predicted mean points
  geom_point(size = 3, color = "black") +
  
  # Manual fill colors
  scale_fill_manual(values = c(
    "Vent" = "#FB8072",     
    "Vent Edge" = "#BEBADA",     
    "Non-vent" = "#8DD3C7",     
    "Non-Vent-west" = "#FFDB4D"
  )) +
  scale_color_manual(values = c(
    "Vent" = "#E46E63",     
    "Vent Edge" = "#A9A0B3",     
    "Non-vent" = "#7EB0B0",     
    "Non-Vent-west" = "#CCB94D"
  )) +
  
  # Labels and theme
  labs(y = "Shannon diversity", x = "Site", fill = "Site") +
  theme_classic() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic"),
    plot.title = element_text(face = "bold", size = 14),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16), 
    panel.border = element_rect(fill = "transparent", linewidth = 0.4), 
    axis.line = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 14)
  )

violin_shannon


rm(Final_path, sponge_phy.cl.rar, 
   sponge_phy.cl.rar, metadata, 
   OTU, TAXA, META, shannon_div, 
   shannon_df, shannon_data, anova_model, 
   glm_shannon, glm_shannon2, glm_shannon3, 
   glm_shannon4, glm_shannon5, sim_res, 
   em_site_shannon, gge_shan

)
