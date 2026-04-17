

library(ggplot2)
library(tidyverse)
library(microbiome)
library(ape)
library(decontam)
library(vegan)
library(phyloseq)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(ggeffects)
library(tidyr)
library(dplyr)
library(tibble)

# Load path and data
Final_path <- "/Users/gj21257/Documents/MScR/Kimbe Data/Narage Organisms 16s- Em/Objects for R"
list.files(Final_path)

sponge_phy.cl.rar <- readRDS(file.path(Final_path, "sponge_no_inner_phy.cl.r.rds"))

# Get metadata structured correctly
metadata <- sample_data(sponge_phy.cl.rar)

# Extract sponge number
metadata$sponge_number <- sub("\\_.*$", "", metadata$SubjectID)
colnames(metadata)[colnames(metadata) == "SubjectID"] <- "SampleID"

# Update phyloseq object
sample_data(sponge_phy.cl.rar) <- metadata

# Objects for code
OTU  <- otu_table(sponge_phy.cl.rar)
TAXA <- tax_table(sponge_phy.cl.rar)
META <- sample_data(sponge_phy.cl.rar)

# OTU to long format
OTU <- as.data.frame(OTU) %>%
  rownames_to_column() %>%
  rename(SampleID = rowname) %>%
  mutate(SampleID = gsub("\\.", "_", SampleID))

head(OTU)

# Shannon diversity
shannon_div <- estimate_richness(sponge_phy.cl.rar, measures = "Shannon")

# Turn into dataframe
shannon_df <- data.frame(
  SampleID = OTU$SampleID,
  Shannon  = shannon_div
)

# Merge with metadata
shannon_data <- left_join(shannon_df, META, by = "SampleID")

# Factor conversions + ORDERING FIX
shannon_data$SampleID <- as.factor(shannon_data$SampleID)
shannon_data$sponge_number <- as.factor(shannon_data$sponge_number)

shannon_data$Site <- factor(
  shannon_data$Site,
  levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")
)

# Visualise
ggplot(shannon_data, aes(x = Site, y = Shannon)) +
  geom_boxplot() +
  geom_point(aes(col = Site), position = position_jitter(width = 0.1), alpha = 0.5)

# Normality checks
hist(shannon_data$Shannon,
     main = "Histogram of Shannon Diversity",
     xlab = "Shannon Index",
     col = "skyblue",
     border = "white")

ggplot(shannon_data, aes(x = Shannon, fill = Site)) +
  geom_histogram(alpha = 0.6, position = "identity") +
  facet_wrap(~ Site) +
  theme_minimal() +
  labs(title = "Shannon Diversity Distribution by Site")

qqnorm(shannon_data$Shannon)
by(shannon_data$Shannon, shannon_data$Site, shapiro.test)

# Fit model
glm_shan_final <- glmmTMB(
  Shannon ~ Site + (1 | sponge_number / SampleID),
  data = shannon_data,
  family = gaussian(link = "identity")
)

# Assumptions
qqnorm(residuals(glm_shan_final))
hist(residuals(glm_shan_final))
shapiro.test(residuals(glm_shan_final))

sim_res <- simulateResiduals(fittedModel = glm_shan_final)
plot(sim_res)
testDispersion(sim_res)
testUniformity(sim_res)
testZeroInflation(sim_res)

library(car)
Anova(glm_shan_final, type = "II")


# Post hoc
em_site_shannon <- emmeans(glm_shan_final, pairwise ~ Site)
em_site_shannon$contrasts

# Predicted values
gge_shan <- ggeffect(glm_shan_final, terms = "Site") %>%
  as_tibble() %>%
  rename(Site = x) %>%
  mutate(Site = factor(Site,
                       levels = c("Vent", "Vent Edge", "Non-vent", "Non-Vent-west")))

# Violin plot
violin_shannon1 <- ggplot(gge_shan, aes(x = Site, y = predicted)) +
  geom_violin(
    data = shannon_data,
    aes(x = Site, y = Shannon, fill = Site),
    alpha = 0.5, width = 0.8, color = NA, inherit.aes = FALSE
  ) +
  geom_jitter(
    data = shannon_data,
    aes(x = Site, y = Shannon, color = Site),
    width = 0.1, alpha = 0.6, inherit.aes = FALSE
  ) +
  geom_linerange(aes(ymin = conf.low, ymax = conf.high), size = 0.5) +
  geom_point(size = 3, color = "black") +
  scale_fill_manual(values = c(
    "Vent"          = "#FB8072",
    "Vent Edge"     = "#BEBADA",
    "Non-vent"      = "#8DD3C7",
    "Non-Vent-west" = "#FFDB4D"
  )) +
  scale_color_manual(values = c(
    "Vent"          = "#E46E63",
    "Vent Edge"     = "#A9A0B3",
    "Non-vent"      = "#7EB0B0",
    "Non-Vent-west" = "#CCB94D"
  )) +
  labs(y = "Shannon diversity", x = "Site", fill = "Site") +
  theme_classic() +
  theme(
    axis.text.y   = element_text(size = 10, face = "italic"),
    plot.title    = element_text(face = "bold", size = 14),
    axis.text.x   = element_text(size = 12, angle = 45, hjust = 1),
    axis.title.y  = element_text(size = 16),
    axis.title.x  = element_text(size = 16),
    panel.border  = element_rect(fill = "transparent", linewidth = 0.4),
    axis.line     = element_blank(),
    legend.position = "right",
    legend.title  = element_text(face = "bold", size = 14)
  )

violin_shannon1


rm(Final_path, sponge_phy.cl.rar, 
   sponge_phy.cl.rar, metadata, 
   OTU, TAXA, META, shannon_div, 
   shannon_df, shannon_data, anova_model, 
   glm_shannon, glm_shannon2, glm_shannon3, 
   glm_shannon4, glm_shannon5, sim_res, 
   em_site_shannon, gge_shan
   
)