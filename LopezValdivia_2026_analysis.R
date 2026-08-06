#######################################################################################
#                                                                                     #
#   Lopez-Valdivia et al 2026                                                         #
#   Root phenotypic plasticity improves yield stability                               #
#   when directed toward an adaptive integrated phenotype                             #
#                                                                                     #
#   This script will extract the data, normalized it, calculate plasticity metrics    #
#   (RDPI, MM, AMMI), run a feature discovery pipeline to find the optimal phenotype  #
#   and once it is found, it will calculate the Phenotypic distance to the optimum    #
#                                                                                     #
#                                                                                     #
#######################################################################################

# load libraries
library('tidyverse')
library('svglite')
library(ggpubr)

# Set working directory
setwd("~/OneDrive - The Pennsylvania State University/OneDrive/IPK/Widiv_maize/Root_plasticity")

# Load data
all = read.csv("Maize_ALL_v5.csv") %>% mutate(species = "Maize") %>% mutate(genotype = str_replace_all(genotype, "_", "-"))
all_barley = read.csv("Barley_ALL_v5.csv") %>% mutate(species = "Barley") %>% filter(medmetva_mm2 < .02)

all_species = rbind(all, all_barley)

all %>%
  pivot_longer(cols = c(biomass_g:medmetva_mm2), names_to = "phenotypes", values_to = "value") -> all2

all2$treatment = factor(all2$treatment, levels = c("HN", "LN", "WW", "WS"))

#########################################
#  Adding data from:                    #
#           South Africa  (maize)       #
#           Arizona   (maize)           #
#           Germany (barley)            #
#########################################
# scaling maize 
all_species %>%
  filter(species == "Maize") %>%
  group_by(env, year, treatment, genotype) %>%
  summarize(across(c(biomass_g:medmetva_mm2), ~mean(.x, na.rm = TRUE))) %>%
  select(env, year, treatment, genotype) -> names_tags

all_species %>%
  filter(species == "Maize") %>%
  group_by(env, year, treatment, genotype) %>%
  summarize(across(c(biomass_g:medmetva_mm2), ~mean(.x, na.rm = TRUE))) %>%
  ungroup() %>%
  select(biomass_g:medmetva_mm2) %>%
  mutate(across(everything(), ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) -> scaled_data # scale from 0 to 1

scaled_final_maize = cbind(names_tags, scaled_data) %>% mutate(species = "Maize")

# scaling barley
all_species %>%
  filter(species == "Barley") %>%
  group_by(env, year, treatment, genotype) %>%
  summarize(across(c(biomass_g:medmetva_mm2), ~mean(.x, na.rm = TRUE))) %>%
  select(env, year, treatment, genotype) -> names_tags

all_species %>%
  filter(species == "Barley") %>%
  group_by(env, year, treatment, genotype) %>%
  summarize(across(c(biomass_g:medmetva_mm2), ~mean(.x, na.rm = TRUE))) %>%
  ungroup() %>%
  select(biomass_g:medmetva_mm2) %>%
  mutate(across(everything(), ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) -> scaled_data # normalize from 0 to 1

scaled_final_barley = cbind(names_tags, scaled_data) %>% mutate(species = "Barley")

# Scaled all
scaled_final_all_species = rbind(scaled_final_maize, scaled_final_barley)

# Violin plots to check distributions of scaled data
scaled_final_all_species %>%
  pivot_longer(cols = c(biomass_g:medmetva_mm2), names_to = "phenotypes", values_to = "value") -> scaled_final_all_species_violin

scaled_final_all_species_violin$treatment = factor(scaled_final_all_species_violin$treatment, levels = c("HN", "LN", "WW", "WS"))


scaled_final_all_species_violin %>%
  ggplot(aes(x=treatment , y=value, fill=env)) +
  geom_violin(trim=FALSE,alpha=.5)+
  geom_jitter(aes(color = env), shape=16, position=position_jitter(0.2),alpha=.5, size=1)+
  geom_boxplot(alpha=.5)+
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))+
  facet_wrap(~phenotypes)



# making a list with the tags that have less than 30% CV
all_species %>%
  mutate(treatment = case_when(treatment %in% c("WS","LN") ~"stress",
                               treatment %in% c("WW","HN") ~"control")) %>%
  group_by(env, year, treatment, genotype) %>%
  summarize(CV = sd(yield_g)/mean(yield_g)) %>%
  mutate(tag = paste(env,year,genotype, treatment, sep="_")) %>%
  filter(CV < .3) %>%
  pull(tag) -> CV_names


# Calculating the RDPI
scaled_final_all_species %>%
  mutate(treatment = case_when(treatment %in% c("WS","LN") ~"stress",
                               treatment %in% c("WW","HN") ~"control")) %>%
  pivot_longer(cols = c(biomass_g:medmetva_mm2), names_to = "phenotypes", values_to = "value") %>%
  pivot_wider(names_from = treatment, values_from = value) %>%
  mutate(RDPI = (abs(control-stress))/(control+stress)) %>%
  pivot_longer(cols=(control:stress), names_to="treatment",values_to="value") %>%
  pivot_wider(names_from = phenotypes, values_from = c(RDPI,value), names_glue = "{phenotypes}_{.value}") %>%
  mutate(tag = paste(env,year,genotype, treatment, sep="_")) %>%
  select(tag, env:medmetva_mm2_RDPI,yield_g_value) %>%
  #filter(tag %in% CV_names) %>% # include filter of < 30% of CV
  mutate(RDPI_all = rowSums(abs(across(angle_degrees_RDPI:medmetva_mm2_RDPI )))) %>%
  mutate(ideotype = case_when(angle_degrees_RDPI > .2 & bf_branches.cm_RDPI < -.2  ~ "SCD", #& bf_branches.cm_RDPI < -.2
                              angle_degrees_RDPI < -.2 & bf_branches.cm_RDPI > .2~ "TSF", # & bf_branches.cm_RDPI > .2
                              TRUE ~ "others")) %>%  # This line handles all other cases
  mutate(yield_g_RDPI_duplicate = yield_g_RDPI) %>%
  pivot_longer(cols = c(biomass_g_RDPI:medmetva_mm2_RDPI), names_to = "phenotypes", values_to = "RDPI") -> RDPI_all_new

# Calculating the RDPI without absolute values
scaled_final_all_species %>%
  mutate(treatment = case_when(treatment %in% c("WS","LN") ~"stress",
                               treatment %in% c("WW","HN") ~"control")) %>%
  pivot_longer(cols = c(biomass_g:medmetva_mm2), names_to = "phenotypes", values_to = "value") %>%
  pivot_wider(names_from = treatment, values_from = value) %>%
  mutate(RDPI = (control-stress)/(control+stress)) %>%
  pivot_longer(cols=(control:stress), names_to="treatment",values_to="value") %>%
  pivot_wider(names_from = phenotypes, values_from = c(RDPI,value), names_glue = "{phenotypes}_{.value}") %>%
  mutate(tag = paste(env,year,genotype, treatment, sep="_")) %>%
  select(tag, env:medmetva_mm2_RDPI,yield_g_value) %>%
  #filter(tag %in% CV_names) %>% # include filter of < 30% of CV
  mutate(RDPI_all = rowSums(abs(across(angle_degrees_RDPI:medmetva_mm2_RDPI )))) %>%
  mutate(ideotype = case_when(angle_degrees_RDPI > .2 & bf_branches.cm_RDPI < -.2  ~ "SCD", #& bf_branches.cm_RDPI < -.2
                              angle_degrees_RDPI < -.2 & bf_branches.cm_RDPI > .2~ "TSF", # & bf_branches.cm_RDPI > .2
                              TRUE ~ "others")) %>%  # This line handles all other cases
  mutate(yield_g_RDPI_duplicate = yield_g_RDPI) %>%
  pivot_longer(cols = c(biomass_g_RDPI:medmetva_mm2_RDPI), names_to = "phenotypes", values_to = "RDPI") -> RDPI_all_not_absolute

# Plot: Independent traits vs yield RDPI
RDPI_all_new %>%
  mutate(tag = paste(env,year, sep = "_")) %>%
  ggplot(aes(x=RDPI, y=yield_g_RDPI_duplicate)) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "RDPI individual", y = "yield RDPI") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))+
  facet_wrap(~phenotypes)

# Fig S5
# Plot: Added root plasticity vs yield RDPI (by Environment and year)
RDPI_all_new %>%
  filter(phenotypes == "yield_g_RDPI") %>%
  filter(!(env == "SA" & RDPI > .5)) %>% # filter the 2 outliers from the South Africa environment. 
  filter(env != "SA") %>%
  mutate(species = factor(species, levels = c("Maize","Barley"))) %>%
  mutate(treatment = factor(treatment, levels = c("control","stress"))) %>%
  #filter(treatment == "stress") %>%
  #filter(yield_g_RDPI_duplicate > 0) %>% # filter for removing the lines where yield is better in control compared to stress
  ggplot(aes(x=RDPI_all  , y=yield_g_value )) +
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson", size =7) +  
  labs(x = "Root system RDPI", y = "Normalized yield") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_grid(vars(species), vars(treatment))

# Fig 2
# Plot: Added root plasticity vs yield RDPI (all) Fig 2
RDPI_all_new %>%
  filter(phenotypes == "yield_g_RDPI") %>%
  filter(!(env == "SA" & RDPI > .5)) %>% # filter the 2 outliers from the South Africa environment. 
  #filter(yield_g_RDPI_duplicate > 0) %>% # filter for removing the lines where yield is better in control compared to stress
  mutate(RDPI = RDPI * -1) %>% # Transform yield plasticity into yield stability by multiplying yield stability by -1
  ggplot(aes(x=RDPI_all  , y=RDPI, color = species)) + #, color=ideotype
  geom_point(alpha =.2, size =3, shape=16) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.1,  hjust = 1) +
  labs(x = "Root system RDPI ", y = "Yield stability (RDPI * -1)") +
  scale_color_manual(values = c(
    "Barley"       = "#E41A1C", 
    "Maize"        = "#377EB8"))+
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size =20),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig1a
print(Fig1a)

# Plot: Added root plasticity vs yield (normalized)
RDPI_all_new %>%
  filter(phenotypes == "yield_g_RDPI") %>%
  filter(env != "SA") %>% # filter the 2 outliers from the South Africa environment. 
  #filter(yield_g_RDPI_duplicate > 0) %>% # filter for removing the lines where yield is better in control compared to stress
  ggplot(aes(x=RDPI_all  , y=yield_g_value, color=treatment)) +
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root System RDPI", y = "Scaled Yield") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_grid(vars(env),vars(year))




RDPI_all_new %>%
  filter(!(env == "SA" & RDPI > .5)) %>% # filter the 2 outliers from the South Africa environment.
  ungroup() %>%
  mutate(model = "RDPI") %>%
  mutate(species = case_when(species == "Maize" ~ "Maize",
                             species == "Barley" ~ "Barley")) %>%
  select(phenotype = phenotypes, genotype, plasticity = RDPI, model, species) -> maize_barley_RDPI


#########################################
#       Ploting all                     #
#########################################

# Merging all species 
all_species %>%
  group_by(env, year, treatment, genotype, species) %>%
  summarize(across(c(biomass_g:medmetva_mm2), ~mean(.x, na.rm = TRUE))) %>%
  mutate(across(yield_g:medmetva_mm2, as.numeric)) %>%
  filter(env != "SA")-> all_species_complete

# Counting the genotype number 
all_species_complete %>%
  group_by(species, genotype) %>%
  summarise(mean(yield_g)) %>%
  count(species)

# Calculating the biomass reduction for all crops
all_species_complete %>%
  group_by(species, treatment) %>%
  summarise(mean_yield = mean(yield_g, na.rm = TRUE)) %>%
  drop_na() %>%
  pivot_wider(names_from = treatment, values_from = mean_yield) %>%
  mutate(percentaje_reduction = round(100 - ((WS * 100) / WW), 2)) -> Percentaje_reduction_all_species

# ploting the biomass percentage for all crops
Percentaje_reduction_all_species %>%
  mutate(species = factor(species, levels = c("Maize", "Barley"))) %>%
  ggplot(aes(x=species, y=percentaje_reduction)) +
  geom_bar(stat="identity", fill="steelblue")+
  geom_text(aes(label=percentaje_reduction), vjust=1.6, color="white", size=5)+
  labs(x = "", y = "Yield percentage reduction (%)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))




# Violin plot with not scaled data for comparision 
all_species_complete$treatment = factor(all_species_complete$treatment, levels = c("HN", "LN", "WW", "WS"))

all_species_complete %>%
  pivot_longer(cols = yield_g:medmetva_mm2 , names_to = "phenotypes", values_to = "value") %>%
  mutate(phenotypes = case_when(phenotypes == "yield_g" ~ "Yield_g",
                                phenotypes == "angle_degrees" ~ "RA_degrees",
                                phenotypes == "bf_branches.cm" ~ "LRBF_branches.cm",
                                phenotypes == "ll_mm" ~ "LL_mm",
                                phenotypes == "rxsa_mm2" ~ "RXSA_mm2",
                                phenotypes == "rca_." ~ "RCA_%",
                                phenotypes == "ccs_um2" ~ "CCS_um2",
                                phenotypes == "ccfn_count" ~ "CCFN_count",
                                phenotypes == "nometv_count" ~ "NMXV_count",
                                phenotypes == "medmetva_mm2" ~ "MXA_mm2")) %>%
  mutate(phenotypes = factor(phenotypes, levels = c("RA_degrees", "LRBF_branches.cm","LL_mm","RXSA_mm2","RCA_%","CCS_um2","CCFN_count", "NMXV_count", "MXA_mm2","Yield_g"))) %>%
  mutate(species = factor(species, levels = c("Maize", "Barley"))) %>%
  ggplot(aes(x=treatment , y=value, fill=species)) +
  geom_violin(trim=FALSE,alpha=.5)+
  geom_jitter(aes(color = species), shape=16, position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9),alpha=.5, size=1)+
  geom_boxplot(alpha=.5)+
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size =20),
        strip.text.x = element_text(size = 20),
        strip.text.y = element_text(size = 20),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~phenotypes, scales = "free", ncol = 3)

#########################################
#      Scaled data                      #
#########################################

all_species_complete %>%
  filter(medmetva_mm2 > -300) %>%
  group_by(species) %>%
  mutate(across(yield_g:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  mutate(env = case_when(env == "AZ" ~ "Arizona",
                         env == "GER" ~ "Germany",
                         TRUE ~ env )) -> all_of_all_normalized

# Violin plot with not scaled data for comparision 
all_of_all_normalized$treatment = factor(all_of_all_normalized$treatment, levels = c("HN", "LN", "WW", "WS"))

all_of_all_normalized %>%
  pivot_longer(cols = yield_g:medmetva_mm2 , names_to = "phenotypes", values_to = "Scaled_value") %>%
  mutate(phenotypes = case_when(phenotypes == "yield_g" ~ "Yield",
                                phenotypes == "angle_degrees" ~ "RA",
                                phenotypes == "bf_branches.cm" ~ "LRBF",
                                phenotypes == "ll_mm" ~ "LL",
                                phenotypes == "rxsa_mm2" ~ "RXSA",
                                phenotypes == "rca_." ~ "RCA",
                                phenotypes == "ccs_um2" ~ "CCS",
                                phenotypes == "ccfn_count" ~ "CCFN",
                                phenotypes == "nometv_count" ~ "NMXV",
                                phenotypes == "medmetva_mm2" ~ "MXA")) %>%
  mutate(phenotypes = factor(phenotypes, levels = c("RA", "LRBF","LL","RXSA","RCA","CCS","CCFN", "NMXV", "MXA","Yield"))) %>%
  ggplot(aes(x=treatment , y=Scaled_value, fill=species)) +
  geom_violin(trim=FALSE,alpha=.5)+
  geom_jitter(aes(color = species), shape=16, position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.9),alpha=.5, size=1)+
  geom_boxplot(alpha=.5)+
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 20),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size =20),
        strip.text.x = element_text(size = 20),
        strip.text.y = element_text(size = 20),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))+
  facet_wrap(~phenotypes, scales = "free", ncol = 3)



#########################################
#      Making Steep Cheap and Deep      #
#       for validation of previous      #
#         results                       #
#########################################



# Data set for Maize, Barley
# By Single Plant
all_of_all_normalized %>%
  pivot_longer(cols = angle_degrees:medmetva_mm2, names_to = "phenotypes", values_to = "value") %>%
  #filter(treatment == "WS") %>%
  ggplot(aes(x=value, y=yield_g, color=treatment)) + #, color=treatment
  geom_point(alpha =.1) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson", size = 7) +  
  labs(x = "Normalized root phenotypic value", y = "Normalized yield") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size =20),
        strip.text.x = element_text(size = 20),
        strip.text.y = element_text(size = 20),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~phenotypes)


# Data set for Maize, Barley
# By Genotype
all_of_all_normalized %>%
  pivot_longer(cols = angle_degrees:medmetva_mm2, names_to = "phenotypes", values_to = "value") %>%
  #filter(treatment == "WS") %>%
  group_by(treatment, phenotypes, genotype) %>%
  #filter(species == "Rice") %>%
  summarise(mean_value = mean(value,  na.rm = TRUE), mean_yield = mean(yield_g ,  na.rm = TRUE)) %>%
  ggplot(aes(x=mean_value, y=mean_yield, color=treatment)) + #, color=treatment
  geom_point(alpha =.1) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson", size = 7) +  
  labs(x = "Normalized root phenotypic value", y = "Normalized yield", title="All Species") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size =20),
        strip.text.x = element_text(size = 20),
        strip.text.y = element_text(size = 20),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~phenotypes)



# Figure S4
# Data set for Maize and Barley
scaled_final_all_species %>%
  pivot_longer(cols = angle_degrees:medmetva_mm2, names_to = "phenotypes", values_to = "value") %>%
  #filter(species == "Maize") %>%
  filter(treatment %in% c("WS")) %>%
  #filter(treatment == "WS") %>%
  mutate(phenotypes = case_when(phenotypes == "angle_degrees" ~ "RA",
                               phenotypes == "bf_branches.cm" ~ "LRBF",
                               phenotypes == "ll_mm" ~ "LL",
                               phenotypes == "rxsa_mm2" ~ "RXSA",
                               phenotypes == "rca_." ~ "RCA",
                               phenotypes == "ccs_um2" ~ "CCS",
                               phenotypes == "ccfn_count" ~ "CCFN",
                               phenotypes == "nometv_count" ~ "NMXV",
                               phenotypes == "medmetva_mm2" ~ "MXA")) %>%
  mutate(phenotypes = factor(phenotypes, levels = c("RA", "LRBF","LL","RXSA","RCA","CCS","CCFN", "NMXV", "MXA"))) %>%
  ggplot(aes(x=value, y=yield_g, color=species)) + #, color=treatment , color=species
  geom_point(alpha =.1) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")), method = "pearson", size = 7)+
  #stat_cor(method = "pearson", size = 7) +  
  labs(x = "Normalized root phenotypic value", y = "Normalized yield") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 20),
        axis.title.x = element_text(size = 20),
        legend.title = element_blank(),
        legend.text = element_text(size =20),
        strip.text.x = element_text(size = 20),
        strip.text.y = element_text(size = 20),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~phenotypes)


########################################
#           Mixed Linear   models      #
#       for yield stability            #
########################################

########################################################
# Iterating the Mixed models for all traits            #
#                   Maize                              #
########################################################

library(tidyverse)
library(lme4)
library(emmeans)

# Get genotype names
all %>%
  select(yield_g:medmetva_mm2) %>%
  names() -> phenotype_names

# Function to scale the data
min_max_norm <- function(x) {
  return((x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
}

# Filtering data (removing the South Africa data)
all %>%
  mutate(across(
    .cols = c(biomass_g:medmetva_mm2),
    .fns = min_max_norm)) %>%
  #filter(treatment == "WW") %>% # analyze the yield stability without stress environment
  filter(env == "AZ") -> all_maize_clean

# Function to calculare the Slope of the Finlay-Wilkinson model for all the root traits

run_stability_analysis <- function(data, phenotype_col_name) {
  # This tells R to treat the string 'phenotype_col_name' as a column name.
  phenotype_col <- sym(phenotype_col_name) # Convert string to a symbol
  
  # Calculate Environmental Indexes (using `!!` to unquote the symbol)
  environment_indexes <- data %>%
    #filter(env == "AZ") %>%
    mutate(env_ID = paste(env, year, treatment, sep = "_")) %>%
    group_by(env_ID) %>%
    # Use !!phenotype_col to correctly reference the column
    summarize(env_index = mean(!!phenotype_col, na.rm = TRUE), .groups = "drop")
  
  # Join and Prepare MM_data
  MM_data <- data %>%
    #filter(env == "AZ") %>%
    mutate(env_ID = paste(env, year, treatment, sep = "_")) %>%
    left_join(environment_indexes, by = "env_ID") %>%
    mutate(tag = paste(env, year, genotype, treatment, sep = "_")) %>%
    # Select specific columns, including the phenotype column
    select(tag, genotype, rep, env_ID, env_index, !!phenotype_col)
  
  # Define and Run the Mixed Model
  # The formula must be constructed dynamically (e.g., as a string then converted to a formula)
  # to correctly place the variable name on the LHS.
  model_formula <- as.formula(paste(phenotype_col_name, "~ genotype * env_index + (1 | env_ID)"))
  
  stability_model <- lmer(model_formula, data = MM_data, REML = TRUE)
  
  # Get Slopes using emtrends
  emtrends_results <- emtrends(stability_model, specs = ~ genotype, var = "env_index")
  
  # Final Data Preparation
  final_plasticity <- as_tibble(emtrends_results) %>%
    mutate(
      plasticity = case_when(
        asymp.LCL < 0 ~ "non_significant",
        asymp.LCL >= 0 ~ "significant"
      ),
      phenotype = phenotype_col_name # Add the phenotype name for tracking
    ) %>%
    rename(slope = env_index.trend) %>%
    select(phenotype, genotype, slope, plasticity)
  
  return(final_plasticity)
}

# Iterate the Function and Combine Results

# Use purrr::map_dfr to run the function for every phenotype and combine results
final_results_df <- phenotype_names %>%
  map_dfr(~ run_stability_analysis(all_maize_clean, .x))

# Print the final combined results
print(final_results_df)

# Plotting the results 

final_results_df %>% 
  filter(phenotype == "yield_g") %>%
  select(genotype, yield_slope_duplicate = slope)  -> slope_yield

final_results_df %>%
  left_join(slope_yield, by='genotype') %>%
  filter(plasticity == "significant") %>%
  ggplot(aes(x=slope, y=yield_slope_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (slope)", y = "Yield plasticity (slope)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free') 

final_results_df %>%
  left_join(slope_yield, by='genotype') %>%
  filter(plasticity == "significant") %>%
  select(phenotype, genotype, plasticity = slope) %>%
  mutate(model = "MM") %>%
  mutate(species = "Maize") -> maize_MM



# End of iteration of mixed models for maize 
########################################################

########################################################
# Iterating the Mixed models for all traits            #
#                   Barley                             #
########################################################

# Your initial setup (assuming 'all' dataframe is loaded)
all_barley %>%
  select(yield_g:medmetva_mm2) %>%
  names() -> phenotype_names

all_barley %>%
  mutate(across(
    .cols = c(biomass_g:medmetva_mm2),
    .fns = min_max_norm)) -> barley_clean

# Iterate the Function and Combine Results 

# Use purrr::map_dfr to run the function for every phenotype and combine results
final_results_df_barley <- phenotype_names %>%
  # .x is the current phenotype name (e.g., "yield_g")
  map_dfr(~ run_stability_analysis(barley_clean, .x))

# Print the final combined results
print(final_results_df_barley)

# Plotting the results 

final_results_df_barley %>% 
  filter(phenotype == "yield_g") %>%
  select(genotype, yield_slope_duplicate = slope)  -> slope_yield

final_results_df_barley %>%
  left_join(slope_yield, by='genotype') %>%
  filter(plasticity == "significant") %>%
  ggplot(aes(x=slope, y=yield_slope_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (slope)", y = "Yield plasticity (slope)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free')

final_results_df_barley %>%
  left_join(slope_yield, by='genotype') %>%
  filter(plasticity == "significant") %>%
  select(phenotype, genotype, plasticity = slope) %>%
  mutate(model = "MM") %>%
  mutate(species = "Barley") -> barley_MM

# End of iteration of mixed models for Barley
########################################################

# Combining data for maize and barley
final_results_df %>% 
  mutate(species = "Maize") %>%
  pivot_wider(names_from = phenotype, values_from = slope) %>%
  mutate(across(
    .cols = c(yield_g:medmetva_mm2),
    .fns = min_max_norm)) %>%
  pivot_longer(cols = c(yield_g:medmetva_mm2), names_to = "phenotype", values_to = "slope") -> maize_slope

final_results_df_barley %>%
  mutate(species = "Barley") %>%
  pivot_wider(names_from = phenotype, values_from = slope) %>%
  mutate(across(
    .cols = c(yield_g:medmetva_mm2),
    .fns = min_max_norm)) %>%
  pivot_longer(cols = c(yield_g:medmetva_mm2), names_to = "phenotype", values_to = "slope") -> barley_slope

slope_maize_barley = rbind(maize_slope, barley_slope)

slope_maize_barley %>% 
  filter(phenotype == "yield_g") %>%
  select(genotype, yield_slope_duplicate = slope)  -> slope_yield_maize_barley

slope_maize_barley %>%
  left_join(slope_yield_maize_barley, by='genotype') %>%
  filter(!(is.na(yield_slope_duplicate))) %>%
  filter(plasticity == "significant") %>%
  ggplot(aes(x=slope, y=yield_slope_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (slope)", y = "Yield plasticity (slope)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free')

slope_maize_barley %>%
  left_join(slope_yield_maize_barley, by='genotype') %>%
  filter(!(is.na(yield_slope_duplicate))) %>%
  #filter(plasticity == "significant") %>%
  ggplot(aes(x=slope, y=yield_slope_duplicate, color=species)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (slope)", y = "Yield plasticity (slope)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype) # , scale='free'

slope_maize_barley %>%
  left_join(slope_yield_maize_barley, by='genotype') %>%
  filter(!(is.na(yield_slope_duplicate))) %>%
  #filter(plasticity == "significant") %>%
  ggplot(aes(x=slope, y=yield_slope_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (slope)", y = "Yield plasticity (slope)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype)

slope_maize_barley %>%
  ggplot(aes(x=slope, color=species, fill=species )) + 
  geom_histogram(aes(y=..density..), alpha=0.5, position="identity")+
  geom_density(alpha=.2) +
  facet_wrap(~phenotype) +
  labs(x = "Root trait plasticity (scaled slope)", y = "Density") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype)

slope_maize_barley %>%
  filter(plasticity == "significant") %>%
  ggplot(aes(x=slope, color=species, fill=species )) + 
  geom_histogram(aes(y=..density..), alpha=0.5, position="identity")+
  geom_density(alpha=.2) +
  facet_wrap(~phenotype) +
  labs(x = "Root trait plasticity (scaled slope)", y = "Density") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype)


########################################
#           AMMI models                #
#       for yield stability            #
########################################
########################################
#               Maize                  #
########################################
# 1. cargar el paquete agricolae
library(agricolae)

all %>%
  select(yield_g:medmetva_mm2) %>%
  names() -> phenotype_names

all %>%
  filter(env == "AZ") %>%
  mutate(env_ID = paste(env, year, treatment, sep = "_")) -> data_maize_AMMI

# Asegurar que NO haya valores faltantes (NA) en las columnas clave
data_maize_AMMI <- na.omit(data_maize_AMMI[, c("genotype", "env_ID","rep", "yield_g")]) %>%
  mutate(env_ID = gsub("AZ_20", "", env_ID)) %>%
  mutate(env_ID = gsub("_", "", env_ID)) 

# Ejecutar el Modelo AMMI
modelo_ammi <- with(data_maize_AMMI, {AMMI(ENV = env_ID, GEN = genotype, REP = rep, Y = yield_g)})

# Convertir la matriz a un tibble y renombrar la primera columna
biplot_data <- as_tibble(modelo_ammi$biplot, rownames = "genotype") %>%
  select(genotype, PC1_yield_g = PC1, type, yield_g)

ggplot(biplot_data, aes(x = PC1_yield_g, y = yield_g, color = type)) +
  geom_point(aes(shape = type), size = 3) +
  geom_text(aes(label = substr(genotype, 1, 4)), vjust = -0.8, check_overlap = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "darkgrey") +
  geom_hline(yintercept = mean(biplot_data$yield_g), 
             linetype = "dotted", color = "darkgrey") +
  labs(
    title = "Biplot AMMI",
    x = "PC1 (Plasticity / GxE interaction)",
    y = "Yield (g)",
    color = ""
  ) +
  theme_minimal() +
  scale_color_manual(values = c("GEN" = "blue", "ENV" = "red"))


# extract genotypes from maize slope mixed model results 
final_results_df %>%
  filter(plasticity == "significant") %>%
  filter(phenotype == "yield_g") %>%
  pull(genotype) -> significant_yield_plasticity_genotypes


biplot_data %>%
  filter(genotype %in% significant_yield_plasticity_genotypes | genotype %in% c("15WW","15WS","16WW","16WS")) %>%
  ggplot(aes(x = PC1_yield_g, y = yield_g, color = type)) +
  geom_point(aes(shape = type), size = 3) +
  geom_text(aes(label = substr(genotype, 1, 4)), vjust = -0.8, check_overlap = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "darkgrey") +
  geom_hline(yintercept = mean(biplot_data$yield_g), 
             linetype = "dotted", color = "darkgrey") +
  labs(
    title = "Biplot AMMI",
    x = "PC1 (Plasticity / GxE interaction)",
    y = "Yield (g)",
    color = ""
  ) +
  theme_minimal() +
  scale_color_manual(values = c("GEN" = "blue", "ENV" = "red"))

#########################################
# Iterating the AMMI model for maize    #
#########################################

library(stringr) 
library(purrr)

all %>%
  select(yield_g:medmetva_mm2) %>%
  names() -> phenotype_names

# Your initial data preparation step (only done once outside the iteration)
data_maize_AMMI_base <- all %>%
  filter(env == "AZ") %>%
  mutate(env_ID = paste(env, year, treatment, sep = "_")) %>%
  mutate(
    env_ID = str_replace_all(env_ID, "AZ_20", ""),
    env_ID = str_replace_all(env_ID, "_", ""))

# AMMI Function
get_ammi_pc1_data <- function(trait_name, base_data) {
  
  data_trait <- base_data %>%
    select(genotype, env_ID, rep, !!sym(trait_name)) %>%
    rename(Y_trait = !!sym(trait_name))
  
  # Clean and Filter (NA removal and Env ID cleaning)
  data_trait_clean <- data_trait %>%
    na.omit()
  
  # Execute the AMMI Model
  modelo_ammi <- with(data_trait_clean, {
    AMMI(ENV = env_ID, GEN = genotype, REP = rep, Y = Y_trait)
  })
  
  # Extract and Format Biplot Data
  biplot_data <- as_tibble(modelo_ammi$biplot, rownames = "genotype") %>%
    # Select genotype and PC1, and rename PC1 with the trait name
    select(genotype, PC1 = PC1, PC2 = PC2, PC3 = PC3) %>%
    # Add a Trait column for easy identification after binding
    mutate(phenotype = trait_name)
  
  return(biplot_data)
}

##################################################### Test function

get_ammi_metrics <- function(trait_name, base_data) {
  
  data_trait <- base_data %>%
    select(genotype, env_ID, rep, !!sym(trait_name)) %>%
    rename(Y_trait = !!sym(trait_name)) %>%
    na.omit()
  
  # 1. Ejecutar el Modelo AMMI
  modelo_ammi <- AMMI(ENV = data_trait$env_ID, 
                      GEN = data_trait$genotype, 
                      REP = data_trait$rep, 
                      Y = data_trait$Y_trait, 
                      console = FALSE)
  
  # 2. Extraer Suma de Cuadrados (SS) para el cálculo de ASV
  # Según tu output: PC1 es fila 1, PC2 es fila 2
  ss_pc1 <- modelo_ammi$analysis$Sum.Sq[1]
  ss_pc2 <- modelo_ammi$analysis$Sum.Sq[2]
  
  # Peso para ASV (Ratio SS_PC1 / SS_PC2)
  asv_weight <- ss_pc1 / ss_pc2
  
  # 3. Extraer Scores y Calcular Métricas
  # Creamos el dataframe con PC1 y PC2
  metrics_data <- as_tibble(modelo_ammi$biplot, rownames = "genotype") %>%
    filter(type == "GEN") %>%
    select(genotype, PC1, PC2) %>%
    mutate(
      phenotype = trait_name,
      # CÁLCULO ASV: sqrt( [ (SSPC1/SSPC2) * PC1 ]^2 + [PC2]^2 )
      ASV = sqrt((asv_weight * PC1)^2 + (PC2)^2),
      # CÁLCULO D: Distancia Euclídea simple de los dos primeros ejes
      # D = sqrt( PC1^2 + PC2^2 )
      D = sqrt(PC1^2 + PC2^2)
    )
  
  return(metrics_data)
}

# Ejecutar para todos los fenotipos
all_ammi_stability <- map_dfr(phenotype_names, 
                              ~get_ammi_metrics(.x, base_data = data_maize_AMMI_base))


# Display the first few rows of the final combined data frame
print(head(all_ammi_stability))

all_ammi_stability %>% 
  filter(phenotype == "yield_g") %>%
  select(genotype, AMMI_yield_duplicate = PC1) -> AMMI_yield

all_ammi_stability %>%
  left_join(AMMI_yield, by='genotype') %>%
  group_by(phenotype) %>%
  filter(
    # Calculate IQR statistics for PC1 within the current 'phenotype' group
    PC1 > (quantile(PC1, 0.01) - 1.5 * IQR(PC1)) &
      PC1 < (quantile(PC1, 0.99) + 1.5 * IQR(PC1))
  ) %>%
  ggplot(aes(x=D, y=AMMI_yield_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (D AMMI)", y = "AMMI_D_yield_plasticity") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free')

# Ploting the AMMI and filtering the genotypes that have significant plasticity based on the mixed models

all_ammi_stability %>%
  left_join(AMMI_yield, by='genotype') %>%
  left_join(final_results_df, by=c("genotype","phenotype")) %>%
  #filter(plasticity == "significant") %>% # extract genotypes from maize slope mixed model results 
  ggplot(aes(x=PC1, y=ASV)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (PC1 AMMI)", y = "AMMI_ASV_yield_plasticity") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free')

all_ammi_stability %>%
  group_by(phenotype) %>%
  filter(
    # Calculate IQR statistics for PC1 within the current 'phenotype' group
    PC1 > (quantile(PC1, 0.01) - 1.5 * IQR(PC1)) &
      PC1 < (quantile(PC1, 0.99) + 1.5 * IQR(PC1))
  ) %>%
  left_join(AMMI_yield, by='genotype') %>%
  select(phenotype, genotype, plasticity = PC1) %>%
  mutate(model = "AMMI") %>%
  mutate(species = "Maize") -> maize_AMMI




########################################
#               Barley                 #
########################################
# cargar el paquete agricolae
all_barley %>%
  select(yield_g:medmetva_mm2) %>%
  names() -> phenotype_names

all_barley %>%
  mutate(env_ID = paste(env, year, treatment, sep = "_")) -> data_barley_AMMI

# Asegurar que NO haya valores faltantes (NA) en las columnas clave
data_barley_AMMI <- na.omit(data_barley_AMMI[, c("genotype", "env_ID","rep", "yield_g")]) %>%
  mutate(env_ID = gsub("GER_20", "", env_ID)) %>%
  mutate(env_ID = gsub("_", "", env_ID)) 

## Ejecutar el Modelo AMMI
modelo_ammi <- with(data_barley_AMMI, {AMMI(ENV = env_ID, GEN = genotype, REP = rep, Y = yield_g)})

# Convertir la matriz a un tibble y renombrar la primera columna
biplot_data <- as_tibble(modelo_ammi$biplot, rownames = "genotype") %>%
  select(genotype, PC1_yield_g = PC1, type, yield_g)

ggplot(biplot_data, aes(x = PC1_yield_g, y = yield_g, color = type)) +
  geom_point(aes(shape = type), size = 3) +
  geom_text(aes(label = substr(genotype, 1, 4)), vjust = -0.8, check_overlap = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "darkgrey") +
  geom_hline(yintercept = mean(biplot_data$yield_g), 
             linetype = "dotted", color = "darkgrey") +
  labs(
    title = "Biplot AMMI",
    x = "PC1 (Plasticity / GxE interaction)",
    y = "Yield (g)",
    color = ""
  ) +
  theme_minimal() +
  scale_color_manual(values = c("GEN" = "blue", "ENV" = "red"))


# extract genotypes from barley slope mixed model results 
final_results_df_barley %>%
  filter(plasticity == "significant") %>%
  filter(phenotype == "yield_g") %>%
  pull(genotype) -> significant_yield_plasticity_genotypes


biplot_data %>%
  filter(genotype %in% significant_yield_plasticity_genotypes | genotype %in% c("13WW","13WS","14WW","14WS","15WW","15WS")) %>%
  ggplot(aes(x = PC1_yield_g, y = yield_g, color = type)) +
  geom_point(aes(shape = type), size = 3) +
  geom_text(aes(label = substr(genotype, 1, 4)), vjust = -0.8, check_overlap = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "darkgrey") +
  geom_hline(yintercept = mean(biplot_data$yield_g), 
             linetype = "dotted", color = "darkgrey") +
  labs(
    title = "Biplot AMMI",
    x = "PC1 (Plasticity / GxE interaction)",
    y = "Yield (g)",
    color = ""
  ) +
  theme_minimal() +
  scale_color_manual(values = c("GEN" = "blue", "ENV" = "red"))

#########################################
# Iterating the AMMI model for barley   #
#########################################

library(stringr) 
library(purrr)

all_barley %>%
  select(yield_g:medmetva_mm2) %>%
  names() -> phenotype_names

# data preparation step (only done once outside the iteration)
data_barley_AMMI_base <- all_barley %>%
  mutate(env_ID = paste(env, year, treatment, sep = "_"))

# Execute the function for all traits and combine results
all_biplot_PC1 <- map_dfr(phenotype_names, ~get_ammi_metrics(.x, base_data = data_barley_AMMI_base))

# Display the first few rows of the final combined data frame
print(head(all_biplot_PC1))

all_biplot_PC1 %>% 
  filter(phenotype == "yield_g") %>%
  select(genotype, AMMI_yield_duplicate = PC1) -> AMMI_yield

all_biplot_PC1 %>%
  left_join(AMMI_yield, by='genotype') %>% # Add the yield duplicate to compare the root plasticity with yield plasticity
  group_by(phenotype) %>%
  filter(
    # Calculate IQR statistics for PC1 within the current 'phenotype' group
    PC1 > (quantile(PC1, 0.01) - 1.5 * IQR(PC1)) &
      PC1 < (quantile(PC1, 0.99) + 1.5 * IQR(PC1))
  ) %>%
  ggplot(aes(x=D, y=AMMI_yield_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (D AMMI)", y = "AMMI_yield_plasticity (D)") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free')

# extract genotypes from barley slope mixed model results 

all_biplot_PC1 %>%
  left_join(AMMI_yield, by='genotype') %>%
  left_join(final_results_df_barley, by=c("genotype","phenotype")) %>%
  #filter(plasticity == "significant") %>%
  ggplot(aes(x=PC1, y=AMMI_yield_duplicate)) + #color=phenotypes
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") +  
  labs(x = "Root trait plasticity (AMMI)", y = "AMMI_yield_plasticity") +
  theme(plot.title = element_text(hjust = 0.5, size = 60),
        axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text.x = element_text(size = 10),
        strip.text.y = element_text(size = 10),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  #facet_grid(vars(env),vars(year))
  facet_wrap(~phenotype, scale='free')

all_biplot_PC1 %>%
  group_by(phenotype) %>%
  filter(
    # Calculate IQR statistics for PC1 within the current 'phenotype' group
    PC1 > (quantile(PC1, 0.01) - 1.5 * IQR(PC1)) &
      PC1 < (quantile(PC1, 0.99) + 1.5 * IQR(PC1))
  ) %>%
  left_join(AMMI_yield, by='genotype') %>%
  select(phenotype, genotype, plasticity = PC1) %>%
  mutate(model = "AMMI") %>%
  mutate(species = "Barley") -> barley_AMMI


#########################################################
#     Binding all Plasticity Measurements               #
#########################################################
all %>%
  filter(env != "SA") %>%
  select(genotype, year, treatment, yield_g) -> maize_yield

all_barley %>%
  select(genotype, year, treatment, yield_g) -> barley_yield

maize_yield %>%
  bind_rows(barley_yield) %>%
  group_by(genotype, treatment) %>%
  summarize(mean_yield = mean(yield_g)) %>% 
  pivot_wider(names_from = treatment, values_from = mean_yield, names_glue = "{treatment}_{.value}") -> yield_maize_barley

# Mergin all the root plasticity metrics 
maize_barley_RDPI %>%
  mutate(phenotype = str_remove(phenotype, "_RDPI$")) %>%
  filter(phenotype != "biomass_g") %>%
  bind_rows(maize_MM) %>%
  bind_rows(barley_MM) %>%
  bind_rows(maize_AMMI) %>%
  bind_rows(barley_AMMI) %>%
  mutate(phenotype = str_remove(phenotype, "_.*")) %>%
  mutate(plasticity = case_when(model == "RDPI" ~ plasticity,  # Hannah request: multiply the yield plasticity by -1 to get the yield stability.
                                     model == "MM" ~ plasticity,
                                     model == "AMMI" ~ plasticity*-1, 
                                     TRUE ~ NA_real_)) %>%
  mutate(trait_stability = case_when(model == "RDPI" ~ plasticity * -1,  # Hannah request: multiply the yield plasticity by -1 to get the yield stability.
                                     model == "MM" ~ -abs(plasticity),
                                     model == "AMMI" ~ plasticity*-1, 
                                     TRUE ~ NA_real_)) %>%
  group_by(genotype, phenotype, species, model) %>%
  summarise(plasticity = mean(plasticity, na.rm=T), trait_stability = mean(trait_stability, na.rm=T)) %>%
  left_join(yield_maize_barley, by='genotype') -> plasticity_three_models_previa

# Calculating and isolating Yield stability
plasticity_three_models_previa %>%
  ungroup() %>%
  filter(phenotype == "yield") %>% 
  mutate(yield_stability = trait_stability) %>% 
  select(genotype, model, yield_stability) -> yield_stability_three_models

plasticity_three_models_previa %>%
  left_join(yield_stability_three_models, by=c('genotype','model')) -> plasticity_three_models


# Function to calculate Correlations
calculate_cor_test <- function(x, y) {
  # We use Pearson's correlation by default for two continuous variables
  test_result <- cor.test(x, y, method = "pearson")
  # Return a tibble containing the key results
  tibble(
    correlation_r = as.numeric(test_result$estimate),
    p_value = test_result$p.value
  )
}



correlation_yield_plasticity_vs_root_plasticity = NULL

# Calculating the correlation coefficient using the previous function
plasticity_three_models %>%
  filter(phenotype != "yield") %>%
  #left_join(yield_stability_all, by=c('genotype','model','species')) %>%
  group_by(species, phenotype, model) %>%
  summarise(
    calculate_cor_test(plasticity, yield_stability), # yield_stability, or WS_mean_yield, or WW_mean_yield
    .groups = "drop" # Drop the grouping structure after summarizing
  ) -> correlation_yield_plasticity_vs_root_plasticity



# Create the significance column (adjusting p-value threshold as needed)
heatmap_data <- correlation_yield_plasticity_vs_root_plasticity %>%
  mutate(
    # Create the significance asterisk column
    significance = case_when(
      p_value < 0.01 ~ "***",
      p_value < 0.05  ~ "**",
      p_value < 0.1  ~ "*",
      TRUE            ~ ""
    ),
    # Combine correlation_r and significance for the label
    label_text = paste0(
      # Format correlation_r to 2 decimal places
      sprintf("%.2f", correlation_r),
      significance
    )
  )


heatmap_data %>%
  mutate(phenotype = case_when(phenotype == "angle" ~ "RA",
                               phenotype == "bf" ~ "LRBF",
                               phenotype == "ll" ~ "LL",
                               phenotype == "rxsa" ~ "RXSA",
                               phenotype == "rca" ~ "RCA",
                               phenotype == "ccs" ~ "CCS",
                               phenotype == "ccfn" ~ "CCFN",
                               phenotype == "nometv" ~ "NMXV",
                               phenotype == "medmetva" ~ "MXA")) -> heatmap_data


heatmap_data$phenotype = factor(heatmap_data$phenotype, levels = rev(c("RA","LRBF","LL","RXSA","RCA","CCS","CCFN","NMXV","MXA")))
heatmap_data$species = factor(heatmap_data$species, levels = c("Maize","Barley"))
heatmap_data$model = factor(heatmap_data$model, levels = c("RDPI","MM","AMMI"))


# Generate the Heatmap
ggplot(heatmap_data, aes(x = model, y = phenotype, fill = correlation_r)) +
  geom_tile(color = "black", linewidth = 0.5) +
  geom_text(aes(label = label_text), color = "white", size = 4) +
  scale_fill_viridis_c(
    name = "Pearson Correlation", # Legend title
    limits = c(-1, 1.0),
    option = "plasma" # Choose a color-blind friendly option (e.g., 'viridis', 'plasma', 'magma')
  ) +
  labs(
    title = "Root Plasticity vs. Yield Stability",
    x = "Model",
    y = "Phenotype"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # Rotate X-axis labels
    panel.grid.major = element_blank(), # Remove grid lines
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    strip.text = element_text(size = 14, face = "bold")
  )  +
  facet_wrap(~ species, scales = "free_x") 


##############################################################
#                                                            #
#   Testing presence/abscense of root plasticity metrics     #
#                                                            #
##############################################################
##############################################################
#                       RDPI                                 #
##############################################################

# Getting the presence or absence plasticity metric
plasticity_three_models %>%
  filter(phenotype != "yield") %>%
  filter(model == "RDPI") %>%
  group_by(phenotype, genotype) %>%
  summarise(plasticity_avg = mean(plasticity, na.rm=T), .groups = "drop_last") %>% 
  mutate(umbral_p75 = quantile(plasticity_avg, probs = 0.75)) %>% # Making a new variable with the 
  mutate(plastic_non_plastic = case_when(
    plasticity_avg > umbral_p75  ~ 1,
    plasticity_avg <= umbral_p75 ~ 0)) %>%
  group_by(genotype) %>%
  summarise(overall_plasticity = sum(plastic_non_plastic)) -> presence_absence_plasticity_RDPI


hist(presence_absence_plasticity_RDPI$overall_plasticity)


# getting the average of yield plasticity and yield stability   
plasticity_three_models %>%
  filter(phenotype == "yield") %>%
  filter(model == "RDPI") %>%
  group_by(species, genotype) %>%
  summarise(yield_stability = mean(yield_stability)) -> presence_absence_yield_plasticity_RDPI

presence_absence_plasticity_RDPI %>%
  left_join(presence_absence_yield_plasticity_RDPI, by='genotype') -> presence_absence_plasticity_yield_plasticity


# Correlation plot 
presence_absence_plasticity_yield_plasticity %>%
  ggplot(aes(x=overall_plasticity, y=yield_stability)) + #, color=env
  geom_point(alpha =.3) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  scale_x_continuous(breaks = 0:7) +
  labs(x = "Plastic trait count", y = "Yield Stability (RDPI * -1)", title = "RDPI") +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.05, hjust = 1, vjust = 0) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_PA_a


print(Fig_PA_a)

##############################################################
#                       MM                                   #
##############################################################

final_results_df %>%
  left_join(slope_yield, by='genotype') %>%
  select(phenotype, genotype, significance = plasticity, plasticity = slope, yield_duplicate = yield_slope_duplicate ) %>%
  mutate(model = "MM") %>%
  mutate(species = "Maize") -> maize_MM_presence_absence

final_results_df_barley %>%
  left_join(slope_yield, by='genotype') %>%
  select(phenotype, genotype, significance = plasticity, plasticity = slope, yield_duplicate = yield_slope_duplicate ) %>%
  mutate(model = "MM") %>%
  mutate(species = "Barley") -> barley_MM_presence_absence

maize_MM_presence_absence %>%
  bind_rows(barley_MM_presence_absence) %>%
  filter(phenotype != "yield_g") %>% 
  mutate(plastic_non_plastic = case_when(significance == "significant" ~ 1,
                                         significance == "non_significant" ~ 0)) %>%
  group_by(genotype) %>%
  summarise(overall_plasticity = sum(plastic_non_plastic)) -> presence_absence_plasticity

# Merge with yield plasticity
maize_MM_presence_absence %>%
  bind_rows(barley_MM_presence_absence) %>%
  filter(phenotype == "yield_g") %>% 
  left_join(presence_absence_plasticity, by='genotype') %>%
  mutate(yield_stability = -abs(plasticity)) -> presence_absence_plasticity_yield_plasticity


# Correlation plot 
presence_absence_plasticity_yield_plasticity %>%
  ggplot(aes(x=overall_plasticity, y=yield_stability)) + # , color = species
  geom_point(alpha =.3) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  scale_x_continuous(breaks = 0:7) +
  labs(x = "Plastic trait count", y = "Yield Stability (-|Slope|)", title = "MM") +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.05, hjust = 1, vjust = 0) +   
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_PA_b


print(Fig_PA_b)


##############################################################
#                       AMMI                                 #
##############################################################

# AMMI estadístico basado en Desviación Estándar (sd) por fenotipo
plasticity_three_models %>%
  filter(phenotype != "yield") %>%
  filter(model == "AMMI") %>%
  group_by(genotype, phenotype) %>%
  summarise(plasticity_avg = mean(plasticity), .groups = "drop_last") %>%
  mutate(sd_phenotype = sd(plasticity_avg)) %>%
  mutate(plastic_non_plastic = case_when(
    abs(plasticity_avg) > (1 * sd_phenotype) ~ 1,
    TRUE ~ 0
  )) %>%
  group_by(genotype) %>%
  summarise(overall_plasticity = sum(plastic_non_plastic)) -> presence_absence_plasticity_AMMI


hist(presence_absence_plasticity_AMMI$overall_plasticity)

# getting the average of yield plasticity     
plasticity_three_models %>%
  filter(phenotype == "yield") %>% 
  filter(model == "AMMI") %>%
  group_by(species, genotype) %>%
  summarise(yield_plasticity = mean(plasticity)) %>%
  mutate(yield_stability = yield_plasticity) -> presence_absence_yield_plasticity_AMMI

# Merging the yield stability (or yield plasticity *-1 -Hannah request-) with the root phenotypic score 
presence_absence_plasticity_AMMI %>%
  left_join(presence_absence_yield_plasticity_AMMI, by='genotype') -> presence_absence_plasticity_yield_plasticity


# Correlation plot 
presence_absence_plasticity_yield_plasticity %>%
  #filter(yield_plasticity > -20 & yield_plasticity < 5) %>%
  ggplot(aes(x=overall_plasticity, y=yield_stability)) + # , color=species
  geom_point(alpha =.3) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  scale_x_continuous(breaks = 0:7) +
  labs(x = "Plastic trait count", y = "Yield Stability (PC1)", title = "AMMI") +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.05, hjust = 1, vjust = 0) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_PA_c


print(Fig_PA_c)

# Fig 1
# Putting all the plots together

ggarrange(Fig_PA_a,
          Fig_PA_b,
          Fig_PA_c,
          ncol = 3, nrow = 1,
          align = "hv",
          labels = c("A", "B", "C"),
          font.label = list(size = 20))

#########################################
#      Bulk analysis                    #  
#             &                         #
#       Mixed models                    #
#########################################

plasticity_three_models %>%
  ungroup() %>%
  filter(model == "MM") %>%
  filter(phenotype == "yield") %>%
  select(genotype, species, yield_stability_MM = yield_stability) -> yield_stability_MM

plasticity_three_models %>%
  ungroup() %>%
  filter(model == "AMMI") %>%
  filter(phenotype == "yield") %>%
  select(genotype, yield_stability_AMMI = yield_stability)-> yield_stability_AMMI

plasticity_three_models %>%
  ungroup() %>%
  filter(model == "RDPI") %>%
  filter(phenotype == "yield") %>%
  select(genotype, yield_stability_RDPI = yield_stability) -> yield_stability_RPDI


yield_stability_MM %>% 
  left_join(yield_stability_AMMI, by='genotype') %>%
  left_join(yield_stability_RPDI, by='genotype') -> yield_stability_three_models

yield_stability_three_models$species = factor(yield_stability_three_models$species, levels=c("Maize","Barley"))


# Correlation plot AMMI vs RDPI
yield_stability_three_models %>%
  ggplot(aes(x=yield_stability_AMMI , y=yield_stability_RDPI)) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Yield stability AMMI (PC1)", y = "Yield stability RDPI (RDPI *-1)", title = "AMMI vs RDPI") +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.05, hjust = 1, vjust = 0) +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~species, scale="free") -> cor_AMMI_RDPI

# Correlation plot AMMI vs MM
yield_stability_three_models %>%
  ggplot(aes(x=yield_stability_AMMI, y=yield_stability_MM)) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Yield stability AMMI (PC1)", y = "Yield stability MM (-|slope|)", title = "AMMI vs MM") +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.05, hjust = 1, vjust = 0) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~species, scale="free") -> cor_AMMI_MM

# Correlation plot RDPI vs MM
yield_stability_three_models %>%
  ggplot(aes(x=yield_stability_MM, y=yield_stability_RDPI)) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Yield stability MM (-|slope|)", y = "Yield stability RDPI (RDPI *-1)", title = "RDPI vs MM") +
  stat_cor(method = "pearson", size =7, label.x.npc = 0.95, label.y.npc = 0.05, hjust = 1, vjust = 0) + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) +
  facet_wrap(~species, scale="free") -> cor_MM_RDPI

ggarrange(cor_AMMI_RDPI,
          cor_AMMI_MM,
          cor_MM_RDPI,
          ncol = 1, nrow = 3,
          align = "hv",
          labels = c("A", "B", "C"),
          font.label = list(size = 20))


#################################
#           Maize               #
#################################

#install.packages('plot3D')
library("plot3D")
library(dplyr)


yield_stability_three_models %>%
  filter(species == "Maize") %>% 
  mutate(stability_category= case_when(yield_stability_MM < -2.16 & yield_stability_RDPI < -.39 ~ "Non-Stable",
                                        yield_stability_MM > -1.62 & yield_stability_RDPI > -.27 ~ "Stable",
                                        TRUE ~ "normal")) -> yield_stability_three_models_v2


x = yield_stability_three_models_v2$yield_stability_MM
y = yield_stability_three_models_v2$yield_stability_AMMI
z = yield_stability_three_models_v2$yield_stability_RDPI

# 1. Setup the Colors
# Convert plasticity_category to a factor so we can use it as an index
species_factor <- as.factor(yield_stability_three_models_v2$stability_category)

# Define your palette (Pick as many colors as you have plasticity_category)
# e.g., if you have Maize and Teosinte, pick 2 colors.
my_palette <- c("orange", "blue", "forestgreen", "red") 


# Create a vector of colors, one for every single row in your data
point_colors <- my_palette[species_factor]

# 2. Create the Plot
scatter3D(x, y, z, 
          colvar = NULL,       # IMPORTANT: Turn off the automatic numeric gradient
          col = point_colors,  # Use our manual list of colors
          phi = 20, theta = 200, # good view: phi = 20, theta = 290
          pch = 18,            # 18 is the diamond shape
          cex = 2,           # Make dots slightly bigger
          main = "Maize", 
          xlab = "MM (-|slope|)",
          ylab = "AMMI (PC1)", 
          zlab = "RDPI (RDPI * -1)",
          ticktype = "detailed",
          type = "h",
          alpha = .5,
          cex.lab = 1.5,       # Increase Axis Titles (default is 1
          cex.axis = 1.5,      # Increase Tick Numbers (default is 1)
          cex.main = 1.5      # Increase Main Title (default is 1) 
)

# 3. Add the Legend Manually
# We have to tell R which color belongs to which name
legend("topleft", 
       legend = levels(species_factor),   # The names (e.g., "Maize")
       col = my_palette[1:length(levels(species_factor))], # The matching colors
       pch = 18, 
       pt.cex = 2.0,       # Size of the colored dots in the legend
       cex = 1.5,          # Increases size of "Maize", "Teosinte", etc.
       title.cex = 1.6,    # Increases size of "Stability" title
       title = "Stability",
       inset = 0.05,
) # Moves legend slightly in


#################################
#           Barley              #
#################################

yield_stability_three_models %>%
  filter(species == "Barley") %>%
  summary()

yield_stability_three_models %>%
  filter(species == "Barley") %>% 
  mutate(stability_category= case_when(yield_stability_MM < -1.23 & yield_stability_RDPI < -.38 ~ "Non-Stable",
                                       yield_stability_MM > -.91 & yield_stability_RDPI > -.28 ~ "Stable",
                                       TRUE ~ "normal")) -> yield_stability_three_models_v2_barley


x = yield_stability_three_models_v2_barley$yield_stability_MM
y = yield_stability_three_models_v2_barley$yield_stability_AMMI
z = yield_stability_three_models_v2_barley$yield_stability_RDPI


# 1. Setup the Colors
# Convert plasticity_category to a factor so we can use it as an index
species_factor <- as.factor(yield_stability_three_models_v2_barley$stability_category)


# Create a vector of colors, one for every single row in your data
point_colors <- my_palette[species_factor]

# 2. Create the Plot
scatter3D(x, y, z, 
          colvar = NULL,       # IMPORTANT: Turn off the automatic numeric gradient
          col = point_colors,  # Use our manual list of colors
          phi = 20, theta = 225, # good view: phi = 20, theta = 290
          pch = 18,            # 18 is the diamond shape
          cex = 2,           # Make dots slightly bigger
          main = "Barley", 
          xlab = "MM (-|slope|)",
          ylab = "AMMI (PC1)", 
          zlab = "RDPI (RDPI * -1)",
          ticktype = "detailed",
          type = "h",
          alpha = .5,
          cex.lab = 1.5,       # Increase Axis Titles (default is 1
          cex.axis = 1.5,      # Increase Tick Numbers (default is 1)
          cex.main = 1.5      # Increase Main Title (default is 1) 
)

# 3. Add the Legend Manually
# We have to tell R which color belongs to which name
legend("topleft", 
       legend = levels(species_factor),   # The names (e.g., "Maize")
       col = my_palette[1:length(levels(species_factor))], # The matching colors
       pch = 18, 
       pt.cex = 2.0,       # Size of the colored dots in the legend
       cex = 1.5,          # Increases size of "Maize", "Teosinte", etc.
       title.cex = 1.6,    # Increases size of "Stability" title
       title = "Stability",
       inset = 0.05) # Moves legend slightly in


# 3D plots with plotly 
#install.packages('plotly')
library(plotly)

# Maize 

p <- plot_ly(
  data = yield_stability_three_models_v2, 
  x = ~yield_stability_MM,   
  y = ~yield_stability_AMMI, 
  z = ~yield_stability_RDPI,            
  color = ~stability_category,             
  colors = "Set1",            # <--- Opcional: Define una paleta de colores
  type = 'scatter3d',  
  mode = 'markers',
  marker = list(size = 5,opacity = 0.5)
)

# Editamos los nombres de los ejes usando layout y scene
p <- p %>% layout(
  scene = list(
    xaxis = list(title = "MM (-|slope|)"),
    yaxis = list(title = "AMMI (PC1)"),
    zaxis = list(title = "RDPI (RDPI * -1)"),
    aspectmode = 'cube'),
  title = list(
    text = "Maize",
    y = 0.9,           # Baja el título (por defecto suele estar en 0.95 o más)
    x = 0.5,           # Lo mantiene centrado horizontalmente
    xanchor = 'center',
    yanchor = 'top'
  ),
  margin = list(t = 50)
)

#p

# Barley


b <- plot_ly(
  data = yield_stability_three_models_v2_barley, 
  x = ~yield_stability_MM,   
  y = ~yield_stability_AMMI, 
  z = ~yield_stability_RDPI,            
  color = ~stability_category,            
  colors = "Set1",            # <--- Opcional: Define una paleta de colores
  type = 'scatter3d',  
  mode = 'markers',
  marker = list(size = 5, opacity = 0.5)
)

# Editamos los nombres de los ejes usando layout y scene
b <- b %>% layout(
  scene = list(
    xaxis = list(title = "MM (-|slope|)"),
    yaxis = list(title = "AMMI (PC1)"),
    zaxis = list(title = "RDPI (RDPI * -1)"),
    aspectmode = 'cube'),
  title = list(
    text = "Barley",
    y = 0.9,           # Baja el título (por defecto suele estar en 0.95 o más)
    x = 0.5,           # Lo mantiene centrado horizontalmente
    xanchor = 'center',
    yanchor = 'top'
  ),
  margin = list(t = 50)
)

# Mostrar el gráfico
#b




###############################################
#      Bulk analysis                          #  
#     Considering Mixed models and RDPI       #
###############################################

# Selecting the yield stable and non stable genotypes 
yield_stability_three_models_v2 %>%
  bind_rows(yield_stability_three_models_v2_barley) %>%
  filter(stability_category == "Non-Stable") %>%
  pull(genotype) -> non_stable_genotypes


yield_stability_three_models_v2 %>%
  bind_rows(yield_stability_three_models_v2_barley)  %>%
  filter(stability_category == "Stable") %>%
  pull(genotype) -> stable_genotypes

# Filter the original dataset considering only the stable and non stable genotypes

# Clustering code: 
# Begin Partition Around Medoid Clustering
library(factoextra)
library(NbClust)

# Create dissimilarity matrix with root phenotype data
# Only use variable data, remove identifiers, remove outliers, move identifying information as row name
library(cluster)



####################################
# Creando non - Absolute - RDPI from zero 

scaled_final_all_species %>%
  mutate(treatment = case_when(treatment %in% c("WS","LN") ~"stress",
                               treatment %in% c("WW","HN") ~"control")) %>%
  pivot_longer(cols = c(biomass_g:medmetva_mm2), names_to = "phenotypes", values_to = "value") %>%
  pivot_wider(names_from = treatment, values_from = value) %>%
  mutate(RDPI = ((control-stress))/(control+stress)) %>% # abs - I removed the abs to get the non absolute
  pivot_longer(cols=(control:stress), names_to="treatment",values_to="value") %>%
  pivot_wider(names_from = phenotypes, values_from = c(RDPI,value), names_glue = "{phenotypes}_{.value}") %>%
  mutate(tag = paste(env,year,genotype, treatment, sep="_")) %>%
  select(tag, env:medmetva_mm2_RDPI,yield_g_value) %>%
  #filter(tag %in% CV_names) %>% # include filter of < 30% of CV
  dplyr::rowwise() %>% 
  dplyr::mutate(RDPI_all = sum(abs(dplyr::c_across(contains("_RDPI"))), na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  mutate(ideotype = case_when(angle_degrees_RDPI > .2 & bf_branches.cm_RDPI < -.2  ~ "SCD", #& bf_branches.cm_RDPI < -.2
                              angle_degrees_RDPI < -.2 & bf_branches.cm_RDPI > .2~ "TSF", # & bf_branches.cm_RDPI > .2
                              TRUE ~ "others")) %>%  # This line handles all other cases
  mutate(yield_g_RDPI_duplicate = yield_g_RDPI) %>%
  pivot_longer(cols = c(biomass_g_RDPI:medmetva_mm2_RDPI), names_to = "phenotypes", values_to = "RDPI") -> RDPI_all_new

#################################################

#####################################################################
#                                                                   #
#         Finding the genotypes which group in specific clusters    #
#           Categories: Yield stable and non-Stable                 #
#           Criteria: They cluster with a silhouette value > 0.13   #
#                                                                   #
#####################################################################

##################################
#      Maize  -   Yield stable   #                                                            #
##################################

# Preparing data
RDPI_all_new %>% 
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  filter(species == "Maize") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-yield_g_RDPI, -biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  filter(genotype %in% stable_genotypes) %>%
  select(-env, -year) %>%
  #mutate(key_name = paste(year, genotype, sep="_")) %>%
  group_by(genotype) %>%
  dplyr::summarize(across(c(angle_degrees_RDPI:medmetva_mm2_RDPI), ~mean(.x, na.rm = TRUE))) %>%
  column_to_rownames(var = "genotype") -> rootProc
# Ivan editions end

# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
#fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()

# Select number of clusters
pamRes <- pam(rootProc, 2)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
maize_yield_stable_clusters <- sil_data %>%
  filter(sil_width > 0.1) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Maize") %>% 
  mutate(category = "stable")


##################################
#     Maize - Yield non-stable   #                                                            #
##################################

# Preparing data
RDPI_all_new %>% 
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  filter(species == "Maize") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-yield_g_RDPI, -biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  filter(genotype %in% non_stable_genotypes) %>%
  select(-env, -year) %>%
  #mutate(key_name = paste(year, genotype, sep="_")) %>%
  group_by(genotype) %>%
  dplyr::summarize(across(c(angle_degrees_RDPI:medmetva_mm2_RDPI), ~mean(.x, na.rm = TRUE))) %>%
  column_to_rownames(var = "genotype") -> rootProc
# Ivan editions end

# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
#fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()

# Select number of clusters
pamRes <- pam(rootProc, 2)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
maize_yield_non_stable_clusters <- sil_data %>%
  filter(sil_width > 0.1) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Maize") %>% 
  mutate(category = "non_stable")

##################################
#     Barley  -   Yield stable   #                                                            #
##################################

# Preparing data
RDPI_all_new %>% 
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  filter(species == "Barley") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-yield_g_RDPI, -biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  filter(genotype %in% stable_genotypes) %>%
  select(-env, -year) %>%
  #mutate(key_name = paste(year, genotype, sep="_")) %>%
  group_by(genotype) %>%
  dplyr::summarize(across(c(angle_degrees_RDPI:medmetva_mm2_RDPI), ~mean(.x, na.rm = TRUE))) %>%
  column_to_rownames(var = "genotype") -> rootProc
# Ivan editions end

# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()

# Select number of clusters
pamRes <- pam(rootProc, 2)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
barley_yield_stable_clusters <- sil_data %>%
  filter(sil_width > 0.1) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Barley") %>% 
  mutate(category = "stable")

##################################
#    Barley - Yield non-stable   #                                                            #
##################################

# Preparing data
RDPI_all_new %>% 
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  filter(species == "Barley") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-yield_g_RDPI, -biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  filter(genotype %in% non_stable_genotypes) %>%
  select(-env, -year) %>%
  #mutate(key_name = paste(year, genotype, sep="_")) %>%
  group_by(genotype) %>%
  dplyr::summarize(across(c(angle_degrees_RDPI:medmetva_mm2_RDPI), ~mean(.x, na.rm = TRUE))) %>%
  column_to_rownames(var = "genotype") -> rootProc
# Ivan editions end

# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()

# Select number of clusters
pamRes <- pam(rootProc, 2)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
barley_yield_non_stable_clusters <- sil_data %>%
  filter(sil_width > 0.1) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Barley") %>% 
  mutate(category = "non_stable")


dim(maize_yield_stable_clusters)
dim(barley_yield_stable_clusters)
dim(maize_yield_non_stable_clusters)
dim(barley_yield_non_stable_clusters)

maize_yield_stable_clusters %>%
  bind_rows(barley_yield_stable_clusters) %>%
  bind_rows(maize_yield_non_stable_clusters) %>%
  bind_rows(barley_yield_non_stable_clusters) -> stable_non_stable_clusters


# Making radar plots of the Stable / Non Stable genotypes and their root phenotypes
# Filtering data 
RDPI_all_new %>% 
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  #filter(species == "barley") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-yield_g_RDPI, -biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  filter(genotype %in% stable_non_stable_clusters$genotype) %>%
  select(-env, -year) %>%
  left_join(stable_non_stable_clusters, by="genotype") %>%
  select(genotype, cluster:category, angle_degrees_RDPI:medmetva_mm2_RDPI) %>%
  #mutate(key_name = paste(year, genotype, sep="_")) %>%
  group_by(species, cluster, category) %>%
  dplyr::summarize(across(c(angle_degrees_RDPI:medmetva_mm2_RDPI), ~mean(.x, na.rm = TRUE))) %>%
  dplyr::rename(RA = angle_degrees_RDPI,
                LL = ll_mm_RDPI,
                LRBF = bf_branches.cm_RDPI, 
                RXSA = rxsa_mm2_RDPI, 
                RCA =  rca_._RDPI, 
                CCFN = ccfn_count_RDPI, 
                CCS = ccs_um2_RDPI, 
                NMXV = nometv_count_RDPI,
                MXA = medmetva_mm2_RDPI) -> RDPI_clusters

# Colors for the radar Plot:
my_palette <- c(
  "stable_1"     = "#440154FF", 
  "non_stable_1" = "#FFA600", 
  "stable_2"     = "#73D055FF",
  "non_stable_2" = "#FDE725FF")


library(ggradar)

# Radar for NON-absolute values of RDPI

RDPI_clusters %>%
  ungroup() %>%
  filter(species == "Maize") %>%
  mutate(tag = paste(category, cluster, sep = "_")) %>%
  select(tag, RA:MXA) %>%
  ggradar(
    # Límites de los valores
    grid.min = -0.5,    
    grid.mid = 0,       
    grid.max = 0.5,     
    values.radar = c("-0.5", "0", "0.5"), 
    # Personalización de colores de las líneas de guía
    gridline.mid.colour = "red",   # Línea del 0 en rojo
    grid.label.size = 5, 
    background.circle.colour = "white",
    group.colours = my_palette,
    axis.label.size = 10
  ) +
  labs(title = "Maize") + 
  theme(plot.title = element_text(hjust = 0.5, size = 30),
        legend.position = "top")


RDPI_clusters %>%
  ungroup() %>%
  filter(species == "Barley") %>%
  mutate(tag = paste(category, cluster, sep = "_")) %>%
  select(tag, RA:MXA) %>%
  ggradar(
    # Límites de los valores
    grid.min = -0.5,    
    grid.mid = 0,       
    grid.max = 0.5,     
    values.radar = c("-0.5", "0", "0.5"), 
    # Personalización de colores de las líneas de guía
    gridline.mid.colour = "red",   # Línea del 0 en rojo
    grid.label.size = 5, 
    background.circle.colour = "white",
    group.colours = my_palette,
    axis.label.size = 10
  ) +
  labs(title = "Barley") + 
  theme(plot.title = element_text(hjust = 0.5, size = 30),
        legend.position = "top")


# Plotting raw data in stable and non stable groups
RDPI_all_new %>% 
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  #filter(species == "Barley") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-yield_g_RDPI, -biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  filter(genotype %in% stable_non_stable_clusters$genotype) %>%
  select(-env, -year) %>%
  left_join(stable_non_stable_clusters, by="genotype") %>%
  select(genotype, cluster:category, angle_degrees_RDPI:medmetva_mm2_RDPI) %>%
  dplyr::rename(RA = angle_degrees_RDPI,
                LL = ll_mm_RDPI,
                LRBF = bf_branches.cm_RDPI, 
                RXSA = rxsa_mm2_RDPI, 
                RCA =  rca_._RDPI, 
                CCFN = ccfn_count_RDPI, 
                CCS = ccs_um2_RDPI, 
                NMXV = nometv_count_RDPI,
                MXA = medmetva_mm2_RDPI) %>%
  pivot_longer(names_to = "phenotype", values_to = "value", cols = RA:MXA) -> RDPI_clusters_raw



RDPI_clusters_raw$phenotype = factor(RDPI_clusters_raw$phenotype, levels = c("RA","LRBF","LL","RXSA","RCA","CCS","CCFN","NMXV","MXA"))

RDPI_clusters_raw %>%
  #filter(species == "Maize") %>%
  mutate(cluster = as.character(cluster)) %>%
  ggplot(aes(x=category, y=value, fill=cluster)) +
  geom_boxplot(position=position_dodge(1), alpha=.5) +
  geom_jitter(aes(colour = cluster, shape =category), position = position_jitterdodge(jitter.width = 0.4, dodge.width = 1), alpha=0.3) +
  theme_bw(base_size = 14) + # Sets a clean base with professional font size
  theme(
    legend.position = "top",          # Often better to hide if you have many accessions
    panel.grid.minor = element_blank(), # Remove minor grid lines
    panel.grid.major.x = element_blank(), # Remove vertical grid lines for cleaner look
    strip.background = element_rect(fill = "gray", color = "black"), # Clean facet labels
    strip.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(face = "italic",size = 12, angle = 45, vjust = 1, hjust = 1),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8)
  ) +
  labs(
    x = "Phenotypes",
    y = "Scaled phenotypic value",
    title = "Root phenotyes of yield stable and non-stable categories under drought stress",
    #subtitle = "Phenotypic response across treatments"
  ) +
  facet_grid(vars(species),vars(phenotype))



# Add cluster assignments to data
WsClust <- cbind(rootProc, cluster = pamRes$cluster)
WsClust2 <- cbind(WsClust, sil = sil[, "sil_width"])

# Visualizing the clusters on a 2D PCA plot
fviz_cluster(pamRes, 
             data = rootProc, 
             ellipse.type = "euclidean", 
             ggtheme = theme_minimal(), 
             palette = "Set2",
             labelsize = 0)

# PCA complement 
pca_results <- prcomp(rootProc, scale. = TRUE)

# Visualize the contribution of variables to Dimension 1 (PC1)
fviz_contrib(pca_results, choice = "var", axes = 1, top = 10)

# Visualize the contribution of variables to Dimension 2 (PC2)
fviz_contrib(pca_results, choice = "var", axes = 2, top = 10)

# Isolating the cluster
WsClust2 %>% 
  rownames_to_column(var = "tag2") %>%
  mutate(tag2 = str_remove(tag2, "_stress$|_control$")) %>%
  select(tag2, cluster, sil) -> clusters

clusters$cluster = as.character(clusters$cluster)

#####################################################################
#                                                                   #
#         Calculating the Distance to Optimal Plasticity            #
#                                                                   #
#####################################################################

# Maize 

# Obtaining the root plasticity from RDPI  
RDPI_all_new %>%
  ungroup() %>%
  filter(treatment == "stress") %>%
  filter(env != "SA") %>%
  select(tag, phenotypes, RDPI) %>%
  pivot_wider(names_from = phenotypes, values_from = RDPI) %>%
  na.omit() %>%
  select(-biomass_g_RDPI) %>% 
  separate(tag, into = c('env', 'year', 'genotype'), sep = "_") %>%
  dplyr::rename(RA = angle_degrees_RDPI,
                LL = ll_mm_RDPI,
                LRBF = bf_branches.cm_RDPI, 
                RXSA = rxsa_mm2_RDPI, 
                RCA =  rca_._RDPI, 
                CCFN = ccfn_count_RDPI, 
                CCS = ccs_um2_RDPI, 
                NMXV = nometv_count_RDPI,
                MXA = medmetva_mm2_RDPI) -> Maize_root_plasticity_RDPI




# Obtaining the clusters
RDPI_clusters %>%
  ungroup() %>%
  filter(species == "Maize") %>%
  mutate(tag = paste(category, cluster, sep = "_")) %>%
  select(tag, RA:MXA) -> optimal_groups_for_yield_stability



# Prepare the cluster data (extracting values for Cluster 1 and 2)
stable_1 <- optimal_groups_for_yield_stability %>% filter(tag == "stable_1") %>% select(-tag)
stable_2 <- optimal_groups_for_yield_stability %>% filter(tag == "stable_2") %>% select(-tag)
non_stable_1 <- optimal_groups_for_yield_stability %>% filter(tag == "non_stable_1") %>% select(-tag)
non_stable_2 <- optimal_groups_for_yield_stability %>% filter(tag == "non_stable_2") %>% select(-tag)


# 2. Calculate the differences and distances
genotype_metrics_RDPI <- Maize_root_plasticity_RDPI %>%
  mutate(
    # Euclidean Distance to stable 1
    dist_to_stable_1 = sqrt(rowSums((select(., RA:MXA) - 
                                 as.list(stable_1))^2)),
    # Euclidean Distance to stable 2
    dist_to_stable_2 = sqrt(rowSums((select(., RA:MXA) - 
                                       as.list(stable_2))^2)),
    # Euclidean Distance to non-stable 1
    dist_to_non_stable_1 = sqrt(rowSums((select(., RA:MXA) - 
                                       as.list(non_stable_1))^2)),
    # Euclidean Distance to non-stable 2
    dist_to_non_stable_2 = sqrt(rowSums((select(., RA:MXA) - 
                                 as.list(non_stable_2))^2))
  )

# Yield stable 
genotype_metrics_RDPI %>%
  #select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  #left_join(genotype_metrics, by="genotype") %>%
  #left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_stable_1, y=dist_to_stable_2, color = yield_g_RDPI)) + #  , color=cluster
  geom_point(aes(size=yield_g_RDPI), alpha =.5) +
  scale_color_viridis_c(option = "plasma") +
  #stat_ellipse(aes(fill = cluster), # Use fill to color the inside
  #             geom = "polygon",    # Change from path to polygon
  #             alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
  #             type = "norm")+       # Keep your distribution type
  labs(x = "Distance to stable phenotype 1", y = "Distance to stable phenotype 2", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        #legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))





# Yield stable 
genotype_metrics_RDPI %>%
  #select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  #left_join(genotype_metrics, by="genotype") %>%
  #left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_non_stable_1, y=dist_to_non_stable_2, color = yield_g_RDPI)) + #  , color=cluster
  geom_point(aes(size=yield_g_RDPI), alpha =.5) +
  scale_color_viridis_c(option = "plasma") +
  #stat_ellipse(aes(fill = cluster), # Use fill to color the inside
  #             geom = "polygon",    # Change from path to polygon
  #             alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
  #             type = "norm")+       # Keep your distribution type
  labs(x = "Distance to non stable phenotype 1", y = "Distance to non stable phenotype 2", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        #legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))





# Yield stable 
genotype_metrics_RDPI %>%
  #select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  #left_join(genotype_metrics, by="genotype") %>%
  #left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_stable_1, y=dist_to_non_stable_1, color = yield_g_RDPI)) + #  , color=cluster
  geom_point(aes(size=yield_g_RDPI), alpha =.5) +
  scale_color_viridis_c(option = "plasma") +
  #stat_ellipse(aes(fill = cluster), # Use fill to color the inside
  #             geom = "polygon",    # Change from path to polygon
  #             alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
  #             type = "norm")+       # Keep your distribution type
  labs(x = "Distance to stable phenotype 1", y = "Distance to non stable phenotype 1", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        #legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))





#####################################################################
#                                                                   #
#         Calculating the Distance to Optimum Phenotype             #
#                                                                   #
#####################################################################
# Since we did not find a clear pattern we are including a filter using flowering time
klein_data = read.csv("klein_data_v1.csv")

klein_data %>%
  filter(Pollen.GDD > 1275 & Pollen.GDD < 1425) %>%
  #ggplot(aes(x=Pollen.GDD)) + geom_histogram()
  filter(TRT == "WS") %>%
  rename(genotype = TAXA) %>%
  group_by(genotype) %>%
  summarize(yield_mean = mean(YIELD, na.rm = TRUE)) %>%
  pull(genotype) -> genotypes_intermediate_flowering


klein_data %>%
  filter(Pollen.GDD < 1275) %>%
  #ggplot(aes(x=Pollen.GDD)) + geom_histogram()
  filter(TRT == "WS") %>%
  rename(genotype = TAXA) %>%
  group_by(genotype) %>%
  summarize(yield_mean = mean(YIELD, na.rm = TRUE)) %>%
  pull(genotype) -> genotypes_early_flowering

klein_data %>%
  filter(Pollen.GDD > 1425) %>%
  #ggplot(aes(x=Pollen.GDD)) + geom_histogram()
  filter(TRT == "WS") %>%
  rename(genotype = TAXA) %>%
  group_by(genotype) %>%
  summarize(yield_mean = mean(YIELD, na.rm = TRUE)) %>%
  pull(genotype) -> genotypes_late_flowering

  
  

##################################
#   Obtaining optimum Phenotype  #
#       Maize                    #
##################################
all %>%
  filter(env == "AZ") %>%
  filter(treatment == "WS") %>%
  mutate(env_ID = paste(env, year, treatment, sep = "_")) %>%
  mutate(
    env_ID = str_replace_all(env_ID, "AZ_20", ""),
    env_ID = str_replace_all(env_ID, "_", "")) %>% 
  group_by(genotype) %>% 
  summarise(mean_yield = mean(yield_g, na.rm=TRUE)) -> optimum_distance_df

# Histogram to see the yield variation under drought stress
hist(optimum_distance_df$mean_yield)

# Establish the quantiles 1 and 3rd quantiles
q1_rdpi <- quantile(optimum_distance_df$mean_yield, 0.25, na.rm = TRUE)
q3_rdpi <- quantile(optimum_distance_df$mean_yield, 0.75, na.rm = TRUE)

# Obtaining the Best genotypes 
optimum_distance_df %>%
  mutate(bulks = case_when(mean_yield > q3_rdpi ~ "Best",
                           mean_yield < q1_rdpi ~ "Worst",
                           TRUE ~ "normal")) %>%
  select(genotype, bulks) -> bulks

# setting levels for treatments 
all$treatment = factor(all$treatment, levels = c("HN", "LN", "WW", "WS"))

# Ploting the best and worst bulks 
all %>%
  filter(env == "AZ") %>%
  #mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(bulks, by='genotype') %>%
  filter(bulks != "normal") %>%
  ggplot(aes(x=bulks , y=yield_g, fill=treatment)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = treatment), alpha=.5, size=1.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  labs(title = "Best and Worst Bulks")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Obtaining the dataset fo r the best genotypes   
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  left_join(bulks, by='genotype') %>%
  filter(treatment == "WS") %>%
  column_to_rownames(var = "genotype") %>%
  filter(bulks == "Best") %>%
  select(bf_branches.cm, rca_.,nometv_count) -> rootProc # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm

# Ivan editions end

# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()

# Select number of clusters
pamRes <- pam(rootProc, 3)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
maize_yield_stable_clusters <- sil_data %>%
  filter(sil_width > 0.25) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Maize") %>% 
  mutate(category = "Best") 



# Obtaining the average root profile morphology under stress
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  ungroup() %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE))) %>%
  mutate(cluster = "Reference") %>%
  select(cluster, bf_branches.cm, rca_.,nometv_count) -> maize_reference # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm

# Obtaining the root profiles of the high yielding clusters
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  group_by(cluster) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  select(cluster, bf_branches.cm, rca_.,nometv_count) %>%
  mutate(cluster = as.character(cluster))-> maize_high_yield_clusters # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm
  
# Joining 
maize_reference %>%
  bind_rows(maize_high_yield_clusters)

my_palette2 <- c(
  "Reference"     = "darkgreen", 
  "1" = "red", 
  "2"     = "blue",
  "3" = "magenta")

# Making a Radar plot showing the Reference, and high yielding root profiles
maize_reference %>%
  bind_rows(maize_high_yield_clusters) %>%
  #select(-yield_g) %>%
  ggradar(
    # Límites de los valores
    grid.min = 0,    
    grid.mid = .5,       
    grid.max = 1,     
    values.radar = c("0","0.5", "1"), 
    # Personalización de colores de las líneas de guía
    gridline.mid.colour = "red",   # Línea del 0 en rojo
    grid.label.size = 4, 
    background.circle.colour = "white",
    group.colours = my_palette2,
    axis.label.size = 4
  ) +
  labs(title = "Best performers (Cluster 1, 2 & 3), and Reference (mean of all genotypes)") + 
  theme(plot.title = element_text(hjust = 0.5, size = 15),
        legend.position = "top")

# check what cluster is the best of them: 
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>%
  mutate(cluster = case_when(is.na(cluster) ~ "normal",
                             TRUE ~ as.character(cluster))) -> clusters_inside_best_performers


clusters_inside_best_performers %>%
  ggplot(aes(x=cluster , y=yield_g, fill=cluster)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = cluster), alpha=.5, size=1.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  labs(title = "Yield of clusters 1, 2 and 3")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))



all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  select(-treatment) %>% 
  select(genotype, yield_g, bf_branches.cm, rca_.,nometv_count) -> all_genotypes



# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c1_vals <- maize_high_yield_clusters %>% filter(cluster == "1") %>% select(-cluster)
c2_vals <- maize_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c3_vals <- maize_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)

# 2. Calculate the differences and distances
genotype_metrics <- all_genotypes %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c1 = sqrt(rowSums((select(., bf_branches.cm:nometv_count) - 
                                 as.list(c1_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c2 = sqrt(rowSums((select(., bf_branches.cm:nometv_count) - 
                                 as.list(c2_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., bf_branches.cm:nometv_count) - 
                                 as.list(c3_vals))^2))
  )


# Validation that the clusters 1,2 and 3 have the lowest distance to clusters 1, 2, and 3. 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c2, y=dist_to_c1, color=cluster)) +
  geom_point(size=2) +
  stat_ellipse(type = "norm") +
  labs(x = "Distance to Optimum Cluster 1", y = "Distance to the Optimum Cluster 2", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Validation that the clusters 1,2 and 3 have the lowest distance to clusters 1, 2, and 3. 
klein_data %>%
  filter(TRT == "WS") %>%
  rename(genotype = TAXA) %>%
  group_by(genotype) %>%
  summarize(flowering_time = mean(Pollen.GDD, na.rm = TRUE)) -> flowering_time_klein



clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  mutate(flowering_cat = case_when(flowering_time < 1200 ~ "Early",
                                   flowering_time > 1200 & flowering_time < 1400 ~ "Intermediate",
                                   flowering_time > 1400 ~ "Late")) %>%
  ggplot(aes(x=flowering_cat, y=yield_g )) + 
  geom_boxplot()



# Cluster 1
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c1, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  labs(x = "Distance to Optimum Cluster 1", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_a

# Cluster 2
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c2, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  labs(x = "Distance to Optimum Cluster 2", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_b

# Cluster 3
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  #filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c3, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  labs(x = "Distance to Optimum Cluster 3", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_c


# Making Fig 6 complete
ggarrange(Fig_OP_a,
          Fig_OP_b,
          Fig_OP_c,
          ncol = 3, nrow = 1,
          align = "hv",
          labels = c("A", "B", "C"),
          font.label = list(size = 20))


# Correlation plot Distance to cluster 1
genotype_metrics %>%
  #filter(dist_to_c2 > .57) %>%
  ggplot(aes(x=dist_to_c1, y=yield_g )) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Distance to Cluster 1", y = "Yield (g)", title = "Distance to the Optimum Cluster 1") +
  stat_cor(method = "pearson", size =7) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Correlation plot Distance to cluster 2
genotype_metrics %>%
  #filter(dist_to_c1 > .53) %>%
  ggplot(aes(x=dist_to_c2, y=yield_g )) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Distance to Cluster 2", y = "Yield (g)", title = "Distance to the Optimum Cluster 2") +
  stat_cor(method = "pearson", size =7) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))

# Correlation plot Distance to cluster 3
genotype_metrics %>%
  #filter(dist_to_c1 > .53) %>%
  ggplot(aes(x=dist_to_c3, y=yield_g )) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Distance to Cluster 2", y = "Yield (g)", title = "Distance to the Optimum Cluster 3") +
  stat_cor(method = "pearson", size =7) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Finding an overall metrics for "Optimal Cluster" 
genotype_metrics %>%
  mutate(min_dist = pmin(dist_to_c1, dist_to_c2, dist_to_c3, na.rm = TRUE)) %>%
  # Categorize based on that minimum distance
  mutate(performance_cat = case_when(
    min_dist <= 0.1 ~ "optimal",
    min_dist > 0.35  ~ "non-optimal",
    TRUE                  ~ "unknown"
  )) -> Distance_to_Optimal_phenotypes

# Looking at the distribution of the Optimal distances
hist(Distance_to_Optimal_phenotypes$min_dist)
hist(Distance_to_Optimal_phenotypes$bf_branches.cm) 
hist(Distance_to_Optimal_phenotypes$rca_.) 
hist(Distance_to_Optimal_phenotypes$nometv_count) 

# Looking at the best performes and the worst performers 
Distance_to_Optimal_phenotypes %>%
  ggplot(aes(x=performance_cat , y=yield_g, fill=performance_cat)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = performance_cat), alpha=.5, size=1.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  labs(title = "Yield of clusters 1, 2 and 3")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))



Distance_to_Optimal_phenotypes %>%
  #filter(dist_to_c1 > .53) %>%
  ggplot(aes(x=min_dist, y=yield_g )) + #, color=env
  geom_point(alpha =.5) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  labs(x = "Min Distance", y = "Yield (g)", title = "Minimum Distance value considering clusters 1, 2 and 3") +
  stat_cor(method = "pearson", size =7) +  
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# A. Ensure performance_cat is a factor
Distance_to_Optimal_phenotypes$performance_cat <- as.factor(Distance_to_Optimal_phenotypes$performance_cat)

# B. Run ANOVA
model <- aov(yield_g ~ performance_cat, data = Distance_to_Optimal_phenotypes)

# C. Run Tukey with agricolae (this replaces the 'cld' step)
# This function calculates the Tukey test AND the letters in one go
tukey_output <- HSD.test(model, "performance_cat", group = TRUE)

print(tukey_output$comparison)

# D. Extract the letters into a clean dataframe
# This creates a table with 'performance_cat' and 'groups' (the letters)
tk_letters_df <- tukey_output$groups %>%
  mutate(performance_cat = rownames(.)) %>%
  rename(letters = groups)

# E. Get the max yield for positioning the letters
# We join the letters to the max yield values
tk_labels <- Distance_to_Optimal_phenotypes %>%
  group_by(performance_cat) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "performance_cat")


Distance_to_Optimal_phenotypes %>%
  ggplot(aes(x = performance_cat, y = yield_g, fill = performance_cat)) +
  geom_boxplot(alpha = 0.5, width = 0.5, position = position_dodge(width = 0.9)) +
  geom_point(aes(color = performance_cat), alpha = 0.5, size = 1.5, 
             position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  
  # The label layer
  geom_text(data = tk_labels, aes(x = performance_cat, y = max_yield + 5, label = letters), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  
  labs(title = "Yield of clusters 1, 2 and 3",
       subtitle = "Significant differences indicated by Tukey HSD letters") +
  theme_minimal()



# Tratando de encontrar los cluster buenos buenos under Drought Stress


#####################################################################
#                                                                   #
#         Calculating the Distance to Optimum Phenotype             #
#                                                                   #
#####################################################################
# Cleaning data for outliers 
all %>%
  filter(env == "AZ") %>%
  select(genotype:treatment, biomass_g:medmetva_mm2) %>%
  group_by(treatment, genotype) %>%
  # --- LÍNEA PARA REMOVER OUTLIERS ---
  filter(if_all(biomass_g:medmetva_mm2, ~ {
    q1 <- quantile(.x, 0.25, na.rm = TRUE)
    q3 <- quantile(.x, 0.75, na.rm = TRUE)
    iqr <- q3 - q1
    .x >= (q1 - 1.5 * iqr) & .x <= (q3 + 1.5 * iqr)
  })) %>%
  # -----------------------------------
  summarise(across(
    .cols = biomass_g:medmetva_mm2, 
    .fns = ~ (sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE)) * 100
    ), .groups = "drop") %>%
  pivot_longer(cols = c(biomass_g:nometv_count), names_to = "phenotype", values_to = "CV") %>%
  ggplot(aes(x=CV)) + geom_histogram() + facet_wrap(~phenotype, scales="free")



##################################
#   Obtaining optimum Phenotype  #
#       Maize                    #
##################################
all %>%
  filter(env == "AZ") %>%
  filter(treatment == "WS") %>%
  mutate(env_ID = paste(env, year, treatment, sep = "_")) %>%
  mutate(
    env_ID = str_replace_all(env_ID, "AZ_20", ""),
    env_ID = str_replace_all(env_ID, "_", "")) %>% 
  group_by(genotype) %>% 
  summarise(mean_yield = mean(yield_g, na.rm=TRUE)) -> optimum_distance_df

# Histogram to see the yield variation under drought stress
hist(optimum_distance_df$mean_yield)

# Establish the quantiles 1 and 3rd quantiles
q1_rdpi <- quantile(optimum_distance_df$mean_yield, 0.25, na.rm = TRUE)
q3_rdpi <- quantile(optimum_distance_df$mean_yield, 0.75, na.rm = TRUE)

# Obtaining the Best genotypes 
optimum_distance_df %>%
  mutate(bulks = case_when(mean_yield > q3_rdpi ~ "Best",
                           mean_yield < q1_rdpi ~ "Worst",
                           TRUE ~ "normal")) %>%
  select(genotype, bulks) -> bulks

# setting levels for treatments 
all$treatment = factor(all$treatment, levels = c("HN", "LN", "WW", "WS"))

# Ploting the best and worst bulks 
all %>%
  filter(env == "AZ") %>%
  #mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(bulks, by='genotype') %>%
  filter(bulks != "normal") %>%
  ggplot(aes(x=bulks , y=yield_g, fill=treatment)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = treatment), alpha=.5, size=1.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  labs(title = "Best and Worst Bulks")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


###############################################
#                                             #
#     Iterating over all variables            #
#     to find the best feature combination    #
#                                             #
###############################################


library(dplyr)
library(cluster)
library(tidyr)
library(purrr)

# Creating Boruta data File
# Tidying data for machine learning
all %>%
  #filter(genotype %in% genotypes_intermediate_flowering) %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  left_join(bulks, by='genotype') %>%
  filter(treatment == "WS") %>%
  filter(bulks == "Best") %>%
  column_to_rownames(var = "genotype") %>%
  select(yield_g:medmetva_mm2) -> Boruta_data


# Making a vector with all the variables (for iteration)
Boruta_data %>%
  select(-yield_g) %>%
  colnames() -> all_vars

k_range <- 2:6  # Testing 2, 3, 4, 5, and 6 clusters

# 2. Pre-scale the data (so we don't repeat this in the loop)
# Note: We use na.omit() because PAM cannot handle NAs
scaled_base <- Boruta_data %>%
  ungroup() %>%
  na.omit() 


# 3. Generate all possible combinations (from 2 variables up to all 7)
combinations <- unlist(lapply(2:length(all_vars), function(x) {
  combn(all_vars, x, simplify = FALSE)
}), recursive = FALSE)


# 4. The Nested Iteration
# We use cross_df or a nested map to test every K for every combination
results_grid <- expand.grid(
  combo_id = 1:length(combinations),
  k_value = k_range
)

final_results <- map2_df(results_grid$combo_id, results_grid$k_value, function(id, k) {
  
  cols <- combinations[[id]]
  temp_data <- scaled_base[, cols]
  
  # Run PAM
  res <- tryCatch({
    fit <- pam(temp_data, k = k)
    fit$silinfo$avg.width
  }, error = function(e) return(NA))
  
  tibble(
    k = k,
    num_vars = length(cols),
    variables = paste(cols, collapse = ", "),
    avg_silhouette = res
  )
})

# 5. View the Top 10 "Global Winners"
global_winners <- final_results %>%
  arrange(desc(avg_silhouette))

global_winners %>% filter(str_detect(variables, "days_to_anthesis"))

global_winners %>%
  filter(num_vars > 2)

global_winners %>%
  filter(k > 4)

global_winners %>%
  #filter(k > 2) %>%
  #filter(num_vars > 2) %>%
  filter(avg_silhouette >.3) -> combinations_to_try

# End of Feture selection 
#################################################

# Start of evaluations of cluster 


# 1. Define the processing function
test_combination <- function(var_string, k_value, data_all, flowering_data) {
  
  # Convert "var1, var2" string into a vector of names
  selected_vars <- str_split(var_string, ", ")[[1]]
  
  tryCatch({
    # Prepare base data (similar to your rootProc steps)
    df_proc <- data_all %>%
      filter(env == "AZ") %>%
      group_by(genotype, treatment) %>%
      summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
      left_join(flowering_data, by='genotype') %>%
      # Scale only the variables needed for clustering
      mutate(across(all_of(selected_vars), 
                    ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
      filter(treatment == "WS") %>%
      column_to_rownames(var = "genotype")
    
    # Run PAM clustering
    pam_res <- pam(df_proc[, selected_vars], k = k_value)
    
    # Filter stable clusters using Silhouette (matching your > 0.3 threshold)
    sil <- silhouette(pam_res$cluster, dist(df_proc[, selected_vars]))
    sil_df <- as.data.frame(as.matrix(sil)) %>%
      mutate(genotype = rownames(df_proc)) %>%
      filter(sil_width > 0.3)
    
    # Join back to original yield data for ANOVA
    analysis_df <- data_all %>%
      filter(env == "AZ", treatment == "WS") %>%
      group_by(genotype) %>%
      summarise(yield_g = mean(yield_g, na.rm = TRUE), .groups = "drop") %>%
      inner_join(sil_df, by = "genotype") %>%
      mutate(cluster = as.factor(cluster))
    
    # Check if we have enough data/clusters to run ANOVA
    if(length(unique(analysis_df$cluster)) < 2) return(NULL)
    
    # Run ANOVA
    mod <- aov(yield_g ~ cluster, data = analysis_df)
    p_val <- summary(mod)[[1]][["Pr(>F)"]][1]
    
    # Run Tukey
    tukey <- HSD.test(mod, "cluster", group = TRUE)
    num_groups <- length(unique(tukey$groups$groups))
    
    # Return results as a small tibble
    tibble(
      anova_p = p_val,
      n_tukey_groups = num_groups,
      n_samples_retained = nrow(analysis_df)
    )
    
  }, error = function(e) return(NULL))
}

# 2. Run the loop across your combinations_to_try table
# We limit to top 100 for a test, or remove slice() for all
results <- combinations_to_try %>%
  # head(100) %>% # Test with a small batch first!
  mutate(stats = map2(variables, k, ~test_combination(.x, .y, all, flowering_time_klein))) %>%
  unnest(stats)

# 3. Filter for significant results
significant_combinations <- results %>%
  filter(anova_p < 0.05) %>%
  arrange(anova_p, desc(n_tukey_groups))


# End of evaluation of clusters

#################################################

# Obtaining the dataset fo r the best genotypes   
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  left_join(bulks, by='genotype') %>%
  filter(treatment == "WS") %>%
  column_to_rownames(var = "genotype") %>%
  #filter(bulks == "Best") %>%
  select(angle_degrees, ccfn_count, nometv_count) -> rootProc 

# What combinations have differences in yield? 
# ccfn_count, medmetva_mm2, flowering_time = hasta ahora el mas pro, 1 cluster unico y mejor que todos (3 clusters)
# angle_degrees, ccfn_count, nometv_count = el segundo mejor creo, hay buenas diferencias (4 clusters)
# ccfn_count, nometv_count, flowering_time = hasta ahora el mejor de todos, tiene un cluster que es top y unico (6 clusters)
# ll_mm, rxsa_mm2, ccs_um2 = hay un cluster top, pero otros 4 clusters que se le parecen (6 clusters)
# ll_mm, nometv_count, flowering_time = tambien es top, tiene un cluster "unico", pero con un poquito mas variacion que el anterior.
# ccs_um2, nometv_count, flowering_time = hay diferencias totales de 1 grupo, masomenos de dos grupos, y muy buenas a 1 grupo, mejor opcion hasta ahora
# bf_branches.cm, ccfn_count, medmetva_mm2 = hay poquitas diferencias, aunque tres clusters tiene "alto" rendimiento
# bf_branches.cm, rxsa_mm2, ccfn_count = no hay differencias obvias entre los clusters, aunque anova dice que si. 
# bf_branches.cm, ccfn_count = not very good differences for yield 
# medmetva_mm2, flowering_time = not very good differences for yield 
# rxsa_mm2, ccs_um2 = some differences between yield, but not super clear.. not good option





# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()

# Select number of clusters
pamRes <- pam(rootProc, 4)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
maize_yield_stable_clusters <- sil_data %>%
  filter(sil_width > 0.3) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Maize") #%>% 
  #mutate(category = "Best") 

# check what cluster is the best of them: 
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>% 
  mutate(cluster = case_when(is.na(cluster) ~ "No category", #filter(cluster != "No category") 
                             TRUE ~ as.character(cluster))) %>%
  filter(!genotype %in% c("B73Htrhm","DK87916W")) %>% # remove outliers 
  filter(cluster != "No category") -> clusters_inside_best_performers


# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ cluster, data = clusters_inside_best_performers)

summary(model)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "cluster", group = TRUE)

tukey_output

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(cluster = rownames(.)) %>%
  select(cluster, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- clusters_inside_best_performers %>%
  group_by(cluster) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "cluster")



clusters_inside_best_performers %>%
  ggplot(aes(x=cluster , y=yield_g, fill=cluster)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = cluster), alpha=.5, size=2, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  geom_text(data = tk_labels, 
            aes(x = cluster, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Clusters for all genotypes under drought stress", y="Yield (g)", x="Cluster")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> yield_5_clusters

yield_5_clusters



# Obtaining the average root profile morphology under stress
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  ungroup() %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE))) %>%
  mutate(cluster = "Reference") %>%
  select(cluster, angle_degrees, ccfn_count, nometv_count) -> maize_reference # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm #Opcion 3 angle_degrees, rxsa_mm2, ll_mm, nometv_count

# Obtaining the root profiles of the high yielding clusters
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  group_by(cluster) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  select(cluster, angle_degrees, ccfn_count, nometv_count) %>%
  mutate(cluster = as.character(cluster))-> maize_high_yield_clusters # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm #Opcion 3: angle_degrees, rxsa_mm2, ll_mm, nometv_count

# Joining 
maize_reference %>%
  bind_rows(maize_high_yield_clusters)


my_palette2 <- c(
  "Reference" = "#2D708EFF", # Professional Blue-Green
  "1"         = "#FDE725FF", # Bright Yellow
  "2"         = "#73D055FF", # Soft Green
  "4"         = "#FFA600", # Teal
  "3"         = "#440154FF" # Deep Purple
  #"5"         = "#FFA600"    # Bright Orange
)


# Making a Radar plot showing the Reference, and high yielding root profiles
maize_reference %>%
  bind_rows(maize_high_yield_clusters) %>%
  #select(-yield_g) %>%
  ggradar(
    # Límites de los valores
    grid.min = 0,    
    grid.mid = .5,       
    grid.max = 1,     
    values.radar = c("0","0.5", "1"), 
    # Personalización de colores de las líneas de guía
    gridline.mid.colour = "red",   # Línea del 0 en rojo
    grid.label.size = 4, 
    background.circle.colour = "white",
    group.colours = my_palette2,
    axis.label.size = 4
  ) +
  labs(title = "Root profiles of clusters") + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        legend.position = "right") -> Radar_5_clusters

Radar_5_clusters



ggarrange(yield_5_clusters,
          Radar_5_clusters,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  select(-treatment) %>% 
  select(genotype, yield_g, angle_degrees, ccfn_count, nometv_count) -> all_genotypes



# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c2_vals <- maize_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c4_vals <- maize_high_yield_clusters %>% filter(cluster == "4") %>% select(-cluster)
c3_vals <- maize_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)


# 2. Calculate the differences and distances
genotype_metrics <- all_genotypes %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c2 = sqrt(rowSums((select(., angle_degrees:nometv_count) - 
                                 as.list(c2_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c4 = sqrt(rowSums((select(., angle_degrees:nometv_count) - 
                                 as.list(c4_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., angle_degrees:nometv_count) - 
                                 as.list(c3_vals))^2))
  )


# Validation that the clusters 1,2 and 3 have the lowest distance to clusters 1, 2, and 3. 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c2, y=dist_to_c4, color=cluster)) +
  geom_point(size=2) +
  stat_ellipse(type = "norm") +
  labs(x = "Distance to Optimum Cluster 2", y = "Distance to the Optimum Cluster 4", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Validation that the clusters 2, 4 an 3 have the lowest distance to clusters 2, 4 and 3
# Cluster 2
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c2, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 2", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_a

# Cluster 4
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c4, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 4", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_b

# Cluster 3
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c3, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 3", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_c


# Making figure1 complete
ggarrange(Fig_OP_a,
          Fig_OP_b,
          Fig_OP_c,
          ncol = 3, nrow = 1,
          align = "hv",
          labels = c("A", "B", "C"),
          font.label = list(size = 20))


# Correlation of the Distance to Cluster 2 to Yield (g)
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c2, y=yield_g)) +
  geom_point(aes(color=cluster), size=2) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") + 
  labs(x = "Distance to Optimum Cluster 2", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) 


#####################################################################
#                                                                   #
#         Calculating if plasticity reduces                         #
#           the Distance to Optimum Phenotype                       #
#                                                                   #
#####################################################################
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  #filter(treatment == "WS") %>%
  #select(-treatment) %>% 
  select(genotype, treatment, yield_g, angle_degrees, ccfn_count, nometv_count) -> plasticity_and_Optimum_distance_df


# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c2_vals <- maize_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c4_vals <- maize_high_yield_clusters %>% filter(cluster == "4") %>% select(-cluster)
c3_vals <- maize_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)


genotype_metrics_Optimum_plasticity <- plasticity_and_Optimum_distance_df %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c2 = sqrt(rowSums((select(., angle_degrees:nometv_count) - 
                                 as.list(c2_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c4 = sqrt(rowSums((select(., angle_degrees:nometv_count) - 
                                 as.list(c4_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., angle_degrees:nometv_count) - 
                                 as.list(c3_vals))^2))
  )


# Making categories of plasticity version 2
genotype_metrics_Optimum_plasticity %>%
  select(genotype, treatment, dist_to_c2) %>%
  #ggplot(aes(x=dist_to_c1, color=treatment, fill = treatment)) + geom_histogram(position="dodge")
  pivot_wider(names_from = treatment, values_from = dist_to_c2) %>%
  mutate(dist_change = WS - WW) %>%
  #filter(dist_change > 0)
  #ggplot(aes(x=dist_change)) + geom_histogram()
  mutate(
    response_category = case_when(
      dist_change < .05 &  dist_change > -.05 ~ "Non-Plastic",
      dist_change > .05 ~ "Away from C2",
      dist_change < -.05 ~ "Towards C2")) %>%
  select(genotype, response_category) -> categories_of_plasticity

# Obtaining the genotypes with structure 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  pull(genotype) -> genotypes_with_cluster_structure

# Obtaining the Distance to cluster metrics:
genotype_metrics_Optimum_plasticity %>%
  select(genotype, dist_to_c2 ) -> distance_to_C2


my_palette3 <- c(
  "Non-Plastic" = "#2D708EFF", # Professional Blue-Green
  "Away from C2"         = "#73D055FF", # Soft Green
  "Towards C2"         = "#FFA600", # Bright Orange
  "Achieving C2"         = "#440154FF" # Deep Purple
)


# Water Stress
# Plotting the plasticity categories 
plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
                                TRUE ~ response_category)) %>%
  ggplot(aes(x=response_category, y=yield_g, fill=response_category)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = response_category, size=dist_to_c2), alpha=.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  labs(title = "Drought stress")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Statistical Test: 


library(agricolae)

# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) #%>%
  #filter(response_category %in% c("Achieving C2","Non-Plastic","Away from C2"))

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "response_category")


plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C2", "Towards C2", "Achieving C2"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = yield_g, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c2), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  # The Label Layer
  geom_text(data = tk_labels, 
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Drought stress", y= "Yield (g)", x="")+
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Drought_distance_to_c2

Drought_distance_to_c2


# Well water 
# Plotting the plasticity categories 
# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WW") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) #%>%
  #filter(response_category %in% c("Achieving C2","Away from C2","Non-Plastic"))

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "response_category")


plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C2", "Towards C2", "Achieving C2"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = yield_g, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c2), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  # The Label Layer
  geom_text(data = tk_labels, size =5,
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Well water", y= "Yield (g)", x="")+
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Well_water_distance_to_c2

Well_water_distance_to_c2



ggarrange(Well_water_distance_to_c2,
          Drought_distance_to_c2,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


# Making a graph to compare the root plasticity categories with the yield plasticity
# Obtain Yield Plasticity
plasticity_three_models %>%
  ungroup() %>%
  filter(phenotype == "yield") %>%
  filter(model == "RDPI") %>%
  select(genotype, plasticity) %>%
  group_by(genotype) %>%
  mutate(plasticity = mean(plasticity, na.rm=TRUE)) %>%
  unique() -> plasticity_yield 

# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  left_join(plasticity_yield, by='genotype', relationship = "many-to-many") %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  #filter(response_category %in% c("Achieving C2","Away from C2","Non-Plastic")) %>%
  mutate(plasticity = plasticity *-1 )  # Hannah multiply plasticity to -1 to obtain the negative value

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(plasticity ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(plasticity, na.rm = TRUE)+.1) %>%
  left_join(tk_letters_df, by = "response_category")

plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C2", "Towards C2", "Achieving C2"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = plasticity, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c2), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  geom_text(data = tk_labels, 
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Yield stability vs Root Plasticity", y= "Yield stability (RDPI * -1)", x="")+
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Plasticity_and_distance_to_C2

Plasticity_and_distance_to_C2


#####################################################################
#                                                                   #
#         Repeating:                                                #
#         MAIZE                                                     #
#         Cluster Selection,                                        # 
#         Testing Yield STABILITY! differences                      #
#         Run the clusters and then measure the distance            #
#         to the Optimum Phenotype                                  #
#                                                                   #
#####################################################################

###############################################
#                                             #
#     Iterating over all variables            #
#     to find the best feature combination    #
#                                             #
###############################################


# Tidying data for machine learning
all %>%
  filter(env == "AZ") %>%
  filter(treatment == "WS") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>% # Klein data for flowering was filtered for drought in a previous step.
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  left_join(bulks, by='genotype') %>%
  #filter(bulks == "Best") %>%
  column_to_rownames(var = "genotype") %>%
  select(yield_g:flowering_time) -> Boruta_data

# Making a vector with all the variables (for iteration)
Boruta_data %>%
  select(-yield_g) %>%
  colnames() -> all_vars

k_range <- 2:6  # Testing 2, 3, 4, 5, and 6 clusters

# 2. Pre-scale the data (so we don't repeat this in the loop)
# Note: We use na.omit() because PAM cannot handle NAs
scaled_base <- Boruta_data %>%
  ungroup() %>%
  na.omit() 


# 3. Generate all possible combinations (from 2 variables up to all 7)
combinations <- unlist(lapply(2:length(all_vars), function(x) {
  combn(all_vars, x, simplify = FALSE)
}), recursive = FALSE)

# Supplementary table 
# build a tidy data frame
df_combinations_supp <- data.frame(
  combination_id = seq_along(combinations),
  n_traits = sapply(combinations, length),
  traits = sapply(combinations, function(x) paste(x, collapse = ", "))
)

write.csv(df_combinations_supp, file="trait_combinations_maize.csv")



# 4. The Nested Iteration
# We use cross_df or a nested map to test every K for every combination
results_grid <- expand.grid(
  combo_id = 1:length(combinations),
  k_value = k_range
)

final_results <- map2_df(results_grid$combo_id, results_grid$k_value, function(id, k) {
  
  cols <- combinations[[id]]
  temp_data <- scaled_base[, cols]
  
  # Run PAM
  res <- tryCatch({
    fit <- pam(temp_data, k = k)
    fit$silinfo$avg.width
  }, error = function(e) return(NA))
  
  tibble(
    k = k,
    num_vars = length(cols),
    variables = paste(cols, collapse = ", "),
    avg_silhouette = res
  )
})

# 5. View the Top 10 "Global Winners"
global_winners <- final_results %>%
  arrange(desc(avg_silhouette))

write.csv(global_winners, file = "trait_combinations_results_maize.csv" )

global_winners %>% filter(str_detect(variables, "days_to_anthesis"))

global_winners %>%
  filter(num_vars > 2)

global_winners %>%
  filter(k > 4)

global_winners %>%
  #filter(k > 2) %>%
  filter(num_vars > 2) %>%
  filter(avg_silhouette >.2) -> combinations_to_try

write.csv(combinations_to_try, file="trait_combinations_filtered_maize.csv")

# End of Feture selection 
#################################################
# Getting Plasticity data
plasticity_three_models %>%
  ungroup() %>%
  filter(phenotype == "yield") %>%
  filter(model == "RDPI") %>%
  select(genotype, plasticity) %>%
  group_by(genotype) %>%
  mutate(plasticity = mean(plasticity, na.rm=TRUE)) %>%
  unique() -> plasticity_yield 

# Start of evaluations of cluster 

# 1. Define the processing function
test_combination <- function(var_string, k_value, data_all, flowering_data) {
  
  # Convert "var1, var2" string into a vector of names
  selected_vars <- str_split(var_string, ", ")[[1]]
  
  tryCatch({
    # Prepare base data (similar to your rootProc steps)
    df_proc <- data_all %>%
      filter(env == "AZ") %>%
      group_by(genotype, treatment) %>%
      summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
      left_join(flowering_data, by='genotype') %>%
      # Scale only the variables needed for clustering
      mutate(across(all_of(selected_vars), 
                    ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
      filter(treatment == "WS") %>%
      column_to_rownames(var = "genotype")
    
    # Run PAM clustering
    pam_res <- pam(df_proc[, selected_vars], k = k_value)
    
    # Filter stable clusters using Silhouette (matching your > 0.3 threshold)
    sil <- silhouette(pam_res$cluster, dist(df_proc[, selected_vars]))
    sil_df <- as.data.frame(as.matrix(sil)) %>%
      mutate(genotype = rownames(df_proc)) %>%
      filter(sil_width > 0.3)
    
    # Join back to original yield data for ANOVA
    analysis_df <- data_all %>%
      filter(env == "AZ", treatment == "WS") %>%
      group_by(genotype) %>%
      left_join(plasticity_yield, by='genotype') %>%
      summarise(plasticity = mean(plasticity, na.rm = TRUE), .groups = "drop") %>%
      inner_join(sil_df, by = "genotype") %>%
      mutate(cluster = as.factor(cluster))
    
    # Check if we have enough data/clusters to run ANOVA
    if(length(unique(analysis_df$cluster)) < 2) return(NULL)
    
    # Run ANOVA
    mod <- aov(plasticity ~ cluster, data = analysis_df)
    p_val <- summary(mod)[[1]][["Pr(>F)"]][1]
    
    # Run Tukey
    tukey <- HSD.test(mod, "cluster", group = TRUE)
    num_groups <- length(unique(tukey$groups$groups))
    
    # Return results as a small tibble
    tibble(
      anova_p = p_val,
      n_tukey_groups = num_groups,
      n_samples_retained = nrow(analysis_df)
    )
    
  }, error = function(e) return(NULL))
}

# 2. Run the loop across your combinations_to_try table
# We limit to top 100 for a test, or remove slice() for all
results <- combinations_to_try %>%
  # head(100) %>% # Test with a small batch first!
  mutate(stats = map2(variables, k, ~test_combination(.x, .y, all, flowering_time_klein))) %>%
  unnest(stats)



# 3. Filter for significant results
significant_combinations <- results %>%
  filter(anova_p < 0.05) %>%
  arrange(anova_p, desc(n_tukey_groups))

write.csv(significant_combinations, file="significant_combinations_maize.csv")

# End of evaluation of clusters

#################################################

# Obtaining the dataset fo r the best genotypes   
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  left_join(bulks, by='genotype') %>%
  filter(treatment == "WS") %>%
  column_to_rownames(var = "genotype") %>%
  #filter(bulks == "Best") %>%
  select(ccfn_count, medmetva_mm2, flowering_time) -> rootProc 

# What combinations have differences in yield? 
# ccfn_count, medmetva_mm2, flowering_time = hasta ahora el mas pro, 1 cluster unico y mejor que todos (3 clusters)
# angle_degrees, ccfn_count, nometv_count = el segundo mejor creo, hay buenas diferencias (4 clusters)
# ccfn_count, nometv_count, flowering_time = hasta ahora el mejor de todos, tiene un cluster que es top y unico (6 clusters)
# ll_mm, rxsa_mm2, ccs_um2 = hay un cluster top, pero otros 4 clusters que se le parecen (6 clusters)
# ll_mm, nometv_count, flowering_time = tambien es top, tiene un cluster "unico", pero con un poquito mas variacion que el anterior.
# ccs_um2, nometv_count, flowering_time = hay diferencias totales de 1 grupo, masomenos de dos grupos, y muy buenas a 1 grupo, mejor opcion hasta ahora
# bf_branches.cm, ccfn_count, medmetva_mm2 = hay poquitas diferencias, aunque tres clusters tiene "alto" rendimiento
# bf_branches.cm, rxsa_mm2, ccfn_count = no hay differencias obvias entre los clusters, aunque anova dice que si. 
# bf_branches.cm, ccfn_count = not very good differences for yield 
# medmetva_mm2, flowering_time = not very good differences for yield 
# rxsa_mm2, ccs_um2 = some differences between yield, but not super clear.. not good option


# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()


# Select number of clusters
pamRes <- pam(rootProc, 3)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# visualizing the clusters: 
# Remove any rows that contain NA values
rootProc_clean <- na.omit(rootProc)

# Then run your pipeline using the cleaned dataset:
dsm <- daisy(rootProc_clean, metric = "euclidean", stand = FALSE)
pamRes <- pam(rootProc_clean, 3)

fviz_cluster(pamRes, 
             data = rootProc_clean, # Use whichever cleaned data name worked for you
             geom = "point",        # This removes the labels from all the dots
             ellipse.type = "convex", 
             repel = TRUE,  
             ggtheme = theme_classic())


# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
maize_yield_stable_clusters <- sil_data %>%
  filter(sil_width > 0.3) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Maize") #%>% 
#mutate(category = "Best") 

# check what cluster is the best of them: 
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>% 
  mutate(cluster = case_when(is.na(cluster) ~ "No category", #filter(cluster != "No category") 
                             TRUE ~ as.character(cluster))) %>%
  filter(!genotype %in% c("B73Htrhm","DK87916W")) %>% # remove outliers 
  filter(cluster != "No category") -> clusters_inside_best_performers


# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ cluster, data = clusters_inside_best_performers)


summary(model)
# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "cluster", group = TRUE)

tukey_output

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(cluster = rownames(.)) %>%
  select(cluster, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- clusters_inside_best_performers %>%
  group_by(cluster) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "cluster")



clusters_inside_best_performers %>%
  ggplot(aes(x=cluster , y=yield_g, fill=cluster)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = cluster), alpha=.5, size=2, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  geom_text(data = tk_labels, 
            aes(x = cluster, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Clusters for all genotypes under drought stress", y="Yield (g)", x="Cluster")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> yield_5_clusters_maize

yield_5_clusters_maize

# Table 2

# Extracting the raw data to make a table for the paper
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  group_by(cluster) %>%
  summarise(across(yield_g:flowering_time, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  select(cluster, ccfn_count, medmetva_mm2, flowering_time) %>%
  mutate(cluster = as.character(cluster))-> maize_cluster_plenotypes_table2


# Avg / Min / Max values 
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  ungroup() %>%
  summarise(
    ccfn_min  = min(ccfn_count),
    ccfn_mean = mean(ccfn_count),
    ccfn_max  = max(ccfn_count),
    
    medmetva_min  = min(medmetva_mm2),
    medmetva_mean = mean(medmetva_mm2),
    medmetva_max  = max(medmetva_mm2),
    
    ft_min  = min(flowering_time),
    ft_mean = mean(flowering_time),
    ft_max  = max(flowering_time)
  ) %>%
  pivot_longer(
    everything(),
    names_to = c("trait_2", ".value"),
    names_sep = "_"
  ) -> mean_values_table_2

# Puting tables together
maize_cluster_plenotypes_table2 %>%
  pivot_longer(
    cols = c(ccfn_count, medmetva_mm2, flowering_time),
    names_to = "trait",
    values_to = "value"
  ) %>%
  pivot_wider(
    names_from = cluster,
    values_from = value
  ) %>%
  bind_cols(mean_values_table_2) %>%
  select(-trait_2) -> final_table2

write.csv(final_table2, "maize_cluster_phenotypes.csv")

# Obtaining the average root profile morphology under stress
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  ungroup() %>%
  summarise(across(yield_g:flowering_time, ~ mean(.x, na.rm = TRUE))) %>%
  mutate(cluster = "Reference") %>%
  select(cluster, ccfn_count, medmetva_mm2, flowering_time) -> maize_reference # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm #Opcion 3 angle_degrees, rxsa_mm2, ll_mm, nometv_count


# Obtaining the root profiles of the high yielding clusters
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(maize_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  group_by(cluster) %>%
  summarise(across(yield_g:flowering_time, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  select(cluster, ccfn_count, medmetva_mm2, flowering_time) %>%
  mutate(cluster = as.character(cluster))-> maize_high_yield_clusters # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm #Opcion 3: angle_degrees, rxsa_mm2, ll_mm, nometv_count






# Joining 
maize_reference %>%
  bind_rows(maize_high_yield_clusters)


my_palette2 <- c(
  "Reference" = "#2D708EFF", # Professional Blue-Green
  "1"         = "#FDE725FF", # Bright Yellow
  "2"         = "#73D055FF", # Soft Green
  "3"         = "#440154FF" # Deep Purple
  #"4"         = "#FFA600"    # Bright Orange
)


# Making a Radar plot showing the Reference, and high yielding root profiles
maize_reference %>%
  bind_rows(maize_high_yield_clusters) %>%
  #select(-yield_g) %>%
  ggradar(
    # Límites de los valores
    grid.min = 0,    
    grid.mid = .5,       
    grid.max = 1,     
    values.radar = c("0","0.5", "1"), 
    # Personalización de colores de las líneas de guía
    gridline.mid.colour = "red",   # Línea del 0 en rojo
    grid.label.size = 4, 
    background.circle.colour = "white",
    group.colours = my_palette2,
    axis.label.size = 4
  ) +
  labs(title = "Root profiles of clusters") + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        legend.position = "right") -> Radar_5_clusters

Radar_5_clusters



ggarrange(yield_5_clusters_maize,
          Radar_5_clusters,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  select(-treatment) %>% 
  select(genotype, yield_g, ccfn_count, medmetva_mm2, flowering_time) -> all_genotypes



# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c1_vals <- maize_high_yield_clusters %>% filter(cluster == "1") %>% select(-cluster)
c2_vals <- maize_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c3_vals <- maize_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)


# 2. Calculate the differences and distances
genotype_metrics <- all_genotypes %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c1 = sqrt(rowSums((select(., ccfn_count:flowering_time) - 
                                 as.list(c1_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c2 = sqrt(rowSums((select(., ccfn_count:flowering_time) - 
                                 as.list(c2_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., ccfn_count:flowering_time) - 
                                 as.list(c3_vals))^2))
  )


# Validation that the clusters 1,2 and 3 have the lowest distance to clusters 1, 2, and 3. 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c2, y=dist_to_c1, color=cluster)) +
  geom_point(size=2) +
  stat_ellipse(type = "norm") +
  labs(x = "Distance to Optimum Cluster 2", y = "Distance to the Optimum Cluster 1", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Validation that the clusters 2, 4 an 3 have the lowest distance to clusters 2, 4 and 3
# Cluster 2
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  #left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c2, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 2", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_a

# Cluster 1
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  #left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c1, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 1", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_b

# Cluster 3
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  #left_join(flowering_time_klein, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c3, y=yield_g, color=cluster)) +
  geom_point(aes(size=flowering_time), alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 3", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_c


# Making figure1 complete
ggarrange(Fig_OP_a,
          Fig_OP_b,
          Fig_OP_c,
          ncol = 3, nrow = 1,
          align = "hv",
          labels = c("A", "B", "C"),
          font.label = list(size = 20))


# Correlation of the Distance to Cluster 2 to Yield (g)
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c2, y=yield_g)) +
  geom_point(aes(color=cluster), size=2) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") + 
  labs(x = "Distance to Optimum Cluster 2", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) 


#####################################################################
#                                                                   #
#         Calculating if plasticity reduces                         #
#           the Distance to Optimum Phenotype                       #
#                                                                   #
#####################################################################
all %>%
  filter(env == "AZ") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  left_join(flowering_time_klein, by='genotype') %>%
  mutate(across(angle_degrees:flowering_time, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  #filter(treatment == "WS") %>%
  #select(-treatment) %>% 
  select(genotype, treatment, yield_g, ccfn_count, medmetva_mm2, flowering_time) -> plasticity_and_Optimum_distance_df


# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c1_vals <- maize_high_yield_clusters %>% filter(cluster == "1") %>% select(-cluster)
c2_vals <- maize_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c3_vals <- maize_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)


genotype_metrics_Optimum_plasticity <- plasticity_and_Optimum_distance_df %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c1 = sqrt(rowSums((select(., ccfn_count:flowering_time) - 
                                 as.list(c1_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c2 = sqrt(rowSums((select(., ccfn_count:flowering_time) - 
                                 as.list(c2_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., ccfn_count:flowering_time) - 
                                 as.list(c3_vals))^2))
  )


# Making categories of plasticity version 2
genotype_metrics_Optimum_plasticity %>%
  select(genotype, treatment, dist_to_c2) %>%
  #ggplot(aes(x=dist_to_c1, color=treatment, fill = treatment)) + geom_histogram(position="dodge")
  pivot_wider(names_from = treatment, values_from = dist_to_c2) %>%
  mutate(dist_change = WS - WW) %>%
  #filter(dist_change > 0)
  #ggplot(aes(x=dist_change)) + geom_histogram()
  mutate(
    response_category = case_when(
      dist_change < .05 &  dist_change > -.05 ~ "Non-Plastic",
      dist_change > .05 ~ "Away from C2",
      dist_change < -.05 ~ "Towards C2")) %>%
  select(genotype, response_category) -> categories_of_plasticity

# Obtaining the genotypes with structure 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  pull(genotype) -> genotypes_with_cluster_structure

# Obtaining the Distance to cluster metrics:
genotype_metrics_Optimum_plasticity %>%
  select(genotype, dist_to_c2 ) -> distance_to_C2


my_palette3 <- c(
  "Non-Plastic" = "#2D708EFF", # Professional Blue-Green
  "Away from C2"         = "#73D055FF", # Soft Green
  "Towards C2"         = "#FFA600", # Bright Orange
  "Achieving C2"         = "#440154FF" # Deep Purple
)


# Water Stress
# Plotting the plasticity categories 
plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
                                       TRUE ~ response_category)) %>%
  drop_na() %>%
  ggplot(aes(x=response_category, y=yield_g, fill=response_category)) +
  #geom_violin(trim=FALSE, alpha=.5) +
  # Replace geom_jitter with geom_point + position_jitterdodge
  geom_point(aes(color = response_category, size=dist_to_c2), alpha=.5, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  labs(title = "Drought stress")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.title.x = element_text(size = 10),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Statistical Test: 


library(agricolae)

# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  drop_na()#%>%
#filter(response_category %in% c("Achieving C2","Non-Plastic","Away from C2"))

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "response_category")


plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C2", "Towards C2", "Achieving C2"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = yield_g, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c2), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  # The Label Layer
  geom_text(data = tk_labels, 
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Drought stress", y= "Yield (g)", x="")+
  scale_y_continuous(limits = c(20, 150)) +
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Drought_distance_to_c2

Drought_distance_to_c2


# Well water 
# Plotting the plasticity categories 
# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WW") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  drop_na() #%>%
#filter(response_category %in% c("Achieving C2","Away from C2","Non-Plastic"))

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "response_category")


plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C2", "Towards C2", "Achieving C2"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = yield_g, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c2), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  # The Label Layer
  geom_text(data = tk_labels, size =5,
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Well watered", y= "Yield (g)", x="")+
  scale_y_continuous(limits = c(20, 150)) +
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Well_water_distance_to_c2

Well_water_distance_to_c2



ggarrange(Well_water_distance_to_c2,
          Drought_distance_to_c2,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


# Making a graph to compare the root plasticity categories with the yield plasticity
# Obtain Yield Plasticity
plasticity_three_models %>%
  ungroup() %>%
  filter(phenotype == "yield") %>%
  filter(model == "RDPI") %>%
  select(genotype, plasticity) %>%
  group_by(genotype) %>%
  mutate(plasticity = mean(plasticity, na.rm=TRUE)) %>%
  unique() -> plasticity_yield 

# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  left_join(plasticity_yield, by='genotype', relationship = "many-to-many") %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C2, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C2" & dist_to_c2 < .2 ~ "Achieving C2",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  drop_na() %>%
  #filter(response_category %in% c("Achieving C2","Away from C2","Non-Plastic")) %>%
  mutate(plasticity = plasticity *-1 )  # Hannah multiply plasticity to -1 to obtain the negative value

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(plasticity ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(plasticity, na.rm = TRUE)+.1) %>%
  left_join(tk_letters_df, by = "response_category")

plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C2", "Towards C2", "Achieving C2"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = plasticity, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c2), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  geom_text(data = tk_labels, 
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Yield stability vs Root Plasticity", y= "Yield stability (RDPI * -1)", x="")+
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Plasticity_and_distance_to_C2_maize

Plasticity_and_distance_to_C2_maize



#####################################################################
#                                                                   #
#         Repeating:                                                #
#         BARLEY                                                    #
#         Cluster Selection,                                        #
#                                                                   #
#         Testing Yield STABILITY! differences                      #
#         Run the clusters and then measure the distance            #
#         to the Optimum Phenotype                                  #
#                                                                   #
#####################################################################

###############################################
#                                             #
#     Iterating over all variables            #
#     to find the best feature combination    #
#                                             #
###############################################


# Tidying data for machine learning
all_barley %>%
  filter(treatment == "WS") %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  column_to_rownames(var = "genotype") %>%
  select(yield_g:medmetva_mm2) -> Boruta_data

# Making a vector with all the variables (for iteration)
Boruta_data %>%
  select(-yield_g) %>%
  colnames() -> all_vars

k_range <- 2:6  # Testing 2, 3, 4, 5, and 6 clusters

# 2. Pre-scale the data (so we don't repeat this in the loop)
# Note: We use na.omit() because PAM cannot handle NAs
scaled_base <- Boruta_data %>%
  ungroup() %>%
  na.omit() 


# 3. Generate all possible combinations (from 2 variables up to all 7)
combinations <- unlist(lapply(2:length(all_vars), function(x) {
  combn(all_vars, x, simplify = FALSE)
}), recursive = FALSE)

# Supplementary table 
# build a tidy data frame
df_combinations_supp <- data.frame(
  combination_id = seq_along(combinations),
  n_traits = sapply(combinations, length),
  traits = sapply(combinations, function(x) paste(x, collapse = ", "))
)

write.csv(df_combinations_supp, file="trait_combinations_barley.csv")


# 4. The Nested Iteration
# We use cross_df or a nested map to test every K for every combination
results_grid <- expand.grid(
  combo_id = 1:length(combinations),
  k_value = k_range
)

final_results <- map2_df(results_grid$combo_id, results_grid$k_value, function(id, k) {
  
  cols <- combinations[[id]]
  temp_data <- scaled_base[, cols]
  
  # Run PAM
  res <- tryCatch({
    fit <- pam(temp_data, k = k)
    fit$silinfo$avg.width
  }, error = function(e) return(NA))
  
  tibble(
    k = k,
    num_vars = length(cols),
    variables = paste(cols, collapse = ", "),
    avg_silhouette = res
  )
})

# 5. View the Top 10 "Global Winners"
global_winners <- final_results %>%
  arrange(desc(avg_silhouette))


global_winners %>%
  filter(num_vars > 2)

global_winners %>%
  filter(k > 4)


write.csv(global_winners, file="trait_combinations_results_barley.csv")

global_winners %>%
  #filter(k > 2) %>%
  filter(num_vars > 2) %>%
  filter(avg_silhouette >.2) -> combinations_to_try

write.csv(combinations_to_try, file="trait_combinations_filtered_barley.csv")

# End of Feture selection 
#################################################
# Getting Plasticity data
plasticity_three_models %>%
  ungroup() %>%
  filter(phenotype == "yield") %>%
  filter(model == "RDPI") %>%
  select(genotype, plasticity) %>%
  group_by(genotype) %>%
  mutate(plasticity = mean(plasticity, na.rm=TRUE)) %>%
  unique() -> plasticity_yield 


# Start of evaluations of cluster 
# 1. Define the processing function
test_combination <- function(var_string, k_value, data_all) {
  
  # Convert "var1, var2" string into a vector of names
  selected_vars <- str_split(var_string, ", ")[[1]]
  
  tryCatch({
    # Prepare base data (similar to your rootProc steps)
    df_proc <- data_all %>%
      group_by(genotype, treatment) %>%
      summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
      # Scale only the variables needed for clustering
      mutate(across(all_of(selected_vars), 
                    ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
      filter(treatment == "WS") %>%
      column_to_rownames(var = "genotype")
    
    # Run PAM clustering
    pam_res <- pam(df_proc[, selected_vars], k = k_value)
    
    # Filter stable clusters using Silhouette (matching your > 0.3 threshold)
    sil <- silhouette(pam_res$cluster, dist(df_proc[, selected_vars]))
    sil_df <- as.data.frame(as.matrix(sil)) %>%
      mutate(genotype = rownames(df_proc)) %>%
      filter(sil_width > 0.3)
    
    # Join back to original yield data for ANOVA
    analysis_df <- data_all %>%
      filter(treatment == "WS") %>%
      group_by(genotype) %>%
      left_join(plasticity_yield, by='genotype') %>%
      summarise(plasticity = mean(plasticity, na.rm = TRUE), .groups = "drop") %>%
      inner_join(sil_df, by = "genotype") %>%
      mutate(cluster = as.factor(cluster))
    
    # Check if we have enough data/clusters to run ANOVA
    if(length(unique(analysis_df$cluster)) < 2) return(NULL)
    
    # Run ANOVA
    mod <- aov(plasticity ~ cluster, data = analysis_df)
    p_val <- summary(mod)[[1]][["Pr(>F)"]][1]
    
    # Run Tukey
    tukey <- HSD.test(mod, "cluster", group = TRUE)
    num_groups <- length(unique(tukey$groups$groups))
    
    # Return results as a small tibble
    tibble(
      anova_p = p_val,
      n_tukey_groups = num_groups,
      n_samples_retained = nrow(analysis_df)
    )
    
  }, error = function(e) return(NULL))
}

# 2. Run the loop across your combinations_to_try table
# We limit to top 100 for a test, or remove slice() for all
results <- combinations_to_try %>%
  # head(100) %>% # Test with a small batch first!
  mutate(stats = map2(variables, k, ~test_combination(.x, .y, all_barley))) %>%
  unnest(stats)

# 3. Filter for significant results
significant_combinations <- results %>%
  filter(anova_p < 0.05) %>%
  arrange(anova_p, desc(n_tukey_groups))


write.csv(significant_combinations, file="significant_combinations_barley.csv")

# End of evaluation of clusters

#################################################

# Obtaining the dataset for the best genotypes   
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  column_to_rownames(var = "genotype") %>%
  #filter(bulks == "Best") %>%
  select(bf_branches.cm, rxsa_mm2, ccs_um2) -> rootProc 

# What combinations have differences in yield? 
# bf_branches.cm, rxsa_mm2, ccs_um2


# build dissimilarity matrix (This step takes several minutes)
dsm <- daisy(rootProc, metric = "euclidean", stand = FALSE)

# To create WSS plot to identify number of clusters
fviz_nbclust(rootProc, pam, method = "wss", k.max = 20) + theme_classic()


# Select number of clusters
pamRes <- pam(rootProc, 3)
# print PAM clustering output
print(pamRes)

# Create the Silhouette Plot
sil <- silhouette(pamRes$cluster, dist(rootProc))
fviz_silhouette(sil, palette = "Set2")

# visualizing the clusters: 
# Remove any rows that contain NA values
rootProc_clean <- na.omit(rootProc)

# Then run your pipeline using the cleaned dataset:
dsm <- daisy(rootProc_clean, metric = "euclidean", stand = FALSE)
pamRes <- pam(rootProc_clean, 3)

fviz_cluster(pamRes, 
             data = rootProc_clean, # Use whichever cleaned data name worked for you
             geom = "point",        # This removes the labels from all the dots
             ellipse.type = "convex", 
             repel = TRUE,  
             ggtheme = theme_classic())


# Extracting the Silhouette values and filtering >0.13

# 1. Convert to data frame correctly
sil_data <- as.data.frame(as.matrix(sil))

# 2. Add genotypes (ensure rootProc is the same data used for pamRes)
sil_data$genotype <- rownames(rootProc)

# 3. Filter for your threshold
barley_yield_stable_clusters <- sil_data %>%
  filter(sil_width > 0.3) %>%
  select(genotype, cluster, sil_width) %>%
  arrange(desc(sil_width)) %>%
  mutate(species = "Barley") 

# check what cluster is the best of them: 
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(barley_yield_stable_clusters, by='genotype') %>% 
  mutate(cluster = case_when(is.na(cluster) ~ "No category", #filter(cluster != "No category") 
                             TRUE ~ as.character(cluster))) %>%
  filter(cluster != "No category") -> clusters_inside_best_performers


# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ cluster, data = clusters_inside_best_performers)


summary(model)
# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "cluster", group = TRUE)

tukey_output

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(cluster = rownames(.)) %>%
  select(cluster, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- clusters_inside_best_performers %>%
  group_by(cluster) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "cluster")



clusters_inside_best_performers %>%
  ggplot(aes(x=cluster , y=yield_g, fill=cluster)) +
  geom_point(aes(color = cluster), alpha=.5, size=2, position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9)) + 
  geom_boxplot(alpha=.5, width=0.5, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  geom_text(data = tk_labels, 
            aes(x = cluster, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Clusters for all genotypes under drought stress", y="Yield (g)", x="Cluster")+
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> yield_5_clusters_barley

yield_5_clusters_barley


# Extracting raw values for table for the paper
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  ungroup() %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE))) %>%
  mutate(cluster = "Reference") %>%
  select(cluster, bf_branches.cm, rxsa_mm2, ccs_um2) -> barley_reference


# Extracting the raw data to make a table for the paper
# Table 2

# Extracting the raw data to make a table for the paper
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  filter(treatment == "WS") %>%
  left_join(barley_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  group_by(cluster) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  select(cluster, bf_branches.cm, rxsa_mm2, ccs_um2) %>%
  mutate(cluster = as.character(cluster))-> barley_cluster_phenotypes_table2


# Avg / Min / Max values 
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  filter(treatment == "WS") %>%
  left_join(barley_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  ungroup() %>%
  summarise(
    bf_min  = min(bf_branches.cm),
    bf_mean = mean(bf_branches.cm),
    bf_max  = max(bf_branches.cm),
    
    rxsa_min  = min(rxsa_mm2),
    rxsa_mean = mean(rxsa_mm2),
    rxsa_max  = max(rxsa_mm2),
    
    ccs_min  = min(ccs_um2),
    ccs_mean = mean(ccs_um2),
    ccs_max  = max(ccs_um2)
  ) %>%
  pivot_longer(
    everything(),
    names_to = c("trait_2", ".value"),
    names_sep = "_"
  ) -> mean_barley_values_table_2

# Puting tables together
barley_cluster_phenotypes_table2 %>%
  pivot_longer(
    cols = c(bf_branches.cm, rxsa_mm2, ccs_um2),
    names_to = "trait",
    values_to = "value"
  ) %>%
  pivot_wider(
    names_from = cluster,
    values_from = value
  ) %>%
  bind_cols(mean_barley_values_table_2) %>%
  select(-trait_2) -> final_table2_barley

write.csv(final_table2_barley, "barley_cluster_phenotypes.csv")




# Obtaining the root profiles of the high yielding clusters
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  left_join(barley_yield_stable_clusters, by='genotype') %>%
  drop_na() %>%
  group_by(cluster) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>% 
  select(cluster, bf_branches.cm, rxsa_mm2, ccs_um2) %>%
  mutate(cluster = as.character(cluster))-> barley_high_yield_clusters # Opcion 1: bf_branches.cm, rca_.,nometv_count # Opcion 2: ccs_um2, rxsa_mm2, ll_mm #Opcion 3: angle_degrees, rxsa_mm2, ll_mm, nometv_count



# Joining 
barley_reference %>%
  bind_rows(barley_high_yield_clusters)


my_palette2 <- c(
  "Reference" = "#2D708EFF", # Professional Blue-Green
  "1"         = "#FDE725FF", # Bright Yellow
  "2"         = "#73D055FF", # Soft Green
  "3"         = "#440154FF" # Deep Purple
  #"4"         = "#FFA600"    # Bright Orange
)


# Making a Radar plot showing the Reference, and high yielding root profiles
barley_reference %>%
  bind_rows(barley_high_yield_clusters) %>%
  #select(-yield_g) %>%
  ggradar(
    # Límites de los valores
    grid.min = 0,    
    grid.mid = .5,       
    grid.max = 1,     
    values.radar = c("0","0.5", "1"), 
    # Personalización de colores de las líneas de guía
    gridline.mid.colour = "red",   # Línea del 0 en rojo
    grid.label.size = 4, 
    background.circle.colour = "white",
    group.colours = my_palette2,
    axis.label.size = 4
  ) +
  labs(title = "Root profiles of clusters") + 
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        legend.position = "right") -> Radar_5_clusters

Radar_5_clusters



ggarrange(yield_5_clusters_barley,
          Radar_5_clusters,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  filter(treatment == "WS") %>%
  select(-treatment) %>% 
  select(genotype, yield_g, bf_branches.cm, rxsa_mm2, ccs_um2) -> all_genotypes



# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c1_vals <- barley_high_yield_clusters %>% filter(cluster == "1") %>% select(-cluster)
c2_vals <- barley_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c3_vals <- barley_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)


# 2. Calculate the differences and distances
genotype_metrics <- all_genotypes %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c1 = sqrt(rowSums((select(., bf_branches.cm:ccs_um2) - 
                                 as.list(c1_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c2 = sqrt(rowSums((select(., bf_branches.cm:ccs_um2) - 
                                 as.list(c2_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., bf_branches.cm:ccs_um2) - 
                                 as.list(c3_vals))^2))
  )


# Validation that the clusters 1,2 and 3 have the lowest distance to clusters 1, 2, and 3. 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c2, y=dist_to_c1, color=cluster)) +
  geom_point(size=2) +
  stat_ellipse(type = "norm") +
  labs(x = "Distance to Optimum Cluster 2", y = "Distance to the Optimum Cluster 1", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid")))


# Validation that the clusters 2, 4 an 3 have the lowest distance to clusters 2, 4 and 3
# Cluster 1
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c1, y=yield_g, color=cluster)) +
  geom_point( alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 1", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_a

# Cluster 2
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c2, y=yield_g, color=cluster)) +
  geom_point(alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 2", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_b

# Cluster 3
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  drop_na() %>%
  ggplot(aes(x=dist_to_c3, y=yield_g, color=cluster)) +
  geom_point(alpha =.5) +
  stat_ellipse(aes(fill = cluster), # Use fill to color the inside
               geom = "polygon",    # Change from path to polygon
               alpha = 0.2,         # Adjust transparency (0.2 is a light shadow)
               type = "norm")+       # Keep your distribution type
  scale_fill_manual(values = my_palette2) +  
  scale_color_manual(values = my_palette2) +
  labs(x = "Distance to Optimum Cluster 3", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) -> Fig_OP_c


# Making figure1 complete
ggarrange(Fig_OP_a,
          Fig_OP_b,
          Fig_OP_c,
          ncol = 3, nrow = 1,
          align = "hv",
          labels = c("A", "B", "C"),
          font.label = list(size = 20))


# Correlation of the Distance to Cluster 1 to Yield (g)
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  left_join(genotype_metrics, by="genotype") %>%
  ggplot(aes(x=dist_to_c1, y=yield_g)) +
  geom_point(aes(color=cluster), size=2) +
  geom_smooth(method=lm, se=FALSE, fullrange=TRUE) +
  #stat_regline_equation(aes(label = ..eq.label..)) +
  stat_cor(method = "pearson") + 
  labs(x = "Distance to Optimum Cluster 1", y = "Yield (g)", title = "") +
  theme(plot.title = element_text(hjust = 0.5, size = 20),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.title = element_blank(),
        legend.text = element_text(size = 15),
        strip.text.x = element_text(size = 15),
        strip.text.y = element_text(size = 15),
        strip.background = element_rect(colour = "black", fill = "white"),
        panel.background = (element_rect(fill = "white", colour = "black", size = 0.7, linetype = "solid"))) 


#####################################################################
#                                                                   #
#         Calculating if plasticity reduces                         #
#           the Distance to Optimum Phenotype                       #
#                                                                   #
#####################################################################
all_barley %>%
  group_by(genotype, treatment) %>%
  summarise(across(yield_g:medmetva_mm2, ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(across(angle_degrees:medmetva_mm2, ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)))) %>%
  select(genotype, treatment, yield_g, bf_branches.cm, rxsa_mm2, ccs_um2) -> plasticity_and_Optimum_distance_df


# 1. Prepare the cluster data (extracting values for Cluster 1 and 2)
c1_vals <- barley_high_yield_clusters %>% filter(cluster == "1") %>% select(-cluster)
c2_vals <- barley_high_yield_clusters %>% filter(cluster == "2") %>% select(-cluster)
c3_vals <- barley_high_yield_clusters %>% filter(cluster == "3") %>% select(-cluster)


genotype_metrics_Optimum_plasticity <- plasticity_and_Optimum_distance_df %>%
  mutate(
    # Euclidean Distance to Cluster 1
    dist_to_c1 = sqrt(rowSums((select(., bf_branches.cm:ccs_um2) - 
                                 as.list(c1_vals))^2)),
    
    # Euclidean Distance to Cluster 2
    dist_to_c2 = sqrt(rowSums((select(., bf_branches.cm:ccs_um2) - 
                                 as.list(c2_vals))^2)),
    # Euclidean Distance to Cluster 2
    dist_to_c3 = sqrt(rowSums((select(., bf_branches.cm:ccs_um2) - 
                                 as.list(c3_vals))^2))
  )


# Making categories of plasticity version 1
genotype_metrics_Optimum_plasticity %>%
  select(genotype, treatment, dist_to_c1) %>%
  pivot_wider(names_from = treatment, values_from = dist_to_c1) %>%
  mutate(dist_change = WS - WW) %>%
  mutate(
    response_category = case_when(
      dist_change < .05 &  dist_change > -.05 ~ "Non-Plastic",
      dist_change > .05 ~ "Away from C1",
      dist_change < -.05 ~ "Towards C1")) %>%
  select(genotype, response_category) -> categories_of_plasticity

# Obtaining the genotypes with structure 
clusters_inside_best_performers %>%
  select(genotype, cluster) %>%
  filter(cluster != "normal") %>%
  pull(genotype) -> genotypes_with_cluster_structure

# Obtaining the Distance to cluster metrics:
genotype_metrics_Optimum_plasticity %>%
  select(genotype, dist_to_c1 ) -> distance_to_C1


my_palette3 <- c(
  "Non-Plastic" = "#2D708EFF", # Professional Blue-Green
  "Away from C1"         = "#73D055FF", # Soft Green
  "Towards C1"         = "#FFA600", # Bright Orange
  "Achieving C1"         = "#440154FF" # Deep Purple
)



# Statistical Test: 


library(agricolae)

# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C1, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C1" & dist_to_c1 < .2 ~ "Achieving C1",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  drop_na()#%>%
#filter(response_category %in% c("Achieving C2","Non-Plastic","Away from C2"))

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "response_category")


plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C1", "Towards C1", "Achieving C1"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = yield_g, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c1), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  # The Label Layer
  geom_text(data = tk_labels, 
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Drought stress", y= "Yield (g)", x="")+
  coord_cartesian(ylim = c(1.7, 3.2)) +
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Drought_distance_to_c1

Drought_distance_to_c1


# Well watered 
# Plotting the plasticity categories 
# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WW") %>%
  left_join(distance_to_C1, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C1" & dist_to_c1 < .2 ~ "Achieving C1",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  drop_na() #%>%
#filter(response_category %in% c("Achieving C2","Away from C2","Non-Plastic"))

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(yield_g ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(yield_g, na.rm = TRUE)) %>%
  left_join(tk_letters_df, by = "response_category")


plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C1", "Towards C1", "Achieving C1"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = yield_g, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c1), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  # The Label Layer
  geom_text(data = tk_labels, size =5,
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Well watered", y= "Yield (g)", x="")+
  coord_cartesian(ylim = c(1.7, 3.2)) +
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Well_water_distance_to_c1

Well_water_distance_to_c1



ggarrange(Well_water_distance_to_c1,
          Drought_distance_to_c1,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


# Making a graph to compare the root plasticity categories with the yield plasticity
# Obtain Yield Plasticity
plasticity_three_models %>%
  ungroup() %>%
  filter(phenotype == "yield") %>%
  filter(model == "RDPI") %>%
  select(genotype, plasticity) %>%
  group_by(genotype) %>%
  mutate(plasticity = mean(plasticity, na.rm=TRUE)) %>%
  unique() -> plasticity_yield 

# 1. Prepare your data exactly as before
plot_data <- plasticity_and_Optimum_distance_df %>%
  left_join(categories_of_plasticity, by='genotype') %>%
  left_join(plasticity_yield, by='genotype', relationship = "many-to-many") %>%
  filter(genotype %in% genotypes_with_cluster_structure) %>%
  filter(treatment == "WS") %>%
  left_join(distance_to_C1, by='genotype') %>%
  mutate(response_category = case_when(
    response_category == "Towards C1" & dist_to_c1 < .2 ~ "Achieving C1",
    TRUE ~ response_category
  )) %>%
  mutate(response_category = as.factor(response_category)) %>%
  drop_na() %>%
  #filter(response_category %in% c("Achieving C2","Away from C2","Non-Plastic")) %>%
  mutate(plasticity = plasticity *-1 )  # Hannah multiply plasticity to -1 to obtain the negative value

# 2. Run ANOVA
# Ensure yield_g and response_category have no NAs for the model
model <- aov(plasticity ~ response_category, data = plot_data)

# 3. Run Tukey with agricolae
# This generates the groups ('a', 'b', etc.)
tukey_output <- HSD.test(model, "response_category", group = TRUE)

# 4. Extract the letters
# agricolae puts the category names in the rownames of the $groups dataframe
tk_letters_df <- tukey_output$groups %>%
  mutate(response_category = rownames(.)) %>%
  select(response_category, groups)

# 5. Get position for labels (max yield per category)
tk_labels <- plot_data %>%
  group_by(response_category) %>%
  summarise(max_yield = max(plasticity, na.rm = TRUE)+.1) %>%
  left_join(tk_letters_df, by = "response_category")

plot_data$response_category = factor(plot_data$response_category, levels = c("Non-Plastic","Away from C1", "Towards C1", "Achieving C1"))


# 6. Plotting
plot_data %>%
  ggplot(aes(x = response_category, y = plasticity, fill = response_category)) +
  geom_boxplot(alpha = 0.5, width = 0.5) +
  geom_point(aes(color = response_category, size = dist_to_c1), 
             alpha = 0.2, position = position_jitter(width = 0.2)) +
  scale_fill_manual(values = my_palette3) +
  scale_color_manual(values = my_palette3) +
  geom_text(data = tk_labels, 
            aes(x = response_category, y = max_yield + (max_yield * 0.05), label = groups), 
            size = 5, fontface = "bold", inherit.aes = FALSE) +
  labs(title = "Yield stability vs Root Plasticity", y= "Yield stability (RDPI * -1)", x="")+
  coord_cartesian(ylim = c(-.6, 0)) +
  #labs(title = "Clusters for All genotypes under well water",
  #     subtitle = "Groups with different letters are significantly different (Tukey HSD, p < 0.05)") +
  theme(plot.title = element_text(hjust = 0.5, size = 18),
        axis.text.x = element_text(size = 15, angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 15),
        axis.title.y = element_text(size = 15),
        axis.title.x = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_blank(),
        panel.background = element_rect(fill = "white", colour = "black")) -> Plasticity_and_distance_to_C2_barley

Plasticity_and_distance_to_C2_barley


# Final plots 
# Clusters yield 
ggarrange(yield_5_clusters_maize,
          yield_5_clusters_barley,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))


# Yield stability
ggarrange(Plasticity_and_distance_to_C2_maize,
          Plasticity_and_distance_to_C2_barley,
          ncol = 2, nrow = 1,
          align = "hv",
          labels = c("A", "B"),
          font.label = list(size = 20))



