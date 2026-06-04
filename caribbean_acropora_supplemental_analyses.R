# purpose: this code runs two analyses for the supplemental section: 
## 1) logistic regression of the effect of ecoregion on mortality and 
## 2) logistic regression of the effect of historical heat stress, acute heat stress, and depth on mortality with observations from Florida and the Greater Antilles removed
# written by: morgan pomeroy
# last modified: 6/3/2026 

library(dplyr)
library(tidyr)
library(ggplot2)
library(brms) 
library(patchwork)
library(bayesplot)
library(tidybayes)

# initialization: set working directory & import data
## setwd("<<insert working directory>>")
## sites <- read.csv("<<insert latest version of mortality database>>")

# 1) run spatial analysis using logistic regression models ####
## finalize data for spatial analysis 
# extract maximum mortality experienced per site over survey period 
site_maxMort <- sites %>%
  group_by(SITE_NAME, depth_bin, new_lat, new_long, siteclust_250m, SPECIES_CODE, ecoregion_comb_5) %>%
  filter(mort_prop == max(mort_prop)) %>% ## extract the max mortality experienced per site and the date it was experienced
  slice_min(Date, n = 1, with_ties = FALSE) # ties = false, select earlier date 

# filter by if site has reached 10 DHW
site_maxMort10 <- site_maxMort[which(site_maxMort$max_dhw_2324_exposure >= 10),]
site_maxMort_final <- site_maxMort10

# subset per species

#### APAL ####
site_maxMort_apal <- site_maxMort_final[which(site_maxMort_final$SPECIES_CODE == "APAL"),]
site_maxMort_apal$ecoregion_comb_5 <- as.factor(site_maxMort_apal$ecoregion_comb_5)

##### run model ####
apal_eco_dhw_log <- brm(
  REC_DEAD_BINARY ~ ecoregion_comb_5 + max_dhw_2324_exposure + (1|siteclust_250m), 
  data = site_maxMort_apal,
  family = bernoulli(),
  prior = c(
    prior(normal(0, 5), class = "b")
  ),
  chains = 4,         # number of Markov chains
  iter = 10000,        # number of iterations for each chain
  cores = 4,          # use multiple cores for faster fitting
  seed = 123          # set seed for reproducibility
)

##### model summary ####
summary(apal_eco_dhw_log)

##### posterior checks ####
ppcheck <- pp_check(apal_eco_dhw_log, ndraws = 500) # basic
ppcheck
y_rep <- posterior_predict(apal_eco_dhw_log, ndraws = 500)
y_obs <- site_maxMort_apal$REC_DEAD_BINARY

# means: overall
mn_log_apal_pp <- pp_check(y_obs, y_rep, fun = "stat", stat = "mean") +
  theme_bw() +
  ylab(expression(italic("Acropora palmata"))) +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none") +
  ggtitle(expression(bold("c")))  
mn_log_apal_pp

# means: per ecoregion
ecoregion_group <- as.character(site_maxMort_apal$ecoregion_comb_5)
group_means <- tapply(y_obs, ecoregion_group, mean)
apal_eco_check_log <- ppc_stat_grouped(y_obs, y_rep, 
                                       group = ecoregion_group,
                                       stat = "mean") +
  facet_wrap(~ group, nrow = 1, scales = "free") +
  facetted_pos_scales(
    x = lapply(group_means, function(m) {
      scale_x_continuous(limits = c(m - 0.1, m + 0.1), 
                         labels = scales::label_number(accuracy = 0.01))
    })
  ) +
  theme(legend.position = "none") +
  theme_bw() + 
  theme(
    plot.title = element_text(size = 14),
    strip.background = element_blank(), 
    text = element_text(size = 14),
    strip.text = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  ggtitle(expression(bold("d")))
apal_eco_check_log

final_plot <- (mn_log_apal_pp | apal_eco_check_log) + 
  plot_layout(
    widths = c(1, 3), 
    guides = "collect",     
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "bottom")
final_plot

##### plot the mean mortality at varying DHWs ####
## create prediction grid
pred_data_apal <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_apal$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
)

## get posterior predictions
pred_posterior_apal <- posterior_epred(apal_eco_dhw_log, 
                                       newdata = pred_data_apal,
                                       re_formula = NA)

## get mean and 80% CI
pred_summary_apal <- pred_data_apal %>%
  mutate(
    predicted_mortality = apply(pred_posterior_apal, 2, mean),
    lower_80 = apply(pred_posterior_apal, 2, quantile, probs = 0.10),  
    upper_80 = apply(pred_posterior_apal, 2, quantile, probs = 0.90)  
  )


obs_apal <- site_maxMort_apal
obs_apal$REC_DEAD_BINARY <- obs_apal$REC_DEAD_BINARY

# set ecoregion order
ecoregion_order <- c("Floridian", "Greater Antilles", "Eastern Caribbean", "Western Caribbean", "Southern Caribbean")
pred_summary <- pred_summary_apal %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
obs_apal <- obs_apal %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

sample_sizes_apal <- obs_apal %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = 'drop') %>%
  mutate(label = paste0("n=", n))


apal_dhw_space <- ggplot(pred_summary_apal, aes(x = ecoregion_comb_5, y = predicted_mortality, 
                                                color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_apal, aes(x = ecoregion_comb_5, y = REC_DEAD_BINARY),
              size = 2,
              alpha = 0.3, shape = 21, stroke = 0,
              fill = "gray50", 
              color = "white",
              width = 0.2, height = 0.02,
              inherit.aes = FALSE) +  
  scale_color_manual(name = "Maximum Degree Heating Weeks (°C-weeks)", values = c("orange1", "red2", "darkorchid3")) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5), 
                width = 0.2, size = 0.75) +
  theme_minimal() +
  geom_text(data = sample_sizes_apal, 
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            #angle = 45, vjust = 1.25, hjust = 0.25,
            position = position_dodge(width = 0.5),
            size = 3) +
  theme_bw() +
  theme(
    #axis.text.x = element_text(angle = 40, hjust = 1),
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.box.just = "left",
    legend.text.align = 0,
    legend.position = "bottom",
    legend.key.size = unit(1.5, "lines"),
    aspect.ratio = 0.6) +  
  ylab("") +
  xlab("") +
  # ylab("Probability of mortality (%)\n") +
  # xlab("\n Ecoregion") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(paste("b) ", italic("Acropora palmata")))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))


#### ACER ####
site_maxMort_acer <- site_maxMort_final[which(site_maxMort_final$SPECIES_CODE == "ACER"),]
site_maxMort_acer$ecoregion_comb_5 <- as.factor(site_maxMort_acer$ecoregion_comb_5)

##### run model ####
acer_eco_dhw_log <- brm(
  REC_DEAD_BINARY ~ ecoregion_comb_5 + max_dhw_2324_exposure + (1|siteclust_250m), 
  data = site_maxMort_acer,
  family = bernoulli(),
  prior = c(
    prior(normal(0, 5), class = "b")
  ),
  chains = 4,        
  iter = 10000,       
  cores = 4,          
  seed = 123          
)

##### model summary ####
summary(acer_eco_dhw_log)

##### posterior checks ####
ppcheck <- pp_check(acer_eco_dhw_log, ndraws = 500) # basic
ppcheck
y_rep <- posterior_predict(acer_eco_dhw_log, ndraws = 500)
y_obs <- site_maxMort_acer$REC_DEAD_BINARY

ppcheck <- pp_check(acer_eco_dhw_log, ndraws = 500) # basic
# means: overall
mn_log_acer_pp <- pp_check(y_obs, y_rep, fun = "stat", stat = "mean") +
  theme_bw() +
  ylab(expression(italic("Acropora cervicornis"))) +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none") +
  ggtitle(expression(bold("a")))  
mn_log_acer_pp

# means: per ecoregion
ecoregion_group <- as.character(site_maxMort_acer$ecoregion_comb_5)
group_means <- tapply(y_obs, ecoregion_group, mean)
acer_eco_check_log <- ppc_stat_grouped(y_obs, y_rep, 
                                       group = ecoregion_group,
                                       stat = "mean") +
  facet_wrap(~ group, nrow = 1, scales = "free", labeller = label_wrap_gen(width=10)) +
  facetted_pos_scales(
    x = lapply(group_means, function(m) {
      scale_x_continuous(limits = c(m - 0.1, m + 0.1), 
                         labels = scales::label_number(accuracy = 0.01))
    })
  ) +
  theme(legend.position = "none") +
  theme_bw() + 
  theme(
    plot.title = element_text(size = 14),
    strip.background = element_blank(), 
    text = element_text(size = 14),
    strip.text = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  ggtitle(expression(bold("b")))
acer_eco_check_log

final_plot_acer <- (mn_log_acer_pp | acer_eco_check_log) + 
  plot_layout(
    widths = c(1, 3), 
    guides = "collect",      # Merges legends
    axis_titles = "collect"  # Merges identical x-axis labels
  ) & 
  theme(legend.position = "bottom")

apal_eco_check_log_2 <- apal_eco_check_log + theme(strip.text = element_blank()) 

log_pp_check <- 
  mn_log_acer_pp + acer_eco_check_log + mn_log_apal_pp + apal_eco_check_log_2 +
  plot_layout(
    widths = c(1, 3), 
    guides = "collect",      # Merges legends
    axis_titles = "collect"  # Merges identical x-axis labels
  ) & 
  theme(legend.position = "bottom")


##### plot the mean mortality at varying DHWs ####
## create prediction grid
pred_data_acer <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_acer$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
)

## get posterior predictions
pred_posterior_acer <- posterior_epred(acer_eco_dhw_log, 
                                       newdata = pred_data_acer,
                                       re_formula = NA)

## get mean and 80% CI
pred_summary_acer <- pred_data_acer %>%
  mutate(
    predicted_mortality = apply(pred_posterior_acer, 2, mean),
    lower_80 = apply(pred_posterior_acer, 2, quantile, probs = 0.10),  
    upper_80 = apply(pred_posterior_acer, 2, quantile, probs = 0.90)  
  )


obs_acer <- site_maxMort_acer
obs_acer$REC_DEAD_BINARY <- obs_acer$REC_DEAD_BINARY

# set ecoregion order
ecoregion_order <- c("Floridian", "Greater Antilles", "Eastern Caribbean", "Western Caribbean", "Southern Caribbean")
pred_summary_acer <- pred_summary_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
obs_acer <- obs_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

sample_sizes_acer <- obs_acer %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = 'drop') %>%
  mutate(label = paste0("n=", n))


acer_dhw_space <- ggplot(pred_summary_acer, aes(x = ecoregion_comb_5, y = predicted_mortality, 
                                                color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_acer, aes(x = ecoregion_comb_5, y = REC_DEAD_BINARY),
              size = 2,
              alpha = 0.3, shape = 21, stroke = 0,
              fill = "gray50", 
              color = "white",
              width = 0.2, height = 0.02,
              inherit.aes = FALSE) +  
  scale_color_manual(name = "Maximum Degree Heating Weeks (°C-weeks)", values = c("orange1", "red2", "darkorchid3")) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5), 
                width = 0.2, size = 0.75) +
  theme_minimal() +
  geom_text(data = sample_sizes_acer, 
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            #angle = 45, vjust = 1.25, hjust = 0.25,
            position = position_dodge(width = 0.5),
            size = 3) +
  theme_bw() +
  theme(
    #axis.text.x = element_text(angle = 40, hjust = 1),
    plot.subtitle = element_text(hjust = 0.5),
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    # legend.box.just = "left",
    # legend.text.align = 0,
    # legend.position = "bottom",
    # legend.key.size = unit(1.5, "lines"),
    # legend.text = element_text(size = 9),
    # legend.title = element_text(size = 9),
    aspect.ratio = 0.6) +  
  ylab("Probability of mortality (%)\n") +
  xlab(" ") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(bold("a"))) +
  labs(
    subtitle = expression(italic("Acropora cervicornis"))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))

apal_dhw_space <- ggplot(pred_summary_apal, aes(x = ecoregion_comb_5, y = predicted_mortality, 
                                                color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_apal, aes(x = ecoregion_comb_5, y = REC_DEAD_BINARY),
              size = 2,
              alpha = 0.3, shape = 21, stroke = 0,
              fill = "gray50", 
              color = "white",
              width = 0.2, height = 0.02,
              inherit.aes = FALSE) +  
  scale_color_manual(name = "Maximum Degree Heating Weeks (°C-weeks)", values = c("orange1", "red2", "darkorchid3")) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5), 
                width = 0.2, size = 0.75) +
  theme_minimal() +
  geom_text(data = sample_sizes_apal, 
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            #angle = 45, vjust = 1.25, hjust = 0.25,
            position = position_dodge(width = 0.5),
            size = 3) +
  theme_bw() +
  theme(
    #axis.text.x = element_text(angle = 40, hjust = 1),
    plot.subtitle = element_text(hjust = 0.5),
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    # legend.box.just = "left",
    # legend.text.align = 0,
    # legend.text = element_text(size = 9),
    # legend.title = element_text(size = 9),
    # legend.position = "bottom",
    # #legend.direction = "vertical",
    # legend.key.size = unit(1, "lines"),
    aspect.ratio = 0.6) +  
  ylab("") +
  xlab("") +
  # ylab("Probability of mortality (%)\n") +
  # xlab("\n Ecoregion") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(bold("b"))) +
  labs(
    subtitle = expression(italic("Acropora palmata"))) +  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))

combined_plot <- (acer_dhw_space + apal_dhw_space) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box.just = "left",
        legend.text.align = 0,
        legend.key.size = unit(1.5, "lines"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))
combined_plot







# 2) re-run drivers analysis, without FL and GA ####
clusts <- sites %>%
  group_by(DATASET_ID, SPECIES_CODE, ecoregion_comb_5, COUNTRY_TERRITORY, Date, siteclust_250m, depth_bin, years_since_DHW8, years_since_DHW8_cat) %>%
  summarize(REC_DEAD_binary = as.numeric(any(REC_DEAD_BINARY == 1)), # mortality = 1 if any site has any level of mortality
            max_dhw_2324_exposure = mean(max_dhw_2324_exposure),
            sites_n = n(),
            depth_mn = mean(DEPTH_M),
            mort_SE = sd(mort_prop) / sqrt(length(mort_prop)))

clusts[which(clusts$years_since_DHW8_cat == "10-Jan"),]$years_since_DHW8_cat <- "1-10"
clusts[which(clusts$years_since_DHW8_cat == "20-Nov"),]$years_since_DHW8_cat <- "11-20"
clusts <- clusts[which(clusts$ecoregion_comb_5 %in% c("Western Caribbean","Eastern Caribbean","Southern Caribbean")),]

# subset datasets per species 
clust_apal <- clusts[which(clusts$SPECIES_CODE == "APAL"),]
clust_acer <- clusts[which(clusts$SPECIES_CODE == "ACER"),]


# APAL ####

## prep drivers
# set categorical variables as factors
clust_apal$depth_bin <- as.factor(clust_apal$depth_bin)
clust_apal$ecoregion_comb_5 <- as.factor(clust_apal$ecoregion_comb_5)
clust_apal[which(clust_apal$years_since_DHW8_cat == "10-Jan"),]$years_since_DHW8_cat <- "1-10"
clust_apal[which(clust_apal$years_since_DHW8_cat == "20-Nov"),]$years_since_DHW8_cat <- "11-20"
clust_apal$years_since_DHW8_cat <- as.factor(clust_apal$years_since_DHW8_cat)
clust_apal <- clust_apal %>%
  mutate(years_since_DHW8_cat = factor(years_since_DHW8_cat, 
                                       levels = c("Never exposed", "11-20", "1-10")))
clust_apal$max_dhw_2324_exposure_s <- as.vector(scale(clust_apal$max_dhw_2324_exposure))

## run model ####
apal_mort_brms_sub <- brm(
  REC_DEAD_binary ~ 
    max_dhw_2324_exposure_s +
    years_since_DHW8_cat +
    depth_bin + 
    max_dhw_2324_exposure_s*years_since_DHW8_cat +
    (1|ecoregion_comb_5),
  data = clust_apal,
  family = bernoulli(),
  prior = c(
    prior(normal(0, 5), class = "b")
  ),
  chains = 4,         
  iter = 10000,        
  cores = 4,          
  control = list(adapt_delta = 0.99), 
  seed = 123
)

summary(apal_mort_brms_sub)
pp_check(apal_mort_brms_sub, ndraws = 100)
pp_check(apal_mort_brms_sub, type = "stat", stat = "mean")
pp_check(apal_mort_brms_sub, 
         type = "stat_grouped", 
         stat = "mean",
         group = "ecoregion_comb_5")

## make figures ####
### effects ####
# extract fixed effects
coefs_apal <- fixef(apal_mort_brms_sub, probs = c(0.025, 0.975, 0.10, 0.90))
coef_df_apal <- data.frame(
  Parameter = rownames(coefs_apal),
  Estimate = coefs_apal[, "Estimate"],
  Lower95 = coefs_apal[, "Q2.5"],
  Upper95 = coefs_apal[, "Q97.5"],
  Lower80 = coefs_apal[, "Q10"],
  Upper80 = coefs_apal[, "Q90"]
)
coef_df_apal$Parameter_clean <- c(
  "Intercept",
  "Maximum heat stress in 2023–2024 (°C-weeks)",
  "Years since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Years since exposure to DHW ≥ 8 °C-weeks: 1-10 years",
  "Depth: 0-6m",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 1-10 years"
)

# set order manually
coef_df_apal$Order <- c(1,2,4,3,5,7,6)

# make the plot:
## effects ###
apal_effects <- ggplot(coef_df_apal, aes(x = Estimate, y = reorder(Parameter_clean, Order))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  # 95% CI - thin lines
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), 
                 color = "#E17B52", size = 0.8) +
  # 80% CI - thick lines
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), 
                 color = "#FF9167", size = 2.5) +
  geom_point(size = 4, color = "#E17B52", shape = 21, fill = "#FF9167", stroke = 1) +
  labs(x = "Effect",
       y = NULL,
       title = expression(bold("b")),
       subtitle = expression(italic("Acropora palmata"))) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.x = element_line(color = "black"),
    axis.line.y = element_line(color = "black"),
    panel.border = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    plot.title = element_text(size = 16, hjust = 0),
    plot.margin = margin(5, 5, 5, 5))

# ACER ####

## prep drivers
# set categorical variables as factors
clust_acer$depth_bin <- as.factor(clust_acer$depth_bin)
clust_acer$ecoregion_comb_5 <- as.factor(clust_acer$ecoregion_comb_5)
clust_acer[which(clust_acer$years_since_DHW8_cat == "10-Jan"),]$years_since_DHW8_cat <- "1-10"
clust_acer[which(clust_acer$years_since_DHW8_cat == "20-Nov"),]$years_since_DHW8_cat <- "11-20"
clust_acer$years_since_DHW8_cat <- as.factor(clust_acer$years_since_DHW8_cat)
clust_acer <- clust_acer %>%
  mutate(years_since_DHW8_cat = factor(years_since_DHW8_cat, 
                                       levels = c("Never exposed", "11-20", "1-10")))
clust_acer$max_dhw_2324_exposure_s <- as.vector(scale(clust_acer$max_dhw_2324_exposure))

## run model ####
acer_mort_brms_sub <- brm(
  REC_DEAD_binary ~ 
    max_dhw_2324_exposure_s +
    years_since_DHW8_cat +
    depth_bin + 
    max_dhw_2324_exposure_s*years_since_DHW8_cat +
    (1|ecoregion_comb_5),
  data = clust_acer,
  family = bernoulli(),
  prior = c(
    prior(normal(0, 5), class = "b")
  ),
  chains = 4,         
  iter = 7000,        
  cores = 4,          
  control = list(adapt_delta = 0.99), 
  seed = 123
)

summary(acer_mort_brms_sub)
pp_check(acer_mort_brms_sub, ndraws = 100)
pp_check(acer_mort_brms_sub, type = "stat", stat = "mean")
pp_check(acer_mort_brms_sub, 
         type = "stat_grouped", 
         stat = "mean",
         group = "ecoregion_comb_5")

## make figures ####
### effects ####
coefs_acer <- fixef(acer_mort_brms_sub, probs = c(0.025, 0.975, 0.10, 0.90))
coef_df_acer <- data.frame(
  Parameter = rownames(coefs_acer),
  Estimate = coefs_acer[, "Estimate"],
  Lower95 = coefs_acer[, "Q2.5"],
  Upper95 = coefs_acer[, "Q97.5"],
  Lower80 = coefs_acer[, "Q10"],
  Upper80 = coefs_acer[, "Q90"]
)
coef_df_acer$Parameter_clean <- c(
  "Intercept",
  "Maximum heat stress in 2023–2024 (°C-weeks)",
  "Years since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Years since exposure to DHW ≥ 8 °C-weeks: 1-10 years",
  "Depth: 0-6m",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 1-10 years"
)

# set order manually
coef_df_acer$Order <- c(1,2,4,3,5,7,6)

# make the plot:
acer_effects <- ggplot(coef_df_acer, aes(x = Estimate, y = reorder(Parameter_clean, Order))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), 
                 color = "#4DB396", size = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), 
                 color = "#78E3C1", size = 2.5) +
  geom_point(size = 4, color = "#4DB396", shape = 21, fill = "#78E3C1", stroke = 1) +
  labs(x = "Effect",
       y = NULL,
       title = expression(bold("a")),
       subtitle = expression(italic("Acropora cervicornis"))) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.x = element_line(color = "black"),
    axis.line.y = element_line(color = "black"),
    panel.border = element_blank(),
    axis.text.y = element_text(hjust = 1, size = 14),
    axis.text.x = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    plot.title = element_text(size = 16, hjust = 0)
  ) 

# combined plots ####
## effects ####

### subset model only ####
combined_effects <- acer_effects + apal_effects + 
  plot_layout(widths = c(1, 1)) 

combined_effects


### full vs. subset comparison ####
# load models run with full dataset
## <insert code to load models from full dataset, see spatial analysis script>

# extract fixed effects
coefs_apal_full <- fixef(apal_mort_yrs_since_DHW8_clust_brms, probs = c(0.025, 0.975, 0.10, 0.90))
coef_df_apal_full <- data.frame(
  Parameter = rownames(coefs_apal_full),
  Estimate = coefs_apal_full[, "Estimate"],
  Lower95 = coefs_apal_full[, "Q2.5"],
  Upper95 = coefs_apal_full[, "Q97.5"],
  Lower80 = coefs_apal_full[, "Q10"],
  Upper80 = coefs_apal_full[, "Q90"]
)
coef_df_apal_full$Parameter_clean <- c(
  "Intercept",
  "Maximum heat stress in 2023–2024 (°C-weeks)",
  "Years since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Years since exposure to DHW ≥ 8 °C-weeks: 1-10 years",
  "Depth: 0-6m",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 1-10 years"
)

# set order manually
coef_df_apal_full$Order <- c(1,2,4,3,5,7,6)

coefs_acer_full <- fixef(acer_mort_yrs_since_DHW8_clust_brms, probs = c(0.025, 0.975, 0.10, 0.90))
coef_df_acer_full <- data.frame(
  Parameter = rownames(coefs_acer_full),
  Estimate = coefs_acer_full[, "Estimate"],
  Lower95 = coefs_acer_full[, "Q2.5"],
  Upper95 = coefs_acer_full[, "Q97.5"],
  Lower80 = coefs_acer_full[, "Q10"],
  Upper80 = coefs_acer_full[, "Q90"]
)
coef_df_acer_full$Parameter_clean <- c(
  "Intercept",
  "Maximum heat stress in 2023–2024 (°C-weeks)",
  "Years since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Years since exposure to DHW ≥ 8 °C-weeks: 1-10 years",
  "Depth: 0-6m",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 1-10 years"
)

# set order manually
coef_df_acer_full$Order <- c(1,2,4,3,5,7,6)

coef_df_acer$model <- "sub_FL_GA"
coef_df_acer_full$model <- "full"
combined_effects_acer <- rbind(coef_df_acer_full, coef_df_acer)

coef_df_apal$model <- "sub_FL_GA"
coef_df_apal_full$model <- "full"
combined_effects_apal <- rbind(coef_df_apal_full, coef_df_apal)

pd <- position_dodge(width = 0.6)

acer_effects_comp <- ggplot(combined_effects_acer, aes(x = Estimate, 
                                        y = reorder(Parameter_clean, Order))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95, color = paste0(model, "_dark")), 
                 position = pd, size = 0.5, show.legend = FALSE) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80, color = paste0(model, "_light")), 
                 position = pd, size = 1.5, show.legend = FALSE) +
  geom_point(aes(color = paste0(model, "_dark"), fill = model), 
             position = pd, size = 4, shape = 21, stroke = 0.8) +
  scale_color_manual(
    values = c("full_dark" = "#4DB396", 
               "full_light" = "#78E3C1",
               "sub_FL_GA_dark" = "gray40",    
               "sub_FL_GA_light" = "gray75"),  
    breaks = c("full_dark", "sub_FL_GA_dark"), 
    labels = c("Full", "Subset") +
    labels = expression(paste("Full (", italic("A. cervicornis"), ")"), "Subset"), 
    name = "Model"                             
  ) +
  scale_fill_manual(
    values = c("full" = "#78E3C1", 
               "sub_FL_GA" = "gray75"),        
    breaks = c("full", "sub_FL_GA"),
    labels = expression(paste("Full (", italic("A. cervicornis"), ")"), "Subset"), 
    name = "Model"
  ) +
  labs(x = "Effect",
       y = NULL,
       title = expression(bold("a")),
       subtitle = expression(italic("Acropora cervicornis"))) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.x = element_line(color = "black"),
    axis.line.y = element_line(color = "black"),
    panel.border = element_blank(),
    axis.text.y = element_text(hjust = 1, size = 14),
    axis.text.x = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    plot.title = element_text(size = 16, hjust = 0),
    legend.position = "bottom",
    #plot.title.position = "plot"
  )

apal_effects_comp <- ggplot(combined_effects_apal, aes(x = Estimate, 
                                             y = reorder(Parameter_clean, Order))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95, color = paste0(model, "_dark")), 
                 position = pd, size = 0.5, show.legend = FALSE) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80, color = paste0(model, "_light")), 
                 position = pd, size = 1.5, show.legend = FALSE) +
  geom_point(aes(color = paste0(model, "_dark"), fill = model), 
             position = pd, size = 4, shape = 21, stroke = 0.8) +
  scale_color_manual(
    values = c("full_dark" = "#E17B52", 
               "full_light" = "#FF9167",
               "sub_FL_GA_dark" = "gray40",    
               "sub_FL_GA_light" = "gray75"),  
    breaks = c("full_dark", "sub_FL_GA_dark"), 
    labels = expression(paste("Full (", italic("A. palmata"), ")"), "Subset"),          
    name = ""                             
  ) +
  scale_fill_manual(
    values = c("full" = "#FF9167", 
               "sub_FL_GA" = "gray75"),        
    breaks = c("full", "sub_FL_GA"),
    labels = expression(paste("Full (", italic("A. palmata"), ")"), "Subset"),
    name = ""
  ) +
  labs(x = "Effect",
       y = NULL,
       title = expression(bold("b")),
       subtitle = expression(italic("Acropora palmata"))) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line.x = element_line(color = "black"),
    axis.line.y = element_line(color = "black"),
    panel.border = element_blank(),
    axis.text.y = element_blank(),       
    axis.ticks.y = element_blank(),      
    axis.text.x = element_text(size = 14),
    axis.title.x = element_text(size = 14),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    plot.title = element_text(size = 16, hjust = 0),
    #plot.title.position = "plot",
    plot.margin = margin(5, 5, 5, 5),    
    legend.position = "bottom"
  )

combined_effects_comp <- acer_effects_comp + apal_effects_comp + 
  plot_layout(widths = c(1, 1)) 

combined_effects_comp