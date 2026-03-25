# purpose: this code runs species-level bayesian ordered beta regression models to investigate the geographic variation in mortality across the caribbean
# written by: morgan pomeroy
# last modified: 3/24/2026 

library(dplyr)
library(tidyr)
library(ggplot2)
library(plotrix)
library(brms) 
library(bayesplot)
library(ordbetareg)
library(lubridate)
library(stringr)
library(patchwork)
library(scales)
library(ggh4x)

# initialization: set working directory & import data
## setwd("<<insert working directory>>")
## sites <- read.csv("<<insert latest version of mortality database>>")

# overall survey effort per ecoregion and species, before subsetting for spatial analysis
sites$Date <- as.Date(sites$Date, format = "%m/%d/%Y")
sites$Year <- year(sites$Date)

effort_dates <- sites %>%
  group_by(ecoregion_comb_5) %>%
  summarise(
    min_survey_date = min(Date),
    max_survey_date = max(Date),
    .groups = 'drop'
  ) %>%
  mutate(
    survey_date_range = paste(
      format(min_survey_date, "%m/%d/%Y"),
      format(max_survey_date, "%m/%d/%Y"),
      sep = "–"
    )
  ) %>%
  dplyr::select(ecoregion_comb_5, survey_date_range)


cluster_counts <- sites %>%
  group_by(ecoregion_comb_5, depth_bin, SPECIES_CODE) %>%
  summarise(
    unique_clusters = n_distinct(siteclust_250m),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = SPECIES_CODE,
    values_from = unique_clusters,
    names_prefix = "clusters_" 
  ) %>%
  replace_na(list(clusters_ACER = 0, clusters_APAL = 0)) 

# TABLE: survey effort ####
final_effort <- sites %>%
  group_by(ecoregion_comb_5, depth_bin, SPECIES_CODE) %>%
  summarise(
    site_visits = n(),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = SPECIES_CODE,
    values_from = site_visits,
    names_prefix = "obs_"
  ) %>%
  left_join(effort_dates, by = "ecoregion_comb_5") %>%
  left_join(cluster_counts, by = "ecoregion_comb_5") %>%
  dplyr::select(ecoregion_comb_5, survey_date_range, starts_with("obs_"), starts_with("clusters_"))

print(final_effort)


### finalize data for spatial analysis ####
# extract maximum mortality experienced per site over survey period 
site_maxMort <- sites %>%
  group_by(SITE_NAME, depth_bin, new_lat, new_long, siteclust_250m, SPECIES_CODE, ecoregion_comb_5) %>%
  filter(mort_prop == max(mort_prop)) %>% ## extract the max mortality experienced per site and the date it was experienced
  slice_min(Date, n = 1, with_ties = FALSE) # ties = false, select earlier date 

# filter by if site has reached 10 DHW
site_maxMort10 <- site_maxMort[which(site_maxMort$max_dhw_2324_exposure >= 10),]
site_maxMort_final <- site_maxMort10

# summary survey effort 
sum <- site_maxMort_final %>%
  group_by(SPECIES_CODE, ecoregion_comb_5) %>%
  summarize(
    n = n(),
    n_clust = length(unique(siteclust_250m))#,
    # across(PERC_REC_DEAD, 
    #        list(mean = ~round(mean(.), 1),
    #             median = ~round(median(.), 1),
    #             min = ~round(min(.), 1),
    #             q25 = ~round(quantile(., 0.25), 1),
    #             q75 = ~round(quantile(., 0.75), 1),
    #             max = ~round(max(.), 1)),
    #        .names = "{.fn}"),
    # .groups = "drop"
  )
sum

# range of DHW experienced per ecoregion
site_maxMort_final %>%
  group_by(ecoregion_comb_5) %>%
  summarize(dhw_mean = mean(max_dhw_2324_exposure),
            dhw_med = median(max_dhw_2324_exposure),
            dhw_max = max(max_dhw_2324_exposure)) # %>% #,
            # dhw_50th = quantile(max_dhw_2324_exposure, 0.50),
            # dhw_95th = quantile(max_dhw_2324_exposure, 0.95)) %>%
  # pivot_longer(cols = starts_with("dhw_"),
  #              names_to = "dhw_level",
  #              values_to = "max_dhw_2324_exposure")


# create species full name column for plotting
site_maxMort_final$species_names <-ifelse(site_maxMort_final$SPECIES_CODE == "ACER", "Acropora cervicornis", "Acropora palmata")

# FIGURE: histogram showing max mortality per site ####
mort_eco_count_acer <- ggplot(site_maxMort_final[which(site_maxMort_final$SPECIES_CODE == "ACER"),], aes(x = mort_prop*100, fill = species_names)) +
  geom_histogram(aes(color = species_names)) +
  facet_grid(ecoregion_comb_5 ~ species_names, scales = "free") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "none") +
  theme(strip.text.x = element_text(face = "italic"),
        strip.text.y = element_blank(),
        strip.background = element_blank()) +
  xlab("Complete mortality experienced (%)") +
  ylab("Count") +
  ggtitle(expression(bold("a"))) + 
  theme(
    text = element_text(size = 12)
  ) +
  scale_fill_manual(name = "", 
                   values = c("Acropora cervicornis" = "#4DB396")) +
  scale_color_manual(values =  c("Acropora cervicornis" = "#4DB396"))

mort_eco_count_apal <- ggplot(site_maxMort_final[which(site_maxMort_final$SPECIES_CODE == "APAL"),], aes(x = mort_prop*100, fill = species_names)) +
  geom_histogram(aes(color = species_names)) +
  facet_grid(ecoregion_comb_5 ~ species_names, scales = "free") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "none") +
  theme(strip.text.x = element_text(face = "italic"),
        strip.background = element_blank()) +
  xlab("Complete mortality experienced (%)") +
  ylab("Count") +
  ggtitle(expression(bold("b"))) + 
  theme(
    text = element_text(size = 12)
  ) +
  scale_fill_manual(name = "", 
                    values = c("Acropora palmata" = "#E17B52")) +
  scale_color_manual(values =  c("Acropora palmata" = "#E17B52"))

mort_eco <- (mort_eco_count_acer | mort_eco_count_apal) + 
  plot_layout(
    guides = "collect",      
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "none")
mort_eco

# set working directory here to where you want to save the figure
ggsave("mort_eco_count.jpg", 
       plot = mort_eco, 
       width = 6, 
       height = 8, 
       dpi = 300,
       bg = "white")



# subset per species before running analyses

#### APAL MODEL ####
site_maxMort_apal <- site_maxMort_final[which(site_maxMort_final$SPECIES_CODE == "APAL"),]
site_maxMort_apal$ecoregion_comb_5 <- as.factor(site_maxMort_apal$ecoregion_comb_5)

##### run ordbetareg() ####
obr_apal_dhw <- ordbetareg(
  formula = mort_prop ~ ecoregion_comb_5 + max_dhw_2324_exposure + (1|siteclust_250m), 
  data = site_maxMort_apal,
  coef_prior_mean = 0, # based upon Speare et al. 2025 and Donovan et al. 2021
  coef_prior_SD = 5,
  chains = 4,         # number of Markov chains
  iter = 10000,        # number of iterations for each chain
  cores = 4,          # use multiple cores for faster fitting
  seed = 123          # set seed for reproducibility
)

##### model summary ####
summary(obr_apal_dhw)

# gelman rubin statistics: Rhat all equal 1


##### posterior checks ####
ppcheck <- pp_check(obr_apal_dhw, ndraws = 500) # basic

y_rep <- posterior_predict(obr_apal_dhw, ndraws = 500)
y_obs <- site_maxMort_apal$mort_prop

# means: overall
apal_mn_overall <- pp_check(y_obs, y_rep, fun = "stat", stat = "mean") +
  ggplot2::labs(
    y = expression(bold(italic("Acropora palmata")))
  ) + 
  theme_bw() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none") +
  ggtitle(expression(bold("c")))

# means: per ecoregion
ecoregion_group <- as.character(site_maxMort_apal$ecoregion_comb_5)
group_means <- tapply(y_obs, ecoregion_group, mean)
apal_eco_check <- ppc_stat_grouped(y_obs, y_rep, 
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
    panel.grid = element_blank(),
    strip.text = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  ggtitle(expression(bold("d")))

apal_pp_eco <- (apal_mn_overall | apal_eco_check) + 
  plot_layout(
    widths = c(1, 3), 
    guides = "collect",      
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "bottom")



##### overall & ecoregion level mortality estimates @ median DHW, using the posterior ####
median_dhw <- median(site_maxMort_apal$max_dhw_2324_exposure) # median heat stress
ecoregions <- unique(site_maxMort_apal$ecoregion_comb_5) # list of unique ecoregions

newdata <- data.frame( # create prediction data frame with all 5 ecoregions at median heat stress
  ecoregion_comb_5 = ecoregions,
  max_dhw_2324_exposure = median_dhw
) # accounts for unequal sampling 

pred_ecoregions_apal <- posterior_epred( # posterior predictions for each ecoregion
  obr_apal_dhw,
  newdata = newdata,
  re_formula = NA  # excludes random effects (population-level prediction)
)

# bring all predictions together across the different ecoregions to avoid taking a 'median of medians'
pred_long_apal <- (c(pred_ecoregions_apal[,1], pred_ecoregions_apal[,2], pred_ecoregions_apal[,3], pred_ecoregions_apal[,4], pred_ecoregions_apal[,5]))
median(pred_long_apal) ## this is the value we want - the median is more informative and better captures central tendency of the active part of the distribution
quantile(pred_long_apal, probs = c(0.10, 0.50, 0.90))
mean(pred_long_apal) ## just to compare

# per ecoregion
pred_all_apal <- posterior_epred(obr_apal_dhw, newdata = newdata, re_formula = NA)
pred_mort_eco_apal <- data.frame(
  ecoregion = ecoregions,
  mean = colMeans(pred_all_apal)*100,
  median = apply(pred_all_apal, 2, quantile, probs = 0.50)*100, ## this is the metric we want
  lower_80 = apply(pred_all_apal, 2, quantile, probs = 0.10)*100,
  upper_80 = apply(pred_all_apal, 2, quantile, probs = 0.90)*100,
 )
print(pred_mort_eco_apal)


##### predict & plot the median mortality at varying DHWs ####
## create prediction grid
pred_data_apal <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_apal$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
  )

## get posterior predictions
pred_posterior_apal <- posterior_epred(obr_apal_dhw, 
                                  newdata = pred_data_apal,
                                  re_formula = NA)

## get mean and 80% CI
pred_summary_apal <- pred_data_apal %>%
  mutate(
    predicted_mortality_mean = apply(pred_posterior_apal, 2, mean),
    predicted_mortality_median = apply(pred_posterior_apal, 2, quantile, probs = 0.50), 
    lower_80 = apply(pred_posterior_apal, 2, quantile, probs = 0.10),  # 10th percentile
    upper_80 = apply(pred_posterior_apal, 2, quantile, probs = 0.90)   # 90th percentile
  )


obs_apal <- site_maxMort_apal
obs_apal$rec_dead_prop <- obs_apal$mort_prop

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


apal_dhw_space <- ggplot(pred_summary_apal, aes(x = ecoregion_comb_5, y = predicted_mortality_median, 
                         color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_apal, aes(x = ecoregion_comb_5, y = rec_dead_prop),
              size = 2,
              alpha = 0.3, shape = 21, stroke = 0,
              fill = "gray50", 
              color = "white",
              width = 0.2, height = 0.02,
              inherit.aes = FALSE) +  
  scale_color_manual(name = "Maximum degree heating weeks (°C-weeks)", values = c("orange1", "red2", "darkorchid3")) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5), 
                width = 0.2, size = 0.75) +
  theme_minimal() +
  geom_text(data = sample_sizes_apal, 
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            position = position_dodge(width = 0.5),
            size = 3) +
  theme_bw() +
  theme(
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
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100),
                     limits = c(0, 1.12)) +
  ggtitle(expression(paste("b) ", italic("Acropora palmata")))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))




#### ACER MODEL ####
site_maxMort_acer <- site_maxMort_final[which(site_maxMort_final$SPECIES_CODE == "ACER"),]
site_maxMort_acer$ecoregion_comb_5 <- as.factor(site_maxMort_acer$ecoregion_comb_5)

##### run ordbetareg() ####
obr_acer_dhw <- ordbetareg(
  formula = mort_prop ~ ecoregion_comb_5 + max_dhw_2324_exposure + (1|siteclust_250m), 
  data = site_maxMort_acer,
  coef_prior_mean = 0, # based upon Speare et al. 2025 and Donovan et al. 2021
  coef_prior_SD = 5,
  chains = 4,         # number of Markov chains
  iter = 10000,        # number of iterations for each chain
  warmup = 2000,
  cores = 4,          # use multiple cores for faster fitting
  seed = 123          # set seed for reproducibility
)

##### model summary ####
summary(obr_acer_dhw)

## code to save & load models
setwd("C:/Users/morgan.pomeroy/Documents/CRW/Caribbean Acropora Mortality/code/models")
save(obr_acer_dhw, file = "obr_dhw_acer_model_012226_eco.rds")
load("obr_dhw_acer_model_012226_eco.rds")

##### posterior checks ####
ppcheck <- pp_check(obr_acer_dhw, ndraws = 500) # basic

y_rep <- posterior_predict(obr_acer_dhw, ndraws = 500)
y_obs <- site_maxMort_acer$mort_prop

# means: overall
acer_mn_overall <- pp_check(y_obs, y_rep, fun = "stat", stat = "mean") +
  ggplot2::labs(
    y = expression(bold(italic("Acropora cervicornis")))
  ) + 
  theme_bw() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none") +
  ggtitle(expression(bold("a")))

# means: per ecoregion
ecoregion_group <- as.character(site_maxMort_acer$ecoregion_comb_5)
group_means <- tapply(y_obs, ecoregion_group, mean)
acer_eco_check <- ppc_stat_grouped(y_obs, y_rep, 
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

acer_pp_eco <- (acer_mn_overall | acer_eco_check) + 
  plot_layout(
    widths = c(1, 3), 
    guides = "collect",      
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "none")

###### FIGURE (extended data): PP check for ecoregions ####
acsp_pp_check_eco <- acer_pp_eco / apal_pp_eco 

setwd("C:/Users/morgan.pomeroy/Documents/CRW/Caribbean Acropora Mortality/Manuscript/figures")
pdf(file = "EFig_pp_check_ecoregions2.pdf", width = 12, height = 8)
acsp_pp_check_eco
dev.off()

ggsave("EFig_pp_check_ecoregions2.jpg", 
       plot = acsp_pp_check_eco, 
       width = 12, 
       height = 8, 
       dpi = 300,
       bg = "white")

##### overall & ecoregion level mortality estimates @ median DHW, using the posterior ####
median_dhw <- median(site_maxMort_acer$max_dhw_2324_exposure) ## median heat stress
ecoregions <- unique(site_maxMort_acer$ecoregion_comb_5)

newdata <- data.frame( # create prediction data frame with all 5 ecoregions at median heat stress
  ecoregion_comb_5 = ecoregions,
  max_dhw_2324_exposure = median_dhw
)

pred_ecoregions_acer <- posterior_epred( # posterior predictions for each ecoregion
  obr_acer_dhw,
  newdata = newdata,
  re_formula = NA  # excludes random effects (population-level prediction)
)

pred_long_acer <- (c(pred_ecoregions_acer[,1], pred_ecoregions_acer[,2], pred_ecoregions_acer[,3], pred_ecoregions_acer[,4], pred_ecoregions_acer[,5]))
median(pred_long_acer) 

# per ecoregion
pred_all_acer <- posterior_epred(obr_acer_dhw, newdata = newdata, re_formula = NA)
pred_mort_eco_acer <- data.frame(
  ecoregion = ecoregions,
  mean = colMeans(pred_all_acer)*100,
  median = apply(pred_all_acer, 2, quantile, probs = 0.5)*100,
  lower_80 = apply(pred_all_acer, 2, quantile, probs = 0.10)*100,
  upper_80 = apply(pred_all_acer, 2, quantile, probs = 0.90)*100
)
print(pred_mort_eco_acer)


##### predict & plot the median mortality at varying DHWs ####
## create prediction grid
pred_data_acer <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_acer$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
)

## get posterior predictions
pred_posterior_acer <- posterior_epred(obr_acer_dhw, 
                                  newdata = pred_data_acer,
                                  re_formula = NA)

## get mean and 80% CI
pred_summary_acer <- pred_data_acer %>%
  mutate(
    predicted_mortality_mn = apply(pred_posterior_acer, 2, mean),
    predicted_mortality_median = apply(pred_posterior_acer, 2, quantile, probs = 0.5),  # 10th percentile
    lower_80 = apply(pred_posterior_acer, 2, quantile, probs = 0.10),  # 10th percentile
    upper_80 = apply(pred_posterior_acer, 2, quantile, probs = 0.90)   # 90th percentile
  )

# observed data points
obs_acer <- site_maxMort_acer
obs_acer$rec_dead_prop <- obs_acer$mort_prop

# set ecoregion order
ecoregion_order <- c("Floridian", "Greater Antilles", "Eastern Caribbean", "Western Caribbean", "Southern Caribbean")
pred_summary_acer <- pred_summary_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
obs_acer <- obs_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

# sample sizes
sample_sizes_acer <- obs_acer %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = 'drop') %>%
  mutate(label = paste0("n=", n))

acer_dhw_space <- ggplot(pred_summary_acer, aes(x = ecoregion_comb_5, y = predicted_mortality_median, 
                         color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_acer, aes(x = ecoregion_comb_5, y = rec_dead_prop),
              size = 2,
              alpha = 0.3, shape = 21, stroke = 0,
              fill = "gray50", 
              color = "white",
              width = 0.2, height = 0.02,
              inherit.aes = FALSE) +  
  scale_color_manual(name = "Maximum degree heating weeks (°C-weeks)", values = c("orange1", "red2", "darkorchid3")) +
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
    text = element_text(size = 12),
    plot.title = element_text(size = 11),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    aspect.ratio = 0.6) +  
  ylab("Complete mortality experienced (%)\n") +
  xlab(" ") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(paste("f) ", italic("Acropora cervicornis")))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))

# create apal figure again
apal_dhw_space <- ggplot(pred_summary_apal, aes(x = ecoregion_comb_5, y = predicted_mortality_median, 
                                                color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_apal, aes(x = ecoregion_comb_5, y = rec_dead_prop),
              size = 2,
              alpha = 0.3, shape = 21, stroke = 0,
              fill = "gray50", 
              color = "white",
              width = 0.2, height = 0.02,
              inherit.aes = FALSE) +  
  scale_color_manual(name = "Maximum degree heating weeks (°C-weeks)", values = c("orange1", "red2", "darkorchid3")) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5), 
                width = 0.2, size = 0.75) +
  theme_minimal() +
  geom_text(data = sample_sizes_apal, 
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            position = position_dodge(width = 0.5),
            size = 3) +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 11),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    aspect.ratio = 0.6) +  
  ylab("") +
  xlab("") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(paste("g) ", italic("Acropora palmata")))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))

###### FIGURE 2: mortality x ecoregion x species ####
combined_plot <- (acer_dhw_space + apal_dhw_space) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.box.just = "left",
        legend.text.align = 0,
        legend.key.size = unit(1.5, "lines"),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9))

setwd("<<set working directory to save plot>>")
pdf(file = "Fig2_ecoregions_median.pdf", width = 12, height = 8)
combined_plot
dev.off()
