# purpose: this code runs species-level bayesian logistic regression models to investigate the effect of depth, recent heat stress, and historical heat stress on mortality 
# written by: morgan pomeroy
# last modified: 3/24/2026 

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

clusts <- sites %>%
  group_by(DATASET_ID, SPECIES_CODE, ecoregion_comb_5, COUNTRY_TERRITORY, Date, siteclust_250m, depth_bin, years_since_DHW8_cat) %>%
  summarize(REC_DEAD_binary = as.numeric(any(REC_DEAD_BINARY == 1)), # mortality = 1 if any site has any level of mortality
            max_dhw_2324_exposure = mean(max_dhw_2324_exposure),
            sites_n = n(),
            depth_mn = mean(DEPTH_M),
            mort_SE = sd(mort_prop) / sqrt(length(mort_prop)))

clusts$species_names <-ifelse(clusts$SPECIES_CODE == "ACER", "Acropora cervicornis", "Acropora palmata")
ggplot(clusts, aes(x = years_since_DHW8_cat, y = max_dhw_2324_exposure, color = ecoregion_comb_5)) +
  facet_wrap(~species_names) +
  geom_jitter(size = 2, width = 0.1) +
  labs(color = "Ecoregion") +
  ylab("Maximum DHW Experienced (2023-2024)\n") +
  xlab("\n Years Since DHW ≥ 8 °C-weeks") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank()) +
  theme(strip.text.x = element_text(face = "italic"))

clusts$ecoregion_comb_5 <- as.factor(clusts$ecoregion_comb_5)
clusts[which(clusts$years_since_DHW8_cat == "10-Jan"),]$years_since_DHW8_cat <- "1-10"
clusts[which(clusts$years_since_DHW8_cat == "20-Nov"),]$years_since_DHW8_cat <- "11-20"
clusts$years_since_DHW8_cat <- as.factor(clusts$years_since_DHW8_cat)
clusts <- clusts %>%
  mutate(years_since_DHW8_cat = factor(years_since_DHW8_cat, 
                                       levels = c("Never exposed", "11-20", "1-10")))

# FIGURE: histogram of clusters per ecoregion x historical heat exposure x recent DHW ####
apal_dhwcat <- ggplot(clusts[which(clusts$SPECIES_CODE == "APAL"),], aes(x = max_dhw_2324_exposure, fill = species_names)) +
  geom_histogram(position = "identity") +
  facet_grid(ecoregion_comb_5~years_since_DHW8_cat, scales = "free", labeller = label_wrap_gen(width=10)) +
  ylab("Count\n") +
  xlab("\nMaximum heat stress in 2023–2024 (°C-weeks)") +
  scale_fill_manual(values = "#E17B52") +
  theme_bw() +
  theme(
    plot.title = element_text(size = 16),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    strip.text = element_text(size = 14),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    strip.background = element_blank(), 
    legend.text = element_text(face = "italic")) +
  ggtitle(expression(bold("b"))) +
  labs(subtitle = expression(italic("Acropora palmata")))

acer_dhwcat <- ggplot(clusts[which(clusts$SPECIES_CODE == "ACER"),], aes(x = max_dhw_2324_exposure, fill = species_names)) +
  geom_histogram(position = "identity") +
  facet_grid(ecoregion_comb_5~years_since_DHW8_cat, scales = "free", labeller = label_wrap_gen(width=10)) +
  ylab("Count\n") +
  xlab("\nMaximum heat stress in 2023–2024 (°C-weeks)") +
  scale_fill_manual(values = "#4DB396") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "top",
    plot.title = element_text(size = 16),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    legend.title = element_blank(),
    strip.background = element_blank(), 
    strip.text.y = element_blank(),
    legend.text = element_text(face = "italic")) +
  ggtitle(expression(bold("a"))) +
  labs(subtitle = expression(italic("Acropora cervicornis")))
  
acsp_hist_dhw_eco <- (acer_dhwcat | apal_dhwcat) + 
  plot_layout(
    guides = "collect",      
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "none")
acsp_hist_dhw_eco

#setwd("...")
ggsave("EFig4_hist_eco_histHeat.jpg", 
       plot = acsp_hist_dhw_eco, 
       width = 12, 
       height = 8, 
       dpi = 300,
       bg = "white")


# subset datasets per species 
clust_apal <- clusts[which(clusts$SPECIES_CODE == "APAL"),]
clust_acer <- clusts[which(clusts$SPECIES_CODE == "ACER"),]


# ~~~~~run model: APAL only ####

## prep drivers ####
# set categorical variables as factors
clust_apal$depth_bin <- as.factor(clust_apal$depth_bin)
clust_apal$ecoregion_comb_5 <- as.factor(clust_apal$ecoregion_comb_5)
clust_apal[which(clust_apal$years_since_DHW8_cat == "10-Jan"),]$years_since_DHW8_cat <- "1-10"
clust_apal[which(clust_apal$years_since_DHW8_cat == "20-Nov"),]$years_since_DHW8_cat <- "11-20"
clust_apal$years_since_DHW8_cat <- as.factor(clust_apal$years_since_DHW8_cat)
clust_apal <- clust_apal %>%
  mutate(years_since_DHW8_cat = factor(years_since_DHW8_cat, 
                                       levels = c("Never exposed", "11-20", "1-10")))

# scale 23-24 heat stress driver
clust_apal$max_dhw_2324_exposure_s <- as.vector(scale(clust_apal$max_dhw_2324_exposure))

## run brms() model ####
apal_mort_yrs_since_DHW8_clust_brms <- brm(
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
  chains = 4,         # number of Markov chains
  iter = 10000,        # number of iterations for each chain
  cores = 4,          # use multiple cores for faster fitting
  control = list(adapt_delta = 0.99), 
  seed = 123
)

# model summary
summary(apal_mort_yrs_since_DHW8_clust_brms)

# posterior predictive checks
apal_pp <- pp_check(apal_mort_yrs_since_DHW8_clust_brms, ndraws = 100) +
  ggplot2::labs(
    y = expression(bold(italic("Acropora palmata")))
  ) + 
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.25, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("c")))

apal_pp_mn <- pp_check(apal_mort_yrs_since_DHW8_clust_brms, type = "stat", stat = "mean") +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.25, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("d")))

### FIGURE: pp check ####
pp_apal <- apal_pp | apal_pp_mn



pp_check(apal_mort_yrs_since_DHW8_clust_brms, 
         type = "stat_grouped", 
         stat = "mean",
         group = "ecoregion_comb_5")

# model fit
bayes_R2(apal_mort_yrs_since_DHW8_clust_brms)

fixef(apal_mort_yrs_since_DHW8_clust_brms)
posterior_summary(apal_mort_yrs_since_DHW8_clust_brms, probs = c(0.10, 0.90))

# plot the coefficients
mcmc_plot(apal_mort_yrs_since_DHW8_clust_brms, 
          type = "intervals",
          pars = "^b_",  
          prob = 0.5,    
          prob_outer = 0.95) +  
  geom_vline(xintercept = 0, linetype = "dashed", color = "red")

# extract fixed effects
coefs_apal <- fixef(apal_mort_yrs_since_DHW8_clust_brms, probs = c(0.025, 0.975, 0.10, 0.90))
coef_df_apal <- data.frame(
  Parameter = rownames(coefs_apal),
  Estimate = coefs[, "Estimate"],
  Lower95 = coefs[, "Q2.5"],
  Upper95 = coefs[, "Q97.5"],
  Lower80 = coefs[, "Q10"],
  Upper80 = coefs[, "Q90"]
)
coef_df_apal <- coef_df_apal[coef_df_apal$Parameter != "Intercept", ]
coef_df_apal$Parameter_clean <- c(
  "Maximum heat stress in 2023–2024 (°C-weeks)",
  "Years since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Years since exposure to DHW ≥ 8 °C-weeks: 1-10 years",
  "Depth: 0-6m",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 1-10 years"
)

# set order manually
coef_df_apal$Order <- c(1, 3, 2, 4, 6, 5)

# make the plot:
#### plot effects ####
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
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    plot.subtitle = element_text(hjust = 0.5),
    plot.title = element_text(hjust = 0),
    plot.margin = margin(5, 5, 5, 5)) 


## ED50 & create predictions: marginalized across depths ####

### find ED50 ####
## use the posterior draws to find the DHW value where P(mortality) = 0.5 for each level of years_since_DHW8_cat
post_draws <- as_draws_df(apal_mort_yrs_since_DHW8_clust_brms)
year_levels <- unique(clust_apal$years_since_DHW8_cat)
depth_levels <- unique(clust_apal$depth_bin)

# proportion of depth bins per category
depth_props <- clust_apal %>%
  group_by(years_since_DHW8_cat, depth_bin) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(prop = n / sum(n)) 

# calculate LD50 for each posterior draw, year category, and depth bin
ld50_posteriors <- post_draws %>%
  expand_grid(
    years_since_DHW8_cat = c("Never exposed", "1-10", "11-20"),
    depth_bin = c("0-6", ">6")
  ) %>%
  mutate(
    intercept = b_Intercept,
    b_dhw = b_max_dhw_2324_exposure_s,
    
    # depth effect
    b_depth = if_else(depth_bin == "0-6", 
                      `b_depth_bin0M6`,  # Try this instead
                      0),
    
    # year category effects
    b_year = case_when(
      years_since_DHW8_cat == "Never exposed" ~ 0,  # reference level
      years_since_DHW8_cat == "1-10" ~ `b_years_since_DHW8_cat1M10`,  
      years_since_DHW8_cat == "11-20" ~ `b_years_since_DHW8_cat11M20`  
    ),
    
    # interaction effects
    b_interaction = case_when(
      years_since_DHW8_cat == "Never exposed" ~ 0,
      years_since_DHW8_cat == "1-10" ~ `b_max_dhw_2324_exposure_s:years_since_DHW8_cat1M10`,
      years_since_DHW8_cat == "11-20" ~ `b_max_dhw_2324_exposure_s:years_since_DHW8_cat11M20`
    ),
    
    # solve for DHW when linear predictor = 0
    ### notes: we use the logistic function here (inverse-logit), 
    ###   and to get 50% probability (p = 0.5) the linear predictor has to equal 0, because logit of 0.5 is: ln(0.5/(1-0.5)) = ln(1) = 0
    ###   thus, our equation is 0 = intercept + bYear + bDepth + bDHW + bYearxDHW; and when we isolate DHW to the lefthand side we get the following:
    DHW_at_50pct = -(intercept + b_year + b_depth) / (b_dhw + b_interaction)
  ) %>%
  # join with depth proportions
  left_join(depth_props, by = c("years_since_DHW8_cat", "depth_bin"))

# calculate weighted average LD50 for each posterior draw and year category
ld50_marginal <- ld50_posteriors %>%
  group_by(years_since_DHW8_cat, .draw) %>%
  summarise(
    DHW_at_50pct_marginal = sum(DHW_at_50pct * prop),
    .groups = "drop"
  )

ld50_summary <- ld50_marginal %>%
  group_by(years_since_DHW8_cat) %>%
  summarise(
    mean_DHW = mean(DHW_at_50pct_marginal),
    lower_80 = quantile(DHW_at_50pct_marginal, 0.10),
    upper_80 = quantile(DHW_at_50pct_marginal, 0.90),
    lower_95 = quantile(DHW_at_50pct_marginal, 0.025),
    upper_95 = quantile(DHW_at_50pct_marginal, 0.975)
  )

dhw_mean <- mean(clust_apal$max_dhw_2324_exposure, na.rm = TRUE)
dhw_sd <- sd(clust_apal$max_dhw_2324_exposure, na.rm = TRUE)

# back-transform
ld50_summary <- ld50_summary %>%
  mutate(
    mean_DHW_original = (mean_DHW * dhw_sd + dhw_mean),
    lower_80_original = (lower_80 * dhw_sd + dhw_mean),
    upper_80_original = (upper_80 * dhw_sd + dhw_mean))


### make predictions ####
# use tidybayes and posterior_epred
pred_grid <- expand_grid(
  max_dhw_2324_exposure_s = seq(min(clust_apal$max_dhw_2324_exposure_s),
                                     max(clust_apal$max_dhw_2324_exposure_s),
                                     length.out = 100),
  years_since_DHW8_cat = c("Never exposed", "1-10", "11-20"),
  depth_bin = c("0-6", ">6"),
  ecoregion_comb_5 = NA  # sets random effect to population level
)

# proportion of depth bins per category
depth_props <- clust_apal %>%
  group_by(years_since_DHW8_cat, depth_bin) %>%
  summarise(n = n()) %>%
  mutate(prop = n / sum(n))

# add depth proportions for weighting
pred_grid <- pred_grid %>%
  left_join(depth_props, by = c("years_since_DHW8_cat", "depth_bin"))

# get posterior predictions for each row
preds <- posterior_epred(apal_mort_yrs_since_DHW8_clust_brms, 
                         newdata = pred_grid,
                         re_formula = NA)  
## this returns a matrix, where each row = posterior draws (samples from posterior distribution) 
##    and columns are predictions for each row
## the matrix is 20,000 x 600 (makes sense, my model had 20,000 total post warmup draws)

# put preds into a data frame so we can work with it to marginalize across depths & calculate means
pred_df <- as.data.frame(preds) %>%
  mutate(.draw = row_number()) %>%
  pivot_longer(cols = -.draw, names_to = "scenario_id", values_to = "predicted") %>%
  bind_cols(pred_grid[as.numeric(gsub("V", "", .$scenario_id)), ])

# marginalize across depth bins (weighted average)
pred_marginal <- pred_df %>%
  group_by(.draw, max_dhw_2324_exposure_s, years_since_DHW8_cat) %>%
  summarise(
    predicted_marginal = sum(predicted * prop),
    .groups = "drop"
  )

# now get the mean per scenario, for which we have marginalized across depth bins
pred_summary <- pred_marginal %>%
  group_by(max_dhw_2324_exposure_s, years_since_DHW8_cat) %>%
  mean_qi(predicted_marginal, .width = 0.80)

# need to change the x-axis labels from the transformed scale back to the original DHW scale while keeping the actual data on the transformed scale
dhw_2324_mn_apal <- mean(clust_apal$max_dhw_2324_exposure, na.rm = TRUE)
dhw_2324_sd_apal <- sd(clust_apal$max_dhw_2324_exposure, na.rm = TRUE)

ld50_display <- ld50_summary %>%
  mutate(
    mean_DHW_original = (mean_DHW * dhw_2324_sd_apal + dhw_2324_mn_apal),
    lower_80_original = (lower_80 * dhw_2324_sd_apal + dhw_2324_mn_apal),
    upper_80_original = (upper_80 * dhw_2324_sd_apal + dhw_2324_mn_apal),
    label = paste0(round(mean_DHW_original, 1), " (", 
                   round(lower_80_original, 1), "–", 
                   round(upper_80_original, 1), ")")
  )

# determine horizontal justification for each label (to avoid overlap)
ld50_display <- ld50_display %>%
  mutate(
    hjust_val = case_when(
      years_since_DHW8_cat == "Never exposed" ~ 1.1,
      years_since_DHW8_cat == "1-10" ~ 1.05,
      years_since_DHW8_cat == "11-20" ~ 1.05
    )
  )

View(ld50_display)
# adjust label text as needed:
ld50_display[which(ld50_display$years_since_DHW8_cat == "Never exposed"),]$label = "2.7 (0-8.8)"


### plot predictions ####
apal_plot <- ggplot(pred_summary, aes(x = max_dhw_2324_exposure_s, 
                         y = predicted_marginal, 
                         color = years_since_DHW8_cat,
                         fill = years_since_DHW8_cat)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
  geom_jitter(data = clust_apal,
              aes(x = max_dhw_2324_exposure_s, 
                  y = REC_DEAD_binary,
                  color = years_since_DHW8_cat),
              alpha = 0.3,
              height = 0.02,
              width = 0,
              size = 1) +
  geom_line(linewidth = 1) +
  geom_ribbon(aes(ymin = .lower, ymax = .upper),
              alpha = 0.2, color = NA) +
  geom_text(data = ld50_display,
            aes(x = mean_DHW, y = 0.5, label = label, 
                color = years_since_DHW8_cat,
                hjust = hjust_val),
            vjust = -0.5, size = 3, fontface = "bold",
            show.legend = FALSE) +
  annotate("text", x = -Inf, y = Inf, 
           label = "italic('Acropora palmata')", parse = TRUE,
           hjust = -0.1, vjust = 1.5, size = 4, fontface = "bold") +
  scale_x_continuous(name = "\n Maximum heat stress in 2023–2024 (°C-weeks)",
                     labels = c(0,4,8,12,16,20,24),
                     breaks = c((0-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (4-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (8-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (12-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (16-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (20-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (24-dhw_2324_mn_apal)/dhw_2324_sd_apal)) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), 
                     labels = c(0, 25, 50, 75, 100)) +
  scale_fill_manual(name = "Years since exposure to DHW ≥ 8 °C-weeks", 
                    values = c("cornflowerblue", "goldenrod", "#F8766D")) +
  scale_color_manual(name = "Years since exposure to DHW ≥ 8 °C-weeks",
                     values = c("cornflowerblue", "goldenrod", "#F8766D")) +
  labs(y = "Probability of mortality (%)\n") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "top") +
  ggtitle(expression(bold("b")))
apal_plot




### ### ### ### ### ### ### ### ###



# ~~~~run model: ACER only ####

table(clust_acer$REC_DEAD_binary)
table(clust_acer$years_since_DHW8_cat)

## prep drivers ####
# set categorical variables as factors
clust_acer$depth_bin <- as.factor(clust_acer$depth_bin)
clust_acer$ecoregion_comb_5 <- as.factor(clust_acer$ecoregion_comb_5)
clust_acer[which(clust_acer$years_since_DHW8_cat == "10-Jan"),]$years_since_DHW8_cat <- "1-10"
clust_acer[which(clust_acer$years_since_DHW8_cat == "20-Nov"),]$years_since_DHW8_cat <- "11-20"
clust_acer$years_since_DHW8_cat <- as.factor(clust_acer$years_since_DHW8_cat)
clust_acer <- clust_acer %>%
  mutate(years_since_DHW8_cat = factor(years_since_DHW8_cat, 
                                       levels = c("Never exposed", "11-20", "1-10")))

# scale 23-24 heat stress driver
clust_acer$max_dhw_2324_exposure_s <- as.vector(scale(clust_acer$max_dhw_2324_exposure))

## run brms() model ####
acer_mort_yrs_since_DHW8_clust_brms <- brm(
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
  iter = 10000,        
  cores = 4,          
  control = list(adapt_delta = 0.99), 
  seed = 123
)


# model summary
summary(acer_mort_yrs_since_DHW8_clust_brms)

# posterior predictive checks
pp_check(acer_mort_yrs_since_DHW8_clust_brms, ndraws = 100)
pp_check(acer_mort_yrs_since_DHW8_clust_brms, type = "dens_overlay", ndraws = 50)
pp_check(acer_mort_yrs_since_DHW8_clust_brms, 
         type = "stat_grouped", 
         stat = "mean",
         group = "ecoregion_comb_5")

# posterior predictive checks
acer_pp <- pp_check(acer_mort_yrs_since_DHW8_clust_brms, ndraws = 100) +
  ggplot2::labs(
    y = expression(bold(italic("Acropora cervicornis")))
  ) + 
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.25, 0.98),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("a")))

acer_pp_mn <- pp_check(acer_mort_yrs_since_DHW8_clust_brms, type = "stat", stat = "mean") +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.3, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("b")))

### FIGURE: pp check ####
pp_acer <- acer_pp | acer_pp_mn

pp <- acer_pp + acer_pp_mn +
      apal_pp + apal_pp_mn + 
      plot_layout(
        guides = "collect",      
        axis_titles = "collect"  
      ) & 
  theme(legend.position = "bottom")


# setwd("....")

ggsave("pp_drivers.jpg", 
       plot = pp, 
       width = 8, 
       height = 8, 
       dpi = 300,
       bg = "white")


# model fit
bayes_R2(acer_mort_yrs_since_DHW8_clust_brms)

fixef(acer_mort_yrs_since_DHW8_clust_brms)
posterior_summary(acer_mort_yrs_since_DHW8_clust_brms, probs = c(0.10, 0.90))

# plot the coefficients
mcmc_plot(acer_mort_yrs_since_DHW8_clust_brms, 
          type = "intervals",
          pars = "^b_",  
          prob = 0.5,   
          prob_outer = 0.95) +  
  geom_vline(xintercept = 0, linetype = "dashed", color = "red")

# extract fixed effects
coefs <- fixef(acer_mort_yrs_since_DHW8_clust_brms, probs = c(0.025, 0.975, 0.10, 0.90))
coef_df <- data.frame(
  Parameter = rownames(coefs),
  Estimate = coefs[, "Estimate"],
  Lower95 = coefs[, "Q2.5"],
  Upper95 = coefs[, "Q97.5"],
  Lower80 = coefs[, "Q10"],
  Upper80 = coefs[, "Q90"]
)
coef_df <- coef_df[coef_df$Parameter != "Intercept", ]
coef_df$Parameter_clean <- c(
  "Maximum heat stress in 2023–2024 (°C-weeks)",
  "Years since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Years since exposure to DHW ≥ 8 °C-weeks: 1-10 years",
  "Depth: 0-6m",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 11-20 years",
  "Maximum heat stress in 2023–2024 (°C-weeks) x\nYears since exposure to DHW ≥ 8 °C-weeks: 1-10 years"
)

# set order manually
coef_df$Order <- c(1, 3, 2, 4, 6, 5)

#### plot effects ####
acer_effects <- ggplot(coef_df, aes(x = Estimate, y = reorder(Parameter_clean, Order))) +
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

apal_effects <- ggplot(coef_df_apal, aes(x = Estimate, y = reorder(Parameter_clean, Order))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), 
                 color = "#E17B52", size = 0.8) +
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


### BOTH SPECIES COMBINED EFFECTS PLOT ####
combined_effects <- acer_effects + apal_effects + 
  plot_layout(widths = c(1, 1))  

#setwd("<<set working directory for saving figures>>")

ggsave("ext_data_2_drivers_effects.jpg", 
       plot = combined_effects, 
       width = 12, 
       height = 8, 
       dpi = 300,
       bg = "white")

## ED50 & create predictions: marginalized across depths ####
## use the posterior draws to find the DHW value where P(mortality) = 0.5 for each level of years_since_DHW8_cat

### find ED50 ####
post_draws_acer <- as_draws_df(acer_mort_yrs_since_DHW8_clust_brms)
year_levels <- unique(clust_acer$years_since_DHW8_cat)
depth_levels <- unique(clust_acer$depth_bin)

# proportion of depth bins per category
depth_props_acer <- clust_acer %>%
  group_by(years_since_DHW8_cat, depth_bin) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(prop = n / sum(n)) 

# calculate LD50 for each posterior draw, year category, and depth bin
ld50_posteriors_acer <- post_draws_acer %>%
  expand_grid(
    years_since_DHW8_cat = c("Never exposed", "1-10", "11-20"),
    depth_bin = c("0-6", ">6")
  ) %>%
  mutate(
    intercept = b_Intercept,
    b_dhw = b_max_dhw_2324_exposure_s,
    
    # depth effect
    b_depth = if_else(depth_bin == "0-6", 
                      `b_depth_bin0M6`,  # Try this instead
                      0),
    
    # year category effects
    b_year = case_when(
      years_since_DHW8_cat == "Never exposed" ~ 0,  # reference level
      years_since_DHW8_cat == "1-10" ~ `b_years_since_DHW8_cat1M10`,  
      years_since_DHW8_cat == "11-20" ~ `b_years_since_DHW8_cat11M20`  
    ),
    
    # interaction effects
    b_interaction = case_when(
      years_since_DHW8_cat == "Never exposed" ~ 0,
      years_since_DHW8_cat == "1-10" ~ `b_max_dhw_2324_exposure_s:years_since_DHW8_cat1M10`,
      years_since_DHW8_cat == "11-20" ~ `b_max_dhw_2324_exposure_s:years_since_DHW8_cat11M20`
    ),
    
    # solve for DHW when linear predictor = 0
    DHW_at_50pct = -(intercept + b_year + b_depth) / (b_dhw + b_interaction)
  ) %>%
  # join with depth proportions
  left_join(depth_props, by = c("years_since_DHW8_cat", "depth_bin"))

# calculate weighted average LD50 for each posterior draw and year category
ld50_marginal_acer <- ld50_posteriors_acer %>%
  group_by(years_since_DHW8_cat, .draw) %>%
  summarise(
    DHW_at_50pct_marginal = sum(DHW_at_50pct * prop),
    .groups = "drop"
  )

ld50_summary_acer <- ld50_marginal_acer %>%
  group_by(years_since_DHW8_cat) %>%
  summarise(
    mean_DHW = mean(DHW_at_50pct_marginal),
    lower_80 = quantile(DHW_at_50pct_marginal, 0.10),
    upper_80 = quantile(DHW_at_50pct_marginal, 0.90),
    lower_95 = quantile(DHW_at_50pct_marginal, 0.025),
    upper_95 = quantile(DHW_at_50pct_marginal, 0.975)
  )

dhw_mean_acer <- mean(clust_acer$max_dhw_2324_exposure, na.rm = TRUE)
dhw_sd_acer <- sd(clust_acer$max_dhw_2324_exposure, na.rm = TRUE)

# back-transform
ld50_summary_acer <- ld50_summary_acer %>%
  mutate(
    mean_DHW_original = (mean_DHW * dhw_sd_acer + dhw_mean_acer),
    lower_80_original = (lower_80 * dhw_sd_acer + dhw_mean_acer),
    upper_80_original = (upper_80 * dhw_sd_acer + dhw_mean_acer)
  )


### make predictions ####
pred_grid_acer <- expand_grid(
  max_dhw_2324_exposure_s = seq(min(clust_acer$max_dhw_2324_exposure_s),
                                max(clust_acer$max_dhw_2324_exposure_s),
                                length.out = 100),
  years_since_DHW8_cat = c("Never exposed", "1-10", "11-20"),
  depth_bin = c("0-6", ">6"),
  ecoregion_comb_5 = NA  # sets random effect to population level
)

# add depth proportions for weighting
pred_grid_acer <- pred_grid_acer %>%
  left_join(depth_props, by = c("years_since_DHW8_cat", "depth_bin"))

# get posterior predictions for each row
preds_acer <- posterior_epred(acer_mort_yrs_since_DHW8_clust_brms, 
                              newdata = pred_grid_acer,
                              re_formula = NA)  

pred_df_acer <- as.data.frame(preds_acer) %>%
  mutate(.draw = row_number()) %>%
  pivot_longer(cols = -.draw, names_to = "scenario_id", values_to = "predicted") %>%
  bind_cols(pred_grid[as.numeric(gsub("V", "", .$scenario_id)), ])

# marginalize across depth bins (weighted average)
pred_marginal_acer <- pred_df_acer %>%
  group_by(.draw, max_dhw_2324_exposure_s, years_since_DHW8_cat) %>%
  summarise(
    predicted_marginal = sum(predicted * prop),
    .groups = "drop"
  )

pred_summary_acer <- pred_marginal_acer %>%
  group_by(max_dhw_2324_exposure_s, years_since_DHW8_cat) %>%
  mean_qi(predicted_marginal, .width = 0.80)  

# need to change the x-axis labels from the transformed scale back to the original DHW scale while keeping the actual data on the transformed scale
dhw_2324_mn_acer <- mean(clust_acer$max_dhw_2324_exposure, na.rm = TRUE)
dhw_2324_sd_acer <- sd(clust_acer$max_dhw_2324_exposure, na.rm = TRUE)

ld50_display_acer <- ld50_summary_acer %>%
  mutate(
    mean_DHW_original = (mean_DHW * dhw_2324_sd_acer + dhw_2324_mn_acer),
    lower_80_original = (lower_80 * dhw_2324_sd_acer + dhw_2324_mn_acer),
    upper_80_original = (upper_80 * dhw_2324_sd_acer + dhw_2324_mn_acer),
    # create label text
    label = paste0(round(mean_DHW_original, 1), " (", 
                   round(lower_80_original, 1), "–", 
                   round(upper_80_original, 1), ")")
  )

# determine horizontal justification for each label (to avoid overlap)
ld50_display_acer <- ld50_display_acer %>%
  mutate(
    hjust_val = case_when(
      years_since_DHW8_cat == "Never exposed" ~ 1.2,
      years_since_DHW8_cat == "1-10" ~ -0.2,
      years_since_DHW8_cat == "11-20" ~ 1.1
    )
  )

View(ld50_display_acer)
# adjust label as needed:
#ld50_display_acer[which(ld50_display_acer$years_since_DHW8_cat == "Never exposed"),]$label = "8.1 (0-13.1)"


### plot predictions ####
acer_plot <- ggplot(pred_summary_acer, aes(x = max_dhw_2324_exposure_s, 
                                           y = predicted_marginal, 
                                           color = years_since_DHW8_cat,
                                           fill = years_since_DHW8_cat)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
  geom_jitter(data = clust_acer,
              aes(x = max_dhw_2324_exposure_s, 
                  y = REC_DEAD_binary,
                  color = years_since_DHW8_cat),
              alpha = 0.3,
              height = 0.02,
              width = 0,
              size = 1) +
  geom_line(linewidth = 1) +
  geom_ribbon(aes(ymin = .lower, ymax = .upper),
              alpha = 0.2, color = NA) +
  # add ED50 text labels
  geom_text(data = ld50_display_acer,
            aes(x = mean_DHW, y = 0.5, label = label, 
                color = years_since_DHW8_cat,
                hjust = hjust_val),
            vjust = -0.5, size = 3, fontface = "bold",
            show.legend = FALSE) +
  annotate("text", x = -Inf, y = Inf, 
           label = "italic('Acropora cervicornis')", parse = TRUE,
           hjust = -0.1, vjust = 1.5, size = 4, fontface = "bold") +
  scale_x_continuous(name = "\n Maximum heat stress in 2023–2024 (°C-weeks)",
                     labels = c(0,4,8,12,16,20,24),
                     breaks = c((0-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (4-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (8-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (12-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (16-dhw_2324_mn_apal)/dhw_2324_sd_apal,                                
                                (20-dhw_2324_mn_apal)/dhw_2324_sd_apal,
                                (24-dhw_2324_mn_apal)/dhw_2324_sd_apal)) +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), 
                     labels = c(0, 25, 50, 75, 100)) +
  scale_fill_manual(name = "Years since exposure to DHW ≥ 8 °C-weeks", 
                    values = c("cornflowerblue", "goldenrod", "#F8766D")) +
  scale_color_manual(name = "Years since exposure to DHW ≥ 8 °C-weeks",
                     values = c("cornflowerblue", "goldenrod", "#F8766D")) +
  labs(y = "Probability of mortality (%)\n") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "top") +
  ggtitle(expression(bold("a")))


# COMBINE FINAL PLOTS: probability of mortality as a function of recent heat stress X thermal history ####
# remove x-axis title, y-axis title, and y-axis text from right plot
apal_plot_modified <- apal_plot + 
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

acer_plot_modified <- acer_plot + theme(axis.title.x = element_blank())

# combine plots side by side with shared legend on top
combined_plot <- (acer_plot_modified | apal_plot_modified) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

# add shared x-axis title at bottom
combined_plot <- combined_plot +
  plot_annotation(
    caption = "Maximum heat stress in 2023–2024 (°C-weeks)"
  ) &
  theme(plot.caption = element_text(hjust = 0.5, size = 11, 
                                    margin = margin(t = 10)))

combined_plot
#setwd("<<set working directory>>")
ggsave("DHW_hist_int.pdf", 
       plot = combined_plot, 
       width = 12, 
       height = 8, 
       dpi = 300,
       bg = "white")
