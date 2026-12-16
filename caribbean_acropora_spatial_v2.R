### caribbean acropora mortality due to the 2023 and 2024 heatwaves ####
### spatial variability invesigation: main and supplemental models ####

# load libraries ####
library(dplyr)
library(tidyr)
library(lubridate)
library(stringr)
library(scales)
library(ggplot2)
library(patchwork)
library(ggh4x)
library(ggthemes)
library(plotrix)
library(brms)
library(bayesplot)
library(ordbetareg)
library(posterior)
library(emmeans)

## sites <- read.csv("<<insert latest version of mortality database>>")
data_dir   <- "<<insert working folder of where data is located directory>>"
models_dir <- "<<insert folder to save models>>"
figs_dir   <- "<<insert folder to save figures>>"

# ecoregion factor order
ecoregion_order <- c("Floridian", "Greater Antilles", "Eastern Caribbean", 
                     "Western Caribbean", "Southern Caribbean")

# dhw color anchors, breaks, and palettes
dhw_anchors   <- c(0, 4, 8, 12, 16, 20, 24)
color_anchors <- c("grey75", "lightblue", "gold", "orange1", "red2", "darkorchid3", "purple4")
dhw_breaks    <- c(-Inf, 4, 8, 12, 16, 20, 24, Inf)
dhw_labels    <- c("< 4", "4–8", "8–12", "12–16", "16–20", "20–24", "> 24")

dhw_palette <- c(
  "< 4"   = "grey75",
  "4–8"   = "lightblue",
  "8–12"  = "gold",
  "12–16" = "orange1",
  "16–20" = "red2",
  "20–24" = "darkorchid3",
  "> 24"  = "purple4"
)

# load and process data ####
setwd(data_dir)
sites <- read.csv("Acropora_mortality_database_final_dec2026.csv")

sites$Date <- as.Date(sites$Date, format = "%m/%d/%Y")
sites$Year <- year(sites$Date)
sites$ecoregion_comb_5 <- factor(sites$ecoregion_comb_5, levels = ecoregion_order)
sites$species_names <- ifelse(sites$SPECIES_CODE == "ACER", "Acropora cervicornis", "Acropora palmata")

# surveys per depth bin
table(sites$depth_bin)

# overall unique sites surveyed across both species
sub <- sites[, c("SITE_NAME", "new_lat", "new_long", "depth_bin")]
nrow(unique(sub))

# survey date ranges per ecoregion
effort_dates <- sites %>%
  group_by(ecoregion_comb_5) %>%
  summarise(
    min_survey_date = min(Date),
    max_survey_date = max(Date),
    .groups = "drop"
  ) %>%
  mutate(
    survey_date_range = paste(
      format(min_survey_date, "%m/%d/%Y"),
      format(max_survey_date, "%m/%d/%Y"),
      sep = "–"
    )
  ) %>%
  dplyr::select(ecoregion_comb_5, survey_date_range)

# unique clusters per ecoregion and depth bin
cluster_counts <- sites %>%
  group_by(ecoregion_comb_5, depth_bin, SPECIES_CODE) %>%
  summarise(
    unique_clusters = n_distinct(siteclust_250m),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = SPECIES_CODE,
    values_from = unique_clusters,
    names_prefix = "clusters_"
  ) %>%
  replace_na(list(clusters_ACER = 0, clusters_APAL = 0))

# table: survey effort ####
final_effort <- sites %>%
  group_by(ecoregion_comb_5, depth_bin, SPECIES_CODE) %>%
  summarise(
    site_visits = n(),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = SPECIES_CODE,
    values_from = site_visits,
    names_prefix = "obs_"
  ) %>%
  left_join(effort_dates, by = "ecoregion_comb_5") %>%
  left_join(cluster_counts, by = c("ecoregion_comb_5", "depth_bin")) %>%
  dplyr::select(ecoregion_comb_5, survey_date_range, starts_with("obs_"), starts_with("clusters_"))

print(final_effort)


# finalize data for spatial analysis ####
# extract maximum mortality experienced per site over survey period
site_maxMort <- sites %>%
  group_by(SITE_NAME, depth_bin, new_lat, new_long, siteclust_250m, SPECIES_CODE, ecoregion_comb_5) %>%
  filter(mort_prop == max(mort_prop)) %>%
  slice_min(Date, n = 1, with_ties = FALSE) %>% # ties = false, select earlier date
  ungroup() %>%
  mutate(
    dhw_bin = cut(max_dhw_2324_exposure, breaks = dhw_breaks, labels = dhw_labels, right = FALSE)
  )

# summary survey effort
sum_all <- site_maxMort %>%
  group_by(SPECIES_CODE, ecoregion_comb_5) %>%
  summarize(
    n = n(),
    n_clust = length(unique(siteclust_250m)),
    .groups = "drop"
  )
print(sum_all)

# range of dhw experienced per ecoregion
site_maxMort %>%
  group_by(ecoregion_comb_5) %>%
  summarize(
    dhw_min  = min(max_dhw_2324_exposure),
    dhw_mean = mean(max_dhw_2324_exposure),
    dhw_med  = median(max_dhw_2324_exposure),
    dhw_max  = max(max_dhw_2324_exposure)
  )

# raw observed mortality summary
site_maxMort %>%
  group_by(SPECIES_CODE, ecoregion_comb_5) %>%
  summarize(
    mn_mort  = mean(mort_prop),
    se_mort  = std.error(mort_prop),
    max_mort = max(mort_prop),
    .groups  = "drop"
  )


# figure: histogram showing max mortality per site ####
mort_eco_count_acer_all <- ggplot(site_maxMort[which(site_maxMort$SPECIES_CODE == "ACER"),], aes(x = mort_prop * 100, fill = species_names)) +
  geom_histogram(aes(color = species_names)) +
  facet_grid(ecoregion_comb_5 ~ species_names, scales = "free") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "none",
    strip.text.x = element_text(face = "italic"),
    strip.text.y = element_blank(),
    strip.background = element_blank(),
    text = element_text(size = 12)
  ) +
  xlab("Complete mortality experienced (%)") +
  ylab("Count") +
  ggtitle(expression(bold("a"))) +
  scale_fill_manual(values = c("Acropora cervicornis" = "#4DB396")) +
  scale_color_manual(values = c("Acropora cervicornis" = "#4DB396"))

mort_eco_count_apal_all <- ggplot(site_maxMort[which(site_maxMort$SPECIES_CODE == "APAL"),], aes(x = mort_prop * 100, fill = species_names)) +
  geom_histogram(aes(color = species_names)) +
  facet_grid(ecoregion_comb_5 ~ species_names, scales = "free") +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.position = "none",
    strip.text.x = element_text(face = "italic"),
    strip.background = element_blank(),
    text = element_text(size = 12)
  ) +
  xlab("Complete mortality experienced (%)") +
  ylab("Count") +
  ggtitle(expression(bold("b"))) +
  scale_fill_manual(values = c("Acropora palmata" = "#E17B52")) +
  scale_color_manual(values = c("Acropora palmata" = "#E17B52"))

mort_eco_all <- (mort_eco_count_acer_all | mort_eco_count_apal_all) +
  plot_layout(guides = "collect", axis_titles = "collect") &
  theme(legend.position = "none")

mort_eco_all

### apal ordered beta model ####

site_maxMort_apal_all <- site_maxMort[which(site_maxMort$SPECIES_CODE == "APAL"), ]
site_maxMort_apal_all$ecoregion_comb_5 <- as.factor(site_maxMort_apal_all$ecoregion_comb_5)

# scale dhw
site_maxMort_apal_all$max_dhw_2324_exposure_s <- as.vector(scale(site_maxMort_apal_all$max_dhw_2324_exposure))

#### run ordbetareg() ####
obr_apal_dhw_s_all <- ordbetareg(
  formula = mort_prop ~ ecoregion_comb_5 + max_dhw_2324_exposure_s + (1 | siteclust_250m),
  data = site_maxMort_apal_all,
  coef_prior_mean = 0,
  coef_prior_SD = 5,
  chains = 4,
  iter = 10000,
  cores = 4,
  seed = 123
)

#### save & load model ####
setwd(models_dir)
#save(obr_apal_dhw_s_all, file = "obr_dhw_scaled_apal_model_eco_ALL.rds")
load("obr_dhw_scaled_apal_model_eco_ALL.rds")

#### model summary ####
summary(obr_apal_dhw_s_all)

#### posterior checks ####
y_rep_apal <- posterior_predict(obr_apal_dhw_s_all, ndraws = 500)
y_obs_apal <- site_maxMort_apal_all$mort_prop

# means: overall
apal_mn_overall <- pp_check(y_obs_apal, y_rep_apal, fun = "stat", stat = "mean") +
  ggplot2::labs(y = expression(bold(italic("Acropora palmata")))) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none"
  ) +
  ggtitle(expression(bold("c")))

# means: per ecoregion
ecoregion_group_apal <- as.character(site_maxMort_apal_all$ecoregion_comb_5)
group_means_apal <- tapply(y_obs_apal, ecoregion_group_apal, mean)
apal_eco_check <- ppc_stat_grouped(y_obs_apal, y_rep_apal, 
                                   group = ecoregion_group_apal,
                                   stat = "mean") +
  facet_wrap(~ group, nrow = 1, scales = "free") +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 3),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  theme_bw() + 
  theme(
    legend.position = "none",
    plot.title = element_text(size = 14),
    strip.background = element_blank(), 
    text = element_text(size = 14),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  ggtitle(expression(bold("d")))

apal_pp_eco <- (apal_mn_overall | apal_eco_check) +
  plot_layout(widths = c(1, 3), guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom")

apal_pp_eco

#### overall & ecoregion level mortality estimates @ median dhw, using the posterior ####
median_dhw_s_apal <- median(site_maxMort_apal_all$max_dhw_2324_exposure_s)
ecoregions_apal <- unique(site_maxMort_apal_all$ecoregion_comb_5)

newdata_apal <- data.frame(
  ecoregion_comb_5 = ecoregions_apal,
  max_dhw_2324_exposure_s = median_dhw_s_apal
)

pred_ecoregions_apal <- posterior_epred(obr_apal_dhw_s_all, newdata = newdata_apal, re_formula = NA)
pred_long_apal <- c(pred_ecoregions_apal[, 1], pred_ecoregions_apal[, 2], pred_ecoregions_apal[, 3], pred_ecoregions_apal[, 4], pred_ecoregions_apal[, 5])
median(pred_long_apal)
quantile(pred_long_apal, probs = c(0.10, 0.50, 0.90))

pred_mort_eco_apal <- data.frame(
  ecoregion = ecoregions_apal,
  mean      = colMeans(pred_ecoregions_apal) * 100,
  median    = apply(pred_ecoregions_apal, 2, quantile, probs = 0.50) * 100,
  lower_80  = apply(pred_ecoregions_apal, 2, quantile, probs = 0.10) * 100,
  upper_80  = apply(pred_ecoregions_apal, 2, quantile, probs = 0.90) * 100
)
print(pred_mort_eco_apal)

# pairwise contrasts between ecoregions
emm_apal <- emmeans(obr_apal_dhw_s_all, ~ ecoregion_comb_5)
pairs(emm_apal)

#### predict & plot the median mortality at varying dhws ####
dhw_mean_apal <- mean(site_maxMort_apal_all$max_dhw_2324_exposure, na.rm = TRUE)
dhw_sd_apal   <- sd(site_maxMort_apal_all$max_dhw_2324_exposure, na.rm = TRUE)

pred_data_apal <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_apal_all$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
) %>%
  mutate(max_dhw_2324_exposure_s = (max_dhw_2324_exposure - dhw_mean_apal) / dhw_sd_apal)

pred_posterior_apal <- posterior_epred(obr_apal_dhw_s_all, newdata = pred_data_apal, re_formula = NA)

pred_summary_apal <- pred_data_apal %>%
  mutate(
    predicted_mortality_mean   = apply(pred_posterior_apal, 2, mean),
    predicted_mortality_median = apply(pred_posterior_apal, 2, quantile, probs = 0.50),
    lower_80                   = apply(pred_posterior_apal, 2, quantile, probs = 0.10),
    upper_80                   = apply(pred_posterior_apal, 2, quantile, probs = 0.90)
  )

obs_apal <- site_maxMort_apal_all
obs_apal$rec_dead_prop <- obs_apal$mort_prop

pred_summary_apal <- pred_summary_apal %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
obs_apal <- obs_apal %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

sample_sizes_apal <- obs_apal %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))

apal_dhw_space <- ggplot(pred_summary_apal, aes(x = ecoregion_comb_5, y = predicted_mortality_median,
                                                color = factor(max_dhw_2324_exposure))) +
  geom_point(
    data = obs_apal,
    aes(x = ecoregion_comb_5, y = rec_dead_prop, fill = dhw_bin),
    size = 2,
    alpha = 0.5,
    shape = 21,
    stroke = 0.25,
    color = "grey30",
    position = position_jitterdodge(
      jitter.width = 0.75,
      jitter.height = 0.02,
      dodge.width = 0.55
    ),
    inherit.aes = FALSE
  ) +
  scale_fill_manual(
    name = "Observed Maximum Degree Heating Weeks (°C-weeks)",
    values = dhw_palette,
    drop = FALSE,
    guide = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 3))
  ) +
  scale_color_manual(
    name = "Modelled Maximum Degree Heating Weeks (°C-weeks)",
    values = c("12" = "orange1", "16" = "red2", "20" = "darkorchid3")
  ) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5),
                width = 0.2, linewidth = 0.75) +
  geom_text(data = sample_sizes_apal,
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            position = position_dodge(width = 0.5),
            size = 3,
            inherit.aes = FALSE) +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.box = "vertical",
    legend.position = "bottom",
    legend.key.size = unit(1.2, "lines"),
    aspect.ratio = 0.6
  ) +
  ylab("") +
  xlab("") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100), limits = c(-0.1, 1.2)) +
  ggtitle(expression(paste("g) ", italic("Acropora palmata")))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))

apal_dhw_space


### acer ordered beta model ####

site_maxMort_acer_all <- site_maxMort[which(site_maxMort$SPECIES_CODE == "ACER"), ]
site_maxMort_acer_all$ecoregion_comb_5 <- as.factor(site_maxMort_acer_all$ecoregion_comb_5)

# scale dhw
site_maxMort_acer_all$max_dhw_2324_exposure_s <- as.vector(scale(site_maxMort_acer_all$max_dhw_2324_exposure))

##### run ordbetareg() ####
obr_acer_dhw_s_all <- ordbetareg(
  formula = mort_prop ~ ecoregion_comb_5 + max_dhw_2324_exposure_s + (1 | siteclust_250m),
  data = site_maxMort_acer_all,
  coef_prior_mean = 0,
  coef_prior_SD = 5,
  chains = 4,
  iter = 10000,
  warmup = 2000,
  cores = 4,
  seed = 123
)

##### save & load model ####
setwd(models_dir)
save(obr_acer_dhw_s_all, file = "obr_dhw_scaled_acer_model_eco_ALL.rds")
load("obr_dhw_scaled_acer_model_eco_ALL.rds")

##### model summary ####
summary(obr_acer_dhw_s_all)

##### posterior checks ####
y_rep_acer <- posterior_predict(obr_acer_dhw_s_all, ndraws = 500)
y_obs_acer <- site_maxMort_acer_all$mort_prop

# means: overall
acer_mn_overall <- pp_check(y_obs_acer, y_rep_acer, fun = "stat", stat = "mean") +
  ggplot2::labs(y = expression(bold(italic("Acropora cervicornis")))) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none"
  ) +
  ggtitle(expression(bold("a")))

# means: per ecoregion
ecoregion_group_acer <- as.character(site_maxMort_acer_all$ecoregion_comb_5)
group_means_acer <- tapply(y_obs_acer, ecoregion_group_acer, mean)
acer_eco_check <- ppc_stat_grouped(y_obs_acer, y_rep_acer, 
                                   group = ecoregion_group_acer,
                                   stat = "mean") +
  facet_wrap(~ group, nrow = 1, scales = "free", labeller = label_wrap_gen(width = 10)) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 3),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  theme_bw() + 
  theme(
    legend.position = "none",
    plot.title = element_text(size = 14),
    strip.background = element_blank(), 
    text = element_text(size = 14),
    strip.text = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  ggtitle(expression(bold("b")))

acer_pp_eco <- (acer_mn_overall | acer_eco_check) +
  plot_layout(widths = c(1, 3), guides = "collect", axis_titles = "collect") &
  theme(legend.position = "none")

#### figure: pp check for ecoregions (extended data) ####
acsp_pp_check_eco <- acer_pp_eco / apal_pp_eco

setwd(figs_dir)
pdf(file = "EFig6_pp_check_ordbetareg_ecoregions_v2.pdf", width = 12, height = 8)
acsp_pp_check_eco
dev.off()

ggsave("EFig6_pp_check_ecoregions_v2.jpg",
       plot = acsp_pp_check_eco,
       width = 12,
       height = 8,
       dpi = 300,
       bg = "white")

##### overall & ecoregion level mortality estimates @ median dhw, using the posterior ####
median_dhw_s_acer <- median(site_maxMort_acer_all$max_dhw_2324_exposure_s)
ecoregions_acer <- unique(site_maxMort_acer_all$ecoregion_comb_5)

newdata_acer <- data.frame(
  ecoregion_comb_5 = ecoregions_acer,
  max_dhw_2324_exposure_s = median_dhw_s_acer
)

pred_ecoregions_acer <- posterior_epred(obr_acer_dhw_s_all, newdata = newdata_acer, re_formula = NA)
pred_long_acer <- c(pred_ecoregions_acer[, 1], pred_ecoregions_acer[, 2], pred_ecoregions_acer[, 3], pred_ecoregions_acer[, 4], pred_ecoregions_acer[, 5])
median(pred_long_acer)

pred_mort_eco_acer <- data.frame(
  ecoregion = ecoregions_acer,
  mean      = colMeans(pred_ecoregions_acer) * 100,
  median    = apply(pred_ecoregions_acer, 2, quantile, probs = 0.50) * 100,
  lower_80  = apply(pred_ecoregions_acer, 2, quantile, probs = 0.10) * 100,
  upper_80  = apply(pred_ecoregions_acer, 2, quantile, probs = 0.90) * 100
)
print(pred_mort_eco_acer)

# pairwise contrasts between ecoregions
emm_acer <- emmeans(obr_acer_dhw_s_all, ~ ecoregion_comb_5)
pairs(emm_acer)

##### predict & plot the median mortality at varying dhws ####
dhw_mean_acer <- mean(site_maxMort_acer_all$max_dhw_2324_exposure, na.rm = TRUE)
dhw_sd_acer   <- sd(site_maxMort_acer_all$max_dhw_2324_exposure, na.rm = TRUE)

pred_data_acer <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_acer_all$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
) %>%
  mutate(max_dhw_2324_exposure_s = (max_dhw_2324_exposure - dhw_mean_acer) / dhw_sd_acer)

pred_posterior_acer <- posterior_epred(obr_acer_dhw_s_all, newdata = pred_data_acer, re_formula = NA)

pred_summary_acer <- pred_data_acer %>%
  mutate(
    predicted_mortality_mean   = apply(pred_posterior_acer, 2, mean),
    predicted_mortality_median = apply(pred_posterior_acer, 2, quantile, probs = 0.50),
    lower_80                   = apply(pred_posterior_acer, 2, quantile, probs = 0.10),
    upper_80                   = apply(pred_posterior_acer, 2, quantile, probs = 0.90)
  )

obs_acer <- site_maxMort_acer_all
obs_acer$rec_dead_prop <- obs_acer$mort_prop

pred_summary_acer <- pred_summary_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
obs_acer <- obs_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

sample_sizes_acer <- obs_acer %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))

acer_dhw_space <- ggplot(pred_summary_acer, aes(x = ecoregion_comb_5, y = predicted_mortality_median,
                                                color = factor(max_dhw_2324_exposure))) +
  geom_point(
    data = obs_acer,
    aes(x = ecoregion_comb_5, y = rec_dead_prop, fill = dhw_bin),
    size = 2,
    alpha = 0.5,
    shape = 21,
    stroke = 0.25,
    color = "grey30",
    position = position_jitterdodge(
      jitter.width = 0.75,
      jitter.height = 0.02,
      dodge.width = 0.55
    ),
    inherit.aes = FALSE
  ) +
  scale_fill_manual(
    name = "Observed Maximum Degree Heating Weeks (°C-weeks)",
    values = dhw_palette,
    drop = FALSE,
    guide = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 3))
  ) +
  scale_color_manual(
    name = "Modelled Maximum Degree Heating Weeks (°C-weeks)",
    values = c("12" = "orange1", "16" = "red2", "20" = "darkorchid3")
  ) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5),
                width = 0.2, linewidth = 0.75) +
  geom_text(data = sample_sizes_acer,
            aes(x = ecoregion_comb_5, y = 1.1, label = label),
            color = "black",
            position = position_dodge(width = 0.5),
            size = 3,
            inherit.aes = FALSE) +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    legend.box = "vertical",
    legend.position = "bottom",
    legend.key.size = unit(1.2, "lines"),
    aspect.ratio = 0.6
  ) +
  ylab("") +
  xlab("") +
  scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100), limits = c(-0.1, 1.2)) +
  ggtitle(expression(paste("f) ", italic("Acropora cervicornis")))) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10))

acer_dhw_space

###### figure 2: mortality x ecoregion x species ####
combined_plot <- (acer_dhw_space + apal_dhw_space) +
  plot_layout(guides = "collect") &
  theme(
    legend.position   = "bottom",
    legend.box        = "vertical",
    legend.box.just   = "center",
    legend.title      = element_text(size = 9.5, face = "bold"),
    legend.text       = element_text(size = 8.5),
    legend.spacing.y  = unit(0.15, "cm"),
    legend.key.size   = unit(1.1, "lines")
  )

setwd(figs_dir)
pdf(file = "Fig2_ecoregions_median_allData_colors.pdf", width = 12, height = 8)
combined_plot
dev.off()


### supplemental models: bayesian logistic regressions ####

#### apal logistic model ####
site_maxMort_apal <- site_maxMort[which(site_maxMort$SPECIES_CODE == "APAL"), ]
site_maxMort_apal$ecoregion_comb_5 <- as.factor(site_maxMort_apal$ecoregion_comb_5)

# scale dhw
site_maxMort_apal$max_dhw_2324_exposure_s <- as.vector(scale(site_maxMort_apal$max_dhw_2324_exposure))

# run bayesian logistic regression
# apal_eco_dhw_log_full <- brm(
#   REC_DEAD_BINARY ~ ecoregion_comb_5 + max_dhw_2324_exposure_s + (1 | siteclust_250m),
#   data = site_maxMort_apal,
#   family = bernoulli(),
#   prior = c(
#     prior(normal(0, 5), class = "b")
#   ),
#   chains = 4,
#   iter = 10000,
#   cores = 4,
#   seed = 123
# )

# save & load model
setwd(models_dir)
save(apal_eco_dhw_log_full, file = "apal_mort_log_eco_dhw_ALLdata.rds")
load("apal_mort_log_eco_dhw_ALLdata.rds")
apal_eco_dhw_log <- apal_eco_dhw_log_full

# model summary
summary(apal_eco_dhw_log)

# posterior checks
y_rep_apal_log <- posterior_predict(apal_eco_dhw_log, ndraws = 500)
y_obs_apal_log <- site_maxMort_apal$REC_DEAD_BINARY

# means: overall
mn_log_apal_pp <- pp_check(y_obs_apal_log, y_rep_apal_log, fun = "stat", stat = "mean") +
  theme_bw() +
  ylab(expression(italic("Acropora palmata"))) +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none"
  ) +
  ggtitle(expression(bold("c")))

# means: per ecoregion
ecoregion_group_apal_log <- as.character(site_maxMort_apal$ecoregion_comb_5)
group_means_apal_log <- tapply(y_obs_apal_log, ecoregion_group_apal_log, mean)
apal_eco_check_log <- ppc_stat_grouped(y_obs_apal_log, y_rep_apal_log,
                                       group = ecoregion_group_apal_log,
                                       stat = "mean") +
                      facet_wrap(~ group, nrow = 1, scales = "free") +
                      scale_x_continuous(
                      breaks = scales::breaks_pretty(n = 3),
                      labels = scales::label_number(accuracy = 0.01)
                         ) +
                      theme_bw() + 
                      theme(
                          legend.position = "none",
                          plot.title = element_text(size = 14),
                          strip.background = element_blank(), 
                          text = element_text(size = 14),
                          panel.grid = element_blank(),
                          strip.text = element_blank(),
                          axis.text.x = element_text(angle = 45, hjust = 1)
                        ) +
                      ggtitle(expression(bold("d"))) 

final_plot_apal_log <- (mn_log_apal_pp | apal_eco_check_log) +
  plot_layout(widths = c(1, 3), guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom")

final_plot_apal_log

# predict across dhws
dhw_mean_apal_log <- mean(site_maxMort_apal$max_dhw_2324_exposure, na.rm = TRUE)
dhw_sd_apal_log   <- sd(site_maxMort_apal$max_dhw_2324_exposure, na.rm = TRUE)

pred_data_apal_log <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_apal$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
) %>%
  mutate(max_dhw_2324_exposure_s = (max_dhw_2324_exposure - dhw_mean_apal_log) / dhw_sd_apal_log)

pred_posterior_apal_log <- posterior_epred(apal_eco_dhw_log_full, newdata = pred_data_apal_log, re_formula = NA)

pred_summary_apal_log <- pred_data_apal_log %>%
  mutate(
    predicted_mortality_mean   = apply(pred_posterior_apal_log, 2, mean),
    predicted_mortality_median = apply(pred_posterior_apal_log, 2, quantile, probs = 0.50),
    lower_80                   = apply(pred_posterior_apal_log, 2, quantile, probs = 0.10),
    upper_80                   = apply(pred_posterior_apal_log, 2, quantile, probs = 0.90)
  )

obs_apal_log <- site_maxMort_apal %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
pred_summary_apal_log <- pred_summary_apal_log %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

sample_sizes_apal_log <- obs_apal_log %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))


#### acer logistic model ####
site_maxMort_acer <- site_maxMort[which(site_maxMort$SPECIES_CODE == "ACER"), ]
site_maxMort_acer$ecoregion_comb_5 <- as.factor(site_maxMort_acer$ecoregion_comb_5)

# scale dhw
site_maxMort_acer$max_dhw_2324_exposure_s <- as.vector(scale(site_maxMort_acer$max_dhw_2324_exposure))

# run bayesian logistic regression
# acer_eco_dhw_log_full <- brm(
#   REC_DEAD_BINARY ~ ecoregion_comb_5 + max_dhw_2324_exposure_s + (1 | siteclust_250m),
#   data = site_maxMort_acer,
#   family = bernoulli(),
#   prior = c(
#     prior(normal(0, 5), class = "b")
#   ),
#   chains = 4,
#   iter = 10000,
#   cores = 4,
#   seed = 123
# )

# save & load model
setwd(models_dir)
save(acer_eco_dhw_log_full, file = "acer_mort_log_eco_dhw_ALLdata.rds")
load("acer_mort_log_eco_dhw_ALLdata.rds")
acer_eco_dhw_log <- acer_eco_dhw_log_full

# model summary
summary(acer_eco_dhw_log)

# posterior checks
y_rep_acer_log <- posterior_predict(acer_eco_dhw_log, ndraws = 500)
y_obs_acer_log <- site_maxMort_acer$REC_DEAD_BINARY

# means: overall
mn_log_acer_pp <- pp_check(y_obs_acer_log, y_rep_acer_log, fun = "stat", stat = "mean") +
  theme_bw() +
  ylab(expression(italic("Acropora cervicornis"))) +
  theme(
    text = element_text(size = 14),
    plot.title = element_text(size = 14),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = "none"
  ) +
  ggtitle(expression(bold("a")))

# means: per ecoregion
ecoregion_group_acer_log <- as.character(site_maxMort_acer$ecoregion_comb_5)
group_means_acer_log <- tapply(y_obs_acer_log, ecoregion_group_acer_log, mean)
acer_eco_check_log <- ppc_stat_grouped(y_obs_acer_log, y_rep_acer_log,
                                       group = ecoregion_group_acer_log,
                                       stat = "mean") +
  facet_wrap(~ group, nrow = 1, scales = "free", labeller = label_wrap_gen(width = 10)) +
  scale_x_continuous(
    breaks = scales::breaks_pretty(n = 3),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  theme_bw() + 
  theme(
    legend.position = "none",
    plot.title = element_text(size = 14),
    strip.background = element_blank(), 
    text = element_text(size = 14),
    strip.text = element_text(size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  ggtitle(expression(bold("b")))
  

#### combined logistic pp check figure ####
apal_eco_check_log_2 <- apal_eco_check_log + theme(strip.text = element_blank())

log_pp_check <- mn_log_acer_pp + acer_eco_check_log + mn_log_apal_pp + apal_eco_check_log_2 +
  plot_layout(widths = c(1, 3), guides = "collect", axis_titles = "collect") &
  theme(legend.position = "bottom")

setwd(figs_dir)
ggsave("pp_check_eco_log_3.jpg",
       plot = log_pp_check,
       width = 12,
       height = 8,
       dpi = 300,
       bg = "white")

# predict across dhws
dhw_mean_acer_log <- mean(site_maxMort_acer$max_dhw_2324_exposure, na.rm = TRUE)
dhw_sd_acer_log   <- sd(site_maxMort_acer$max_dhw_2324_exposure, na.rm = TRUE)

pred_data_acer_log <- expand.grid(
  ecoregion_comb_5 = unique(site_maxMort_acer$ecoregion_comb_5),
  max_dhw_2324_exposure = c(12, 16, 20)
) %>%
  mutate(max_dhw_2324_exposure_s = (max_dhw_2324_exposure - dhw_mean_acer_log) / dhw_sd_acer_log)

pred_posterior_acer_log <- posterior_epred(acer_eco_dhw_log, newdata = pred_data_acer_log, re_formula = NA)

pred_summary_acer_log <- pred_data_acer_log %>%
  mutate(
    predicted_mortality_mean   = apply(pred_posterior_acer_log, 2, mean),
    predicted_mortality_median = apply(pred_posterior_acer_log, 2, quantile, probs = 0.50),
    lower_80                   = apply(pred_posterior_acer_log, 2, quantile, probs = 0.10),
    upper_80                   = apply(pred_posterior_acer_log, 2, quantile, probs = 0.90)
  )

obs_acer_log <- site_maxMort_acer %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))
pred_summary_acer_log <- pred_summary_acer_log %>%
  mutate(ecoregion_comb_5 = factor(ecoregion_comb_5, levels = ecoregion_order))

sample_sizes_acer_log <- obs_acer_log %>%
  group_by(ecoregion_comb_5, SPECIES_CODE) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(label = paste0("n=", n))


##### figure s1: supplemental logistic manuscript figure ####
setwd(figs_dir)

fill_title  <- "Observed Maximum DHW (°C-weeks)"
color_title <- "Modelled Maximum DHW (°C-weeks)"

shared_guides <- guides(
  fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    barwidth = unit(10, "lines"),
    barheight = unit(0.4, "lines"),
    order = 1
  ),
  color = guide_legend(
    title.position = "top",
    title.hjust = 0.5,
    override.aes = list(size = 2),
    order = 2
  )
)

nature_theme <- theme_bw() + theme(
  text = element_text(family = "sans", size = 7, color = "black"),
  axis.title = element_text(size = 7, color = "black"),
  axis.text = element_text(size = 7, color = "black"),
  axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
  plot.title = element_text(size = 8, face = "bold", hjust = -0.05),
  plot.subtitle = element_text(size = 7, face = "italic", hjust = 0.5),
  legend.title = element_text(size = 7, face = "bold"),
  legend.text = element_text(size = 6, color = "black"),
  panel.grid = element_blank(),
  panel.background = element_rect(fill = "white"),
  strip.background = element_blank(),
  plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")
)

min_obs_dhw_acer <- min(obs_acer_log$max_dhw_2324_exposure, na.rm = TRUE)
max_obs_dhw_acer <- max(obs_acer_log$max_dhw_2324_exposure, na.rm = TRUE)

acer_dhw_space_log <- ggplot(pred_summary_acer_log, aes(x = ecoregion_comb_5, y = predicted_mortality_median, color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_acer_log, aes(x = ecoregion_comb_5, y = REC_DEAD_BINARY, fill = max_dhw_2324_exposure),
              size = 1, alpha = 0.25, shape = 21, stroke = 0.25, color = "grey30",
              width = 0.2, height = 0.02, inherit.aes = FALSE) +
  scale_fill_gradientn(
    name = fill_title,
    colors = color_anchors,
    values = scales::rescale(dhw_anchors),
    limits = c(min_obs_dhw_acer, max_obs_dhw_acer),
    breaks = c(0, 4, 8, 12, 16, 20, 24)
  ) +
  scale_color_manual(
    name = color_title,
    values = c("12" = "orange1", "16" = "red2", "20" = "darkorchid3")
  ) +
  geom_point(position = position_dodge(width = 0.5), size = 1.5) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5),
                width = 0.2, linewidth = 0.4,
                show.legend = FALSE) +
  geom_text(data = sample_sizes_acer_log,
            aes(x = ecoregion_comb_5, y = 1.14, label = label),
            color = "black", position = position_dodge(width = 0.5),
            size = 2, inherit.aes = FALSE) +
  shared_guides +
  nature_theme +
  ylab("Probability of mortality (%)\n") +
  xlab(NULL) +
  scale_y_continuous(limits = c(-0.05, 1.20), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(bold("a"))) +
  labs(subtitle = expression(italic("Acropora cervicornis"))) +
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 10))

min_obs_dhw_apal <- min(obs_apal_log$max_dhw_2324_exposure, na.rm = TRUE)
max_obs_dhw_apal <- max(obs_apal_log$max_dhw_2324_exposure, na.rm = TRUE)

apal_dhw_space_log <- ggplot(pred_summary_apal_log, aes(x = ecoregion_comb_5, y = predicted_mortality_median, color = factor(max_dhw_2324_exposure))) +
  geom_jitter(data = obs_apal_log, aes(x = ecoregion_comb_5, y = REC_DEAD_BINARY, fill = max_dhw_2324_exposure),
              size = 1, alpha = 0.25, shape = 21, stroke = 0.25, color = "grey30",
              width = 0.2, height = 0.02, inherit.aes = FALSE) +
  scale_fill_gradientn(
    name = fill_title,
    colors = color_anchors,
    values = scales::rescale(dhw_anchors),
    limits = c(min_obs_dhw_apal, max_obs_dhw_apal),
    breaks = c(0, 4, 8, 12, 16, 20, 24)
  ) +
  scale_color_manual(
    name = color_title,
    values = c("12" = "orange1", "16" = "red2", "20" = "darkorchid3")
  ) +
  geom_point(position = position_dodge(width = 0.5), size = 1.5) +
  geom_errorbar(aes(ymin = lower_80, ymax = upper_80),
                position = position_dodge(width = 0.5),
                width = 0.2, linewidth = 0.4,
                show.legend = FALSE) +
  geom_text(data = sample_sizes_apal_log,
            aes(x = ecoregion_comb_5, y = 1.14, label = label),
            color = "black", position = position_dodge(width = 0.5),
            size = 2, inherit.aes = FALSE) +
  shared_guides +
  nature_theme +
  theme(
    axis.title.y = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  ylab(NULL) +
  xlab(NULL) +
  scale_y_continuous(limits = c(-0.05, 1.20), breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c(0, 25, 50, 75, 100)) +
  ggtitle(expression(bold("b"))) +
  labs(subtitle = expression(italic("Acropora palmata"))) +
  scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 10))

combined_plot_nature <- (acer_dhw_space_log + apal_dhw_space_log) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "center",
    legend.spacing.y = unit(0.2, "cm")
  )

ggsave(
  filename = "SFig1_revised.pdf",
  plot = combined_plot_nature,
  device = cairo_pdf,
  width = 183,
  height = 115,
  units = "mm"
)