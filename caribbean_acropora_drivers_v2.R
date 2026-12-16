library(corrplot)
library(GGally)
library(car)
library(dplyr)
library(tidyr)
library(ggplot2)
library(tidyverse)   
library(brms)        
library(ordbetareg)   
library(bayesplot)    
library(tidybayes)   
library(patchwork)   
library(ggh4x)        
library(scales)       

setwd("<<insert location of where data is located>>")
sites <- read.csv("Acropora_mortality_database_final_dec2026.csv")

## CORRELATION ANALYSIS ####

gcbe4_metrics <- c(
  "GCBE4_maxDHW_experienced", 
  "GCBE4_maxDHW.HS.0._experienced",
  "days_HS..1..max.between.23...24.", 
  "days_HS..1.75", 
  "days_HS..2", 
  "days_HS..2.25",
  #"GCBE4_maxExp...HistMaxDHW", 
  "GCBE4_maxHS_experienced", 
  "HS28", 
  "rotc_gcbe4"
)

hist_metrics <- c(
  "n_gt0", "n_ge2", "n_ge4", "n_ge6", "n_ge8",
  "rp_gt0", "rp_ge2", "rp_ge4", "rp_ge6", "rp_ge8",
  "cummulative_dhw_10yrs", "cummulative_dhw_20yrs", "cummulative_dhw_38yrs",
  "X1985.2022_maxDHW", 
  "recency_i.e._time_since_maxDHW.0.75",
  "mean_withinyear_sd_warmseason", 
  "trend_maxmonth", 
  "rotc_clim", 
  "years_since_DHW8",
  "years_since_DHW4"
)

non_thermal <- c(
    "ln_wave_exposure",
    "pop_gpw2020_10km",
    "depth_bin"
)

all_raw_vars <- c(hist_metrics, gcbe4_metrics, non_thermal)

# display labels mapping
metric_labels <- c(
  "n_gt0"                               = "Events DHW > 0",
  "n_ge2"                               = "Events DHW ≥ 2",
  "n_ge4"                               = "Events DHW ≥ 4",
  "n_ge6"                               = "Events DHW ≥ 6",
  "n_ge8"                               = "Events DHW ≥ 8",
  "rp_gt0"                              = "Return interval DHW > 0",
  "rp_ge2"                              = "Return interval DHW ≥ 2",
  "rp_ge4"                              = "Return interval DHW ≥ 4",
  "rp_ge6"                              = "Return interval DHW ≥ 6",
  "rp_ge8"                              = "Return interval DHW ≥ 8",
  "cummulative_dhw_10yrs"               = "Cum. DHW (10-yr)",
  "cummulative_dhw_20yrs"               = "Cum. DHW (20-yr)",
  "cummulative_dhw_38yrs"               = "Cum. DHW (38-yr)",
  "X1985.2022_maxDHW"                   = "Historical max DHW",
  "years_since_DHW8"                    = "Recency DHW ≥ 8",
  "years_since_DHW4"                    = "Recency DHW ≥ 4",
  "recency_i.e._time_since_maxDHW.0.75" = "Recency ≥ 75% hist. max",
  "mean_withinyear_sd_warmseason"       = "Summer SST variability",
  "trend_maxmonth"                      = "Summer SST trend",
  "rotc_clim"                           = "Clim. seasonal warming rate",
  "GCBE4_maxDHW_experienced"           = "Acute max DHW",
  "GCBE4_maxDHW.HS.0._experienced"      = "Acute max DHW (HS > 0)",
  "GCBE4_maxExp...HistMaxDHW"           = "Thermal exceedance anomaly",
  "GCBE4_maxHS_experienced"             = "Acute max HotSpot",
  "days_HS..1..max.between.23...24."    = "Days HotSpot ≥ 1.0",
  "days_HS..1.75"                       = "Days HotSpot ≥ 1.75",
  "days_HS..2"                          = "Days HotSpot ≥ 2.0",
  "days_HS..2.25"                       = "Days HotSpot ≥ 2.25",
  "HS28"                                = "HS28",
  "rotc_gcbe4"                          = "GCBE4 warming rate",
  "ln_wave_exposure"                    = "Wave exposure",
  "pop_gpw2020_10km"                    = "Human population (10 km)",
  "depth_bin"                           = "Depth bin"
)

# prepare data
cor_data <- dat %>%
  mutate(
    years_since_DHW8 = as.numeric(as.character(years_since_DHW8)),
    HS28             = as.numeric(as.character(HS28))
  ) %>%
  dplyr::select(all_of(all_raw_vars)) %>%
  mutate(
    depth_bin = as.numeric(factor(depth_bin, levels = c("0-6", ">6"), ordered = TRUE)),
    across(-depth_bin, ~ suppressWarnings(as.numeric(as.character(.))))
  ) %>%
  mutate(across(everything(), ~ suppressWarnings(as.numeric(as.character(.)))))

# spearman correlation matrix
cor_matrix <- cor(cor_data, use = "pairwise.complete.obs", method = "spearman")

# assign labels
rownames(cor_matrix) <- metric_labels[rownames(cor_matrix)]
colnames(cor_matrix) <- metric_labels[colnames(cor_matrix)]

# flag pairs with |r| >= 0.59
collinear_pmat <- ifelse(abs(cor_matrix) >= 0.59 & abs(cor_matrix) < 1, 0.01, 1)

class_cols <- c(
  hist  = "#00685B",  
  acute = "#6A1B9A",  
  env   = "#9A5B00"   
)

group_colors <- c(
  rep(class_cols["hist"],  length(hist_metrics)),
  rep(class_cols["acute"], length(gcbe4_metrics)),
  rep(class_cols["env"],   length(non_thermal))
)

# export png
png("Figure_S1_correlation_matrix_legend_2.png", width = 10, height = 10, units = "in", res = 300)

par(mar = c(0, 0, 1, 0))

p <- corrplot(
  cor_matrix,
  method     = "color",
  type       = "upper",
  p.mat      = collinear_pmat,
  sig.level  = 0.05,
  insig      = "label_sig",
  pch        = "*",
  pch.cex    = 1.5,
  pch.col    = "black",
  tl.col     = group_colors,              
  tl.srt     = 45,
  tl.cex     = 0.9,
  cl.cex     = 0.8,
  diag       = FALSE,
  na.label   = " ",
  mar        = c(0, 0, 0, 0)
)

# draw boxes for 3 categories
corrRect(
  p,
  index = c(
    1,
    length(hist_metrics) + 1,
    length(hist_metrics) + length(gcbe4_metrics) + 1,
    length(all_raw_vars)
  ),
  col = "black",
  lwd = 2.2
)

legend(
  x = 0,
  y = 6.4,
  legend = c(
    "Historical Heat Stress (1985–2022)",
    "Recent Heat Stress (GCBE4)",
    "Environmental/Anthropogenic"
  ),
  fill      = unname(class_cols),
  border = "black",
  bty    = "n",
  cex    = 0.93,
  title  = expression(bold("Predictor Classes")),
  title.adj = 0
)

dev.off()


# extract highly correlated pairs into a table
high_cor_pairs <- which(abs(cor_matrix) >= 0.59 & lower.tri(cor_matrix), arr.ind = TRUE)

collinear_summary <- data.frame(
  Variable_1 = rownames(cor_matrix)[high_cor_pairs[, 1]],
  Variable_2 = colnames(cor_matrix)[high_cor_pairs[, 2]],
  Spearman_r = round(cor_matrix[high_cor_pairs], 2)
) %>% 
  arrange(desc(abs(Spearman_r)))

collinear_summary



## PREP CLUSTER DATA ####
sites <- dat %>%
  mutate(
    # clean hs28 by replacing NA with 0
    hs28_clean = case_when(
      HS28 %in% c("n/a", "NA", "n/a ", "") | is.na(HS28) ~ 0,
      TRUE ~ suppressWarnings(as.numeric(as.character(HS28)))
    ),
    
    # fix recency before clustering
    years_since_DHW8_cat = case_when(
      grepl("1-10|10-Jan", years_since_DHW8_cat)   ~ "1-10 yrs",
      grepl("11-20|20-Nov", years_since_DHW8_cat)  ~ "11-20 yrs",
      grepl("Never", years_since_DHW8_cat)         ~ "Never exposed",
      TRUE                                         ~ as.character(years_since_DHW8_cat)
    ),
    
    # set factor levels with never exposed as baseline
    years_since_DHW8_cat = factor(
      years_since_DHW8_cat,
      levels = c("Never exposed", "11-20 yrs", "1-10 yrs")
    ),
    
    # ensure clean factor and numeric types
    depth_bin                = factor(depth_bin, ordered = FALSE),
    rotc_clim_num            = suppressWarnings(as.numeric(as.character(rotc_clim))),
    gcbe4_maxdhw_num         = suppressWarnings(as.numeric(as.character(GCBE4_maxDHW_experienced))),
    cum_dhw10_num            = suppressWarnings(as.numeric(as.character(cummulative_dhw_10yrs))),
    sst_var_num              = suppressWarnings(as.numeric(as.character(mean_withinyear_sd_warmseason))),
    wave_num                 = suppressWarnings(as.numeric(as.character(ln_wave_exposure))),
    pop_num                  = suppressWarnings(as.numeric(as.character(pop_gpw2020_10km)))
  )

# group by site clusters 
clusts <- sites %>%
  filter(SPECIES_CODE %in% c("APAL", "ACER")) %>%
  group_by(
    DATASET_ID, SPECIES_CODE, ecoregion_comb_5, COUNTRY_TERRITORY,
    Date, siteclust_250m, depth_bin, years_since_DHW8_cat
  ) %>%
  summarize(
    # response metrics
    rec_dead_binary               = as.numeric(any(REC_DEAD_BINARY == 1)),
    mort_prop_mean                = mean(mort_prop, na.rm = TRUE),
    # finalized suite averages across the cluster
    gcbe4_maxdhw                  = mean(gcbe4_maxdhw_num, na.rm = TRUE),
    hs28                          = mean(hs28_clean, na.rm = TRUE),
    cummulative_dhw_10yrs         = mean(cum_dhw10_num, na.rm = TRUE),
    mean_withinyear_sd_warmseason = mean(sst_var_num, na.rm = TRUE),
    ln_wave_exposure              = mean(wave_num, na.rm = TRUE),
    pop_gpw2020_10km              = mean(pop_num, na.rm = TRUE),
    rotc_clim                     = mean(rotc_clim, na.rm = TRUE),
    .groups                       = "drop"
  )

### subset species ####
clust_apal <- clusts %>% filter(SPECIES_CODE == "APAL") %>%
  mutate(
    dhw_s            = as.vector(scale(gcbe4_maxdhw)),
    hs28_s           = as.vector(scale(hs28)),
    cum_dhw10_s      = as.vector(scale(cummulative_dhw_10yrs)),
    sst_var_s        = as.vector(scale(mean_withinyear_sd_warmseason)),
    rotc_clim_s      = as.vector(scale(rotc_clim)),
    waves_s          = as.vector(scale(ln_wave_exposure)),
    pop_10k_log1_s   = as.vector(scale(log1p(pop_gpw2020_10km))),
    ecoregion_comb_5 = droplevels(as.factor(ecoregion_comb_5))
  )

clust_acer <- clusts %>% filter(SPECIES_CODE == "ACER") %>%
  mutate(
    dhw_s            = as.vector(scale(gcbe4_maxdhw)),
    hs28_s           = as.vector(scale(hs28)),
    cum_dhw10_s      = as.vector(scale(cummulative_dhw_10yrs)),
    sst_var_s        = as.vector(scale(mean_withinyear_sd_warmseason)),
    rotc_clim_s      = as.vector(scale(rotc_clim)),
    waves_s          = as.vector(scale(ln_wave_exposure)),
    pop_10k_log1_s   = as.vector(scale(log1p(pop_gpw2020_10km))),
    ecoregion_comb_5 = droplevels(as.factor(ecoregion_comb_5))
  )


# RUN MODELS ####

### bernoulli models ####

# priors
priors <- c(
  prior(normal(0, 5), class = "b"),
  prior(student_t(3, 0, 2.5), class = "sd")
)

#### apal model 
m_apal_drivers_final_binom <- brm(
  rec_dead_binary ~ dhw_s * years_since_DHW8_cat + 
    hs28_s + 
    cum_dhw10_s + 
    rotc_clim_s + 
    depth_bin + 
    waves_s + 
    pop_10k_log1_s + 
    (1 | ecoregion_comb_5),
  data    = clust_apal,
  family  = bernoulli(),
  prior   = priors,
  chains  = 4,
  iter    = 3000,
  warmup  = 1000,
  cores   = 4,
  control = list(adapt_delta = 0.99),
  seed    = 123
)
summary(m_apal_drivers_final_binom)
setwd("<<insert directory of where to save models>>")
save(m_apal_drivers_final_binom, file = "m_apal_drivers_final_binom.rds")
load("m_apal_drivers_final_binom.rds")


#### acer model 
m_acer_drivers_final_binom <- brm(
  rec_dead_binary ~ dhw_s * years_since_DHW8_cat +
    hs28_s + 
    cum_dhw10_s + 
    rotc_clim_s + 
    depth_bin + 
    waves_s + 
    pop_10k_log1_s + 
    (1 | ecoregion_comb_5),
  data    = clust_acer,
  family  = bernoulli(),
  prior   = priors,
  chains  = 4,
  iter    = 3000,
  warmup  = 1000,
  cores   = 4,
  control = list(adapt_delta = 0.99),
  seed    = 123
)
summary(m_acer_drivers_final_binom)
save(m_acer_drivers_final_binom, file = "m_acer_drivers_final_binom.rds")
load("m_acer_drivers_final_binom.rds")


#### posterior predictive checks ####
apal_pp <- pp_check(m_apal_drivers_final_binom, ndraws = 100) +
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

apal_pp_mn <- pp_check(m_apal_drivers_final_binom, type = "stat", stat = "mean") +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.25, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("d")))

acer_pp <- pp_check(m_acer_drivers_final_binom, ndraws = 100) +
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

acer_pp_mn <- pp_check(m_acer_drivers_final_binom, type = "stat", stat = "mean") +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.3, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("b")))

# save figure
pp <- acer_pp + acer_pp_mn +
  apal_pp + apal_pp_mn + 
  plot_layout(
    guides = "collect",      
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "bottom")

setwd("<<insert directory of where to save figure>>")
ggsave("pp_full_drivers_binom.jpg", 
       plot = pp, 
       width = 8, 
       height = 8, 
       dpi = 300,
       bg = "white")


#### model effects ####

format_coefs <- function(model, species_name) {
  cf <- fixef(model, probs = c(0.025, 0.975, 0.10, 0.90))
  data.frame(
    Species   = species_name,
    Parameter = rownames(cf),
    Estimate  = cf[, "Estimate"],
    Lower95   = cf[, "Q2.5"],
    Upper95   = cf[, "Q97.5"],
    Lower80   = cf[, "Q10"],
    Upper80   = cf[, "Q90"]
  )
}

# clean parameter labels with max gcbe4 dhw naming
clean_labels <- function(df) {
  df %>%
    mutate(
      Parameter_clean = case_when(
        Parameter %in% c("Intercept", "b_Intercept")                    ~ "Intercept",
        Parameter == "dhw_s"                                            ~ "Max GCBE4 DHW (°C-weeks)",
        Parameter == "years_since_DHW8_cat11M20yrs"                     ~ "Years since DHW ≥ 8: 11-20 yrs",
        Parameter == "years_since_DHW8_cat1M10yrs"                      ~ "Years since DHW ≥ 8: 1-10 yrs",
        Parameter == "hs28_s"                                           ~ "28-day pre-peak heat accumulation",
        Parameter == "cum_dhw10_s"                                      ~ "Cumulative 10-yr DHW",
        Parameter == "rotc_clim_s"                                      ~ "Climatological rate of seasonal warming",
        grepl("depth_bin", Parameter)                                   ~ "Depth: 0-6m",
        Parameter == "waves_s"                                          ~ "Wave exposure",
        Parameter == "pop_10k_log1_s"                                   ~ "Human population",
        Parameter == "dhw_s:years_since_DHW8_cat11M20yrs"                ~ "Max GCBE4 DHW x Years since DHW ≥ 8: 11-20 yrs",
        Parameter == "dhw_s:years_since_DHW8_cat1M10yrs"                 ~ "Max GCBE4 DHW x Years since DHW ≥ 8: 1-10 yrs",
        TRUE                                                            ~ Parameter
      )
    )
}

# set shared biological factor order from bottom to top
param_order <- c(
  "Intercept",
  "Human population",
  "Wave exposure",
  "Depth: 0-6m",
  "Climatological rate of seasonal warming",
  "Cumulative 10-yr DHW",
  "28-day pre-peak heat accumulation",
  "Years since DHW ≥ 8: 11-20 yrs",
  "Years since DHW ≥ 8: 1-10 yrs",
  "Max GCBE4 DHW (°C-weeks)",
  "Max GCBE4 DHW x Years since DHW ≥ 8: 11-20 yrs",
  "Max GCBE4 DHW x Years since DHW ≥ 8: 1-10 yrs"
)

coef_df_apal <- format_coefs(m_apal_drivers_final_binom, "Acropora palmata") %>%
  clean_labels() %>%
  mutate(Parameter_clean = factor(Parameter_clean, levels = param_order))

coef_df_acer <- format_coefs(m_acer_drivers_final_binom, "Acropora cervicornis") %>%
  clean_labels() %>%
  mutate(Parameter_clean = factor(Parameter_clean, levels = param_order))

make_effect_plot <- function(df, panel_letter, species_italic, col_dark, col_light, show_y = TRUE) {
  y_top <- length(param_order) + 1.05
  
  df <- df %>%
    mutate(
      pt_fill = case_when(
        Lower95 > 0 | Upper95 < 0 ~ col_dark,
        Lower80 > 0 | Upper80 < 0 ~ col_light,
        TRUE                      ~ "white"
      )
    )
  
  ggplot(df, aes(x = Estimate, y = Parameter_clean)) +
    annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf,
             fill = "grey94", alpha = 0.7) +
    geom_hline(yintercept = 1.5, linetype = "dotted", color = "grey75", linewidth = 0.5) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.7) +
    geom_linerange(aes(xmin = Lower95, xmax = Upper95), color = col_dark, linewidth = 0.85) +
    geom_linerange(aes(xmin = Lower80, xmax = Upper80), color = col_light, linewidth = 2.6) +
    geom_point(aes(fill = pt_fill), size = 3.1, color = col_dark, shape = 21, stroke = 1.1) +
    scale_fill_identity() +
    annotate("text", x = 0, y = y_top, label = "\u2190 Lower mortality      ",
             hjust = 1, size = 3.2, color = "grey25") +
    annotate("text", x = 0, y = y_top, label = "      Higher mortality \u2192",
             hjust = 0, size = 3.2, color = "grey25") +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.45))) +
    labs(
      x        = "Effect",
      y        = NULL,
      title    = bquote(bold(.(panel_letter))),
      subtitle = bquote(italic(.(species_italic)))
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.line.x        = element_line(color = "black"),
      axis.line.y        = element_line(color = "black"),
      panel.border       = element_blank(),
      axis.text.y        = if (show_y) element_text(size = 10, color = "black") else element_blank(),
      axis.ticks.y       = element_blank(),
      axis.text.x        = element_text(size = 11, color = "black"),
      axis.title.x       = element_text(size = 11, margin = margin(t = 8)),
      plot.subtitle      = element_text(hjust = 0.5),
      plot.title         = element_text(hjust = 0)
    )
}

acer_effects_plot <- make_effect_plot(
  coef_df_acer, "a", "Acropora cervicornis",
  col_dark = "#338A72", col_light = "#78E3C1", show_y = TRUE
)

apal_effects_plot <- make_effect_plot(
  coef_df_apal, "b", "Acropora palmata",
  col_dark = "#C85A32", col_light = "#FF9167", show_y = FALSE
)

combined_effects_plot <- wrap_plots(acer_effects_plot, apal_effects_plot, ncol = 2) +
  plot_layout(widths = c(1.35, 1), axis_titles = "collect")

ggsave("effects_full_drivers_binom.jpg", 
       plot = combined_effects_plot, 
       width    = 12,
       height   = 7.5,
       units    = "in",
       dpi      = 600,
       bg       = "white"
)


#### predicted mortality plots ####

## max DHW x years since DHW 8

# pipeline function: ed50 calculation, predictions, and plotting
generate_species_figure <- function(model, data, species_scientific, panel_letter, show_y = TRUE) {
  
  # unscaling parameters from gcbe4_maxdhw
  raw_dhw <- if ("gcbe4_maxdhw" %in% names(data)) data$gcbe4_maxdhw else data$max_dhw_2324_exposure
  dhw_mean <- mean(raw_dhw, na.rm = TRUE)
  dhw_sd   <- sd(raw_dhw, na.rm = TRUE)
  
  # depth proportions across historical categories
  depth_props <- data %>%
    group_by(years_since_DHW8_cat, depth_bin) %>%
    summarise(n = n(), .groups = "drop_last") %>%
    mutate(prop = n / sum(n))
  
  # extract posterior draws and dynamic parameter identification
  post_draws   <- as_draws_df(model)
  param_names  <- colnames(post_draws)
  depth_param  <- grep("^b_depth_bin", param_names, value = TRUE)[1]
  b_yr_1_10    <- grep("^b_years_since_DHW8_cat.*1.*10", param_names, value = TRUE)[1]
  b_yr_11_20   <- grep("^b_years_since_DHW8_cat.*11.*20", param_names, value = TRUE)[1]
  b_int_1_10   <- grep("dhw_s:years_since_DHW8_cat.*1.*10|years_since_DHW8_cat.*1.*10:dhw_s", param_names, value = TRUE)[1]
  b_int_11_20  <- grep("dhw_s:years_since_DHW8_cat.*11.*20|years_since_DHW8_cat.*11.*20:dhw_s", param_names, value = TRUE)[1]
  
  # continuous covariate sample means
  mean_hs28  <- mean(data$hs28_s, na.rm = TRUE)
  mean_cum10 <- mean(data$cum_dhw10_s, na.rm = TRUE)
  mean_rotc  <- mean(data$rotc_clim_s, na.rm = TRUE)
  mean_waves <- mean(data$waves_s, na.rm = TRUE)
  mean_pop   <- mean(data$pop_10k_log1_s, na.rm = TRUE)
  
  # compute ed50 per posterior draw
  ld50_posteriors <- post_draws %>%
    expand_grid(
      years_since_DHW8_cat = unique(data$years_since_DHW8_cat),
      depth_bin            = unique(data$depth_bin)
    ) %>%
    mutate(
      intercept    = b_Intercept,
      b_dhw        = b_dhw_s,
      b_other_covs = (b_hs28_s * mean_hs28) + 
        (b_cum_dhw10_s * mean_cum10) + 
        (b_rotc_clim_s * mean_rotc) + 
        (b_waves_s * mean_waves) + 
        (b_pop_10k_log1_s * mean_pop),
      
      b_depth      = if (grepl("0.*6", depth_param)) {
        if_else(grepl("0.*6", depth_bin), .data[[depth_param]], 0)
      } else {
        if_else(grepl(">|6", depth_bin) & !grepl("0.*6", depth_bin), .data[[depth_param]], 0)
      },
      
      b_year       = case_when(
        grepl("Never", years_since_DHW8_cat)        ~ 0,
        grepl("1-10|1.*10", years_since_DHW8_cat)   ~ .data[[b_yr_1_10]],
        grepl("11-20|11.*20", years_since_DHW8_cat) ~ .data[[b_yr_11_20]]
      ),
      
      b_interaction = case_when(
        grepl("Never", years_since_DHW8_cat)        ~ 0,
        grepl("1-10|1.*10", years_since_DHW8_cat)   ~ .data[[b_int_1_10]],
        grepl("11-20|11.*20", years_since_DHW8_cat) ~ .data[[b_int_11_20]]
      ),
      
      DHW_at_50pct = -(intercept + b_year + b_depth + b_other_covs) / (b_dhw + b_interaction)
    ) %>%
    left_join(depth_props, by = c("years_since_DHW8_cat", "depth_bin"))
  
  # marginalize ed50 across depths, unscale, and position labels
  ld50_summary <- ld50_posteriors %>%
    group_by(years_since_DHW8_cat, .draw) %>%
    summarise(DHW_at_50pct_marginal = sum(DHW_at_50pct * prop), .groups = "drop") %>%
    group_by(years_since_DHW8_cat) %>%
    summarise(
      mean_DHW = mean(DHW_at_50pct_marginal),
      .groups  = "drop"
    ) %>%
    mutate(
      mean_DHW_original = (mean_DHW * dhw_sd) + dhw_mean,
      label             = as.character(round(mean_DHW_original, 1)),
      # puts red (11-20) to the right; yellow and blue stay to the left
      hjust_val         = case_when(
        grepl("11-20|11.*20", years_since_DHW8_cat) ~ -0.15,
        grepl("Never", years_since_DHW8_cat)        ~ 1.10,
        TRUE                                        ~ 1.10
      )
    )
  
  # posterior expected predictions (marginalized over depth)
  pred_grid <- expand_grid(
    dhw_s                = seq(min(data$dhw_s, na.rm = TRUE), max(data$dhw_s, na.rm = TRUE), length.out = 100),
    years_since_DHW8_cat = unique(data$years_since_DHW8_cat),
    depth_bin            = unique(data$depth_bin),
    hs28_s               = mean_hs28,
    cum_dhw10_s          = mean_cum10,
    rotc_clim_s          = mean_rotc,
    waves_s              = mean_waves,
    pop_10k_log1_s       = mean_pop,
    ecoregion_comb_5     = NA
  ) %>%
    left_join(depth_props, by = c("years_since_DHW8_cat", "depth_bin"))
  
  preds <- posterior_epred(model, newdata = pred_grid, re_formula = NA)
  
  pred_summary <- as.data.frame(preds) %>%
    mutate(.draw = row_number()) %>%
    pivot_longer(cols = -.draw, names_to = "scenario_id", values_to = "predicted") %>%
    bind_cols(pred_grid[as.numeric(gsub("V", "", .$scenario_id)), ]) %>%
    group_by(.draw, dhw_s, years_since_DHW8_cat) %>%
    summarise(predicted_marginal = sum(predicted * prop), .groups = "drop") %>%
    group_by(dhw_s, years_since_DHW8_cat) %>%
    mean_qi(predicted_marginal, .width = 0.80)
  
  # plot generation
  mort_col <- if ("rec_dead_binary" %in% names(data)) "rec_dead_binary" else "REC_DEAD_binary"
  
  p <- ggplot(pred_summary, aes(x = dhw_s, y = predicted_marginal, 
                                color = years_since_DHW8_cat, fill = years_since_DHW8_cat)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40") +
    geom_jitter(data = data, aes(x = dhw_s, y = .data[[mort_col]], color = years_since_DHW8_cat),
                alpha = 0.25, height = 0.02, width = 0, size = 0.9) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = .lower, ymax = .upper), alpha = 0.2, color = NA) +
    geom_text(data = ld50_summary,
              aes(x = mean_DHW, y = 0.5, label = label, 
                  color = years_since_DHW8_cat, hjust = hjust_val),
              vjust = -0.5, size = 3, fontface = "bold", show.legend = FALSE) +
    annotate("text", x = -Inf, y = Inf, 
             label = paste0("italic('", species_scientific, "')"), parse = TRUE,
             hjust = -0.1, vjust = 1.5, size = 3.8, fontface = "bold") +
    scale_x_continuous(
      name   = "Maximum heat stress in 2023–2024 (°C-weeks)",
      labels = seq(0, 24, 4),
      breaks = (seq(0, 24, 4) - dhw_mean) / dhw_sd
    ) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = seq(0, 100, 25)) +
    scale_fill_manual(name = "Years since exposure to DHW ≥ 8 °C-weeks", 
                      values = c("cornflowerblue", "goldenrod", "#F8766D")) +
    scale_color_manual(name = "Years since exposure to DHW ≥ 8 °C-weeks",
                       values = c("cornflowerblue", "goldenrod", "#F8766D")) +
    labs(y = if (show_y) "Probability of mortality (%)\n" else NULL) +
    theme_bw() +
    theme(
      panel.background = element_rect(fill = "white"),
      panel.grid       = element_blank(),
      plot.title       = element_text(face = "bold", size = 12),
      axis.text.y      = if (show_y) element_text() else element_blank(),
      axis.ticks.y     = if (show_y) element_line() else element_blank()
    ) +
    ggtitle(panel_letter)
  
  return(list(plot = p, summary = ld50_summary))
}

# run for both species
out_acer <- generate_species_figure(
  model              = m_acer_drivers_final_binom, 
  data               = clust_acer, 
  species_scientific = "Acropora cervicornis", 
  panel_letter       = "a",
  show_y             = TRUE
)

out_apal <- generate_species_figure(
  model              = m_apal_drivers_final_binom, 
  data               = clust_apal, 
  species_scientific = "Acropora palmata", 
  panel_letter       = "b",
  show_y             = FALSE
)

# combine side-by-side with collected legend and shared x-axis title
combined_coral_plot <- wrap_plots(out_acer$plot, out_apal$plot) +
  plot_layout(guides = "collect", axis_titles = "collect") &
  theme(
    legend.position = "top",
    legend.title    = element_text(size = 10, face = "bold"),
    legend.text     = element_text(size = 9)
  )

combined_coral_plot

ggsave(
  filename = "figure_coral_mortality_interaction.pdf",
  plot     = combined_coral_plot,
  width    = 8.8,
  height   = 4.6,
  units    = "in",
  device   = cairo_pdf
)

#### for supplement: ecoregion check ####

# run models with obs from FL and GA removed
target_ecoregions <- c("Western Caribbean", "Eastern Caribbean", "Southern Caribbean")

# filter first, then scale all continuous predictors strictly within APAL subset
clust_apal_sub <- clusts %>%
  filter(
    SPECIES_CODE == "APAL",
    ecoregion_comb_5 %in% target_ecoregions
  ) %>%
  mutate(
    # standardizing to the subset's mean and SD
    dhw_s            = as.vector(scale(gcbe4_maxdhw)),
    hs28_s           = as.vector(scale(hs28)),
    cum_dhw10_s      = as.vector(scale(cummulative_dhw_10yrs)),
    rotc_clim_s      = as.vector(scale(rotc_clim)),
    waves_s          = as.vector(scale(ln_wave_exposure)),
    pop_10k_log1_s   = as.vector(scale(log1p(pop_gpw2020_10km))),
    
    # factor conversions
    depth_bin        = as.factor(depth_bin),
    years_since_DHW8_cat = case_when(
      years_since_DHW8_cat %in% c("10-Jan", "1-10", "1-10 yrs")   ~ "1-10 yrs",
      years_since_DHW8_cat %in% c("20-Nov", "11-20", "11-20 yrs") ~ "11-20 yrs",
      TRUE                                                        ~ "Never exposed"
    ),
    years_since_DHW8_cat = factor(years_since_DHW8_cat, levels = c("Never exposed", "11-20 yrs", "1-10 yrs")),
    ecoregion_comb_5     = droplevels(as.factor(ecoregion_comb_5))
  )

# filter first, then scale all continuous predictors strictly within ACER subset
clust_acer_sub <- clusts %>%
  filter(
    SPECIES_CODE == "ACER",
    ecoregion_comb_5 %in% target_ecoregions
  ) %>%
  mutate(
    # standardizing strictly to the subset's mean and SD
    dhw_s            = as.vector(scale(gcbe4_maxdhw)),
    hs28_s           = as.vector(scale(hs28)),
    cum_dhw10_s      = as.vector(scale(cummulative_dhw_10yrs)),
    rotc_clim_s      = as.vector(scale(rotc_clim)),
    waves_s          = as.vector(scale(ln_wave_exposure)),
    pop_10k_log1_s   = as.vector(scale(log1p(pop_gpw2020_10km))),
    
    # factor conversions
    depth_bin        = as.factor(depth_bin),
    years_since_DHW8_cat = case_when(
      years_since_DHW8_cat %in% c("10-Jan", "1-10", "1-10 yrs")   ~ "1-10 yrs",
      years_since_DHW8_cat %in% c("20-Nov", "11-20", "11-20 yrs") ~ "11-20 yrs",
      TRUE                                                        ~ "Never exposed"
    ),
    years_since_DHW8_cat = factor(years_since_DHW8_cat, levels = c("Never exposed", "11-20 yrs", "1-10 yrs")),
    ecoregion_comb_5     = droplevels(as.factor(ecoregion_comb_5))
  )

# APAL subset model
m_apal_sub_drivers <- brm(
  rec_dead_binary ~ dhw_s * 
  years_since_DHW8_cat + 
  hs28_s + 
  cum_dhw10_s + 
  rotc_clim_s + 
  depth_bin + 
  waves_s + 
  pop_10k_log1_s + 
  (1 | ecoregion_comb_5),
  data    = clust_apal_sub,
  family  = bernoulli(),
  prior   = priors,
  chains  = 4,
  iter    = 3000,
  warmup  = 1000,
  cores   = 4,
  control = list(adapt_delta = 0.99),
  seed    = 123
)
setwd("<<insert folder path to save models>>")
save(m_apal_sub_drivers, file = "m_apal_subEcoregion_drivers_binom.rds")
load("m_apal_subEcoregion_drivers_binom.rds")

# ACER subset model
m_acer_sub_drivers <- brm(
  rec_dead_binary ~ dhw_s * 
  years_since_DHW8_cat + 
  hs28_s + 
  cum_dhw10_s + 
  rotc_clim_s + 
  depth_bin + 
  waves_s + 
  pop_10k_log1_s + 
  (1 | ecoregion_comb_5),
  data    = clust_acer_sub,
  family  = bernoulli(),
  prior   = priors,
  chains  = 4,
  iter    = 3000,
  warmup  = 1000,
  cores   = 4,
  control = list(adapt_delta = 0.99),
  seed    = 123
)
save(m_acer_sub_drivers, file = "m_acer_subEcoregion_drivers_binom.rds")
load("m_acer_subEcoregion_drivers_binom.rds")

# format effects for plotting
coef_df_acer_sub <- clean_labels(format_coefs(m_acer_sub_drivers, "Acropora cervicornis")) %>%
  mutate(
    Parameter_clean = factor(Parameter_clean, levels = param_order),
    Model           = "Subset"
  )
coef_df_apal_sub <- clean_labels(format_coefs(m_apal_sub_drivers, "Acropora palmata")) %>%
  mutate(
    Parameter_clean = factor(Parameter_clean, levels = param_order),
    Model           = "Subset"
  )

# and bind to existing data for full models
# tag existing full-model data frames and bind
comp_acer <- bind_rows(
  coef_df_acer %>% mutate(Model = "Full"),
  coef_df_acer_sub
) %>%
  mutate(Model = factor(Model, levels = c("Full", "Subset")))

comp_apal <- bind_rows(
  coef_df_apal %>% mutate(Model = "Full"),
  coef_df_apal_sub
) %>%
  mutate(Model = factor(Model, levels = c("Full", "Subset")))

# build out comparison effect plot for manuscript
pd <- position_dodge(width = 0.55)

## focus just on the parameters of interest (the interaction)
focal_params <- c(
  "Years since DHW ≥ 8: 11-20 yrs",
  "Years since DHW ≥ 8: 1-10 yrs",
  "Max GCBE4 DHW (°C-weeks)",
  "Max GCBE4 DHW x Years since DHW ≥ 8: 11-20 yrs",
  "Max GCBE4 DHW x Years since DHW ≥ 8: 1-10 yrs"
)

comp_acer_focal <- comp_acer %>%
  filter(Parameter_clean %in% focal_params) %>%
  mutate(Parameter_clean = factor(Parameter_clean, levels = focal_params))

comp_apal_focal <- comp_apal %>%
  filter(Parameter_clean %in% focal_params) %>%
  mutate(Parameter_clean = factor(Parameter_clean, levels = focal_params))

p_focal_acer <- ggplot(comp_acer_focal, aes(x = Estimate, y = Parameter_clean, color = Model, fill = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), position = pd, linewidth = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), position = pd, linewidth = 2.2) +
  geom_point(position = pd, size = 2.4, shape = 21, stroke = 0.8) +
  scale_color_manual(values = c("Full" = "#4DB396", "Subset" = "gray40")) +
  scale_fill_manual(values  = c("Full" = "#78E3C1", "Subset" = "gray75")) +
  labs(
    x        = "Effect",
    y        = NULL,
    title    = expression(bold("a")),
    subtitle = expression(italic("Acropora cervicornis"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x        = element_line(color = "black"),
    axis.line.y        = element_line(color = "black"),
    axis.text.y        = element_text(size = 10, color = "black"),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 11, color = "black"),
    axis.title.x       = element_text(size = 11),
    plot.subtitle      = element_text(hjust = 0.5),
    plot.title         = element_text(hjust = 0),
    legend.position    = "bottom"
  )

p_focal_apal <- ggplot(comp_apal_focal, aes(x = Estimate, y = Parameter_clean, color = Model, fill = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), position = pd, linewidth = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), position = pd, linewidth = 2.2) +
  geom_point(position = pd, size = 2.4, shape = 21, stroke = 0.8) +
  scale_color_manual(values = c("Full" = "#E17B52", "Subset" = "gray40")) +
  scale_fill_manual(values  = c("Full" = "#FF9167", "Subset" = "gray75")) +
  labs(
    x        = "Effect",
    y        = NULL,
    title    = expression(bold("b")),
    subtitle = expression(italic("Acropora palmata"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x        = element_line(color = "black"),
    axis.line.y        = element_line(color = "black"),
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 11, color = "black"),
    axis.title.x       = element_text(size = 11),
    plot.subtitle      = element_text(hjust = 0.5),
    plot.title         = element_text(hjust = 0),
    legend.position    = "bottom"
  )

combined_focal_plot <- wrap_plots(p_focal_acer, p_focal_apal, ncol = 2) +
  plot_layout(widths = c(1.35, 1), guides = "collect", axis_titles = "collect") &
  theme(
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 10)
  )

combined_focal_plot

ggsave(
  filename = "SI_figure_sensitivity_focal_effects.pdf",
  plot     = combined_focal_plot,
  width    = 10.5,
  height   = 4.8,
  units    = "in",
  device   = cairo_pdf,
  bg       = "white"
)



# panel a: ACER
p_comp_acer <- ggplot(comp_acer, aes(x = Estimate, y = Parameter_clean, color = Model, fill = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), position = pd, linewidth = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), position = pd, linewidth = 2.2) +
  geom_point(position = pd, size = 2.4, shape = 21, stroke = 0.8) +
  scale_color_manual(values = c("Full" = "#246B57", "Subset" = "gray40")) +
  scale_fill_manual(values  = c("Full" = "#78E3C1", "Subset" = "gray75")) +
  labs(
    x        = "Effect",
    y        = NULL,
    title    = expression(bold("a")),
    subtitle = expression(italic("Acropora cervicornis"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x        = element_line(color = "black"),
    axis.line.y        = element_line(color = "black"),
    axis.text.y        = element_text(size = 10, color = "black"),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 11, color = "black"),
    axis.title.x       = element_text(size = 11),
    plot.subtitle      = element_text(hjust = 0.5),
    plot.title         = element_text(hjust = 0),
    legend.position    = "bottom"
  )

# panel b: APAL
p_comp_apal <- ggplot(comp_apal, aes(x = Estimate, y = Parameter_clean, color = Model, fill = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), position = pd, linewidth = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), position = pd, linewidth = 2.2) +
  geom_point(position = pd, size = 2.4, shape = 21, stroke = 0.8) +
  scale_color_manual(values = c("Full" = "#A8411B", "Subset" = "gray40")) +
  scale_fill_manual(values  = c("Full" = "#FF9167", "Subset" = "gray75")) +
  labs(
    x        = "Effect",
    y        = NULL,
    title    = expression(bold("b")),
    subtitle = expression(italic("Acropora palmata"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x        = element_line(color = "black"),
    axis.line.y        = element_line(color = "black"),
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 11, color = "black"),
    axis.title.x       = element_text(size = 11),
    plot.subtitle      = element_text(hjust = 0.5),
    plot.title         = element_text(hjust = 0),
    legend.position    = "bottom"
  )

# combine side-by-side with shared legend and axes
combined_sensitivity_plot <- wrap_plots(p_comp_acer, p_comp_apal, ncol = 2) +
  plot_layout(widths = c(1.35, 1), guides = "collect", axis_titles = "collect") &
  theme(
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 10)
  )

combined_sensitivity_plot

# export high-resolution png
setwd("<<insert where to save figures>>")
ggsave(
  filename = "SI_figure_sensitivity_full_vs_subset.png",
  plot     = combined_sensitivity_plot,
  width    = 10.5,
  height   = 7.5,
  units    = "in",
  dpi      = 600,
  bg       = "white"
)

### for supplement: ord beta reg vs. bernoulli ####

# formula matching full environmental models
ordbeta_formula <- mort_prop_mean ~ 
  dhw_s * years_since_DHW8_cat + 
  hs28_s + 
  cum_dhw10_s + 
  rotc_clim_s + 
  depth_bin + 
  waves_s + 
  pop_10k_log1_s + 
  (1 | ecoregion_comb_5)

# fit ordered beta models
m_apal_ordbeta <- ordbetareg(
  formula         = ordbeta_formula,
  data            = clust_apal,
  coef_prior_mean = 0,
  coef_prior_SD   = 5,
  chains          = 4,
  iter            = 3000,
  warmup          = 1000,
  cores           = 4,
  control         = list(adapt_delta = 0.99),
  seed            = 123
)

m_acer_ordbeta <- ordbetareg(
  formula         = ordbeta_formula,
  data            = clust_acer,
  coef_prior_mean = 0,
  coef_prior_SD   = 5,
  chains          = 4,
  iter            = 3000,
  warmup          = 1000,
  cores           = 4,
  control         = list(adapt_delta = 0.99),
  seed            = 123
)

# save models
setwd("<<insert where to load models>>")
saveRDS(m_apal_ordbeta, "m_apal_ordbeta_full.rds")
saveRDS(m_acer_ordbeta, "m_acer_ordbeta_full.rds")

# extract coefficients without intercepts or ordbeta cutpoints
format_comparison_coefs <- function(model, species_name, model_type) {
  cf <- fixef(model, probs = c(0.025, 0.975, 0.10, 0.90))
  data.frame(
    Species   = species_name,
    Model     = model_type,
    Parameter = rownames(cf),
    Estimate  = cf[, "Estimate"],
    Lower95   = cf[, "Q2.5"],
    Upper95   = cf[, "Q97.5"],
    Lower80   = cf[, "Q10"],
    Upper80   = cf[, "Q90"]
  ) %>%
    filter(!Parameter %in% c("Intercept", "b_Intercept", "phi", "cutzero", "cutone"))
}

# combine binary and proportion models
comp_acer_ord <- bind_rows(
  format_comparison_coefs(m_acer_drivers_final_binom, "Acropora cervicornis", "Logistic"),
  format_comparison_coefs(m_acer_ordbeta,             "Acropora cervicornis", "Ordered Beta")
) %>%
  clean_labels() %>%
  mutate(
    Parameter_clean = factor(Parameter_clean, levels = param_order[param_order != "Intercept"]),
    Model           = factor(Model, levels = c("Logistic", "Ordered Beta"))
  )

comp_apal_ord <- bind_rows(
  format_comparison_coefs(m_apal_drivers_final_binom, "Acropora palmata", "Logistic"),
  format_comparison_coefs(m_apal_ordbeta,             "Acropora palmata", "Ordered Beta")
) %>%
  clean_labels() %>%
  mutate(
    Parameter_clean = factor(Parameter_clean, levels = param_order[param_order != "Intercept"]),
    Model           = factor(Model, levels = c("Logistic", "Ordered Beta"))
  )

# shared colors across models
model_colors <- c("Logistic" = "#2B2D42", "Ordered Beta" = "#C27D00")
model_fills  <- c("Logistic" = "#4A4E69", "Ordered Beta" = "#F0B24A")

pd <- position_dodge(width = 0.55)

# acer panel
p_ord_acer <- ggplot(comp_acer_ord, aes(x = Estimate, y = Parameter_clean, color = Model, fill = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), position = pd, linewidth = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), position = pd, linewidth = 2.2) +
  geom_point(position = pd, size = 2.6, shape = 21, stroke = 0.8) +
  scale_color_manual(values = model_colors) +
  scale_fill_manual(values  = model_fills) +
  labs(
    x        = "Effect",
    y        = NULL,
    title    = expression(bold("a")),
    subtitle = expression(italic("Acropora cervicornis"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x        = element_line(color = "black"),
    axis.line.y        = element_line(color = "black"),
    axis.text.y        = element_text(size = 10, color = "black"),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 11, color = "black"),
    axis.title.x       = element_text(size = 11),
    plot.subtitle      = element_text(hjust = 0.5),
    plot.title         = element_text(hjust = 0)
  )

# apal panel
p_ord_apal <- ggplot(comp_apal_ord, aes(x = Estimate, y = Parameter_clean, color = Model, fill = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_linerange(aes(xmin = Lower95, xmax = Upper95), position = pd, linewidth = 0.8) +
  geom_linerange(aes(xmin = Lower80, xmax = Upper80), position = pd, linewidth = 2.2) +
  geom_point(position = pd, size = 2.6, shape = 21, stroke = 0.8) +
  scale_color_manual(values = model_colors) +
  scale_fill_manual(values  = model_fills) +
  labs(
    x        = "Effect",
    y        = NULL,
    title    = expression(bold("b")),
    subtitle = expression(italic("Acropora palmata"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x        = element_line(color = "black"),
    axis.line.y        = element_line(color = "black"),
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 11, color = "black"),
    axis.title.x       = element_text(size = 11),
    plot.subtitle      = element_text(hjust = 0.5),
    plot.title         = element_text(hjust = 0)
  )

# combine panels and export
combined_ord_plot <- wrap_plots(p_ord_acer, p_ord_apal, ncol = 2) +
  plot_layout(widths = c(1.35, 1), guides = "collect", axis_titles = "collect") &
  theme(
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(size = 10)
  )

combined_ord_plot

setwd("<<where to save figures>>")
ggsave(
  filename = "SI_figure_logistic_vs_ordbeta.jpg",
  plot     = combined_ord_plot,
  width    = 11,
  height   = 7,
  units    = "in",
  #device   = cairo_pdf,
  bg       = "white"
)


#### posterior predictive checks ####
apal_pp_ord <- pp_check(m_apal_ordbeta, ndraws = 100) +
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

apal_pp_mn_ord <- pp_check(m_apal_ordbeta, type = "stat", stat = "mean") +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.25, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("d")))

acer_pp_ord <- pp_check(m_acer_ordbeta, ndraws = 100) +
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

acer_pp_mn_ord <- pp_check(m_acer_ordbeta, type = "stat", stat = "mean") +
  theme_bw() +
  theme(
    text = element_text(size = 12),
    plot.title = element_text(size = 12),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white"),
    legend.position = c(0.3, 0.95),      
    legend.justification = c("right", "top")) +
  ggtitle(expression(bold("b")))

# save figure
pp_ord <- acer_pp_ord + acer_pp_mn_ord +
  apal_pp_ord + apal_pp_mn_ord + 
  plot_layout(
    guides = "collect",      
    axis_titles = "collect"  
  ) & 
  theme(legend.position = "bottom")

ggsave("pp_full_drivers_ord.jpg", 
       plot = pp_ord,
       width = 8, 
       height = 8, 
       dpi = 300,
       bg = "white")
