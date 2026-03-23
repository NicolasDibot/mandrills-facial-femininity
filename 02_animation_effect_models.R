## ==========================================================================
## Script 02 — Femininity preference and animation effect models
##             (split data: animated vs. static stimuli)
##
## Associated article: Dibot et al. — Mandrills facial femininity preference
##
## Data   : data/looking_time_by_stimulus_type.csv (276 trials, 22 male mandrills)
##
## Models :
##   Analysis 1 — Beta-GLMM on proportion of looking time toward the
##                less feminine image (mod_prop_rank_factor retained)
##   Analysis 2 — Zero-inflated negative-binomial GLMM on raw looking
##                duration (mod_zinb retained)
##
## Output :
##   Figure 3  — Proportion vs. femininity score (A) and delta (B)
##   Figure 4  — Animation effect on looking duration (EMMs from ZI-NB)
##   Supplementary Figures 1–3
## ==========================================================================

rm(list = ls())
'%!in%' <- function(x, y) !('%in%'(x, y))

# ---- Packages ---------------------------------------------------------------
library(glmmTMB)
library(ggplot2)
library(gridExtra)
library(broom.mixed)
library(performance)
library(dplyr)
library(forcats)
library(ggeffects)
library(emmeans)
library(patchwork)
library(scales)
theme_set(theme_classic(base_size = 20))

# ---- Publication theme -------------------------------------------------------
theme_pub <- function() {
  theme_classic(base_size = 14) +
    theme(
      axis.title       = element_text(face = "bold"),
      axis.text        = element_text(color = "black"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      legend.position  = "none"
    )
}

# =============================================================================
# 1. Data import & preparation
# =============================================================================

raw_data <- read.csv("data/looking_time_by_stimulus_type.csv", header = TRUE, sep = ";")
dim(raw_data)  # 276

# -- Set variable types --------------------------------------------------------
raw_data$ID_trial       <- as.factor(raw_data$ID_trial)
raw_data$vid            <- as.factor(raw_data$vid)
raw_data$trio           <- as.factor(raw_data$trio)
raw_data$ecr_plus_fem   <- as.factor(raw_data$ecr_plus_fem)
raw_data$ord_trio       <- as.numeric(raw_data$ord_trio)
raw_data$ID_ind         <- as.factor(raw_data$ID_ind)
raw_data$cage           <- as.factor(raw_data$cage)
raw_data$jour_test      <- as.factor(raw_data$jour_test)
raw_data$img            <- as.factor(raw_data$img)
raw_data$age_annee      <- as.numeric(raw_data$age_annee)
raw_data$nb_test_ind    <- as.numeric(raw_data$nb_test_ind)
raw_data$Trial          <- as.factor(as.character(raw_data$Trial))
raw_data$animation[raw_data$animation %in% "anime"] <- "animated"

# -- Response variable: proportion of looking time to the less feminine image --
raw_data$prop_less_fem <- raw_data$L_suc / (raw_data$L_suc + raw_data$L_ech)

# -- Exclude trials where the subject looked at neither screen -----------------
dat <- droplevels(subset(raw_data, raw_data$prop_less_fem %!in% NaN))
dim(dat)  # 210

# -- Smithson & Verkuilen (2006) transformation to avoid exact 0 and 1 --------
dat$prop_less_fem_t <- (dat$prop_less_fem * (nrow(dat) - 1) + 0.5) / nrow(dat)

# -- Sample description --------------------------------------------------------
cat("N individuals  :", length(unique(dat$ID_ind)),    "\n")
cat("N images       :", length(unique(dat$img)),       "\n")
cat("N test days    :", length(unique(dat$jour_test)), "\n")
cat("N cages        :", length(unique(dat$cage)),      "\n")
cat("N trials       :", length(unique(dat$Trial)),     "\n")
cat("N observations :", nrow(dat),                     "\n")

# =============================================================================
# 2. Analysis 1 — Beta-GLMM (proportion models)
# =============================================================================

# Model 1: Null (intercept-only)
mod_prop_null <- glmmTMB(
  prop_less_fem_t ~ 1 +
    (1 | ID_ind) + (1 | Trial) + (1 | img) + (1 | jour_test),
  data = dat, ziformula = ~ 0,
  family = beta_family(link = "logit")
)
summary(mod_prop_null)

# Model 2: Full fixed effects, unweighted
mod_prop_full <- glmmTMB(
  prop_less_fem_t ~
    scale(suc_w) + scale(delta) +
    animation + statut_animation +
    scale(nb_test_ind) + scale(age_annee) + scale(rang_ind) +
    ecr_plus_fem + cage +
    (1 | ID_ind) + (1 | Trial) + (1 | img) + (1 | jour_test),
  data = dat, ziformula = ~ 0,
  family = beta_family(link = "logit")
)
summary(mod_prop_full)

# -- Relative weights (proportion of total accumulated looking time) -----------
dat$rel_weight <- (dat$L_suc + dat$L_ech) / sum(dat$L_suc + dat$L_ech)

# Model 3: Full fixed effects + relative weights (rank numeric)
mod_prop_weighted <- glmmTMB(
  prop_less_fem_t ~
    scale(suc_w) + scale(delta) +
    animation + statut_animation +
    scale(nb_test_ind) + scale(age_annee) + scale(rang_ind) +
    ecr_plus_fem + cage +
    (1 | ID_ind) + (1 | Trial) + (1 | img) + (1 | jour_test),
  data = dat, weights = rel_weight, ziformula = ~ 0,
  family = beta_family(link = "logit")
)
summary(mod_prop_weighted)

# Model 4: Same + rank as factor  *** RETAINED FOR RESULTS ***
dat$rank_factor <- as.factor(as.character(dat$rang_ind))
mod_prop_rank_factor <- glmmTMB(
  prop_less_fem_t ~
    scale(suc_w) + scale(delta) +
    animation + statut_animation +
    scale(nb_test_ind) + scale(age_annee) + rank_factor +
    ecr_plus_fem + cage +
    (1 | ID_ind) + (1 | Trial) + (1 | img) + (1 | jour_test),
  data = dat, weights = rel_weight, ziformula = ~ 0,
  family = beta_family(link = "logit")
)
summary(mod_prop_rank_factor)

# =============================================================================
# 3. Analysis 2 — Looking duration models (Poisson / NB / ZI-NB)
# =============================================================================

# Reshape to long format: one row per image x femininity level
df_less <- raw_data[, c("L_suc", "animation", "statut_animation", "nb_test_ind",
                         "age_annee", "rang_ind", "cage", "Trial", "img",
                         "ID_ind", "jour_test")]
df_more <- raw_data[, c("L_ech", "animation", "statut_animation", "nb_test_ind",
                         "age_annee", "rang_ind", "cage", "Trial", "img",
                         "ID_ind", "jour_test")]
colnames(df_less)[1] <- "looking_time"
colnames(df_more)[1] <- "looking_time"
df_less$image_id <- paste(df_less$img, "less_fem", sep = "_")
df_more$image_id <- paste(df_more$img, "more_fem", sep = "_")
df_long <- rbind(df_less, df_more)
df_long$image_id <- as.factor(as.character(df_long$image_id))
dim(df_long)  # 552

cat("Proportion of zeros:", round(mean(df_long$looking_time == 0) * 100, 1), "%\n")

# Model 1: Poisson
mod_pois <- glmmTMB(
  looking_time ~ animation + statut_animation +
    scale(nb_test_ind) + scale(age_annee) + scale(rang_ind) + cage +
    (1 | ID_ind) + (1 | Trial) + (1 | image_id) + (1 | jour_test),
  data = df_long, family = poisson(link = "log"), ziformula = ~ 0
)
summary(mod_pois)
performance::check_overdispersion(mod_pois)

# Model 2: Negative binomial (NB2), no zero-inflation
mod_nb <- glmmTMB(
  looking_time ~ animation + statut_animation +
    scale(nb_test_ind) + scale(age_annee) + scale(rang_ind) + cage +
    (1 | ID_ind) + (1 | Trial) + (1 | image_id) + (1 | jour_test),
  data = df_long, family = nbinom2, ziformula = ~ 0
)
summary(mod_nb)
performance::check_overdispersion(mod_nb)
anova(mod_pois, mod_nb)

# Model 3: Zero-inflated NB2  *** RETAINED FOR RESULTS ***
mod_zinb <- glmmTMB(
  looking_time ~ animation + statut_animation +
    scale(nb_test_ind) + scale(age_annee) + scale(rang_ind) + cage +
    (1 | ID_ind) + (1 | Trial) + (1 | image_id) + (1 | jour_test),
  data = df_long, family = nbinom2, ziformula = ~ 1
)
summary(mod_zinb)
performance::check_overdispersion(mod_zinb)
anova(mod_nb, mod_zinb)

# =============================================================================
# 4. Figure 3 — Proportion toward the less feminine image (from mod_prop_rank_factor)
# =============================================================================

rng_fem   <- range(dat$suc_w, na.rm = TRUE)
rng_delta <- range(dat$delta, na.rm = TRUE)

pred_fem <- ggpredict(
  mod_prop_rank_factor,
  terms = sprintf("suc_w [%.3f:%.3f by=0.05]", rng_fem[1], rng_fem[2]),
  type = "fixed", bias_correction = TRUE
) |> as.data.frame()
names(pred_fem)[names(pred_fem) %in% c("x", "predicted", "conf.low", "conf.high")] <-
  c("x_val", "fit", "lwr", "upr")

pred_delta <- ggpredict(
  mod_prop_rank_factor,
  terms = sprintf("delta [%.3f:%.3f by=0.05]", rng_delta[1], rng_delta[2]),
  type = "fixed", bias_correction = TRUE
) |> as.data.frame()
names(pred_delta)[names(pred_delta) %in% c("x", "predicted", "conf.low", "conf.high")] <-
  c("x_val", "fit", "lwr", "upr")

col_pt   <- "grey35"
col_fit  <- "black"
col_band <- "grey75"

# -- Panel A: Femininity score of the less feminine image ----------------------
panel_A <- ggplot() +
  geom_hline(yintercept = 0.5, colour = "grey50", linewidth = 0.6) +
  geom_point(data = dat, aes(x = suc_w, y = prop_less_fem_t),
             colour = col_pt, alpha = 0.55, size = 1.8) +
  geom_ribbon(data = pred_fem, aes(x = x_val, ymin = lwr, ymax = upr, group = 1),
              fill = col_band, alpha = 0.35) +
  geom_line(data = pred_fem, aes(x = x_val, y = fit, group = 1),
            colour = col_fit, linewidth = 0.9) +
  scale_x_continuous(limits = rng_fem,   expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1),   expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Femininity score of the less feminine image",
       y = "Proportion of looking time to the less feminine image") +
  theme_classic(base_size = 14)

# -- Panel B: Between-image femininity difference (delta) ----------------------
panel_B <- ggplot() +
  geom_hline(yintercept = 0.5, colour = "grey50", linewidth = 0.6) +
  geom_point(data = dat, aes(x = delta, y = prop_less_fem_t),
             colour = col_pt, alpha = 0.55, size = 1.8) +
  geom_ribbon(data = pred_delta, aes(x = x_val, ymin = lwr, ymax = upr, group = 1),
              fill = col_band, alpha = 0.35) +
  geom_line(data = pred_delta, aes(x = x_val, y = fit, group = 1),
            colour = col_fit, linewidth = 0.9) +
  scale_x_continuous(limits = rng_delta, expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1),   expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Between-image femininity difference (Delta)", y = NULL) +
  theme_classic(base_size = 14)

# -- Assemble and export -------------------------------------------------------
fig3 <- (panel_A | panel_B) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(size = 16, face = "bold")))

ggsave("outputs/Figure3_proportion_femininity_and_delta.png", fig3, width = 10, height = 5, dpi = 300)
ggsave("outputs/Figure3_proportion_femininity_and_delta.pdf", fig3, width = 10, height = 5, dpi = 300)
print(fig3)

# =============================================================================
# 5. Figure 4 — Animation effect on looking duration (ZI-NB EMMs)
# =============================================================================

emm_anim <- emmeans(mod_zinb, ~ animation, type = "response") |> as.data.frame()

# Harmonise CI column names across emmeans versions
if ("lower.CL" %in% names(emm_anim)) {
  emm_anim$lcl <- emm_anim$lower.CL
  emm_anim$ucl <- emm_anim$upper.CL
} else if ("asymp.LCL" %in% names(emm_anim)) {
  emm_anim$lcl <- emm_anim$asymp.LCL
  emm_anim$ucl <- emm_anim$asymp.UCL
}

emm_anim$condition <- fct_recode(emm_anim$animation,
                                 "Animated" = "animated",
                                 "Static"   = "statique")
emm_anim$condition <- fct_relevel(emm_anim$condition, "Static", "Animated")

# -- Individual means per condition --------------------------------------------
df_ind <- df_long %>%
  mutate(condition = fct_recode(animation,
                                "Animated" = "animated",
                                "Static"   = "statique")) %>%
  group_by(ID_ind, condition) %>%
  summarise(looking_time = mean(looking_time, na.rm = TRUE), .groups = "drop")

# -- Contrast: Animated vs. Static (ratio and p-value) -------------------------
contrast_res <- emmeans(mod_zinb, ~ animation, type = "response") |>
  contrast(method = "revpairwise") |>
  summary(infer = TRUE) |>
  as.data.frame()

p_value <- suppressWarnings(as.numeric(contrast_res$p.value[1]))

if ("ratio" %in% names(contrast_res)) {
  ratio_est <- suppressWarnings(as.numeric(contrast_res$ratio[1]))
} else if ("estimate" %in% names(contrast_res)) {
  est_num <- suppressWarnings(as.numeric(contrast_res$estimate[1]))
  if (is.na(est_num)) {
    emm_tmp <- as.data.frame(emmeans(mod_zinb, ~ animation, type = "response"))
    ratio_est <- as.numeric(emm_tmp$response[emm_tmp$animation == "animated"] /
                              emm_tmp$response[emm_tmp$animation == "statique"])
  } else {
    ratio_est <- exp(est_num)
  }
}

label_p     <- paste0("Animated > Static, p = ",
                      format.pval(p_value, digits = 2, eps = 1e-4))
label_ratio <- sprintf("Ratio Animated/Static = %.2f", ratio_est)

fig4 <- ggplot() +
  geom_jitter(data = df_ind, aes(x = condition, y = looking_time),
              width = 0.08, alpha = 0.45, size = 2.1, colour = "grey55") +
  geom_point(data = emm_anim, aes(x = condition, y = response),
             size = 4.2, colour = "black") +
  geom_errorbar(data = emm_anim, aes(x = condition, ymin = lcl, ymax = ucl),
                width = 0.10, linewidth = 1.0, colour = "black") +
  annotate("text", x = 1.5, y = max(df_ind$looking_time, na.rm = TRUE) * 0.95,
           label = paste(label_p, label_ratio, sep = "\n"), size = 4.2) +
  labs(x = NULL, y = "Looking time (s)",
       caption = "Grey dots = individual means; black dots = EMMs (\u00b195% CI) from the ZI-NB model") +
  theme_pub()

ggsave("outputs/Figure4_animation_ZINB_EMMs.png", fig4, width = 6.2, height = 5.0, dpi = 300)
ggsave("outputs/Figure4_animation_ZINB_EMMs.pdf", fig4, width = 6.2, height = 5.0, dpi = 300)
print(fig4)

# =============================================================================
# 6. Supplementary Figures
# =============================================================================

dat_plot <- dat %>%
  mutate(condition = fct_recode(animation,
                                "Animated" = "animated",
                                "Static"   = "statique"))

df_long_plot <- df_long %>%
  mutate(condition = fct_recode(animation,
                                "Animated" = "animated",
                                "Static"   = "statique"))

# -- Supp. Fig. 1: Distribution of transformed proportions ---------------------
supp_fig1 <- ggplot(dat_plot, aes(x = prop_less_fem_t)) +
  geom_histogram(bins = 40, fill = "grey70", colour = "white") +
  geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  labs(x = "Proportion to less feminine (transformed)", y = "Count") +
  theme_pub()
ggsave("outputs/Supp_Fig1_hist_proportion.png", supp_fig1, width = 5.5, height = 4.2, dpi = 300)
ggsave("outputs/Supp_Fig1_hist_proportion.pdf", supp_fig1, width = 5.5, height = 4.2, dpi = 300)

# -- Supp. Fig. 2: Distribution of raw looking times --------------------------
supp_fig2 <- ggplot(df_long_plot, aes(x = looking_time)) +
  geom_histogram(bins = 60, fill = "grey70", colour = "white") +
  labs(x = "Raw looking time (s) per image \u00d7 condition", y = "Count") +
  theme_pub()
ggsave("outputs/Supp_Fig2_hist_looking_time.png", supp_fig2, width = 5.5, height = 4.2, dpi = 300)
ggsave("outputs/Supp_Fig2_hist_looking_time.pdf", supp_fig2, width = 5.5, height = 4.2, dpi = 300)

# -- Supp. Fig. 3: Zero vs. non-zero proportion -------------------------------
df_zeros <- data.frame(
  category = factor(c("Zero", "Non-zero"), levels = c("Zero", "Non-zero")),
  n        = c(sum(df_long_plot$looking_time == 0),
               sum(df_long_plot$looking_time > 0))
)
supp_fig3 <- ggplot(df_zeros, aes(x = category, y = n)) +
  geom_col(fill = "grey70", colour = "black") +
  geom_text(aes(label = percent(n / sum(n), accuracy = 0.1)),
            vjust = -0.3, size = 4.2, fontface = "bold") +
  labs(x = NULL, y = "Count") +
  theme_pub()
ggsave("outputs/Supp_Fig3_zero_share.png", supp_fig3, width = 4.2, height = 3.8, dpi = 300)
ggsave("outputs/Supp_Fig3_zero_share.pdf", supp_fig3, width = 4.2, height = 3.8, dpi = 300)

# =============================================================================
# Session information
# =============================================================================
writeLines(capture.output(sessionInfo()), "outputs/session_info_02.txt")
