## ==========================================================================
## Script 01 — Femininity preference models (pooled data)
##
## Associated article: Dibot et al. — Mandrills facial femininity preference
##
## Data   : data/looking_time_pooled.csv (138 trials, 22 male mandrills)
## Models : Beta-GLMM (proportion of looking time toward the less feminine
##          image), weighted by relative accumulated looking time.
## Output : Figure 2 — Marginal effect of femininity score (A) and
##          inter-image femininity difference (B)
## ==========================================================================

rm(list = ls())

# ---- Packages ---------------------------------------------------------------
library(glmmTMB)
library(ggplot2)
library(ggeffects)
library(patchwork)
theme_set(theme_classic(base_size = 20))

# =============================================================================
# 1. Data import & preparation
# =============================================================================

raw_data <- read.csv("data/looking_time_pooled.csv", header = TRUE, sep = ";")
dim(raw_data)  # 138

# -- Set variable types -------------------------------------------------------
raw_data$ID_trial    <- as.factor(raw_data$ID_trial)
raw_data$vid         <- as.factor(raw_data$vid)
raw_data$trio        <- as.factor(raw_data$trio)
raw_data$ecr_plus_fem <- as.factor(raw_data$ecr_plus_fem)
raw_data$ord_trio    <- as.numeric(raw_data$ord_trio)
raw_data$ID_ind      <- as.factor(raw_data$ID_ind)
raw_data$cage        <- as.factor(raw_data$cage)
raw_data$jour_test   <- as.factor(raw_data$jour_test)
raw_data$statut_age  <- as.factor(raw_data$statut_age)
raw_data$img         <- as.factor(raw_data$img)
raw_data$age_annee   <- as.numeric(raw_data$age_annee)
raw_data$nb_test_ind <- as.numeric(raw_data$nb_test_ind)

# -- Exclude trials where the subject did not look at either screen -----------
dat <- droplevels(subset(raw_data, suc_ecr != 0 & ech_ecr != 0))
dim(dat)  # 110

# -- Keep only variables used in models and remove incomplete cases -----------
dat <- na.omit(dat[, c("suc_ecr", "ech_ecr", "suc_w", "delta",
                        "nb_test_ind", "age_annee", "rang_ind",
                        "ecr_plus_fem", "ID_ind", "img",
                        "jour_test", "cage")])

# -- Response variable: proportion of looking time to the less feminine image -
dat$prop_less_fem <- dat$suc_ecr / (dat$suc_ecr + dat$ech_ecr)

# -- Sample description -------------------------------------------------------
cat("N individuals :", length(unique(dat$ID_ind)),    "\n")
cat("N images      :", length(unique(dat$img)),       "\n")
cat("N test days   :", length(unique(dat$jour_test)), "\n")
cat("N cages       :", length(unique(dat$cage)),      "\n")
cat("N trials      :", nrow(dat),                     "\n")

# -- Relative weights (proportion of total accumulated looking time) ----------
dat$rel_weight <- (dat$suc_ecr + dat$ech_ecr) / sum(dat$suc_ecr + dat$ech_ecr)

# =============================================================================
# 2. Beta-GLMM — Proportion models
# =============================================================================

# Model 1: Null (intercept-only, random effects only)
mod_null <- glmmTMB(
  prop_less_fem ~ 1 +
    (1 | ID_ind) +
    (1 | img) +
    (1 | jour_test),
  data      = dat,
  ziformula = ~ 0,
  family    = beta_family(link = "logit")
)
summary(mod_null)

# Model 2: Full fixed effects, unweighted
mod_full <- glmmTMB(
  prop_less_fem ~
    scale(suc_w) +
    scale(delta) +
    scale(nb_test_ind) +
    scale(age_annee) +
    scale(rang_ind) +
    ecr_plus_fem +
    cage +
    (1 | ID_ind) +
    (1 | img) +
    (1 | jour_test),
  data      = dat,
  ziformula = ~ 0,
  family    = beta_family(link = "logit")
)
summary(mod_full)

# Model 3: Full fixed effects + relative weights  *** ARTICLE MODEL ***
mod_weighted <- glmmTMB(
  prop_less_fem ~
    scale(suc_w) +
    scale(delta) +
    scale(nb_test_ind) +
    scale(age_annee) +
    scale(rang_ind) +
    ecr_plus_fem +
    cage +
    (1 | ID_ind) +
    (1 | img) +
    (1 | jour_test),
  data      = dat,
  weights   = rel_weight,
  ziformula = ~ 0,
  family    = beta_family(link = "logit")
)
summary(mod_weighted)

# Model 4: Same as Model 3, rank treated as factor (robustness check)
dat$rank_factor <- as.factor(as.character(dat$rang_ind))
mod_weighted_rank_factor <- glmmTMB(
  prop_less_fem ~
    scale(suc_w) +
    scale(delta) +
    scale(nb_test_ind) +
    scale(age_annee) +
    rank_factor +
    ecr_plus_fem +
    cage +
    (1 | ID_ind) +
    (1 | img) +
    (1 | jour_test),
  data      = dat,
  weights   = rel_weight,
  ziformula = ~ 0,
  family    = beta_family(link = "logit")
)
summary(mod_weighted_rank_factor)

# =============================================================================
# 3. Figure 2 — Marginal predictions from the weighted model (mod_weighted)
# =============================================================================

rng_fem   <- range(dat$suc_w, na.rm = TRUE)
rng_delta <- range(dat$delta, na.rm = TRUE)

# -- Predicted marginal effects ------------------------------------------------
pred_fem <- ggpredict(
  mod_weighted,
  terms = sprintf("suc_w [%.3f:%.3f by=0.05]", rng_fem[1], rng_fem[2]),
  type  = "fixed",
  bias_correction = TRUE
) |> as.data.frame()

pred_delta <- ggpredict(
  mod_weighted,
  terms = sprintf("delta [%.3f:%.3f by=0.05]", rng_delta[1], rng_delta[2]),
  type  = "fixed",
  bias_correction = TRUE
) |> as.data.frame()

names(pred_fem)[names(pred_fem)    %in% c("x", "predicted", "conf.low", "conf.high")] <- c("x_val", "fit", "lwr", "upr")
names(pred_delta)[names(pred_delta) %in% c("x", "predicted", "conf.low", "conf.high")] <- c("x_val", "fit", "lwr", "upr")

# -- Panel A: Femininity score of the less feminine image ----------------------
panel_A <- ggplot() +
  geom_hline(yintercept = 0.5, colour = "grey50", linewidth = 0.6) +
  geom_point(data = dat, aes(x = suc_w, y = prop_less_fem),
             colour = "grey40", alpha = 0.55, size = 1.8) +
  geom_ribbon(data = pred_fem, aes(x = x_val, ymin = lwr, ymax = upr),
              fill = "grey75", alpha = 0.35) +
  geom_line(data = pred_fem, aes(x = x_val, y = fit),
            colour = "black", linewidth = 0.9) +
  scale_x_continuous(limits = rng_fem,   expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1),   expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Femininity score of the less feminine image",
       y = "Proportion of looking time to the less feminine image") +
  theme_classic(base_size = 20)

# -- Panel B: Between-image femininity difference (delta) ----------------------
panel_B <- ggplot() +
  geom_hline(yintercept = 0.5, colour = "grey50", linewidth = 0.6) +
  geom_point(data = dat, aes(x = delta, y = prop_less_fem),
             colour = "grey40", alpha = 0.55, size = 1.8) +
  geom_ribbon(data = pred_delta, aes(x = x_val, ymin = lwr, ymax = upr),
              fill = "grey75", alpha = 0.35) +
  geom_line(data = pred_delta, aes(x = x_val, y = fit),
            colour = "black", linewidth = 0.9) +
  scale_x_continuous(limits = rng_delta, expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(limits = c(0, 1),   expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Between-image femininity difference (Delta)", y = NULL) +
  theme_classic(base_size = 20)

# -- Assemble and export ------------------------------------------------------
fig2 <- (panel_A | panel_B) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(size = 18, face = "bold"))
  )

ggsave("outputs/Figure2_proportion_femininity.png", fig2, width = 10, height = 5, dpi = 300)
ggsave("outputs/Figure2_proportion_femininity.pdf", fig2, width = 10, height = 5, dpi = 300)
print(fig2)

# =============================================================================
# Session information
# =============================================================================
writeLines(capture.output(sessionInfo()), "outputs/session_info_01.txt")
