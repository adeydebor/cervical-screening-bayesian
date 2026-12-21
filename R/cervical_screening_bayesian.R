# =============================================================================
# Racial and ethnic differences in up-to-date cervical cancer screening
# Bayesian logistic regression with posterior g-computation | 2024 BRFSS
#
# Source: CDC Behavioral Risk Factor Surveillance System, 2024 public file
#         (LLCP2024.XPT) and the 2024 calculated-variables guide.
#         https://www.cdc.gov/brfss/annual_data/annual_2024.html
#
# Population: women aged 21-65 with an intact cervix (HADHYST2 = 2), 50 states
#         and DC, with a known screening status and race/ethnicity.
# Outcome: up to date with screening = Pap test in the last 3 years or HPV
#         test in the last 5 years (_CRVSCRN = 1).
# Models (brms, Bernoulli/logit):
#   MM1 unadjusted: race/ethnicity only
#   MM2 adjusted:   race/ethnicity + age group + census region + urban/rural
#   Sensitivity:    MM2 with broader priors
#   Sub-analyses:   MM2 stratified by health insurance (insured / uninsured)
# Estimands: posterior odds ratios; marginal standardized probabilities
#         (posterior g-computation, standardized to the weighted study
#         population) and risk differences vs non-Hispanic White women.
# Survey design: design-based weighted prevalence (survey package) is reported
#         as the descriptive benchmark. In the Bayesian models the final weight
#         enters as a normalized likelihood weight (pseudo-likelihood); this
#         gives weighted point estimates but does not carry strata/PSU
#         information, so credible intervals are somewhat too narrow.
# =============================================================================

suppressPackageStartupMessages({
  library(haven); library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(survey); library(brms); library(posterior); library(loo); library(patchwork)
})

# ---- Settings ---------------------------------------------------------------
XPT_FILE <- Sys.getenv("BRFSS_FILE", "data/LLCP2024.XPT")
ITER <- 2000; WARMUP <- 1000; CHAINS <- 4; SEED <- 1234
N_DRAWS_GCOMP <- 1000      # posterior draws used for standardization
options(mc.cores = CHAINS, survey.lonely.psu = "adjust")
dir.create("output", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)

# ---- Data -------------------------------------------------------------------
region_of <- function(fips) {
  ne <- c(9, 23, 25, 33, 44, 50, 34, 36, 42)
  mw <- c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46)
  so <- c(10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48)
  we <- c(4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53)
  case_when(fips %in% ne ~ "Northeast", fips %in% mw ~ "Midwest",
            fips %in% so ~ "South", fips %in% we ~ "West")
}

raw <- read_xpt(XPT_FILE, col_select = c("_STATE", "SEXVAR", "_AGE80", "HADHYST2", "_CRVSCRN",
                                          "_RACE", "_HLTHPL2", "_URBSTAT", "_LLCPWT", "_STSTR", "_PSU"))
names(raw) <- tolower(sub("^_", "", names(raw)))

flow <- tibble(step = "All 2024 BRFSS respondents", n = nrow(raw))
step <- function(d, label) { n <- nrow(d); flow <<- add_row(flow, step = label, n = n); d }

d <- raw %>%
  filter(sexvar == 2, age80 >= 21, age80 <= 65) %>% step("Women aged 21-65") %>%
  filter(hadhyst2 == 2)                          %>% step("Intact cervix (no hysterectomy)") %>%
  mutate(region = region_of(state)) %>%
  filter(!is.na(region))                         %>% step("50 states and DC") %>%
  filter(crvscrn %in% 1:3, race %in% 1:8)        %>% step("Known screening status and race/ethnicity") %>%
  mutate(
    uptodate = as.integer(crvscrn == 1),
    race = factor(case_when(race == 1 ~ "NH White", race == 2 ~ "NH Black", race == 3 ~ "NH AIAN",
                            race == 4 ~ "NH Asian", race == 8 ~ "Hispanic",
                            TRUE ~ "NH Other/Multiracial"),
                  levels = c("NH White", "NH Black", "Hispanic", "NH Asian", "NH AIAN", "NH Other/Multiracial")),
    agecat = cut(age80, c(20, 29, 39, 49, 65), labels = c("21-29", "30-39", "40-49", "50-65")),
    region = factor(region, levels = c("Northeast", "Midwest", "South", "West")),
    rural  = factor(case_when(urbstat == 2 ~ "Rural", TRUE ~ "Urban/unknown")),
    insured = factor(case_when(hlthpl2 == 1 ~ "Insured", hlthpl2 == 2 ~ "Uninsured")),
    w = llcpwt / mean(llcpwt)                      # normalized weight for brms
  )
write_csv(flow, "output/00_flow_table.csv")
print(flow)

# ---- Design-based descriptives (Table 1) ------------------------------------
if (!file.exists("output/01b_weighted_prevalence_by_race_insurance.csv")) {   # slow step; skip on reruns
des <- svydesign(ids = ~psu, strata = ~ststr, weights = ~llcpwt, data = d, nest = TRUE)
t1 <- svyby(~uptodate, ~race, des, svyciprop, vartype = "ci", method = "logit") %>%
  as_tibble() %>%
  left_join(count(d, race, name = "unweighted_n"), by = "race") %>%
  rename(weighted_prev = uptodate, lo = ci_l, hi = ci_u)
write_csv(t1, "output/01_weighted_prevalence_by_race.csv")

t1_ins <- svyby(~uptodate, ~race + insured, subset(des, !is.na(insured)), svyciprop,
                vartype = "ci", method = "logit") %>% as_tibble()
write_csv(t1_ins, "output/01b_weighted_prevalence_by_race_insurance.csv")
}

# ---- Priors -----------------------------------------------------------------
weak_priors <- c(set_prior("normal(0, 1.5)", class = "Intercept"),
                 set_prior("normal(0, 0.7)", class = "b"))
sens_priors <- c(set_prior("normal(0, 2.5)", class = "Intercept"),
                 set_prior("normal(0, 1.0)", class = "b"))

fit_model <- function(formula, data, priors, tag) {
  t0 <- Sys.time()
  m <- brm(formula, data = data, family = bernoulli(link = "logit"), prior = priors,
           iter = ITER, warmup = WARMUP, chains = CHAINS, seed = SEED, refresh = 0,
           backend = "rstan", silent = 2)
  cat(sprintf("%s fitted in %.1f min\n", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  m
}

f_mm1 <- bf(uptodate | weights(w) ~ race)
f_mm2 <- bf(uptodate | weights(w) ~ race + agecat + region + rural)

FITS_FILE <- "output/model_fits.rds"     # large; keep out of version control
d_ins <- filter(d, !is.na(insured))
if (file.exists(FITS_FILE)) {
  fits <- readRDS(FITS_FILE)
} else {
  fits <- list(
    MM1      = fit_model(f_mm1, d, weak_priors, "MM1"),
    MM2      = fit_model(f_mm2, d, weak_priors, "MM2"),
    MM2_sens = fit_model(f_mm2, d, sens_priors, "MM2 broader priors")
  )
  for (g in levels(d_ins$insured)) {
    fits[[paste0("MM2_", g)]] <- fit_model(f_mm2, filter(d_ins, insured == g), weak_priors, paste("MM2", g))
  }
  saveRDS(fits, FITS_FILE)
}

# ---- Convergence ------------------------------------------------------------
conv <- lapply(names(fits), function(nm) {
  s <- summarise_draws(as_draws_df(fits[[nm]]), "rhat", "ess_bulk", "ess_tail")
  s <- s[grepl("^b_", s$variable), ]
  tibble(model = nm, max_rhat = max(s$rhat), min_ess_bulk = min(s$ess_bulk), min_ess_tail = min(s$ess_tail),
         divergences = sum(nuts_params(fits[[nm]])$Value[nuts_params(fits[[nm]])$Parameter == "divergent__"]))
}) %>% bind_rows()
write_csv(conv, "output/02_convergence.csv")
print(conv)

# ---- Odds ratios ------------------------------------------------------------
or_table <- lapply(names(fits), function(nm) {
  dr <- as_draws_df(fits[[nm]]) %>% as_tibble() %>% select(starts_with("b_race"))
  tibble(model = nm, term = sub("^b_race", "", names(dr)),
         or = sapply(dr, function(x) mean(exp(x))),
         lo = sapply(dr, function(x) quantile(exp(x), .025)),
         hi = sapply(dr, function(x) quantile(exp(x), .975)),
         p_below_1 = sapply(dr, function(x) mean(x < 0)))
}) %>% bind_rows()
write_csv(or_table, "output/03_odds_ratios.csv")

# ---- Posterior g-computation: standardized probabilities and RDs -----------
gcomp <- function(fit, data, ndraws = N_DRAWS_GCOMP, ref = "NH White") {
  set.seed(SEED)
  ids <- sample(seq_len(ndraws(fit)), ndraws)
  wt <- data$w / sum(data$w)
  probs <- sapply(levels(data$race), function(r) {
    nd <- mutate(data, race = factor(r, levels = levels(data$race)))
    as.numeric(posterior_epred(fit, newdata = nd, draw_ids = ids) %*% wt)
  })
  rdm <- probs - probs[, ref]
  summ <- function(x) c(mean = mean(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)))
  tibble(race = colnames(probs),
         prob = apply(probs, 2, summ)[1, ], prob_lo = apply(probs, 2, summ)[2, ], prob_hi = apply(probs, 2, summ)[3, ],
         rd = apply(rdm, 2, summ)[1, ], rd_lo = apply(rdm, 2, summ)[2, ], rd_hi = apply(rdm, 2, summ)[3, ],
         p_rd_below_0 = colMeans(rdm < 0))
}

STD_FILE <- "output/04_standardized_probabilities_and_RDs.csv"
if (file.exists(STD_FILE)) std <- read_csv(STD_FILE, show_col_types = FALSE) else {
std <- bind_rows(
  gcomp(fits$MM1, d)      %>% mutate(model = "MM1"),
  gcomp(fits$MM2, d)      %>% mutate(model = "MM2"),
  gcomp(fits$MM2_sens, d) %>% mutate(model = "MM2_sens"),
  gcomp(fits$MM2_Insured, filter(d_ins, insured == "Insured"))     %>% mutate(model = "MM2_Insured"),
  gcomp(fits$MM2_Uninsured, filter(d_ins, insured == "Uninsured")) %>% mutate(model = "MM2_Uninsured")
)
write_csv(std, STD_FILE)
}

# ---- LOO: unadjusted vs adjusted --------------------------------------------
# The full log-likelihood matrix is draws x observations (about 3 GB per model here),
# so it is computed observation by observation (pointwise = TRUE) to fit in memory.
loo_mm1 <- loo(fits$MM1, pointwise = TRUE, cores = 1); gc()
loo_mm2 <- loo(fits$MM2, pointwise = TRUE, cores = 1); gc()
loo_cmp <- loo_compare(loo_mm1, loo_mm2)
write_csv(as_tibble(loo_cmp, rownames = "model"), "output/05_loo_comparison.csv")
print(loo_cmp)

# ---- Figures ----------------------------------------------------------------
theme_set(theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
                                                plot.title.position = "plot"))
pa <- std %>% filter(model == "MM2") %>%
  ggplot(aes(prob * 100, reorder(race, prob))) +
  geom_pointrange(aes(xmin = prob_lo * 100, xmax = prob_hi * 100), colour = "#2a78d6") +
  labs(title = "A. Standardized probability of up-to-date screening",
       subtitle = "Adjusted model (MM2), 95% credible intervals", x = "%", y = NULL)
pb <- std %>% filter(model %in% c("MM2_Insured", "MM2_Uninsured"), race != "NH White") %>%
  mutate(model = sub("MM2_", "", model)) %>%
  ggplot(aes(rd * 100, race, colour = model)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_pointrange(aes(xmin = rd_lo * 100, xmax = rd_hi * 100), position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c(Insured = "#2a78d6", Uninsured = "#eb6834")) +
  labs(title = "B. Risk difference vs NH White women, by insurance",
       x = "Percentage points", y = NULL, colour = NULL) + theme(legend.position = "top")
ggsave("figures/fig1_screening_disparities.png", pa + pb, width = 11, height = 4.8, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), "output/session_info.txt")
cat("Done.\n")
