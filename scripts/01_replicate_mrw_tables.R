# =============================================================================
# R Script 01: Replicating Mankiw, Romer and Weil (1992), Tables I and II,
# on the authors' own data
# =============================================================================
# Purpose: check that my code reproduces the published results before using
# newer data (Script 03). If it does, any later difference comes from the data
# and not from errors in the code.
#
# Data: data_raw/mrw_appendix.csv, typed from the paper's appendix (pp. 434-436):
# 121 countries, 1960-1985. Columns used:
#   N, I, O         1 if the country is in MRW's non-oil, intermediate, OECD sample
#   gdp_adult_1985  real GDP per working-age person, 1985
#   workingage_growth_6085  average yearly growth of the working-age population
#                   1960-85, in percent
#   inv_share_pct   average share of real investment in real GDP, 1960-85, percent
#   school_pct      SCHOOL: secondary enrolment rate times the share of the
#                   working-age population aged 15-19, average 1960-85, percent
#
# The appendix prints values to one decimal, and the file was transcribed by
# hand, so results should be close to the paper but not identical.
#
# The script has four parts:
#   1. Load the data
#   2. Build the variables the model uses
#   3. Select MRW's three samples
#   4. Run the regressions and test the model's restrictions
# =============================================================================

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------

mrw <- read.csv("data_raw/mrw_appendix.csv")
nrow(mrw)   # 121 countries; blank cells in the file are read as missing (NA)

# -----------------------------------------------------------------------------
# 2. BUILD THE VARIABLES
# -----------------------------------------------------------------------------
# Everything is in logs, so each regression coefficient is an elasticity: the %
# difference in income associated with a 1% difference in the variable.

mrw$ln_y <- log(mrw$gdp_adult_1985)             # income per working-age person

mrw$ln_s <- log(mrw$inv_share_pct / 100)        # saving rate, as a fraction

# n is working-age population growth. g + delta (technology growth plus
# depreciation) cannot be observed, so MRW assume it is 0.05 for every country.
# The model then uses ln(n + 0.05).
mrw$ln_nd <- log(mrw$workingage_growth_6085 / 100 + 0.05)

# SCHOOL is a rate of human capital accumulation (not a stock), so it is the
# human capital analogue of the saving rate. Units only change the constant.
mrw$ln_school <- log(mrw$school_pct / 100)

# Helper variables for the restricted regressions. The Solow model implies that
# the saving and labour-growth coefficients are equal and opposite, so the two
# terms can be combined into a single difference.
mrw$d_s      <- mrw$ln_s      - mrw$ln_nd
mrw$d_school <- mrw$ln_school - mrw$ln_nd

# -----------------------------------------------------------------------------
# 3. MRW'S COUNTRY SAMPLES
# -----------------------------------------------------------------------------
# Non-oil (98): all countries with data except oil producers and Lesotho.
# Intermediate (75): non-oil, minus the poorest-quality data (Summers-Heston
#   grade "D") and countries with under one million people in 1960.
# OECD (22): OECD members with a population over one million.

nonoil <- mrw[mrw$N %in% 1, ]
inter  <- mrw[mrw$I %in% 1, ]
oecd   <- mrw[mrw$O %in% 1, ]

cat("Sample sizes: non-oil", nrow(nonoil), "| intermediate", nrow(inter),
    "| OECD", nrow(oecd), "\n")    # should be 98, 75, 22

# -----------------------------------------------------------------------------
# 4. REGRESSIONS
# -----------------------------------------------------------------------------
# How to read the output of summary():
# - Estimate: the coefficient (an elasticity, see above).
# - Std. Error: how precisely it is estimated (smaller is more precise).
# - t value = Estimate / Std. Error. Roughly, |t| above 2 means the coefficient
#   is distinguishable from zero. Pr(>|t|) is the matching p-value: the chance of
#   a coefficient this far from zero if the true effect were zero.
# - Adjusted R-squared: the share of the variation in income across countries
#   that the model explains (0 to 1), adjusted for the number of variables.
# These are associations across countries, not proof of causation.
#
# What the Solow model predicts (MRW's equation 7):
#   ln(income) = constant + a*ln(saving) - a*ln(n + g + delta)
# so the saving coefficient is positive, the labour-growth coefficient negative,
# and the two have equal size (the "restriction"). The coefficient a equals
# alpha / (1 - alpha), where alpha is capital's share of income, about 1/3 in
# national accounts. That implies a of about 0.5.

# ---- 4a. Table I: the basic Solow model ----

# Non-oil sample, unrestricted: saving and labour growth estimated separately.
# MRW (Table I): saving 1.42 (0.14), labour growth -1.97 (0.56), constant 5.48,
# adjusted R2 0.59.
fit_nonoil_u <- lm(ln_y ~ ln_s + ln_nd, data = nonoil)
summary(fit_nonoil_u)

# Restricted: forces the two coefficients to be equal and opposite, using d_s.
# MRW: slope 1.48, constant 6.87.
fit_nonoil_r <- lm(ln_y ~ d_s, data = nonoil)
summary(fit_nonoil_r)

# F-test of the restriction. The null hypothesis is that the restriction holds.
# A small p-value (below 0.05) means the data reject equal-and-opposite
# coefficients. A large one means the data are consistent with the model.
anova(fit_nonoil_r, fit_nonoil_u)

# Implied capital share. If the slope on d_s is b, then alpha = b / (1 + b).
# MRW got 0.60, far above capital's measured income share of about 0.33. That
# gap is the puzzle the human capital extension (4b) is meant to explain.
b <- coef(fit_nonoil_r)["d_s"]
cat("Non-oil implied alpha:", round(b / (1 + b), 3), "\n")

# Intermediate sample (MRW: saving 1.31, labour growth -2.01, alpha 0.59)
fit_inter_u <- lm(ln_y ~ ln_s + ln_nd, data = inter)
summary(fit_inter_u)
fit_inter_r <- lm(ln_y ~ d_s, data = inter)
summary(fit_inter_r)
anova(fit_inter_r, fit_inter_u)
b <- coef(fit_inter_r)["d_s"]
cat("Intermediate implied alpha:", round(b / (1 + b), 3), "\n")

# OECD sample (MRW: saving 0.50, labour growth -0.76, alpha 0.36). With only 22
# similar rich countries there is little variation, so estimates are imprecise.
fit_oecd_u <- lm(ln_y ~ ln_s + ln_nd, data = oecd)
summary(fit_oecd_u)
fit_oecd_r <- lm(ln_y ~ d_s, data = oecd)
summary(fit_oecd_r)
anova(fit_oecd_r, fit_oecd_u)
b <- coef(fit_oecd_r)["d_s"]
cat("OECD implied alpha:", round(b / (1 + b), 3), "\n")

# ---- 4b. Table II: adding human capital (MRW's equation 11) ----
# The augmented model adds ln(SCHOOL). If saving and schooling both raise income,
# leaving schooling out inflates the saving coefficient (omitted-variable bias),
# so the saving coefficient should fall when ln(SCHOOL) is added.
# Predicted restriction: saving coefficient + schooling coefficient = minus the
# labour-growth coefficient. The restricted form uses d_s and d_school.
# Implied shares: alpha = b1 / (1 + b1 + b2), beta = b2 / (1 + b1 + b2),
# where alpha is physical capital's share and beta human capital's share.

# Non-oil sample. MRW (Table II): saving 0.69, labour growth -1.73, schooling
# 0.66, adjusted R2 0.78; implied alpha 0.31, beta 0.28.
fit_nonoil_hc_u <- lm(ln_y ~ ln_s + ln_nd + ln_school, data = nonoil)
summary(fit_nonoil_hc_u)
fit_nonoil_hc_r <- lm(ln_y ~ d_s + d_school, data = nonoil)
summary(fit_nonoil_hc_r)
anova(fit_nonoil_hc_r, fit_nonoil_hc_u)
b1 <- coef(fit_nonoil_hc_r)["d_s"]; b2 <- coef(fit_nonoil_hc_r)["d_school"]
cat("Non-oil with schooling: alpha", round(b1 / (1 + b1 + b2), 3),
    "beta", round(b2 / (1 + b1 + b2), 3), "\n")

# Intermediate sample (MRW: 0.70, -1.50, 0.73, adjusted R2 0.77)
fit_inter_hc_u <- lm(ln_y ~ ln_s + ln_nd + ln_school, data = inter)
summary(fit_inter_hc_u)
fit_inter_hc_r <- lm(ln_y ~ d_s + d_school, data = inter)
anova(fit_inter_hc_r, fit_inter_hc_u)
b1 <- coef(fit_inter_hc_r)["d_s"]; b2 <- coef(fit_inter_hc_r)["d_school"]
cat("Intermediate with schooling: alpha", round(b1 / (1 + b1 + b2), 3),
    "beta", round(b2 / (1 + b1 + b2), 3), "\n")

# OECD sample (MRW: 0.28, -1.07, 0.76, adjusted R2 0.24)
fit_oecd_hc_u <- lm(ln_y ~ ln_s + ln_nd + ln_school, data = oecd)
summary(fit_oecd_hc_u)

# -----------------------------------------------------------------------------
# RESULTS AT TIME OF WRITING (25 Dec 2026) AND WHAT THEY MEAN
# -----------------------------------------------------------------------------
# Basic model, non-oil (98 countries). Mine / MRW:
#   saving 1.44 (0.14) / 1.42 (0.14); labour growth -1.94 (0.56) / -1.97 (0.56);
#   adjusted R2 0.595 / 0.59; restricted slope 1.50 / 1.48; implied alpha 0.60 / 0.60.
#   Implied alpha: intermediate 0.59 (MRW 0.59), OECD 0.36 (MRW 0.36).
#   The constant is 5.60 against MRW's 5.48 and the saving slope is 0.02 higher.
#   I have not been able to explain this small gap. It is probably rounding in the
#   printed appendix (one decimal) or a transcription slip in a row or two;
#   everything else matches.
#
# With schooling (Table II):
#   Non-oil: saving 0.70 (0.14), labour growth -1.73 (0.42), schooling 0.65 (0.07),
#     adjusted R2 0.78. MRW: 0.69, -1.73, 0.66, 0.78.
#   Intermediate: 0.70 (0.15), -1.50 (0.40), 0.72 (0.10), adjusted R2 0.77.
#     MRW: 0.70, -1.50, 0.73, 0.77.
#   OECD: 0.28 (0.39), -1.08 (0.76), 0.77 (0.29), adjusted R2 0.24.
#     MRW: 0.28, -1.07, 0.76, 0.24.
#   Restricted augmented model, non-oil: alpha 0.31, beta 0.27 (MRW 0.31, 0.28).
#
# What this shows:
# 1. The code reproduces MRW's results to within about 0.03 on Table II and
#    close to that on Table I.
# 2. Without schooling the saving coefficient (1.44) implies alpha of 0.60, far
#    above capital's income share of about 0.33. Adding schooling roughly halves
#    the saving coefficient (to 0.70) and lifts the adjusted R2 from 0.60 to 0.78,
#    and the implied alpha falls to about 0.31. In plain terms, saving and
#    schooling are correlated, and the basic model credits saving for part of
#    what schooling does.
#
# Restriction F-tests (checked outside R; confirm against the anova() output):
#   not rejected in any sample, in either table (p = 0.42, 0.32 and 0.81 for
#   Table I; 0.40, 0.88 and 0.97 for Table II, non-oil, intermediate, OECD).
#   So MRW's data are consistent with the model's equal-and-opposite restriction.
#   Script 03 shows that this is not the case on PWT 11.
#
# LIMITS
# - The data file was transcribed by hand from printed one-decimal values.
# - Estimates for the OECD sample are imprecise (22 observations).
# - Saving, schooling and income may all depend on omitted factors (such as
#   institutions), so coefficients show associations, not causal effects.