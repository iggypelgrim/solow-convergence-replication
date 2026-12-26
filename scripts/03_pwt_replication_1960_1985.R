# =============================================================================
# R Script 03: Replicating Mankiw, Romer and Weil (1992) on Penn World Table 11
# =============================================================================
# Question: does the Solow model explain differences in income per working-age
# person across countries, using newer data than MRW had?
#
# The script has four parts:
#   1. Load the data (PWT 11 and World Bank working-age population)
#   2. Build one row per country with the variables MRW used
#   3. Select MRW's three country samples (non-oil, intermediate, OECD)
#   4. Run the regressions and test the model's restrictions
#
# Period: 1960-1985, as in MRW, so that differences from their results come from
# the data (PWT 11 versus Summers-Heston) and not from the period or countries.
#
# Needs in data_raw/: pwt110.xlsx, mrw_countries_iso3.csv
# Downloads once into data_raw/: wdi_workingage_1960_1985.csv
# Writes to data_clean/: pwt_mrw_1960_1985.csv
# =============================================================================

library(readxl)

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------

# Penn World Table 11.0: one row per country and year (185 countries, 1950-2023)
pwt <- read_excel("data_raw/pwt110.xlsx", sheet = "Data")

# Working-age population (ages 15-64) from the World Bank, as MRW used.
# PWT has no working-age series, only total population and employment.
# The file is downloaded once and saved, so the script runs offline afterwards.
wa_file <- "data_raw/wdi_workingage_1960_1985.csv"
if (!file.exists(wa_file)) {
  library(WDI)
  wb_new <- WDI(country = "all", indicator = "SP.POP.1564.TO", start = 1960, end = 1985)
  write.csv(wb_new, wa_file, row.names = FALSE)
}
wb <- read.csv(wa_file)
stopifnot("iso3c" %in% names(wb))   # stops with an error if the download has an unexpected format

# MRW's 121 appendix countries, with ISO3 codes and flags for their three samples:
# N = non-oil, I = intermediate, O = OECD (1 = in the sample)
iso <- read.csv("data_raw/mrw_countries_iso3.csv")

# -----------------------------------------------------------------------------
# 2. BUILD THE COUNTRY DATASET (one row per country)
# -----------------------------------------------------------------------------

start_year <- 1960
end_year   <- 1985
n_years    <- end_year - start_year

# Real output-side GDP in the final year (rgdpo: millions of 2021 US dollars,
# chained PPPs, comparable across countries)
end_rows <- pwt[pwt$year == end_year, c("countrycode", "country", "rgdpo")]
names(end_rows)[3] <- "rgdpo_end"

# Working-age population in the first and last year
wa0 <- wb[wb$year == start_year, c("iso3c", "SP.POP.1564.TO")]
names(wa0) <- c("countrycode", "wa_start")
wa1 <- wb[wb$year == end_year, c("iso3c", "SP.POP.1564.TO")]
names(wa1) <- c("countrycode", "wa_end")

# Period averages for 1960-85. aggregate() ignores missing years, so a country
# with data for only part of the period is averaged over the years it has.
pwt_window <- pwt[pwt$year >= start_year & pwt$year <= end_year, ]

# Saving rate: csh_i, the share of gross capital formation in GDP at current PPPs.
# MRW used the share of REAL (constant-price) investment. PWT 11 has no such
# series, so this is the closest available measure. It is likely noisier,
# which tends to pull the estimated saving coefficient towards zero.
s_avg  <- aggregate(csh_i ~ countrycode, data = pwt_window, FUN = mean)

# Human capital: hc, PWT's index built from years of schooling and returns to
# education (a LEVEL index, equal to 1 with no schooling). MRW used SCHOOL, an
# enrolment RATE, so the two are not the same variable.
hc_avg <- aggregate(hc ~ countrycode, data = pwt_window, FUN = mean)

d <- merge(end_rows, s_avg,  by = "countrycode")
d <- merge(d, hc_avg, by = "countrycode", all.x = TRUE)   # keep countries without hc
d <- merge(d, wa0, by = "countrycode")
d <- merge(d, wa1, by = "countrycode")

# Variables in logs, as in the model. Each regression coefficient below is then
# an elasticity: the % difference in income associated with a 1% difference in
# the variable.
d$ln_y  <- log(d$rgdpo_end / (d$wa_end / 1e6))   # income per working-age person, last year
d$ln_s  <- log(d$csh_i)                          # saving rate

# n = average yearly growth of working-age population (log difference / years).
# g + delta (technology growth plus depreciation) cannot be observed, so MRW
# assume it is 0.05 for every country. The model then uses ln(n + 0.05).
d$n     <- (log(d$wa_end) - log(d$wa_start)) / n_years
d$ln_nd <- log(d$n + 0.05)
d$ln_hc <- log(d$hc)

# Helper variables for the restricted regressions. The Solow model implies that
# the saving and labour-growth coefficients are equal and opposite, so the two
# terms can be combined into one difference.
d$d_s  <- d$ln_s  - d$ln_nd
d$d_hc <- d$ln_hc - d$ln_nd

# -----------------------------------------------------------------------------
# 3. MRW'S COUNTRY SAMPLES
# -----------------------------------------------------------------------------
# Non-oil (98 in MRW): every country with data except oil producers and Lesotho.
# Intermediate (75): non-oil, minus countries with the poorest data quality
#   (Summers-Heston grade "D") and with a 1960 population under one million.
#   PWT has no equivalent quality grade; the country list is simply MRW's.
# OECD (22): OECD members with a population over one million.
# Using MRW's own country lists means any difference in results comes from the
# data, not from a different choice of countries.

d$in_nonoil <- d$countrycode %in% iso$iso3[iso$N == 1]
d$in_inter  <- d$countrycode %in% iso$iso3[iso$I == 1]
d$in_oecd   <- d$countrycode %in% iso$iso3[iso$O == 1]

# Keep only countries with all three core variables
ok <- !is.na(d$ln_y) & !is.na(d$ln_s) & !is.na(d$ln_nd)

nonoil <- d[ok & d$in_nonoil, ]
inter  <- d[ok & d$in_inter, ]
oecd   <- d[ok & d$in_oecd, ]

# Sample sizes (MRW: 98, 75, 22). Papua New Guinea is missing from PWT 11 or
# the World Bank data, which is why the non-oil sample is one short.
cat("Sample sizes: non-oil", nrow(nonoil), "| intermediate", nrow(inter),
    "| OECD", nrow(oecd), "\n")
setdiff(iso$iso3[iso$N == 1], nonoil$countrycode)   # MRW countries we lack

# Sanity checks on the variables. For comparison, MRW's non-oil sample has a
# mean saving rate of 17.6% and mean working-age growth of 2.2% a year.
summary(d[, c("csh_i", "n", "hc")])

# Save the finished dataset (with sample flags) so later scripts can use it
write.csv(d, "data_clean/pwt_mrw_1960_1985.csv", row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. REGRESSIONS
# -----------------------------------------------------------------------------
# How to read the output of summary():
# - Estimate: the coefficient. Here, an elasticity (see above).
# - Std. Error: how precisely it is estimated (smaller is more precise).
# - t value = Estimate / Std. Error. Roughly, |t| above 2 means the coefficient
#   is distinguishable from zero. Pr(>|t|) is the matching p-value: the chance of
#   a coefficient this far from zero if the true effect were zero.
# - Adjusted R-squared: share of the variation in income across countries that
#   the model explains (0 to 1), adjusted for the number of variables.
# These are associations across countries, not proof of causation, and the
# standard errors assume the errors are roughly equally spread (not tested here).
#
# What the Solow model predicts (MRW's equation 7):
#   ln(income) = constant + a*ln(saving) - a*ln(n + g + delta)
# so the saving coefficient is positive, the labour-growth coefficient negative,
# and the two have equal size (the "restriction"). The coefficient a equals
# alpha / (1 - alpha), where alpha is capital's share of income, about 1/3 in
# national accounts. That implies a of about 0.5.

# ---- 4a. Table I: the basic Solow model ----

# Non-oil sample, unrestricted: saving and labour growth estimated separately.
# MRW found 1.42 (saving) and -1.97 (labour growth), adjusted R2 0.59.
fit_nonoil_u <- lm(ln_y ~ ln_s + ln_nd, data = nonoil)
summary(fit_nonoil_u)

# Restricted: forces the coefficients to be equal and opposite, using d_s.
fit_nonoil_r <- lm(ln_y ~ d_s, data = nonoil)
summary(fit_nonoil_r)

# F-test of the restriction: the null hypothesis is that the restriction holds.
# A small p-value (below 0.05) means the data reject equal-and-opposite coefficients.
anova(fit_nonoil_r, fit_nonoil_u)

# Implied capital share. If the slope on d_s is b, then alpha = b / (1 + b).
# MRW got 0.60, far above capital's measured income share of about 0.33.
# That gap is the puzzle the human capital extension (4b) is meant to explain.
b <- coef(fit_nonoil_r)["d_s"]
cat("Non-oil implied alpha:", round(b / (1 + b), 3), "\n")

# Intermediate sample (MRW: 1.31 and -2.01, adjusted R2 0.59, alpha 0.59)
fit_inter_u <- lm(ln_y ~ ln_s + ln_nd, data = inter)
summary(fit_inter_u)
fit_inter_r <- lm(ln_y ~ d_s, data = inter)
summary(fit_inter_r)
anova(fit_inter_r, fit_inter_u)
b <- coef(fit_inter_r)["d_s"]
cat("Intermediate implied alpha:", round(b / (1 + b), 3), "\n")

# OECD sample. With only 22 similar rich countries there is little variation to
# learn from, so MRW also found weak, imprecise results here.
fit_oecd_u <- lm(ln_y ~ ln_s + ln_nd, data = oecd)
summary(fit_oecd_u)
fit_oecd_r <- lm(ln_y ~ d_s, data = oecd)
anova(fit_oecd_r, fit_oecd_u)
b <- coef(fit_oecd_r)["d_s"]
cat("OECD implied alpha:", round(b / (1 + b), 3), "\n")

# ---- 4b. Adding human capital (MRW's equation 12, with the level of human capital) ----
# The augmented model adds ln(hc). If saving and schooling both raise income,
# leaving schooling out inflates the saving coefficient (omitted-variable bias),
# so the saving coefficient should fall when ln(hc) is added.
# Predicted restriction: saving coefficient + human capital coefficient =
# minus the labour-growth coefficient. The restricted form uses d_s and d_hc.
# Implied shares: alpha = b1 / (1 + b1 + b2), beta = b2 / (1 + b1 + b2).
# Only countries with an hc value are used (some countries lack one).

# Intermediate sample
fit_inter_hc_u <- lm(ln_y ~ ln_s + ln_nd + ln_hc, data = inter)
summary(fit_inter_hc_u)
fit_inter_hc_r <- lm(ln_y ~ d_s + d_hc, data = inter)
summary(fit_inter_hc_r)
anova(fit_inter_hc_r, fit_inter_hc_u)
b1 <- coef(fit_inter_hc_r)["d_s"]; b2 <- coef(fit_inter_hc_r)["d_hc"]
cat("Intermediate with hc: alpha", round(b1 / (1 + b1 + b2), 3),
    "beta", round(b2 / (1 + b1 + b2), 3), "\n")

# Non-oil sample
fit_nonoil_hc_u <- lm(ln_y ~ ln_s + ln_nd + ln_hc, data = nonoil)
summary(fit_nonoil_hc_u)
fit_nonoil_hc_r <- lm(ln_y ~ d_s + d_hc, data = nonoil)
summary(fit_nonoil_hc_r)
anova(fit_nonoil_hc_r, fit_nonoil_hc_u)
b1 <- coef(fit_nonoil_hc_r)["d_s"]; b2 <- coef(fit_nonoil_hc_r)["d_hc"]
cat("Non-oil with hc: alpha", round(b1 / (1 + b1 + b2), 3),
    "beta", round(b2 / (1 + b1 + b2), 3), "\n")

# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# RESULTS AT TIME OF WRITING (25 Dec 2026) AND WHAT THEY MEAN
# -----------------------------------------------------------------------------
# Basic model (compare MRW Table I):
#   Non-oil, 97 countries: saving 0.83 (se 0.12), labour growth -2.40 (0.60),
#     adjusted R2 0.43, implied alpha 0.48. MRW: 1.42, -1.97, 0.59, alpha 0.60.
#   Intermediate, 75 countries: 0.94 (0.13), -2.04 (0.52), adjusted R2 0.53,
#     implied alpha 0.51. MRW: 1.31, -2.01, 0.59, alpha 0.59.
#   OECD, 22 countries: nothing is significant at the 5% level (saving 0.74,
#     se 0.40; adjusted R2 0.07), as in MRW. Little variation among similar
#     rich countries means little to learn from.
#   The signs and sizes match the Solow model, and the implied alpha is well
#   above one third in both larger samples, as in MRW. The saving coefficient
#   is smaller than MRW's, probably because csh_i is noisier than MRW's saving
#   series (a regressor measured with error has its coefficient pulled towards
#   zero). The labour-growth coefficient is close to MRW's.
#   Restriction (equal and opposite coefficients): rejected at 5% in the non-oil
#   sample (p = 0.015), borderline in the intermediate sample (p = 0.058), not
#   rejected for the OECD (p = 0.30).
#
# With human capital (ln hc):
#   Intermediate, 75 countries: saving 0.55 (0.11), labour growth 0.02 (0.46, not
#     significant), ln(hc) 1.86 (0.23), adjusted R2 0.75.
#   Non-oil, 95 countries with an hc value: saving 0.39 (0.09), labour growth 0.34
#     (0.44, not significant), ln(hc) 2.24 (0.20), adjusted R2 0.77.
#   MRW (Table II, with SCHOOL): saving 0.69-0.70, labour growth -1.73 to -1.50,
#     schooling 0.66-0.73, adjusted R2 0.77-0.78.
#   As in MRW, adding human capital cuts the saving coefficient by 40-50% and
#   lifts the fit sharply (adjusted R2 from 0.43 to 0.77 in the non-oil sample).
#   But the labour-growth term vanishes, and the restriction is rejected in both
#   samples (intermediate F = 15.99, p = 0.00015; non-oil F = 28.5, p < 0.001).
#   So in this form the data do not support the exact link between the three
#   coefficients, and the implied shares (alpha 0.15-0.21, beta 0.43-0.52)
#   should not be relied on.
#