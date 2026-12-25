##R Script #01
#Deriving the Mankiw-Romer-Weil (MRW) Model from scratch
#For reference:
  #Y = output = income
  #K = (physical) capital
  #L = labor
  #A = technology / level of technological progress
  #t = time

  #L and A are assumes to grow exogenous at rates n and g, 
  #the growth rates of population (and thus labor force) and tech. progress, respectively.


#Step 02 == Building Variables

mrw <- read.csv("data_raw/mrw_appendix.csv")

mrw$ln_y      <- log(mrw$gdp_adult_1985)
mrw$ln_s      <- log(mrw$inv_share_pct / 100)
mrw$ln_nd     <- log(mrw$workingage_growth_6085 / 100 + 0.05)
mrw$ln_school <- log(mrw$school_pct / 100)
mrw$ln_diff   <- mrw$ln_s - mrw$ln_nd

nonoil <- subset(mrw, N == 1)
inter  <- subset(mrw, I == 1)
oecd   <- subset(mrw, O == 1)
nrow(nonoil); nrow(inter); nrow(oecd)     # expect 98, 75, 22
fit <- lm(ln_y ~ ln_s + ln_nd, data = nonoil) #Run linear regression
summary(fit)

nonoil$ln_diff <- nonoil$ln_s - nonoil$ln_nd
fit_r <- lm(ln_y ~ ln_diff, data = nonoil)
summary(fit_r)
b <- coef(fit_r)["ln_diff"]
b / (1 + b)

#Running for table I 

summary(lm(ln_y ~ ln_s + ln_nd, data = inter))
fit_r <- lm(ln_y ~ ln_diff, data = inter); summary(fit_r)
coef(fit_r)["ln_diff"] / (1 + coef(fit_r)["ln_diff"])

summary(lm(ln_y ~ ln_s + ln_nd, data = oecd))
fit_r <- lm(ln_y ~ ln_diff, data = oecd); summary(fit_r)
coef(fit_r)["ln_diff"] / (1 + coef(fit_r)["ln_diff"])

#RESULTS: insignificant rounding issue, but further matches the paper's table I

#Running for table II

summary(lm(ln_y ~ ln_s + ln_nd + ln_school, data = nonoil))
summary(lm(ln_y ~ ln_s + ln_nd + ln_school, data = inter))
summary(lm(ln_y ~ ln_s + ln_nd + ln_school, data = oecd))

nonoil$d_s      <- nonoil$ln_s - nonoil$ln_nd
nonoil$d_school <- nonoil$ln_school - nonoil$ln_nd
fit_r2 <- lm(ln_y ~ d_s + d_school, data = nonoil)
summary(fit_r2)
b1 <- coef(fit_r2)["d_s"]; b2 <- coef(fit_r2)["d_school"]
b1 / (1 + b1 + b2)    # alpha, paper: 0.31
b2 / (1 + b1 + b2)    # beta, paper: 0.28

#RESULTS: Matches Table II of MRW

