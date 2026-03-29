############################################################
# REPLICATION: MomRev (Chan & Ko, 2006)
# Final working version
############################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(DBI)
  library(RSQLite)
  library(dbplyr)
  library(broom)
  library(lmtest)
  library(sandwich)
  library(knitr)
  library(kableExtra)
})

############################################################
# 1) CONNECT TO DATABASE
############################################################

db_path <- "/home/shared/data/tidy_finance.sqlite"

tidy_finance <- dbConnect(
  SQLite(),
  db_path,
  extended_types = TRUE
)

crsp_monthly_tbl <- tbl(tidy_finance, "crsp_monthly")
crsp_signals_tbl <- tbl(tidy_finance, "crsp_monthly_signals")
ff3 <- tbl(tidy_finance, "factors_ff3_monthly")
momf <- tbl(tidy_finance, "factors_momentum_monthly")

############################################################
# 2) BUILD SIGNAL DATA (MomRev from June signal assignments)
############################################################

signal_june <- crsp_signals_tbl %>%
  select(permno, date, MomRev) %>%
  collect() %>%
  filter(!is.na(MomRev)) %>%
  filter(format(date, "%m") == "06") %>%
  transmute(
    permno,
    signal_year = as.integer(format(date, "%Y")),
    MomRev
  )

############################################################
# 3) BUILD MONTHLY RETURN DATA
# Apply June t signal to returns from Jul t to Jun t+1
############################################################

returns_monthly <- crsp_monthly_tbl %>%
  select(permno, date, ret_excess, mktcap_lag) %>%
  collect() %>%
  filter(date >= as.Date("1965-07-01"),
         date <= as.Date("2001-12-01")) %>%
  transmute(
    permno,
    month = date,
    ret_excess,
    mktcap_lag,
    signal_year = ifelse(
      as.integer(format(date, "%m")) >= 7,
      as.integer(format(date, "%Y")),
      as.integer(format(date, "%Y")) - 1
    )
  )

############################################################
# 4) MERGE SIGNALS WITH RETURNS
############################################################

stocks <- returns_monthly %>%
  inner_join(signal_june, by = c("permno", "signal_year")) %>%
  filter(
    !is.na(ret_excess),
    !is.na(mktcap_lag),
    !is.na(MomRev)
  )

############################################################
# 5) CONSTRUCT DECILE PORTFOLIOS AND LONG-SHORT FACTOR
############################################################

port_rets <- stocks %>%
  group_by(month) %>%
  mutate(decile = ntile(MomRev, 10)) %>%
  group_by(month, decile) %>%
  summarise(
    vw_ret = weighted.mean(ret_excess, w = mktcap_lag, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(decile = paste0("D", decile)) %>%
  tidyr::pivot_wider(names_from = decile, values_from = vw_ret) %>%
  arrange(month) %>%
  mutate(long_short = D10 - D1)

############################################################
# 6) PERFORMANCE STATISTICS
############################################################

mean_return <- mean(port_rets$long_short, na.rm = TRUE)
sd_return <- sd(port_rets$long_short, na.rm = TRUE)

fit_mean <- lm(long_short ~ 1, data = port_rets)
nw_mean <- coeftest(fit_mean, vcov = NeweyWest(fit_mean, lag = 6))

summary_stats <- tibble(
  Statistic = c(
    "Mean monthly return",
    "Standard deviation",
    "Newey-West t-stat (6 lags)",
    "p-value",
    "Number of months"
  ),
  Value = c(
    mean_return,
    sd_return,
    as.numeric(nw_mean[1, "t value"]),
    as.numeric(nw_mean[1, "Pr(>|t|)"]),
    nrow(port_rets)
  )
)

print(summary_stats)

############################################################
# 7) LOAD FACTOR DATA
############################################################

ff3_data <- ff3 %>%
  select(date, mkt_excess, smb, hml) %>%
  collect() %>%
  rename(month = date)

mom_data <- momf %>%
  select(date, mom) %>%
  collect() %>%
  rename(month = date)

reg_data <- port_rets %>%
  select(month, long_short) %>%
  inner_join(ff3_data, by = "month") %>%
  inner_join(mom_data, by = "month") %>%
  drop_na()

############################################################
# 8) RUN CAPM / FF3 / FF-C4 REGRESSIONS
############################################################

capm_fit <- lm(long_short ~ mkt_excess, data = reg_data)
ff3_fit  <- lm(long_short ~ mkt_excess + smb + hml, data = reg_data)
ffc4_fit <- lm(long_short ~ mkt_excess + smb + hml + mom, data = reg_data)

capm_nw <- coeftest(capm_fit, vcov = NeweyWest(capm_fit, lag = 6))
ff3_nw  <- coeftest(ff3_fit, vcov = NeweyWest(ff3_fit, lag = 6))
ffc4_nw <- coeftest(ffc4_fit, vcov = NeweyWest(ffc4_fit, lag = 6))

print(capm_nw)
print(ff3_nw)
print(ffc4_nw)

############################################################
# 9) CREATE CLEAN REGRESSION TABLE
############################################################

run_nw <- function(fit, model_name) {
  nw <- coeftest(fit, vcov = NeweyWest(fit, lag = 6))
  tibble(
    Model = model_name,
    term = rownames(nw),
    estimate = nw[, "Estimate"],
    statistic = nw[, "t value"],
    p.value = nw[, "Pr(>|t|)"]
  )
}

reg_results <- bind_rows(
  run_nw(capm_fit, "CAPM"),
  run_nw(ff3_fit, "FF3"),
  run_nw(ffc4_fit, "FF-C4")
)

print(reg_results)

############################################################
# 10) OPTIONAL: ALPHA-ONLY TABLE
############################################################

alpha_table <- reg_results %>%
  filter(term == "(Intercept)")

print(alpha_table)

############################################################
# 11) OPTIONAL: PLOT CUMULATIVE RETURNS
############################################################

cum_plot_data <- port_rets %>%
  mutate(cum_growth = cumprod(1 + long_short))

ggplot(cum_plot_data, aes(x = month, y = cum_growth)) +
  geom_line(linewidth = 0.8) +
  labs(
    title = "Cumulative Growth of $1: MomRev Long-Short Portfolio",
    x = NULL,
    y = "Cumulative Growth of $1"
  ) +
  theme_minimal()

############################################################
# 12) OPTIONAL: NICE TABLES FOR PAPER
############################################################

summary_stats %>%
  kbl(digits = 4, caption = "MomRev long-short performance statistics") %>%
  kable_styling(full_width = FALSE)

reg_results %>%
  kbl(digits = 4, caption = "Time-series regressions of MomRev long-short on risk factors") %>%
  kable_styling(full_width = FALSE)

alpha_table %>%
  kbl(digits = 4, caption = "Alpha (Intercept) across models") %>%
  kable_styling(full_width = FALSE)

############################################################
# 13) DISCONNECT
############################################################

dbDisconnect(tidy_finance)