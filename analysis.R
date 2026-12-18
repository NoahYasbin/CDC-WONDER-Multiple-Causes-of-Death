# All data wrangling and model fitting for final_report.qmd.
# The report sources this file, so `quarto render final_report.qmd` reproduces everything.
# Run from the project folder. Takes ~1-2 minutes (the random-imputation fits dominate).

suppressPackageStartupMessages({
  library(tidyverse)
  library(MASS, exclude = "select") # glm.nb
  library(sandwich)                 # cluster-robust covariance
})
set.seed(380)
knot <- 2013 # trend break year; chosen by AIC below (knot_aic)

# ---- Wrangling ---------------------------------------------------------------
raw <- read_csv(
  "Unintentional_Drug_Poisoning_Deaths_by_County_Year_and_Age_2001-2020.csv",
  show_col_types = FALSE
)

obs <- raw |>
  transmute(
    fips = `County Code`, county = County, state = str_sub(County, -2),
    year = Year, age = `Ten-Year Age Groups Code`,
    deaths = Deaths, population = Population,
    wonder_unreliable = `Crude Rate` == "Unreliable"
  ) |>
  filter(age != "75-84") # a single row in 20 years

stopifnot(
  !anyDuplicated(select(obs, fips, year, age)),
  min(obs$deaths) >= 10,
  !anyNA(obs$population),
  # WONDER's "Unreliable" label is exactly the 10-19 death cells
  all(obs$wonder_unreliable == (obs$deaths < 20))
)

# Population for a year the cell was suppressed: log-linear interpolation between
# the series' observed years, carried flat beyond the first/last observed year.
fill_pop <- function(y, p) {
  ok <- !is.na(p)
  if (sum(ok) == 1) return(rep(p[ok], length(p)))
  exp(approx(y[ok], log(p[ok]), xout = y, rule = 2)$y)
}

# Universe: every county-age series that is reported at least once, crossed with all 20 years.
grid <- obs |>
  distinct(fips, county, state, age) |>
  crossing(year = 2001:2020) |>
  left_join(select(obs, fips, age, year, deaths, population), by = c("fips", "age", "year")) |>
  group_by(fips, age) |>
  mutate(pop_observed = !is.na(population), population = fill_pop(year, population)) |>
  ungroup() |>
  mutate(
    age = factor(age),
    cens10 = is.na(deaths),                 # suppressed: true count in 0-9
    cens20 = is.na(deaths) | deaths < 20,   # suppressed or "Unreliable": treat as 0-19
    t = year - 2001,
    tk = pmax(year - knot, 0),             # hinge: extra slope after the knot year
    y2020 = as.integer(year == 2020)
  )
stopifnot(nrow(grid) == n_distinct(obs$fips, obs$age) * 20, !anyNA(grid$population))

# Check the population fill: leave out each interior observed year and re-predict it.
pop_check <- grid |>
  filter(pop_observed) |>
  group_by(fips, age) |>
  filter(n() >= 3) |>
  group_modify(\(g, k) tibble(
    truth = g$population[-c(1, nrow(g))],
    pred = map_dbl(2:(nrow(g) - 1), \(i) exp(approx(g$year[-i], log(g$population[-i]), xout = g$year[i])$y))
  )) |>
  ungroup() |>
  mutate(ape = abs(pred / truth - 1))

# County size proxy (no urban-rural code in this extract). Ten-year age groups of
# 15-64 year olds each hold roughly 13-15% of a county's people, so the largest
# age-group population / 0.14 approximates total county population.
county_size <- grid |>
  group_by(fips) |>
  summarise(est_pop = max(population) / 0.14) |>
  mutate(size = cut(est_pop, c(0, 250e3, 1e6, Inf),
                    labels = c("Small (<250k)", "Medium (250k-1M)", "Large (>1M)")))
grid <- left_join(grid, county_size, by = "fips")

# ---- Imputation scenarios ------------------------------------------------------
# A censored cell's count lies in [0, c - 1]. Each method fills it differently.
impute <- function(d, c, method) {
  cens <- if (c == 10) d$cens10 else d$cens20
  fill <- switch(method,
    zero   = rep(0, sum(cens)),
    half   = rep(ceiling((c - 1) / 2), sum(cens)), # 5 or 10: rounded so negative binomial gets integers
    upper  = rep(c - 1, sum(cens)),
    random = sample.int(c, sum(cens), replace = TRUE) - 1
  )
  d$deaths[cens] <- fill
  d
}

scenario_data <- function(c, method) {
  cens <- if (c == 10) grid$cens10 else grid$cens20
  switch(method,
    complete = grid[!cens, ],
    balanced = grid[!cens, ] |> group_by(fips, age) |> filter(n() == 20) |> ungroup(),
    impute(grid, c, method)
  )
}

# ---- Models ----------------------------------------------------------------------
# Negative binomial with a log(population) exposure offset; age-specific level,
# age-specific slope, age-specific change in slope after 2013, and a common 2020 shift.
f_main <- deaths ~ 0 + age + age:t + age:tk + y2020 + offset(log(population))

fit_nb <- function(d, f = f_main) glm.nb(f, data = droplevels(d))

# Rate ratios with county-clustered (CR) standard errors. Annual change after the knot
# is the sum of the two slope coefficients, so it needs the covariance too.
summarise_fit <- function(fit, d) {
  b <- coef(fit)
  V <- vcovCL(fit, cluster = d$fips)
  ages <- levels(droplevels(d$age))
  lc <- function(terms) {
    est <- sum(b[terms]); se <- sqrt(sum(V[terms, terms]))
    c(est = est, lo = est - 1.96 * se, hi = est + 1.96 * se)
  }
  rows <- c(
    map(ages, \(a) c(term = "Annual change 2001-2013", age = a, lc(paste0("age", a, ":t")))),
    map(ages, \(a) c(term = "Annual change 2013-2019", age = a,
                     lc(c(paste0("age", a, ":t"), paste0("age", a, ":tk"))))),
    list(c(term = "2020 vs. trend", age = "All", lc("y2020")))
  )
  bind_rows(map(rows, as_tibble_row)) |>
    mutate(across(c(est, lo, hi), \(x) exp(as.numeric(x))))
}

# Main analysis: balanced panel at the 10-death threshold (same design as the midpoint)
panel <- scenario_data(10, "balanced")
fit_main <- fit_nb(panel)
main_est <- summarise_fit(fit_main, panel)

# Trend shape: linear vs. 2015 hinge vs. natural spline; hinge location
shape_fits <- list(
  Linear = fit_nb(panel, deaths ~ 0 + age + age:t + y2020 + offset(log(population))),
  `Hinge at 2013` = fit_main,
  `Natural spline (4 df)` = fit_nb(panel, deaths ~ 0 + age + age:splines::ns(t, 4) + y2020 + offset(log(population)))
)
shape_aic <- tibble(Model = names(shape_fits), AIC = map_dbl(shape_fits, AIC),
                    Parameters = map_int(shape_fits, \(m) length(coef(m)) + 1L))
knot_aic <- tibble(knot = 2011:2018) |>
  mutate(AIC = map_dbl(knot, \(k) AIC(fit_nb(mutate(panel, tk = pmax(year - k, 0))))))
stopifnot(knot == knot_aic$knot[which.min(knot_aic$AIC)])

# How much do the standard errors depend on the error model / clustering?
f_qp <- deaths ~ 0 + age + age:t + age:tk + y2020
fit_pois <- glm(f_qp, offset = log(population), family = poisson, data = panel)
fit_qp <- glm(f_qp, offset = log(population), family = quasipoisson, data = panel)
fit_fe <- glm.nb(deaths ~ 0 + factor(fips):age + age:t + age:tk + y2020 + offset(log(population)), data = panel)
se_row <- function(name, fit, V) {
  b <- coef(fit)["y2020"]; s <- sqrt(V["y2020", "y2020"])
  tibble(Model = name, RR = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s))
}
se_compare <- bind_rows(
  se_row("Poisson, model SE", fit_pois, vcov(fit_pois)),
  se_row("Quasi-Poisson, model SE", fit_qp, vcov(fit_qp)),
  se_row("Negative binomial, model SE", fit_main, vcov(fit_main)),
  se_row("Negative binomial, county-clustered SE", fit_main, vcovCL(fit_main, cluster = panel$fips)),
  se_row("NB + series fixed effects, clustered SE", fit_fe, vcovCL(fit_fe, cluster = panel$fips))
)

# ---- Sensitivity to suppression ---------------------------------------------------------
methods <- c("complete", "balanced", "zero", "half", "upper", "random")
M <- 10 # random-imputation draws per threshold
sens <- expand_grid(c = c(10, 20), method = methods) |>
  mutate(est = map2(c, method, \(c, m) {
    draws <- if (m == "random") M else 1
    map_dfr(seq_len(draws), \(i) {
      d <- scenario_data(c, m)
      summarise_fit(fit_nb(d), d) |> mutate(draw = i, n = nrow(d))
    })
  })) |>
  unnest(est) |>
  # random imputation: average the draws; interval = middle of the per-draw CIs (draw spread is tiny)
  group_by(c, method, term, age) |>
  summarise(n = first(n), spread = diff(range(est)),
            across(c(est, lo, hi), \(x) exp(mean(log(x)))), .groups = "drop")

# ---- Prediction: does the model forecast held-out years? ------------------------------------
# Train on 2001-2017 of the balanced panel, predict 2018-2019; then train on 2001-2019, predict 2020.
forecast_eval <- function(train_end, test_years) {
  tr <- filter(panel, year <= train_end)
  te <- filter(panel, year %in% test_years)
  f_fc <- deaths ~ 0 + age + age:t + age:tk + offset(log(population)) # no 2020 term: it is the target
  nb <- glm.nb(update(f_fc, ~ . + factor(fips)), data = tr) # county level so forecasts are county-specific
  last <- tr |> filter(year == train_end) |> transmute(fips, age, last_rate = deaths / population)
  te |>
    left_join(last, by = c("fips", "age")) |>
    mutate(
      `Negative binomial trend` = predict(nb, newdata = te, type = "response"),
      `Last observed rate` = last_rate * population
    ) |>
    pivot_longer(c(`Negative binomial trend`, `Last observed rate`), names_to = "Method", values_to = "pred") |>
    group_by(Method) |>
    summarise(
      MAE = mean(abs(deaths - pred)),
      `MAE (per 100k)` = mean(abs(deaths - pred) / population) * 1e5,
      Bias = mean(pred - deaths), .groups = "drop"
    ) |>
    mutate(Test = paste(range(test_years), collapse = "-"), .before = 1)
}
forecast <- bind_rows(forecast_eval(2017, 2018:2019), forecast_eval(2019, 2020)) |>
  mutate(Test = recode(Test, "2020-2020" = "2020"))

save.image("analysis_results.RData")
