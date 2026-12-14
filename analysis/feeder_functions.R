# Functions used by feeder_diel_activity.R and sensitivity_checks.R.
# You do not need to run this file yourself; the other two scripts load it.

suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(lubridate)
  library(suncalc); library(GLMMadaptive); library(glmmTMB); library(DHARMa)
})
tz <- "America/Chicago"

# ---------------------------------------------------------------------------
# 1. Read the detections and decide which days to keep
# ---------------------------------------------------------------------------
# A day is kept only if, between 07:00 and 17:20, there is no stretch longer
# than max_gap minutes without any trigger (any trigger counts, even unnamed
# ones). Days with no triggers at all (Nov 29) count as dropped days.
prep_data <- function(max_gap = 150, min_total = 100,
                      path = "../data/all_detections.csv") {
  raw <- read.csv(path, colClasses = c(event_id = "character")) %>%
    mutate(date_time = ymd_hms(paste(date, time), tz = tz), date = as.Date(date))
  all_days <- tibble(date = seq(min(raw$date), max(raw$date), by = "day"))
  effort <- raw %>%
    mutate(mins = hour(date_time) * 60 + minute(date_time)) %>%
    group_by(date) %>%
    summarise(gap = max(diff(c(420, sort(mins[mins >= 420 & mins <= 1040]), 1040))),
              .groups = "drop") %>%
    right_join(all_days, by = "date") %>%
    mutate(gap = coalesce(gap, 620)) %>% arrange(date)
  good_days <- effort$date[effort$gap <= max_gap]

  # one row per species per event; sexes pooled; generic labels removed
  det <- raw %>%
    filter(date %in% good_days, species != "") %>%
    separate_rows(species, sep = "; ") %>%
    mutate(species = sub(" \\((fe)?male\\)", "", species)) %>%
    filter(!species %in% c("Bird", "Animal", "Squirrel", "Snake")) %>%
    distinct(event_id, species, date, date_time)
  focal <- det %>% count(species) %>% filter(n >= min_total) %>% pull(species)
  list(raw = raw, effort = effort, good_days = good_days, det = det, focal = focal)
}

# ---------------------------------------------------------------------------
# 2. Build the occasions: every day x every time block x every species,
#    1 if the species visited in that block, 0 if not (Iannarilli et al.
#    Tutorial 4). Time is the start of the block in hours (0 to 23.5 or 23).
# ---------------------------------------------------------------------------
make_occasions <- function(P, block = 60) {
  step <- block / 60
  hits <- P$det %>%
    filter(species %in% P$focal) %>%
    mutate(Time = floor((hour(date_time) + minute(date_time) / 60) / step) * step) %>%
    distinct(species, date, Time) %>% mutate(success = 1)
  expand_grid(date = P$good_days, Time = seq(0, 24 - step, by = step), species = P$focal) %>%
    left_join(hits, by = c("species", "date", "Time")) %>%
    mutate(success = coalesce(success, 0), failure = 1 - success, day = factor(date))
}

# ---------------------------------------------------------------------------
# 3. Trigonometric GLMMs (Iannarilli et al. Tutorials 3 and 5)
#    null    : no daily pattern
#    one peak: 24 hour sine and cosine
#    two peak: 24 hour and 12 hour sine and cosine
#    ADAPTATION: the guide groups by camera site; we have one feeder, so the
#    random intercept is for DAY.
#    max_coef_value is raised from its default of 10 because there are no
#    visits at night, which needs coefficients larger than 10. Every model is
#    refitted in glmmTMB (which has no such limit) as a check.
# ---------------------------------------------------------------------------
trig1 <- "cos(2 * pi * Time / 24) + sin(2 * pi * Time / 24)"
trig2 <- paste(trig1, "+ cos(2 * pi * Time / 12) + sin(2 * pi * Time / 12)")
fixed_for <- function(shape) switch(shape,
  null = cbind(success, failure) ~ 1,
  one_peak = as.formula(paste("cbind(success, failure) ~", trig1)),
  two_peak = as.formula(paste("cbind(success, failure) ~", trig2)))

fit_mm <- function(fixed, d) {
  t0 <- Sys.time()
  m <- try(GLMMadaptive::mixed_model(fixed = fixed, random = ~ 1 | day, data = d,
             family = binomial(), iter_EM = 0, control = list(max_coef_value = 100)),
           silent = TRUE)
  attr(m, "secs") <- as.numeric(Sys.time() - t0, units = "secs")
  m
}

# glmmTMB twin of a GLMMadaptive fit: same model, used as a check and for
# DHARMa residual diagnostics
fit_tmb <- function(fixed, d) {
  rhs <- paste(deparse(fixed[[3]], width.cutoff = 500), collapse = "")
  glmmTMB(as.formula(paste("success ~", rhs, "+ (1 | day)")), data = d, family = binomial())
}

# Peak and dip times are reported at the MIDDLE of the time block (Time is the
# block start, so half a block is added).
find_peaks <- function(m, block) {
  nd <- data.frame(Time = seq(0, 24, by = 1 / 12))
  p <- plogis(GLMMadaptive::effectPlotData(m, nd, marginal = FALSE)$pred)
  turn <- diff(sign(diff(p)))
  pk <- which(turn == -2) + 1; dp <- which(turn == 2) + 1
  dp <- dp[p[dp] > 0.001]                     # ignore the night-time floor
  clock <- (nd$Time + block / 120) %% 24
  hh <- function(i) sprintf("%02d:%02d", floor(clock[i]), round(60 * (clock[i] %% 1)) %% 60)
  list(peaks = paste0(hh(pk), " (", round(p[pk], 2), ")", collapse = ", "),
       dips  = if (length(dp)) paste0(hh(dp), " (", round(p[dp], 2), ")", collapse = ", ") else "none")
}

fit_diel <- function(occ, species_list, block) {
  out <- list(); aic <- list(); pred <- list(); diag <- list()
  for (sp in species_list) {
    d <- as.data.frame(filter(occ, species == sp))
    ms <- lapply(c(null = "null", one_peak = "one_peak", two_peak = "two_peak"),
                 function(s) fit_mm(fixed_for(s), d))
    ok <- !sapply(ms, inherits, "try-error")
    a <- tibble(species = sp, block = block, model = names(ms), fitted = ok,
                converged = sapply(ms, function(m) if (inherits(m, "try-error")) FALSE else m$converged),
                AIC = sapply(ms, function(m) if (inherits(m, "try-error")) NA else AIC(m))) %>%
      mutate(dAIC = AIC - min(AIC, na.rm = TRUE))
    best <- a$model[which.min(a$AIC)]
    mb <- ms[[best]]
    # check against glmmTMB and run DHARMa on the twin
    g <- fit_tmb(fixed_for(best), d)
    sim <- simulateResiduals(g, n = 500, plot = FALSE)
    r <- residuals(sim)
    lag1 <- d %>% mutate(r = r) %>% arrange(day, Time) %>% group_by(day) %>%
      reframe(a = r[-1], b = r[-n()])
    pk <- if (best == "null") list(peaks = "none", dips = "none") else find_peaks(mb, block)
    diag[[sp]] <- tibble(species = sp, block = block, best_model = best,
      dAIC_next_best = sort(a$dAIC)[2], converged = mb$converged,
      max_abs_coef = max(abs(fixef(mb))),
      max_coef_diff_vs_glmmTMB = max(abs(fixef(mb) - fixef(g)$cond)),
      glmmTMB_pdHess = g$sdr$pdHess,
      day_sd = sqrt(mb$D[1, 1]),
      DHARMa_uniform_p = testUniformity(sim, plot = FALSE)$p.value,
      DHARMa_dispersion_p = testDispersion(sim, plot = FALSE)$p.value,
      resid_lag1_cor = cor(lag1$a, lag1$b),
      peaks = pk$peaks, dips = pk$dips)
    aic[[sp]] <- a
    # predict from half a block before midnight so the curve, placed at block
    # middles, covers the whole day from 00:00 to 24:00
    nd <- data.frame(Time = seq(-block / 120, 24 - block / 120, length.out = 289))
    e <- GLMMadaptive::effectPlotData(mb, nd, marginal = FALSE)
    # 'hour' is the middle of the block, used for plotting
    pred[[sp]] <- tibble(species = sp, block = block, model = best, Time = e$Time,
                         hour = e$Time + block / 120,
                         fit = plogis(e$pred), low = plogis(e$low), high = plogis(e$upp))
    out[[sp]] <- mb
  }
  list(models = out, aic = bind_rows(aic), pred = bind_rows(pred), diag = bind_rows(diag))
}

# ---------------------------------------------------------------------------
# 4. First visit after sunrise and last visit before sunset
#    (Pease & Gilbert 2025 definitions: earliest detection between solar
#    midnight and solar noon minus sunrise; latest detection between solar noon
#    and solar midnight minus sunset; a species-day needs MORE than 10
#    detections, which is their lowest threshold.) Here the calendar day is used,
#    which differs from solar midnight by about 15 minutes, and no visits
#    happen then.
# ---------------------------------------------------------------------------
sun_times <- function(days, lat, lon)
  getSunlightTimes(data = data.frame(date = days, lat = lat, lon = lon),
                   keep = c("sunrise", "sunset", "solarNoon"), tz = tz)

onset_cessation <- function(P, sun, min_daily = 11) {
  P$det %>%
    filter(species %in% P$focal) %>%
    group_by(species, date) %>% filter(n() >= min_daily) %>%
    inner_join(select(sun, date, sunrise, sunset, solarNoon), by = "date") %>%
    group_by(species, date) %>%
    summarise(
      onset = suppressWarnings(as.numeric(difftime(min(date_time[date_time < solarNoon]), first(sunrise), units = "mins"))),
      cessation = suppressWarnings(as.numeric(difftime(max(date_time[date_time >= solarNoon]), first(sunset), units = "mins"))),
      .groups = "drop") %>%
    mutate(across(c(onset, cessation), ~ ifelse(is.finite(.x), .x, NA)))
}

# ---------------------------------------------------------------------------
# 5. Weather (Oklahoma Mesonet, Stillwater, 5 minute readings)
#    Cloud index: 1 minus measured solar radiation divided by the expected
#    clear-sky radiation for that moment (Haurwitz clear-sky formula, sun
#    height from suncalc), limited to 0 to 1. An estimate, not measured cloud.
# ---------------------------------------------------------------------------
read_weather <- function(lat, lon, path = "../weather/stillwater_5min.csv") {
  wx <- read.csv(path) %>%
    mutate(date_time = ymd_hm(time_CST, tz = tz), date = as.Date(substr(time_CST, 1, 10)))
  alt <- getSunlightPosition(date = wx$date_time, lat = lat, lon = lon)$altitude
  wx$clear_sky <- ifelse(alt > 0, 1098 * sin(alt) * exp(-0.057 / sin(alt)), 0)
  wx
}

cloud <- function(solar, clear) {
  keep <- clear > 50 & !is.na(solar)        # ignore the lowest sun angles
  if (!any(keep)) return(NA)
  min(1, max(0, 1 - sum(solar[keep]) / sum(clear[keep])))
}

dawn_dusk_weather <- function(wx, sun) {
  wx %>% inner_join(select(sun, date, sunrise, sunset), by = "date") %>%
    group_by(date) %>%
    summarise(
      temp_dawn = mean(temp_F[abs(difftime(date_time, sunrise, units = "mins")) <= 30], na.rm = TRUE),
      temp_dusk = mean(temp_F[abs(difftime(date_time, sunset, units = "mins")) <= 30], na.rm = TRUE),
      cloud_am  = cloud(solar_W_m2[date_time >= sunrise & date_time < sunrise + hours(3)],
                        clear_sky[date_time >= sunrise & date_time < sunrise + hours(3)]),
      cloud_pm  = cloud(solar_W_m2[date_time > sunset - hours(3) & date_time <= sunset],
                        clear_sky[date_time > sunset - hours(3) & date_time <= sunset]),
      .groups = "drop")
}

# Gaussian glmmTMB models as in Pease & Gilbert 2025 (they used glmmTMB with a
# Gaussian response). Species is a FIXED effect here because there are only a
# handful of species (they had hundreds, as random effects). Day is random.
timing_models <- function(timing, ddw) {
  tw <- timing %>% left_join(ddw, by = "date") %>%
    mutate(across(c(temp_dawn, temp_dusk, cloud_am, cloud_pm), ~ as.numeric(scale(.x)),
                  .names = "{.col}_sc"))
  m_on <- glmmTMB(onset ~ species + temp_dawn_sc + cloud_am_sc + (1 | date), data = tw)
  m_ce <- glmmTMB(cessation ~ species + temp_dusk_sc + cloud_pm_sc + (1 | date), data = tw)
  list(data = tw, onset = m_on, cessation = m_ce)
}

# Weather and the daily pattern (Iannarilli et al. Tutorial 6 approach):
# daily temperature interacts with each sine and cosine term, so cold can
# change WHEN birds visit, not only how often. Compared by AIC with the same
# model without the interactions. Wind and rain are for the same time block.
# Temperature is the day's mean, not the block's, because temperature itself
# rises and falls through the day and would be tangled up with time of day.
block_weather <- function(wx, block) {
  step <- block / 60
  daily <- wx %>% group_by(date) %>% summarise(temp_day = mean(temp_F, na.rm = TRUE))
  wx %>% mutate(Time = floor((hour(date_time) + minute(date_time) / 60) / step) * step) %>%
    group_by(date, Time) %>%
    summarise(wind = mean(wind_mph, na.rm = TRUE),
              rain = as.integer(sum(rain_in, na.rm = TRUE) > 0), .groups = "drop") %>%
    left_join(daily, by = "date")
}

fit_weather <- function(occ, bw, species_list, shapes, block) {
  ow <- occ %>% inner_join(bw, by = c("date", "Time")) %>%
    mutate(temp_sc = as.numeric(scale(temp_day)), wind_sc = as.numeric(scale(wind)))
  res <- list()
  for (sp in species_list) {
    shape <- shapes[[sp]]
    if (shape == "null") next
    trig <- if (shape == "two_peak") trig2 else trig1
    terms <- strsplit(trig, " \\+ ")[[1]]
    f_add <- as.formula(paste("cbind(success, failure) ~", trig, "+ temp_sc + wind_sc + rain"))
    f_int <- as.formula(paste("cbind(success, failure) ~",
                              paste(terms, "* temp_sc", collapse = " + "), "+ wind_sc + rain"))
    d <- as.data.frame(filter(ow, species == sp))
    m_add <- fit_mm(f_add, d); m_int <- fit_mm(f_int, d)
    get <- function(m, term, what) {
      if (inherits(m, "try-error")) return(NA)
      s <- summary(m)$coef_table; if (term %in% rownames(s)) s[term, what] else NA }
    res[[sp]] <- tibble(species = sp, block = block, shape = shape,
      rain_blocks_with_visit = sum(d$rain == 1 & d$success == 1),
      rain_blocks_daytime = sum(d$rain == 1 & d$Time >= 7 & d$Time < 17.5),
      no_interaction_converged = if (inherits(m_add, "try-error")) FALSE else m_add$converged,
      interaction_converged    = if (inherits(m_int, "try-error")) FALSE else m_int$converged,
      AIC_no_interaction = if (inherits(m_add, "try-error")) NA else AIC(m_add),
      AIC_interaction    = if (inherits(m_int, "try-error")) NA else AIC(m_int),
      temp_est = get(m_add, "temp_sc", "Estimate"), temp_p = get(m_add, "temp_sc", "p-value"),
      wind_est = get(m_add, "wind_sc", "Estimate"), wind_p = get(m_add, "wind_sc", "p-value"),
      rain_est = get(m_add, "rain", "Estimate"), rain_p = get(m_add, "rain", "p-value")) %>%
      mutate(dAIC_interaction = AIC_interaction - AIC_no_interaction)
    attr(res[[sp]], "models") <- list(add = m_add, int = m_int)
  }
  bind_rows(res)
}
