# Do the results change if the analysis choices change?
# Changes ONE setting at a time from the main analysis and reruns everything.
# Run from this folder after feeder_diel_activity.R. Writes results/sensitivity.csv.
source("feeder_functions.R")

base <- list(max_gap = 150, min_total = 100, min_daily = 11,
             lat = 36.0740278, lon = -97.0877222, block = 60)
runs <- list(
  list(name = "main analysis"),
  list(name = "gap limit 120 min", max_gap = 120),
  list(name = "gap limit 180 min", max_gap = 180),
  list(name = "no gap rule (all days)", max_gap = Inf),
  list(name = "species need 50 detections", min_total = 50),
  list(name = "species need 150 detections", min_total = 150),
  list(name = "first/last visit need >5 per day", min_daily = 6),
  list(name = "first/last visit need >25 per day", min_daily = 26),
  list(name = "sunrise for town center", lat = 36.12, lon = -97.07),
  list(name = "30 minute blocks", block = 30))

one_run <- function(r) {
  s <- modifyList(base, r[names(r) != "name"])
  message("Running: ", r$name)
  P <- prep_data(s$max_gap, s$min_total)
  occ <- make_occasions(P, s$block)
  dl <- fit_diel(occ, P$focal, s$block)
  sun <- sun_times(P$good_days, s$lat, s$lon)
  wx <- read_weather(s$lat, s$lon)
  timing <- onset_cessation(P, sun, s$min_daily)
  tm <- timing_models(timing, dawn_dusk_weather(wx, sun))
  co <- function(m, term) { ct <- summary(m)$coefficients$cond
    sprintf("%.1f min (p=%.3f)", ct[term, 1], ct[term, 4]) }
  shapes <- setNames(as.list(dl$diag$best_model), dl$diag$species)
  w <- fit_weather(occ, block_weather(wx, s$block), P$focal, shapes, s$block)
  ts <- timing %>% group_by(species) %>%
    summarise(days = n(), on = median(onset, na.rm = TRUE), ce = median(cessation, na.rm = TRUE))
  none <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"
  tibble(
    check = r$name,
    days_used = length(P$good_days),
    species_modeled = paste(P$focal, collapse = ", "),
    best_daily_model = paste0(dl$diag$species, ": ", dl$diag$best_model, collapse = "; "),
    all_models_converged = all(dl$aic$converged),
    peaks = paste0(dl$diag$species, " ", dl$diag$peaks, collapse = "; "),
    species_days_first_last = paste0(ts$species, " ", ts$days, collapse = "; "),
    median_first_visit_min = paste0(ts$species, " ", round(ts$on), collapse = "; "),
    median_last_visit_min = paste0(ts$species, " ", round(ts$ce), collapse = "; "),
    first_visit_temp = co(tm$onset, "temp_dawn_sc"),
    first_visit_cloud = co(tm$onset, "cloud_am_sc"),
    last_visit_temp = co(tm$cessation, "temp_dusk_sc"),
    last_visit_cloud = co(tm$cessation, "cloud_pm_sc"),
    temp_interaction_dAIC = paste0(w$species, " ", round(w$dAIC_interaction, 1), collapse = "; "),
    temp_p_below_005 = none(w$species[which(w$temp_p < 0.05)]),
    wind_p_below_005 = none(w$species[which(w$wind_p < 0.05)]),
    rain_p_below_005 = none(w$species[which(w$rain_p < 0.05)]))
}

sens <- bind_rows(lapply(runs, one_run))
write.csv(sens, "results/sensitivity.csv", row.names = FALSE)
print(as.data.frame(sens))
