# Extra checks behind statements in the README.
# Run from this folder after feeder_diel_activity.R. Writes results/robustness_checks.txt.
source("feeder_functions.R")
R <- readRDS("results/all_results.rds")
out <- character()
say <- function(...) { line <- paste0(...); message(line); out <<- c(out, line) }

# ---------------------------------------------------------------------------
# 1. Was the Northern Cardinal the first and last species each day?
#    Version A uses the same species-days as the first/last visit analysis
#    (more than 10 detections of that species that day).
#    Version B uses every named detection on the kept days, with no minimum.
#    Only days with the cardinal and at least one other species are compared.
#    Ties (same minute) are counted as "not first" to be strict.
# ---------------------------------------------------------------------------
first_last <- function(d, label) {
  on <- d %>% filter(!is.na(first)) %>% group_by(date) %>%
    filter("Northern Cardinal" %in% species, n_distinct(species) >= 2) %>%
    summarise(card = first[species == "Northern Cardinal"],
              others = min(first[species != "Northern Cardinal"]), .groups = "drop")
  ce <- d %>% filter(!is.na(last)) %>% group_by(date) %>%
    filter("Northern Cardinal" %in% species, n_distinct(species) >= 2) %>%
    summarise(card = last[species == "Northern Cardinal"],
              others = max(last[species != "Northern Cardinal"]), .groups = "drop")
  say(label)
  say(sprintf("  Cardinal first: %d of %d days", sum(on$card < on$others), nrow(on)))
  say(sprintf("  Cardinal last:  %d of %d days", sum(ce$card > ce$others), nrow(ce)))
  if (any(on$card >= on$others)) say("  Days not first: ",
    paste(format(on$date[on$card >= on$others]), collapse = ", "))
  if (any(ce$card <= ce$others)) say("  Days not last: ",
    paste(format(ce$date[ce$card <= ce$others]), collapse = ", "))
}

# Version A: the first/last visit data used in the analysis
first_last(R$timing %>% rename(first = onset, last = cessation),
           "A. Species-days with more than 10 detections (as in the first/last visit analysis)")

# Version B: all named detections on kept days, any number per day
sun <- sun_times(R$P$good_days, 36.0740278, -97.0877222)
allv <- R$P$det %>% filter(species %in% R$P$focal) %>%
  inner_join(select(sun, date, solarNoon), by = "date") %>%
  group_by(species, date) %>%
  summarise(first = suppressWarnings(min(date_time[date_time < solarNoon])),
            last  = suppressWarnings(max(date_time[date_time >= solarNoon])), .groups = "drop") %>%
  mutate(first = if_else(is.finite(as.numeric(first)), first, NA),
         last  = if_else(is.finite(as.numeric(last)), last, NA))
first_last(allv, "B. All named detections of the six species on kept days (no minimum)")

# ---------------------------------------------------------------------------
# 2. Does the cloud result hold when any single date is left out?
#    Refits the last-visit model 20 times, each time without one date.
# ---------------------------------------------------------------------------
tw <- R$tm$data %>% filter(!is.na(cessation))
loo <- bind_rows(lapply(sort(unique(tw$date)), function(d) {
  m <- glmmTMB(cessation ~ species + temp_dusk_sc + cloud_pm_sc + (1 | date),
               data = filter(tw, date != d))
  ct <- summary(m)$coefficients$cond
  tibble(left_out = d, estimate = ct["cloud_pm_sc", 1], p = ct["cloud_pm_sc", 4],
         converged = m$sdr$pdHess)
}))
full <- summary(R$tm$cessation)$coefficients$cond["cloud_pm_sc", ]
say("")
say("C. Cloud and last visit, leaving out one date at a time (", nrow(loo), " refits)")
say(sprintf("  Full model: %.1f minutes per 1 SD of cloud index (p = %.4f)", full[1], full[4]))
say(sprintf("  Leave-one-out estimates: %.1f to %.1f minutes", min(loo$estimate), max(loo$estimate)))
say(sprintf("  Largest p value: %.4f (when %s is left out)", max(loo$p), format(loo$left_out[which.max(loo$p)])))
say(sprintf("  All refits converged: %s", all(loo$converged)))

# Same check leaving out each of the cloudy dates all at once is not possible
# (there would be no cloudy dates left), so also report the spread of the index.
u <- distinct(tw, date, cloud_pm)
say("")
say("D. Cloud index values per date (late afternoon)")
say(sprintf("  Dates with index above 0.5: %d; below 0.2: %d; between: %d",
            sum(u$cloud_pm > 0.5), sum(u$cloud_pm < 0.2), sum(u$cloud_pm >= 0.2 & u$cloud_pm <= 0.5)))
say(sprintf("  Highest clear-side value: %.3f; lowest cloudy-side value: %.3f",
            max(u$cloud_pm[u$cloud_pm < 0.5]), min(u$cloud_pm[u$cloud_pm > 0.5])))

writeLines(out, "results/robustness_checks.txt")
write.csv(loo, "results/cloud_leave_one_date_out.csv", row.names = FALSE)
