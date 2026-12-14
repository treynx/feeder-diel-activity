# Diel activity of winter feeder birds, Stillwater OK (version 2)
#
# Methods follow:
#   Iannarilli et al. 2024, J Anim Ecol, doi:10.1111/1365-2656.14213
#     (tutorials: hms-activity.netlify.app; code: github.com/FabiolaIannarilli/HMs_Activity)
#   Gilbert's trigonometric GLMM code: github.com/n-a-gilbert/activity_highlight
#   Pease & Gilbert 2025, Science, doi:10.1126/science.adv9472 (code: github.com/BrentPease1/alan)
#
# ADAPTATION: those studies group by camera site or recording station. This
# study has one feeder, so every random effect here is grouped by DAY.
#
# How to run: in RStudio open this file, choose
#   Session > Set Working Directory > To Source File Location, then click Source.
# Or in Terminal: cd to this folder and run  Rscript feeder_diel_activity.R
# Needs data/all_detections.csv and weather/stillwater_5min.csv (see README).
# Nothing here changes the data. Results go to analysis/results.

needed <- c("dplyr", "tidyr", "ggplot2", "lubridate", "suncalc", "GLMMadaptive", "glmmTMB", "DHARMa")
missing <- needed[!sapply(needed, requireNamespace, quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
source("feeder_functions.R")
dir.create("results", showWarnings = FALSE)

# ---- settings ----
lat <- 36.0740278; lon <- -97.0877222   # the feeder: 36 04' 26.5" N, 97 05' 15.8" W
min_total <- 100     # detections a species needs to be modeled
max_gap   <- 150     # daytime minutes with no triggers before a day is dropped
min_daily <- 11      # first and last visit need more than 10 detections that day
blocks    <- c(30, 60)   # time block lengths in minutes, both are run

# ---- data ----
P <- prep_data(max_gap, min_total)
message("Using ", length(P$good_days), " of ", nrow(P$effort), " days")
write.csv(P$effort %>% mutate(kept = date %in% P$good_days), "results/days_kept.csv", row.names = FALSE)
print(P$det %>% count(species, sort = TRUE), n = 50)
sun <- sun_times(P$good_days, lat, lon)
wx  <- read_weather(lat, lon)

# ---- 1. Daily activity: null vs one peak vs two peak (Tutorial 5) ----
diel <- lapply(blocks, function(b) fit_diel(make_occasions(P, b), P$focal, b))
names(diel) <- blocks
aic_tab  <- bind_rows(lapply(diel, `[[`, "aic"))
diag_tab <- bind_rows(lapply(diel, `[[`, "diag"))
pred_tab <- bind_rows(lapply(diel, `[[`, "pred"))
write.csv(aic_tab,  "results/diel_model_comparison.csv", row.names = FALSE)
write.csv(diag_tab, "results/diel_diagnostics.csv", row.names = FALSE)
write.csv(pred_tab, "results/diel_predictions.csv", row.names = FALSE)
print(aic_tab, n = 50); print(as.data.frame(diag_tab))

# ---- 2. First and last visits (Pease & Gilbert 2025) ----
timing <- onset_cessation(P, sun, min_daily)
write.csv(timing, "results/onset_cessation.csv", row.names = FALSE)
timing_summary <- timing %>% group_by(species) %>%
  summarise(days = n(),
            first_visit_median = median(onset, na.rm = TRUE),
            first_visit_IQR = IQR(onset, na.rm = TRUE),
            last_visit_median = median(cessation, na.rm = TRUE),
            last_visit_IQR = IQR(cessation, na.rm = TRUE))
write.csv(timing_summary, "results/onset_cessation_summary.csv", row.names = FALSE)
print(timing_summary)

# ---- 3a. Weather and first/last visits ----
ddw <- dawn_dusk_weather(wx, sun)
tm <- timing_models(timing, ddw)
print(summary(tm$onset)); print(summary(tm$cessation))
timing_diag <- bind_rows(lapply(c(onset = "onset", cessation = "cessation"), function(k) {
  s <- simulateResiduals(tm[[k]], n = 1000, plot = FALSE)
  ct <- summary(tm[[k]])$coefficients$cond
  w <- grep("temp|cloud", rownames(ct))
  tibble(response = k, n = nobs(tm[[k]]), converged = tm[[k]]$sdr$pdHess,
         term = rownames(ct)[w], estimate_min = ct[w, 1], se = ct[w, 2], p = ct[w, 4],
         DHARMa_uniform_p = testUniformity(s, plot = FALSE)$p.value,
         DHARMa_dispersion_p = testDispersion(s, plot = FALSE)$p.value,
         date_sd = sqrt(VarCorr(tm[[k]])$cond$date[1]))
}))
write.csv(timing_diag, "results/weather_first_last_visit.csv", row.names = FALSE)
print(timing_diag)

# ---- 3b. Weather and the daily pattern (Tutorial 6) ----
shapes <- lapply(blocks, function(b) {
  x <- filter(diag_tab, block == b); setNames(as.list(x$best_model), x$species) })
names(shapes) <- blocks
wx_tab <- bind_rows(lapply(blocks, function(b)
  fit_weather(make_occasions(P, b), block_weather(wx, b), P$focal, shapes[[as.character(b)]], b)))
write.csv(wx_tab, "results/weather_daily_pattern.csv", row.names = FALSE)
print(as.data.frame(wx_tab))

# ---- 4. Figure ----
# Curves from the best model per species, 60 minute blocks (the guide's
# default). Points show the share of kept days with a visit in each hour.
# Grey shading marks night at the middle of the study (Dec 1).
obs <- make_occasions(P, 60) %>% group_by(species, Time) %>%
  summarise(prop = mean(success), .groups = "drop")
mid_sun <- sun_times(as.Date("2026-12-01"), lat, lon)
hr <- function(x) hour(x) + minute(x) / 60
sr <- hr(mid_sun$sunrise); ss <- hr(mid_sun$sunset)
sci <- c("Blue Jay" = "Cyanocitta cristata", "Carolina Chickadee" = "Poecile carolinensis",
         "House Finch" = "Haemorhous mexicanus", "House Sparrow" = "Passer domesticus",
         "Northern Cardinal" = "Cardinalis cardinalis", "Red-winged Blackbird" = "Agelaius phoeniceus")
# panel titles: common name in bold, scientific name in italics (plotmath)
labs_sp <- tibble(species = P$focal) %>%
  mutate(lab = paste0('atop(bold("', species, '"), italic("', sci[species], '"))'))
best60 <- unique(filter(diag_tab, block == 60)$best_model)
model_note <- if (identical(best60, "two_peak"))
  "For every species the two peak model (24 and 12 hour terms) had the lowest AIC, so all curves are from that model." else
  "Curves are from the model with the lowest AIC for each species (see diel_model_comparison.csv)."
hour_lab <- function(x) sprintf("%02d:00", as.integer(x))
fig <- ggplot(filter(pred_tab, block == 60) %>% left_join(labs_sp, by = "species"), aes(hour, fit)) +
  annotate("rect", xmin = 0, xmax = sr, ymin = -Inf, ymax = Inf, fill = "grey90") +
  annotate("rect", xmin = ss, xmax = 24, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_point(data = obs %>% mutate(Time = Time + 0.5) %>% left_join(labs_sp, by = "species"),
             aes(Time, prop), colour = "grey45", size = 1.2) +
  geom_ribbon(aes(ymin = low, ymax = high), fill = "#1e466e", alpha = 0.25) +
  geom_line(colour = "#1e466e", linewidth = 0.9) +
  facet_wrap(~ lab, ncol = 3, labeller = label_parsed) +
  scale_x_continuous(breaks = seq(0, 24, 6), labels = hour_lab, limits = c(0, 24), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Time of day (Central time)",
       y = "Probability of at least one visit in the hour",
       caption = paste0("One feeder, Stillwater OK. ", length(P$good_days), " of ", nrow(P$effort),
                        " camera days (", format(min(P$effort$date), "%b %d"), " to ", format(max(P$effort$date), "%b %d, %Y"),
                        ") passed the gap rule; all fall between ", format(min(P$good_days), "%b %d"),
                        " and ", format(max(P$good_days), "%b %d"), ".\n", model_note,
                        " Random intercept for day.\nLines and bands: model estimate and 95% interval for a typical day. ",
                        "Points: share of days with a visit. Both at the middle of each hour.\n",
                        "Grey: night (sunset to sunrise) on Dec 1.")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.spacing.x = unit(2.6, "lines"), plot.margin = margin(8, 22, 8, 8),
        strip.text = element_text(size = 10.5),
        plot.caption = element_text(hjust = 0, colour = "grey30"))
ggsave("results/figure_diel_activity.png", fig, width = 9.5, height = 6.8, dpi = 300, bg = "white")

saveRDS(list(P = P, diel = diel, timing = timing, tm = tm, wx_tab = wx_tab), "results/all_results.rds")
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
message("Done. See the results folder.")
