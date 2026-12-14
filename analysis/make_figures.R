# Makes the three figures shown in the README, from the saved results of
# feeder_diel_activity.R. Figures are saved in the figures folder.
suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(glmmTMB)})
R <- readRDS("results/all_results.rds")
dir.create("../figures", showWarnings = FALSE)
ink <- "#1e466e"; grey <- "grey55"
base <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.caption = element_text(hjust = 0, colour = "grey30"),
        plot.title.position = "plot", plot.caption.position = "plot",
        strip.text = element_text(face = "bold", size = 11))

# 1. Daily activity curves (made by the main script)
file.copy("results/figure_diel_activity.png", "../figures/1_daily_activity.png", overwrite = TRUE)

# 2. First and last visits relative to sunrise and sunset
tm <- R$timing %>% pivot_longer(c(onset, cessation), values_drop_na = TRUE) %>%
  mutate(name = factor(name, c("onset", "cessation"),
                       c("First visit: minutes after sunrise", "Last visit: minutes after sunset")))
ord <- R$timing %>% group_by(species) %>% summarise(m = median(onset, na.rm = TRUE), d = n()) %>% arrange(desc(m))
tm <- tm %>% left_join(ord, by = "species") %>%
  mutate(lab = factor(paste0(species, " (", d, " days)"), paste0(ord$species, " (", ord$d, " days)")))
med <- tm %>% group_by(lab, name) %>% summarise(value = median(value), .groups = "drop")
f2 <- ggplot(tm, aes(value, lab)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  geom_point(colour = grey, size = 2.2, alpha = 0.7, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_point(data = med, shape = 124, size = 9, colour = ink) +
  facet_grid(. ~ name, scales = "free_x", space = "free_x") +   # same width per minute in both panels
  labs(x = "Minutes (negative = before sunrise or sunset)", y = NULL,
       caption = paste0("Grey dots: one species on one day (days with more than 10 detections of that species).\n",
                        "Blue bar: median. Dashed line: sunrise (left) or sunset (right). Sunrise and sunset from suncalc.")) +
  base + theme(panel.spacing.x = unit(2.5, "lines"))
ggsave("../figures/2_first_last_visits.png", f2, width = 10, height = 4.6, dpi = 200, bg = "white")

# 3. Cloudier late afternoons and the last visit
# Line and band: the model's prediction (glmmTMB, last visit ~ species + dusk
# temperature + cloud + random day), averaged over the six species, at average
# dusk temperature, with a 95% confidence band from the fixed effects.
# Points: each species-day's last visit, shifted by that species' model effect
# so all species sit on the same scale (temperature is not adjusted).
source("feeder_functions.R")
m  <- R$tm$cessation
tw <- R$tm$data %>% filter(!is.na(cessation), !is.na(cloud_pm))
sc <- coef(lm(cloud_pm_sc ~ cloud_pm, data = R$tm$data))          # how cloud_pm was scaled
b  <- fixef(m)$cond; V <- vcov(m)$cond
sp_terms <- grep("^species", names(b), value = TRUE)
sp_eff <- c(0, b[sp_terms]); names(sp_eff) <- c(levels(factor(tw$species))[1], sub("^species", "", sp_terms))
avg_sp <- mean(sp_eff)
tw <- tw %>% mutate(adj = cessation - sp_eff[species] + avg_sp)
grid <- tibble(cloud_pm = seq(min(tw$cloud_pm), max(tw$cloud_pm), length.out = 100))
X <- cbind(1, matrix(1 / length(sp_eff), nrow(grid), length(sp_terms)), 0, sc[1] + sc[2] * grid$cloud_pm)
colnames(X) <- names(b)
X <- X[, names(b)]
grid <- grid %>% mutate(fit = as.vector(X %*% b), se = sqrt(rowSums((X %*% V) * X)),
                        low = fit - 1.96 * se, high = fit + 1.96 * se)
# rain around sunset, from the Mesonet 5 minute data. No date had rain in the
# 3 hours BEFORE sunset, so the point shape marks rain that began within the
# 3 hours AFTER sunset (an approaching storm), and the caption says so.
wx  <- read_weather(36.0740278, -97.0877222)
sun <- sun_times(unique(tw$date), 36.0740278, -97.0877222)
rain_win <- wx %>% inner_join(select(sun, date, sunset), by = "date") %>%
  group_by(date) %>%
  summarise(before = sum(rain_in[date_time > sunset - hours(3) & date_time <= sunset], na.rm = TRUE) > 0,
            after  = sum(rain_in[date_time > sunset & date_time <= sunset + hours(3)], na.rm = TRUE) > 0,
            .groups = "drop")
n_before <- sum(rain_win$before)
tw <- tw %>% left_join(rain_win, by = "date") %>%
  mutate(rain = factor(ifelse(after, "Rain began within 3 hours after sunset", "No rain within 3 hours after sunset"),
                       c("No rain within 3 hours after sunset", "Rain began within 3 hours after sunset")))
u <- distinct(tw, date, cloud_pm, rain)
ct <- summary(m)$coefficients$cond
gap_lo <- max(u$cloud_pm[u$cloud_pm < 0.5]); gap_hi <- min(u$cloud_pm[u$cloud_pm > 0.5])
f3 <- ggplot(tw, aes(cloud_pm, adj)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_ribbon(data = grid, aes(cloud_pm, ymin = low, ymax = high), inherit.aes = FALSE,
              fill = ink, alpha = 0.2) +
  geom_line(data = grid, aes(cloud_pm, fit), colour = ink, linewidth = 1) +
  geom_point(aes(shape = rain), colour = "grey35", size = 2.4, alpha = 0.8, stroke = 0.9) +
  scale_shape_manual(values = c(16, 2), name = NULL) +
  scale_x_continuous(limits = c(0, 0.9), breaks = seq(0, 0.8, 0.2)) +
  labs(x = "Cloud index for the 3 hours before sunset (0 = clear, 1 = fully overcast)",
       y = "Last visit, minutes after sunset\n(adjusted for species)",
       caption = paste0(
         "Each point is one species on one day (", nrow(tw), " species-days, ", n_distinct(tw$date), " dates, 6 species). ",
         "Dashed line: sunset.\n",
         "Line and band: model estimate and 95% confidence band, averaged over species, at average dusk temperature.\n",
         "About ", round(abs(ct["cloud_pm_sc", 1])), " minutes earlier per 0.31 rise in the index (p = ", signif(ct["cloud_pm_sc", 4], 1), "). ",
         "No dates had a cloud index between about ", sprintf("%.2f", gap_lo), " and ", sprintf("%.1f", gap_hi), ",\n",
         "so the line joins ", sum(u$cloud_pm < 0.5), " clear dates to ", sum(u$cloud_pm > 0.5), " cloudy dates. ",
         "The cloud index is estimated from solar radiation, not measured cloud.\n",
         if (n_before == 0) "No date had rain in the 3 hours before sunset." else paste(n_before, "dates had rain in the 3 hours before sunset."))) +
  base + theme(panel.grid.major.y = element_line(colour = "grey92"), legend.position = "top",
               legend.justification = "left")
ggsave("../figures/3_cloud_last_visit.png", f3, width = 8.5, height = 6, dpi = 200, bg = "white")
cat("Rain before sunset:", n_before, " Rain after sunset dates:", format(u$date[u$rain != levels(u$rain)[1]]), "\n")
cat("Cloudy dates:", format(u$date[u$cloud_pm > 0.5]), "\n")
message("Figures saved in ../figures")
