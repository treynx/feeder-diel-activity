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
  facet_wrap(~ name, scales = "free_x") +
  labs(x = "Minutes (negative = before sunrise or sunset)", y = NULL,
       caption = paste0("Grey dots: one species on one day (days with more than 10 detections of that species).\n",
                        "Blue bar: median. Dashed line: sunrise (left) or sunset (right). Sunrise and sunset from suncalc.")) +
  base + theme(panel.spacing.x = unit(2.5, "lines"))
ggsave("../figures/2_first_last_visits.png", f2, width = 9, height = 4.6, dpi = 200, bg = "white")

# 3. Cloudier late afternoons and the last visit
tw <- R$tm$data %>% filter(!is.na(cessation), !is.na(cloud_pm)) %>%
  group_by(species) %>% mutate(rel = cessation - mean(cessation)) %>% ungroup()
ct <- summary(R$tm$cessation)$coefficients$cond
slope <- ct["cloud_pm_sc", 1] / sd(unique(tw[, c("date", "cloud_pm")])$cloud_pm)  # minutes per 1.0 of the index
x0 <- mean(tw$cloud_pm)
line <- tibble(cloud_pm = range(tw$cloud_pm)) %>% mutate(rel = slope * (cloud_pm - x0))
f3 <- ggplot(tw, aes(cloud_pm, rel)) +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_point(colour = grey, size = 2.2, alpha = 0.75) +
  geom_line(data = line, colour = ink, linewidth = 1) +
  scale_x_continuous(limits = c(0, 0.9), breaks = seq(0, 0.8, 0.2)) +
  labs(x = "Cloud index for the 3 hours before sunset (0 = clear, 1 = fully overcast)",
       y = "Last visit, minutes earlier (-) or later (+)\nthan that species' average",
       caption = paste0("Each dot is one species on one day (70 species-days, 20 dates, 6 species).\n",
                        "Line: model estimate, about ", round(abs(ct["cloud_pm_sc", 1])), " minutes earlier per 0.31 rise in the index (p = ",
                        signif(ct["cloud_pm_sc", 4], 1), ").\nThe cloud index is estimated from solar radiation, not measured cloud.")) +
  base + theme(panel.grid.major.y = element_line(colour = "grey92"))
ggsave("../figures/3_cloud_last_visit.png", f3, width = 8, height = 5.3, dpi = 200, bg = "white")
message("Figures saved in ../figures")
