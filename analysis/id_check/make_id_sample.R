# Draws a random sample of Birdfy events to check by eye against the video.
# Run from this folder. It only reads the original data; it writes one new file.
#   Part A: 60 events chosen completely at random from all named events.
#           Use this part to report overall Birdfy accuracy.
#   Part B: every event of a species named fewer than 5 times (the labels most
#           likely to be wrong), plus daytime events labeled only "Bird", which
#           the analysis drops. Report this part separately.
#   Events labeled only "Bird" or "Animal" are left out of Part A because they
#   name no species. (All night events carry only those two labels.)
suppressMessages({library(dplyr); library(tidyr)})
video_folder <- "../../videos"   # folder holding the dated Birdfy video folders; change if needed
set.seed(20261214)   # fixed, so the same sample comes out every time
raw <- read.csv("../../data/all_detections.csv", colClasses = c(event_id = "character"))
generic <- function(x) all(sub(" \\((fe)?male\\)", "", strsplit(x, "; ")[[1]]) %in% c("Bird", "Animal"))
labeled <- raw %>% filter(species != "")
is_gen  <- sapply(labeled$species, generic)
named <- labeled[!is_gen, ]                       # at least one species name
bird_only <- labeled[is_gen & grepl("Bird", labeled$species) &
                     labeled$time >= "07:00:00" & labeled$time <= "17:30:00", ]
long  <- named %>% separate_rows(species, sep = "; ") %>%
  mutate(sp = sub(" \\((fe)?male\\)", "", species))
rare_sp <- long %>% count(sp) %>% filter(n < 5, !sp %in% c("Bird", "Animal", "Snake", "Squirrel")) %>% pull(sp)
rare_ids <- unique(long$event_id[long$sp %in% rare_sp])
partA <- named %>% sample_n(60) %>% mutate(part = "A_random")
left  <- setdiff(named$event_id, partA$event_id)
b_rare  <- intersect(rare_ids, left)
partB <- bind_rows(
  named %>% filter(event_id %in% b_rare) %>% mutate(part = "B_rare_species"),
  bird_only %>% sample_n(40 - length(b_rare)) %>% mutate(part = "B_bird_only"))
# find any clip already on disk (file names use the local date and time)
clips <- list.files(video_folder, pattern = "\\.mp4$", recursive = TRUE)
key   <- sub("_[^_]*$", "", basename(clips))     # e.g. 2026-11-15_08-36-48
sheet <- bind_rows(partA, partB) %>%
  mutate(stamp = paste0(date, "_", gsub(":", "-", time)),
         video_file = clips[match(stamp, key)],
         video_on_disk = !is.na(video_file),
         true_species = "", birdfy_correct = "", notes = "") %>%
  select(part, event_id, date, time, birdfy_label = species, video_on_disk, video_file,
         true_species, birdfy_correct, notes) %>% arrange(part, date, time)
write.csv(sheet, "id_check_sheet.csv", row.names = FALSE, na = "")
print(count(sheet, part, video_on_disk))
