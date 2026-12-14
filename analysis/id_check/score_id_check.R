# Scores the hand check of Birdfy species IDs.
# Fill in id_check_sheet.csv first (a copy is fine; change the file name below):
#   true_species   : what you see in the video, species separated by "; "
#                    (write "none" if no bird, "unknown" if you cannot tell)
#   birdfy_correct : yes = every species Birdfy named is right and none is missing
#                    partly = some right, some wrong or missing
#                    no = none right
#                    cannot_tell = video too poor to judge (left out of the rates)
# Then run this file from this folder.
suppressMessages({library(dplyr); library(tidyr)})
s <- read.csv("id_check_sheet.csv", colClasses = "character") %>%
  mutate(birdfy_correct = tolower(trimws(birdfy_correct)))
if (all(s$birdfy_correct == "")) stop("The sheet has not been filled in yet.")

# Wilson 95% interval for a proportion
wilson <- function(k, n) { if (n == 0) return(c(NA, NA)); p <- k / n; z <- 1.96
  c((p + z^2/(2*n) - z*sqrt(p*(1-p)/n + z^2/(4*n^2))) / (1 + z^2/n),
    (p + z^2/(2*n) + z*sqrt(p*(1-p)/n + z^2/(4*n^2))) / (1 + z^2/n)) }

judged <- s %>% filter(birdfy_correct %in% c("yes", "partly", "no"))
cat("Clips judged:", nrow(judged), "of", nrow(s),
    "(", sum(s$birdfy_correct == "cannot_tell"), "could not be judged )\n\n")

# Part A is a simple random sample, so it estimates overall accuracy
a <- filter(judged, part == "A_random"); k <- sum(a$birdfy_correct == "yes")
ci <- wilson(k, nrow(a))
cat(sprintf("Part A (random sample): fully correct in %d of %d clips = %.0f%% (95%% interval %.0f%% to %.0f%%)\n",
            k, nrow(a), 100 * k / nrow(a), 100 * ci[1], 100 * ci[2]))

# Per named species, across all parts: how often each Birdfy label was right
lab <- judged %>%
  separate_rows(birdfy_label, sep = "; ") %>%
  mutate(label = sub(" \\((fe)?male\\)", "", birdfy_label),
         truth = lapply(strsplit(true_species, "; "), function(x) sub(" \\((fe)?male\\)", "", trimws(x))),
         label_right = mapply(function(l, t) l %in% t, label, truth)) %>%
  filter(!label %in% c("Bird", "Animal")) %>%
  group_by(label) %>% summarise(times_named = n(), right = sum(label_right), .groups = "drop") %>%
  arrange(desc(times_named))
cat("\nEach Birdfy species label, all parts (Part B targets rare labels on purpose,\n",
    "so do not combine these into one overall rate):\n")
print(as.data.frame(lab))

b <- filter(judged, part == "B_bird_only")
cat("\nEvents labeled only 'Bird' (dropped from the analysis): true species seen\n")
print(sort(table(unlist(strsplit(b$true_species, "; "))), decreasing = TRUE))
write.csv(lab, "id_check_results_by_label.csv", row.names = FALSE)
