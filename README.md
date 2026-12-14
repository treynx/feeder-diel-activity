# When do winter birds visit a feeder?

A one-month trial using a camera bird feeder in Stillwater, Oklahoma. The camera ran from the evening of November 14 to December 14, 2026 (31 calendar days). After dropping days with long recording gaps, 22 days were analyzed, all between November 15 and December 13. The aim was to try published methods for studying bird activity through the day on my own data, and to see what a single feeder can and cannot show.

**In short:** all six common species visited in two waves, one in the morning and one in the afternoon. Northern Cardinals were the first to arrive and the last to leave on almost every day. Last visits tended to come earlier on cloudy afternoons, which often came just before evening rain. No clear effect of temperature was found. These are early results from one feeder over 22 analyzed days, and the camera's species names have not yet been checked by eye.

## The data

- **Camera:** one Birdfy camera feeder at 36.0740 N, 97.0877 W. It recorded 4,360 events, and its software named the species in each. The data are in [`data/all_detections.csv`](data/all_detections.csv).
- **Days used:** 22 of 31 calendar days. The 31 days run from November 14 to December 14, 2026. A day was kept only if the camera never went more than 150 minutes without a trigger between 07:00 and 17:20. This dropped the two partial days at the start and end (recording began at 19:00 on November 14, and December 14 was cut short), November 29 (no recordings at all), and six other days with long gaps. The 22 kept days all fall between November 15 and December 13.
- **Species studied:** the six with at least 100 detections: Northern Cardinal, Blue Jay, House Sparrow, House Finch, Red-winged Blackbird and Carolina Chickadee.
- **Weather:** Oklahoma Mesonet, Stillwater station, 5 minute readings.

## Finding 1: visits come in two waves

![Daily activity curves for six species](figures/1_daily_activity.png)

For each species I compared three models of activity through the day: no pattern, one daily peak, and two daily peaks. **The two peak model was clearly best for all six species.** It beat the one peak model by at least 19 AIC points.

| Species | Morning peak | Afternoon peak | Midday dip |
|---|---|---|---|
| Blue Jay | 08:30 | 15:15 | deep |
| Red-winged Blackbird | 08:25 | 15:20 | deep |
| Northern Cardinal | 08:30 | 15:50 | moderate |
| Carolina Chickadee | 08:50 | 15:10 | moderate |
| House Finch | 09:20 | 14:40 | shallow |
| House Sparrow | 09:20 | 14:30 | shallow |

The pattern was the same whether the day was split into 1 hour or 30 minute blocks; peak times moved by 35 minutes at most.

## Finding 2: cardinals are first and last

![First and last visits relative to sunrise and sunset](figures/2_first_last_visits.png)

**Northern Cardinals** usually arrived about **29 minutes before sunrise** and made their last visit about **16 minutes after sunset** (medians over 20 days). On days when at least one other species could be compared, the cardinal was the first species at the feeder on **15 of 16 days** and the last on **15 of 15 days**. These counts use the same species-days as the graph (days with more than 10 detections of a species). Counting every detection with no minimum gives 20 of 21 days first and 19 of 20 days last.

The medians for the other species were:

| Species | First visit | Last visit |
|---|---|---|
| Blue Jay | 18 min after sunrise | 72 min before sunset |
| Red-winged Blackbird | 21 min after sunrise | 80 min before sunset |
| House Sparrow | 34 min after sunrise | 80 min before sunset |
| House Finch | 83 min after sunrise | 96 min before sunset |
| Carolina Chickadee | 175 min after sunrise | 53 min before sunset |

Carolina Chickadee had only 5 usable days, so its numbers are rough. The other species had 10 to 14 days each.

## Finding 3: earlier last visits on cloudy afternoons

![Cloud index and last visit](figures/3_cloud_last_visit.png)

On days with cloudier late afternoons, birds made their last visit earlier: about **15 minutes earlier** for each 0.31 step up in the cloud index (p = 0.001). All six species leaned the same way. When the model was refitted 20 times, each time leaving out one date, the estimate stayed between 13 and 18 minutes earlier, and the largest p value was 0.015 (script: `analysis/robustness_checks.R`).

This needs care, for three reasons:

- **The cloud index is an estimate.** It comes from sunlight measurements, not direct observations of cloud.
- **The days split into two groups.** No date had a cloud index between about 0.12 and 0.6. So the result rests on comparing **5 cloudy dates** with 15 clear ones. It is not a smooth trend.
- **Rain may be part of it.** No date had rain in the 3 hours before sunset. But on **4 of the 5 cloudy dates, rain began within 3 hours after sunset**. Three of the clear dates also had rain after sunset. Still, most cloudy afternoons came just before evening storms, so the earlier last visits may reflect approaching bad weather and not cloud alone.

## Finding 4: no clear effect of temperature, wind or rain

- **Temperature and timing.** I tested whether cold days changed *when* birds visited, by letting the day's temperature reshape the daily curve. This did not improve the model for any species.
- **Temperature, wind and rain on how often birds visited.** No consistent effect was found.

With only 22 days, this means no effect was detected. It does not mean there is none.

## How it was done

- **Daily activity curves.** These are trigonometric generalized linear mixed models (GLMMs), fitted in R with GLMMadaptive. They follow the guide by Iannarilli et al. (2025) and the example code of Gilbert and Dominoni (2025). Each 1 hour block of each day was scored 1 if the species visited and 0 if not.
- **An adaptation.** Those studies used many camera sites and let each site differ. This study has only one feeder, so the models let each **day** differ instead (a random intercept for day).
- **First and last visits.** These follow the definitions of Pease and Gilbert (2025). Sunrise and sunset times come from the R package suncalc.
- **Checks.** Every model converged. A second package (glmmTMB) gave the same answers, and residual checks with DHARMa found no problems.
- **Sensitivity.** I re-ran everything under different rules: other cutoffs for dropping days, other species and detection thresholds, a different location for sunrise, and 30 minute blocks. The main findings did not change.

## Limits

- **One feeder, one month, 22 analyzed days.** The results describe this feeder in late fall, not the species in general.
- **Feeder visits, not song or overall activity.** A bird may be active nearby without coming to the feeder.
- **Species names come from the camera's software and have not been checked yet.** Every name has the same confidence score (80), and a few names are unlikely for Oklahoma in winter, such as Canyon Towhee and Red Crossbill. A hand check of 100 videos is planned.
- **Some days were dropped** because of long gaps between triggers. A quiet day may sometimes mean few birds rather than a camera problem.
- **The curves are smooth**, so they rise and fall a little more gently than the real visits at dawn and dusk.
- **Nothing here** says anything about light pollution or about change across seasons.

## Files

- `data/all_detections.csv`: every camera event (event ID, local date and time, species named, confidence)
- `analysis/`: the R scripts used for the models, the checks and the figures (`robustness_checks.R` checks the cardinal counts and the leave-one-date-out result)
- `figures/`: the graphs shown above

The weather data are not included, because the Oklahoma Mesonet has its own terms of use.

## References

- Iannarilli, F., Gerber, B. D., Erb, J., & Fieberg, J. R. (2025). A 'how-to' guide for estimating animal diel activity using hierarchical models. *Journal of Animal Ecology*, 94(2), 182-194. https://doi.org/10.1111/1365-2656.14213
- Gilbert, N. A., & Dominoni, D. M. (2025). Robust analysis of diel activity patterns. *Journal of Animal Ecology*, 94(2), 172-174. https://doi.org/10.1111/1365-2656.14235
- Pease, B. S., & Gilbert, N. A. (2025). Light pollution prolongs avian activity. *Science*, 389(6762), 818-821. https://doi.org/10.1126/science.adv9472
