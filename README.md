# When do winter birds visit a feeder?

This project looks at when birds visited one camera bird feeder in Stillwater, Oklahoma, from November 14 to December 14, 2026. It asks three questions:

1. At what times of day does each species visit?
2. How long after sunrise does each species first visit, and how long before sunset does it last visit?
3. Do temperature, cloud, wind or rain change those visits?

This is a small, one-month study of a single feeder. It measures feeder visits, not song or overall activity, so it describes how birds used this feeder. It does not describe the species in general.

## What is in this repository

| File | What it is |
|---|---|
| `data/all_detections.csv` | Every camera event recorded by the feeder (see below) |
| `analysis/feeder_diel_activity.R` | The main analysis. Run this one. |
| `analysis/feeder_functions.R` | Functions the other scripts use. You do not run it yourself. |
| `analysis/sensitivity_checks.R` | Reruns the analysis with different rules, to see if the results change |
| `analysis/id_check/make_id_sample.R` | Picks 100 events to check by eye against the video |
| `analysis/id_check/score_id_check.R` | Works out how accurate the camera's species names were, once the check is done |

## The bird data

`data/all_detections.csv` has one row per camera event, 4,360 in total. The columns are:

- **event_id**: the camera's ID for the event. It is the event time in UTC, written as year, month, day, hour, minute, second.
- **date** and **time**: local time in Stillwater (US Central time).
- **species**: the species the camera's software named. When there is more than one bird, the names are separated by "; ". Sex is sometimes added, for example "Northern Cardinal (male)". It is blank when no animal was named (906 events). "Bird" and "Animal" mean the software saw something but did not name a species.
- **confidence**: the software's confidence score for each name. It is 80 for every name, so it does not help tell right from wrong IDs.

The species names come from the camera (a Birdfy feeder) and have not yet been checked by a person. Some of them are unlikely for Oklahoma in winter, for example Canyon Towhee and Red Crossbill. The scripts in `analysis/id_check` are for checking a random sample of videos by eye.

The feeder is at 36.0740 N, 97.0877 W.

## Weather data (not included)

The weather data come from the Oklahoma Mesonet, Stillwater station, at 5 minute intervals. Mesonet data have their own terms of use, so they are not included here. To run the analysis, download the 5 minute data for Stillwater for November 11 to December 13, 2026 from https://www.mesonet.org. Save it as `weather/stillwater_5min.csv` with these columns:

`time_CST, temp_F, dewpoint_F, humidity_pct, wind_mph, wind_dir_deg, gust_mph, rain_in, station_pressure_inHg, solar_W_m2`

Here `time_CST` is written like `2026-11-15 07:05`, and `rain_in` is the rain in each 5 minute period.

## How to run it

1. Install R (https://cran.r-project.org) and, if you like, RStudio.
2. Download this repository and add the weather file as described above.
3. Open `analysis/feeder_diel_activity.R` in RStudio. Choose **Session > Set Working Directory > To Source File Location**, then click **Source**. Or, in a terminal, go to the `analysis` folder and type `Rscript feeder_diel_activity.R`.
4. The first time, the script installs the R packages it needs. This can take a few minutes.
5. Results (tables and a figure) are saved in `analysis/results`.

To see whether the results change under different rules, run `sensitivity_checks.R` the same way afterwards.

## What the analysis does

**Which days and species are used.** A day is kept only if the camera never went more than 150 minutes without being triggered between 07:00 and 17:20. That left 22 of 31 days. A species is modeled only if it was named at least 100 times. Six species met this: Northern Cardinal, Blue Jay, House Sparrow, House Finch, Red-winged Blackbird and Carolina Chickadee.

**Time of day.** Each day is split into 1 hour blocks (and, as a check, 30 minute blocks). Each block gets a 1 if the species visited and a 0 if not. A curve made of sine and cosine waves (a "trigonometric GLMM") is fitted to these. This follows Iannarilli et al. (2025) and Gilbert and Dominoni (2025). For each species, three curves are compared by AIC: no daily pattern, one daily peak, and two daily peaks.

**One important change from those papers.** They had many camera sites and allowed each site to differ. This study has one feeder, so the models allow each **day** to differ instead (a random intercept for day).

**First and last visits.** These follow Pease and Gilbert (2025). The first visit is measured in minutes from sunrise, and the last visit in minutes from sunset. Sunrise and sunset come from the R package suncalc. A species is only counted on days when it was detected more than 10 times.

**Weather.** The script tests whether temperature and cloudiness relate to the first and last visits. Cloudiness is estimated by comparing the measured sunlight with the sunlight expected on a clear day; it is an estimate, not a measurement of cloud. It also tests whether the day's temperature changes the shape of the daily curve, and whether wind or rain change the chance of a visit.

## Main results so far

- All six species fit a two peak pattern best, with one peak in the morning and one in the afternoon.
- Northern Cardinals arrived about half an hour before sunrise and left a little after sunset. The other species came later and left earlier.
- On days when the late afternoon was cloudier, the last visit tended to come earlier.
- No clear effect of temperature, wind or rain was found, but 22 days is too few to detect small effects.

These are early results from one feeder over one month. The species names have not yet been checked against the videos.

## References

- Iannarilli, F., Gerber, B. D., Erb, J., & Fieberg, J. R. (2025). A 'how-to' guide for estimating animal diel activity using hierarchical models. *Journal of Animal Ecology*, 94(2), 182-194. https://doi.org/10.1111/1365-2656.14213. Tutorials: https://hms-activity.netlify.app
- Gilbert, N. A., & Dominoni, D. M. (2025). Robust analysis of diel activity patterns. *Journal of Animal Ecology*, 94(2), 172-174. https://doi.org/10.1111/1365-2656.14235. Code: https://github.com/n-a-gilbert/activity_highlight
- Pease, B. S., & Gilbert, N. A. (2025). Light pollution prolongs avian activity. *Science*, 389(6762), 818-821. https://doi.org/10.1126/science.adv9472. Code: https://github.com/BrentPease1/alan
