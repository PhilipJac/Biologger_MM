
##################################
##
## Jacobson et al. First use of ##
##
##################################

## Script: 3_Statistical_analyses_tt_methods_manus.R
## This script reads in data generated from script 2_analysis_tt_methods_manus.R and includes all statistical tests of the manuscript

#rm(list = ls()) #clear workspace

## Install needed packages:

# install.packages(c("dplyr",
#                    "tidyr",
#                    "readr",
#                    "TOSTER",
#                    "glmmTMB",
#                    "emmeans",
#                    "DHARMa"))

## Load needed packages:
library(tidyverse)
library(readr)
library(TOSTER)
library(glmmTMB)
library(emmeans)
library(DHARMa)

#####

outputdir <- file.path("output")

timezone = "Europe/Berlin" # Assign timezone manually to each POSIXct object in the data to ensure consistency and avoid that one datetime is listed as CEST and another as UTC


## GLM model assessing factors explaining variation in QI=0.

### LOAD DATA
d.heartrate = read.csv(file.path(outputdir, "heartrate_data.csv")) %>%
  mutate(datetime = as.POSIXct(datetime, tz = timezone, format = "%Y-%m-%d %H:%M:%S")) %>%
  filter(!is.na(datetime),
        !(location == "Control" & tagnr %in% c(633, 635, 643))
        ) %>%
  distinct() %>%
  mutate(location = recode_values(
          location,
          "Control" ~ "1",
          "Glan" ~ "2A",
          "Glan2" ~ "2B",
          "Vanern" ~ "3A",
          "Vanern2" ~ "3B"))

# We want to know if tagging event, surgeon, eel size and/or biologger placement contribute to explain observed differences in QI=0 proportions

Model_heart_rate<-d.heartrate |> 
  select(date, hr, qi, tagnr, location, corf, temperature)

head(Model_heart_rate) # Combine with eel size data (length and/or weight)

sort(unique(Model_heart_rate$location))

## Summarise the data per ind:

Model_heart_rate_summary <- Model_heart_rate |> 
  group_by(tagnr, location) |> 
  summarise(QI0 = sum(qi == 0, na.rm = TRUE),
            total_recordings = sum(!is.na(qi)),
            proportion_QI0 = QI0 / total_recordings,
            .groups = "drop")

head(Model_heart_rate_summary)

### Add tagging data:
d.tagging <- read.csv2(file = file.path(outputdir, "tagging_data_cleaned.csv"), fileEncoding="Latin1", sep=";") |>
  filter(!surgeon %in% c("Birgitta+Andreas", "Philip"),
         !(is.na(surgeon) & location == "Vanern2"), # Filter out one eel that never woke up after surgery
         !(location == "Control" & biologger_nr %in% c(633, 635, 643)) # filter out dead and sick eel from control
        ) 
head(d.tagging)
tail(d.tagging)
str(d.tagging)

## Based on meassurement after freeze and thaw individuals:

d.tagging_summary<-d.tagging %>%
  separate(datum, into = c("Year", "Month", "Day"), sep = "-", remove = FALSE) %>%
  select(location, Year, Month, lenght, weight, biologger_nr, surgeon)

head(d.tagging_summary)

d.tagging_summary|> 
  distinct(location, Year, Month) |> 
  arrange(location, Year, Month)

## Fix format for merging:

head(Model_heart_rate_summary)
head(d.tagging_summary)
sort(unique(d.tagging_summary$surgeon))

## Change location to tagging event
d.tagging_summary<-d.tagging_summary |>            
                     mutate(location_name=location, 
                            location = case_match(location_name,
                                       "Control" ~ "1",
                                       "Glan" ~ "2A",
                                       "Glan2" ~ "2B",
                                       "Vanern" ~ "3A",
                                       "Vanern2" ~ "3B"),
                            tagnr=biologger_nr) |> 
   mutate(
    surgeon_code = case_when(
      surgeon == "Andreas EkstrÃ¶m" ~ "1",
      surgeon == "Elin MyrenÃ¥s" ~ "3",
      surgeon == "Andreas" ~ "1",
      surgeon == "Elin" ~ "3",
      surgeon == "Birgitta Jacobson" ~ "2",
      surgeon == "Birgitta" ~ "2",
      surgeon == "Albin" ~ "4",
      surgeon == "John" ~ "5",
      TRUE ~ surgeon))
                             
head(d.tagging_summary)
sort(unique(d.tagging_summary$surgeon_code))
## Check so that the enncoding worked:

d.tagging_summary %>%
  distinct(surgeon, surgeon_code) %>%
  arrange(surgeon_code, surgeon)

d.tagging_summary %>%
  count(surgeon, surgeon_code) %>%
  arrange(surgeon_code, surgeon)

head(Model_heart_rate_summary)


## Merge the data:
model_data <- Model_heart_rate_summary |> 
  left_join(d.tagging_summary,
    by = c("tagnr", "location"))

head(model_data) # Works!

## Check the data: 

d.heartrate %>%
  group_by(location) %>%
  summarise(
    QI0 = sum(qi == 0, na.rm = TRUE),
    total = sum(!is.na(qi)),
    proportion_QI0 = QI0 / total,
    .groups = "drop"
  )

model_data %>%
  group_by(location) %>%
  summarise(
    n_eels = n(),
    QI0 = sum(QI0),
    total_recordings = sum(total_recordings),
    pooled_proportion = QI0 / total_recordings,
    mean_eel_proportion = mean(proportion_QI0),
    .groups = "drop"
  )

d.heartrate %>%
  distinct(tagnr, location) %>%
  summarise(n_eels_original = n())

model_data %>%
  summarise(n_eels_model = n())

model_data %>%
  count(location, name = "n_eels_model")

## crate a unique code for each tag and event:

model_data <- model_data |> 
  mutate(fish_event_id = paste(tagnr, location, sep = "_"))

model_data |> 
  count(fish_event_id) |> 
  filter(n > 1) # Good, no duplicates

## Additional data checks:

model_data |> 
  count(location_name, Year, Month) # some NA, needs to be removed.

model_data<-na.omit(model_data)

model_data |> 
  count(location_name, Year, Month)

# Surgeon:
model_data |> 
  count(location_name, Year, Month, surgeon_code)

table(model_data$surgeon_code, model_data$location_name) # SO, surgeon nr 4 only did surgey at one tagging event

##
summary(model_data$proportion_QI0)

### The loggers that Birgitta implanted was implanted wrongly, with the eounded side away from the heart. This was for the tagging in 2023:

model_data<-model_data |> 
  mutate(Tag_placement=ifelse(surgeon_code==2 & Year==2023, "Wrong", "Correct"))

model_data |> 
  group_by(surgeon,surgeon_code, location_name, Tag_placement) |> 
  summarise(n_distinct(tagnr))

# Now, the data is combined and fixed:
head(model_data)

model_data |> 
  summarise(
    n = n(),
    min_total = min(total_recordings, na.rm = TRUE),
    max_total = max(total_recordings, na.rm = TRUE),
    min_QI0 = min(QI0, na.rm = TRUE),
    max_QI0 = max(QI0, na.rm = TRUE),
    n_zero_total = sum(total_recordings == 0, na.rm = TRUE),
    n_QI0_gt_total = sum(QI0 > total_recordings, na.rm = TRUE),
    n_missing_QI0 = sum(is.na(QI0)),
    n_missing_total = sum(is.na(total_recordings))
  )

model_data <- model_data |> 
  mutate(
    length_c = lenght - mean(lenght, na.rm = TRUE)
  )
summary(model_data$length_c) # Looks good:

model_data <- model_data |> 
  mutate(
    weight_c = weight - mean(weight, na.rm = TRUE)
  )

summary(model_data$weight_c)

head(model_data)

# Fix structure:

model_data <- model_data |> 
  mutate(location = factor(location,
                           levels = c("1", "2A", "2B", "3A", "3B")),
         surgeon_code = factor(surgeon_code))


## Fit the model, start with a simple one wiht only location:

m1 <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location),
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m1) # Sign. diff between tagging events.

## add Surgeon:

m2 <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) +
    factor(surgeon_code),
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m2) # some sig. diff between surgeons

## Add eel weight:

m3w <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) +
    factor(surgeon_code) +
    weight_c,
   family = betabinomial(link = "logit"),
  data = model_data)

summary(m3w) #Does not seem to be any effect of eel weight

## add eel length instead:

m3l <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) +
    factor(surgeon_code) +
    length_c,
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m3l) # Noe effect of length here either (not suprising given thath weight and length correlate in fish).

# m2 with interaction.

m2_int <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) *
    factor(surgeon_code),
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m2_int)

# what if we include placement of the biologger?:

m4_int<- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) +
    factor(surgeon_code) *
    factor(Tag_placement),
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m4_int)

m4<- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) +
    factor(surgeon_code) +
    factor(Tag_placement),
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m4)

## Create a NULL-model:

m0 <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~ 1,
  family = betabinomial(link = "logit"),
  data = model_data
)

# Model selection:

AIC(m0, m1, m2, m2_int, m3w, m3l, m4) # m2 and m4 have the lowest AIC:

## Test against a NULL model:

## Assess model diff using anova:

anova(m0, m1)       # Does adding tagging event improve the NULL-model? -Yes!
anova(m1, m2)       # Does surgeon improve m1? - Yes!
anova(m2, m3w)      # Does weight improve m2? - No!
anova(m2, m3l)      # Does length improve m2? - No!
anova(m2, m2_int)   # Does location × surgeon improve m2? No!
anova(m2, m4)       # Does tag placement (wrong/correct) improve m2? No, not significantly!

# Final model according to model selection: 

m_final <- glmmTMB(
  cbind(QI0, total_recordings - QI0) ~
    factor(location) +
    factor(surgeon_code),
  family = betabinomial(link = "logit"),
  data = model_data)

summary(m_final)

## Evalute the model:

# Location:
emmeans(m_final, ~ location,
       type = "response")

pairs(emmeans(m_final, ~ location),
  adjust = "tukey", type="response")

# Surgeon:
emmeans(m_final, ~ surgeon_code,
        type = "response")

pairs(emmeans(m_final, ~ surgeon_code),
  adjust = "tukey", type="response")

### Model diagnostics:

set.seed(12345)

res <- simulateResiduals(m_final)
plot(res)

testDispersion(res)
testOutliers(res)
testUniformity(res)

### TOSTER test for assessing wether biologger and temperature logger meassures are equal or not

## TOSTER TEST:
d.temperature_mean = read_delim(file.path(outputdir, "temperature_difference.tsv")) %>%
  mutate(
      location = case_match(
        location,
        "Control" ~ "1",
        "Glan" ~ "2A",
        "Glan2" ~ "2B",
        "Vanern" ~ "3A",
        "Vanern2" ~ "3B"))


### two one-sided tests (TOST) procedure with an equivalence margin of ±0.1 °C
TOSTER::t_TOST(x = d.temperature_mean$biologger,
               y = d.temperature_mean$external,
               paired = TRUE,
               eqb = 0.1,
               alpha = 0.05)