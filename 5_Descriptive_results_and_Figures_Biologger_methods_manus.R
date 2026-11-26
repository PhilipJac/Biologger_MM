##################################
##
## Jacobson et al. First use of ##
##
##################################

## Script: 3_figures_methods_manus.R
## This script reads in data generated from script 2_analysis_tt_methods_manus.R and genereates the figures of the manuscript.

#rm(list = ls()) #clear workspace

#install.packages(c("TOSTER",
#                  "ggpubr")) # Additional package not installed in Script 2_analysis_tt_methods.R

## Install needed packages:
# install.packages(c("tidyverse",
#                    "tidytext",
#                    "lubridate"))

## Load needed packages:
library(tidyverse)
library(tidytext)
library(lubridate)


### OPTIONS
timezone = "Europe/Berlin" # Assign timezone manually to each POSIXct object in the data to ensure consistency and avoid that one datetime is listed as CEST and another as UTC
outputdir <- file.path("output")
fig_dir <- file.path("Manuscript_Figures")
if (!dir.exists(fig_dir)) {
    dir.create(fig_dir)
}

#Set a theme for the plots
theme.parms = list(
  width = 8, # panel width in cm
  doublewidth = 16,
  height = 8,
  doubleheight = 16,
  thick = 1, # thick line
  thin = 0.25, # thin line
  vthin = 0.1, # very thin line
  axistext = 8,
  axistitle = 10,
  legendtext = 8,
  legendtitle = 8,
  plottitle = 12,
  key = 0.5 #Legend key size
)
mytheme = function(theme.parms){ #custom theme for ggplot
  theme_bw() + theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
                     axis.text.x = element_text(size=theme.parms$axistext, color = "black"),
                     axis.text.y = element_text(size=theme.parms$axistext, color = "black"),
                     axis.title.x = element_text(size=theme.parms$axistitle),
                     axis.title.y = element_text(size=theme.parms$axistitle),
                     legend.text = element_text(size=theme.parms$legendtext),
                     legend.title = element_text(size=theme.parms$legendtitle),
                     legend.key.size = unit(theme.parms$key, "line"),
                     plot.title = element_text(size = theme.parms$plottitle, face = "bold"),
                     plot.margin = unit(c(0.5, 1, 0.5, 0.5), "lines"),
                     legend.position = c(0.15, 0.85)
  )
}

### LOAD DATA from script 2_analysis_tt_method_manus.R

## Pilot trial data:

## Fig. 1 - Pilot trial ECG data:

d.hat_raw_pilot <- read.csv(
  file.path(outputdir, "hat_raw_pilot.csv")
) %>%
  mutate(datetime = as.POSIXct(
    datetime,
    tz = timezone,
    format = "%Y-%m-%d %H:%M:%OS"
  ))

head(d.hat_raw_pilot)

## Create Figure 1:

# Create time in milliseconds relative to the first measurement
d.hat_raw_pilot = d.hat_raw_pilot %>%
  group_by(tagnr, location) %>%
  mutate(time_ms = as.numeric(
    difftime(datetime, first(datetime), units = "secs")
  ) * 1000) %>%
  ungroup()

## Plot Fig_1

Fig_1<-d.hat_raw_pilot %>%
   mutate(trial_label = case_when(
    location == "MHL1024 - run 1" ~
      "Trial 1, 150 Hz, Normal Sensitivity",
    location == "MHL1024 - run 2" ~
      "Trial 2, 125 Hz, Normal Sensitivity",
    location == "MHL1060 - run 1" ~
      "Trial 1, 150 Hz, High Sensitivity",
    location == "MHL1060 - run 2" ~
      "Trial 2, 125 Hz, High Sensitivity",
    TRUE ~ NA_character_
  )) |> 
    mutate(trial_label = factor(trial_label,
    levels = c(
      "Trial 1, 150 Hz, Normal Sensitivity",
      "Trial 1, 150 Hz, High Sensitivity",
      "Trial 2, 125 Hz, Normal Sensitivity",
      "Trial 2, 125 Hz, High Sensitivity"
    )
  )) |> 
  group_by(tagnr, location) %>%
  filter(time_ms >= 4000, time_ms <= 120000) |> 
  ungroup() |> 
ggplot(aes(x = time_ms/1000, y = voltage,
           group = interaction(tagnr, location))) +
  geom_line() +
  facet_wrap(~ trial_label , scales = "free_x") +
  labs(x = "Time (seconds)",
       y = "Bin ECG")+
  theme_bw()+
  theme(strip.background = element_rect(fill = "white", colour = "black"),
        strip.text = element_text(colour = "black"))+
  ylim(300, 700)

Fig_1

## Save the plot:

 ggsave(filename = "Manuscript_Figures/Fig_1.png",
         plot = Fig_1,
         device = "png",
         width = theme.parms$width*1.5,
         height = theme.parms$height,
         units = "cm")  


####################

## LOAD Trap and trasnport and control sites data:

d.heartrate = read.csv(file.path(outputdir, "heartrate_data.csv")) %>%
  mutate(datetime = as.POSIXct(datetime, tz = timezone, format = "%Y-%m-%d %H:%M:%S")) %>%
  filter(!is.na(datetime),
        !(location == "Control" & tagnr %in% c(633, 635, 643))
  ) %>%
  distinct() %>%
  mutate(location = case_match(
          location,
          "Control" ~ "1",
          "Glan" ~ "2A",
          "Glan2" ~ "2B",
          "Vanern" ~ "3A",
          "Vanern2" ~ "3B"
  ))

head(d.heartrate)

d.heartrate_filtered = read_delim(file.path(outputdir, "heartrate_filtered.tsv")) %>%
  # re-order the filter levels
  mutate(
    filter_level = factor(
      filter_level,
      levels = c(
        "QI = 0-3",
        "QI = 0-2",
        "QI = 0-1",
        "QI = 0",
        "QI = 0 + HRV",
        "QI = 0 + HRV + MAD < 3"
      )
    ),
    location = case_match(
      location,
      "Control" ~ "1",
      "Glan" ~ "2A",
      "Glan2" ~ "2B",
      "Vanern" ~ "3A",
      "Vanern2" ~ "3B"
    )
  )

head(d.heartrate_filtered)


d.quality_surgery = read_delim(file.path(outputdir, "quality_surgery.tsv")) %>%
  mutate(
    location = case_match(
      location,
      "Control" ~ "1",
      "Glan" ~ "2A",
      "Glan2" ~ "2B",
      "Vanern" ~ "3A",
      "Vanern2" ~ "3B"
    )
  )

head(d.quality_surgery)


###############################################

## Fig. 2 and reported proportions of each QI per tagging event:

proportion_QI_per_site<-d.heartrate %>% 
  group_by(location, qi) %>% 
   summarise(Number_of_obs=n()) %>% 
   group_by(location) %>% 
  mutate(Sum_all_location=sum(Number_of_obs), # Calculate the total amount of ECG per location
         Proportion_ECG=Number_of_obs/Sum_all_location) %>%  # Calculate the proportion per QI and location
  ungroup() %>% 
  mutate(All_Observations=sum(Number_of_obs)) %>% # Should be 194967 
  mutate(location = factor(location, levels = c("1", "2A", "2B", "3A", "3B"))) # For the facet order

# Proportion of QI=0 per event
  proportion_QI_per_site |> 
    filter(qi==0) # Show the QI=0 proportions

# Most common QI in total:
proportion_QI_per_site %>%
  group_by(qi) %>%
  summarise(Total_obs = sum(Number_of_obs),
            Proportion = Total_obs / first(All_Observations)) %>%
  arrange(desc(Total_obs))

## Figure 2:

Fig_2 = d.heartrate %>% 
  group_by(location, qi) %>% 
   summarise(Number_of_obs=n()) %>% 
   group_by(location) %>% 
  mutate(Sum_all_location=sum(Number_of_obs), # Calculate the total amount of ECG per location
         Proportion_ECG=Number_of_obs/Sum_all_location) %>%  # Calculate the proportion per QI and location
  ungroup() %>% 
  mutate(All_Observations=sum(Number_of_obs)) %>% # Should be 245049 (same as the number of observation (rows) in d.heartrate.No.NA)
  mutate(location = factor(location, levels = c("1", "2A", "2B", "3A", "3B"))) %>% # For the facet order
ggplot(., aes(x=location, y=Proportion_ECG, fill=fct_rev(as.factor(qi))))+
   geom_bar(stat='identity', position = "stack", colour="black")+
  ylab("Proportion of heart rate recordings")+
  xlab("Tagging event")+
 # annotate("text", x = 0.7, y=1.05, label="(B)", size=6)+
  labs(fill="Quality index (QI)")+
  theme_classic()+
  theme(axis.text = element_text(size = 10),
        axis.title = element_text(size = 12))

Fig_2

  ggsave(filename = file.path(fig_dir, "Fig_2.png"),
         plot = Fig_2,
         device = "png",
         width = theme.parms$width*1.5,
         height = theme.parms$height,
         units = "cm")  

##########################################

## Fig. 3. QI per surgeon and tagging event

Fig_3 = d.quality_surgery %>% 
  filter(!is.na(qi),
          !is.na(surgeon)) %>% 
  group_by(location, surgeon, qi) %>% 
   summarise(Number_of_obs=n()) %>% 
   group_by(location, surgeon) %>% 
  mutate(Sum_all_location=sum(Number_of_obs), # Calculate the total amount of ECG per location
         Proportion_ECG=Number_of_obs/Sum_all_location) %>%  # Calculate the proportion per QI and location
  ungroup() %>% 
  mutate(All_Observations=sum(Number_of_obs)) %>% # Should be 245049 (same as the number of observation (rows) in d.heartrate.No.NA)
ggplot(., aes(x=surgeon, fill=fct_rev(as.factor(qi)), y=Number_of_obs))+
  geom_bar(position="fill", stat="identity", col="black")+
  #geom_bar(stat='identity', position = position_dodge(), colour="black")+
 # ylim(0,45000)+
  geom_text(
    data = data.frame(
      location = c("1", "2A", "2B", "3A"),
      surgeon = 2,
      label = "*"
    ),
    aes(x = surgeon, y = 1.05, label = label),
    inherit.aes = FALSE,
    size = 6
  ) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  coord_cartesian(ylim = c(0, 1.12), clip = "off") +
  labs(
    x = "Surgeon",
    y = "Proportion of heart rate recordings",
    fill = "Quality Index (QI)"
  ) +
    facet_wrap(~location, scales="free_y") + # Shows all surgeons at all locations, easier to compare the performance of a single surgeon between locations?
  # facet_wrap(~location, scales="free") # Shows only relevant surgeons per location
 # annotate("text", x = -0.5, y=45000, label="(A)", size=6)+
  theme_classic() +
   theme(axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.position = c(0.85, 0.2),
        legend.text = element_text(size = 14),       
        legend.title = element_text(size = 16),      
        legend.key.size = unit(0.8, "cm"),          
        legend.spacing.y = unit(0.3, "cm"))

Fig_3

  ggsave(filename = file.path(fig_dir, "Fig_3.png"),
         plot = Fig_3,
         device = "png",
         width = theme.parms$doublewidth*1.5,
         height = theme.parms$doubleheight,
         units = "cm")

###############################################

## Fig. 4. Temp-logger vs. biologger water temperature comparisons

d.temperature = read_delim(file.path(outputdir, "temperature.tsv")) %>%
  mutate(location = case_match(location,
                     "Control" ~ "1",
                     "Glan" ~ "2A",
                     "Glan2" ~ "2B",
                     "Vanern" ~ "3A",
                     "Vanern2" ~ "3B"),
          Logger=ifelse(method=="biologger", 
          "Bio-logger", "Temperature-logger"))

head(d.temperature)
sort(unique(d.temperature$deployment))

## get the amount of biologgers and temperature loggers per tagging event for the figure caption::

d.temperature |> 
  group_by(Logger) |> 
   summarise(n=n_distinct(deployment),
             n_meassures=n()) ## Figure caption text.


# Scatterplot of raw temp over time, per location

Fig_4 = ggplot(data = d.temperature,
         aes(x = datetime, y = temperature, colour = Logger)) +
         geom_point(size = 0.5) +
        scale_colour_manual(values = c("#0072B2",  # Blue
                                         "#E69F00"   # Orange
                                     )) +
  scale_x_datetime(breaks = scales::breaks_width("1 day"),
                   labels = function(x) {
                             n <- length(x)
                             ifelse(
                             seq_along(x) %% 2 == 1 |
                             seq_along(x) == n,
                             format(x, "%d %b"),
                             "")
                             })+
        guides(colour = guide_legend(
               override.aes = list(size = 3))) +
         facet_wrap(~location, scales = "free") +
      labs(x = "Date",
       y = "Temperature (°C)",
       colour = "Logger") +
      theme_classic() +
      theme(axis.text.x = element_text(size = 10),
            axis.text.y = element_text(size = 10),
            axis.title = element_text(size = 16),
            strip.text = element_text(size = 16),
            legend.position = "top",
            legend.text = element_text(size = 14),
            legend.title = element_text(size = 16),
            legend.key.size = unit(0.8, "cm"),
            legend.spacing.y = unit(0.3, "cm"),
            plot.margin = margin(t = 10,
                                 r = 20,
                                 b = 25,
                                 l = 20,
                                unit = "pt"))

Fig_4

  ggsave(filename = file.path(fig_dir, "Fig_4.png"),
         plot = Fig_4,
         device = "png",
         width = theme.parms$doublewidth*1.5,
         height = theme.parms$doubleheight,
         units = "cm")


#####################################

## Fig 5, activity data:

d.activity = read_delim(file.path(outputdir, "activity.tsv")) %>%
  mutate(location = case_match(
         location,
         "Control" ~ "1",
         "Glan" ~ "2A",
         "Glan2" ~ "2B",
         "Vanern" ~ "3A",
         "Vanern2" ~ "3B"))

sort(unique(d.activity$tagnr))
n_distinct(d.activity$tagnr)
sort(unique(d.activity$datetime))

activity_summary <- d.activity |> 
  group_by(datetime) |> 
  summarise(p25 = quantile(avg_ea, 0.25, na.rm = TRUE),
            median_activity = median(avg_ea, na.rm = TRUE),
            p75 = quantile(avg_ea, 0.75, na.rm = TRUE),
           .groups = "drop")

Fig_5<-ggplot(activity_summary, aes(x = datetime, y = median_activity)) +
                  geom_ribbon(aes(ymin = p25, ymax = p75), alpha = 0.2) +
                  geom_line() +
                  labs(x = "Date", y = "Median activity (EA)") +
                   scale_x_datetime(breaks = scales::breaks_width("1 day"),
                   labels = function(x) {
                             n <- length(x)
                             ifelse(
                             seq_along(x) %% 2 == 1 |
                             seq_along(x) == n,
                             format(x, "%d %b"),
                             "")
                             })+
                    ylim(0,15)+
                  theme_classic()+
                  theme(axis.text.x = element_text(size = 10),
                        axis.text.y = element_text(size = 10),
                        axis.title = element_text(size = 16),
                        strip.text = element_text(size = 16),
                        legend.position = "top",
                        legend.text = element_text(size = 14),
                        legend.title = element_text(size = 16),
                        legend.key.size = unit(0.8, "cm"),
                        legend.spacing.y = unit(0.3, "cm"))
 
Fig_5

  ggsave(filename = file.path(fig_dir, "Fig_5.png"),
         plot = Fig_5,
         device = "png",
         width = theme.parms$doublewidth*1.5,
         height = theme.parms$doubleheight*0.75,
         units = "cm")

######################################

## Supplementary material Figures:

## Fig. S2:

# QI proportion overview per location, shown for each individual tag ordered by percentage of QI=0 measurements
Fig_S2 = d.heartrate %>% 
  group_by(location, tagnr, qi) %>% 
   summarise(Number_of_obs=n()) %>% 
   group_by(location, tagnr) %>% 
  mutate(Sum_all_location_tag=sum(Number_of_obs), # Calculate the total amount of ECG per location per tag
         Proportion_ECG=Number_of_obs/Sum_all_location_tag,  # Calculate the proportion per QI and location and tag
        # Now make ordering columns for the plot, ordering by qi
         best_qi = Proportion_ECG[qi == 0]) %>%
  ungroup() %>%
    mutate(
    tagnr = reorder_within(tagnr, best_qi, location, .desc = TRUE), # order tag nrs by highest qi quality frequency
    location = factor(location, levels = c("1", "2A", "2B", "3A", "3B")) # reorder location levels for facet order of plot
  ) %>%
ggplot(., aes(x=tagnr, y=Proportion_ECG, fill=fct_rev(factor(qi))))+
   geom_bar(stat='identity', position = "stack", colour="black")+
  ylab("Proportion of heart rate recordings")+
  xlab("Tag number")+
 # annotate("text", x = 0.7, y=1.05, label="(B)", size=6)+
  labs(fill="Quality index (QI)")+
  facet_wrap(~location, ncol = 1, scales = "free_x") +
  scale_x_reordered() +
  theme_classic()+
  theme(axis.text.x = element_text(size = 8, angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.position = "top")

Fig_S2 

  ggsave(filename = file.path(fig_dir, "Fig_S2.png"),
         plot = Fig_S2,
         device = "png",
         width = theme.parms$doublewidth,
         height = theme.parms$doubleheight*1.5,
         units = "cm")  

##################

## Fig. S3:

### QI variation for each tag between tagging events
Fig_S3 = d.heartrate %>% 
  ggplot(., aes(x=location, fill=fct_rev(as.factor(qi))))+
  geom_bar(position="fill", col="black")+
  facet_wrap(~as.factor(tagnr), ncol=10)+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  xlab("Tagging event")+
  ylab("Proportion of heart rate recordings")+
  labs(fill="Quality index (QI)") +
  theme_classic()+
    theme(axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.position = "top")

Fig_S3

 ggsave(filename = file.path(fig_dir, "Fig_S3.png"),
         plot = Fig_S3,
         device = "png",
         width = theme.parms$doublewidth*1.5,
         height = theme.parms$doubleheight,
         units = "cm")  

#######################

## Fig. S4:

# Same code as in Script 3_Stat_test_Biologger_Method_manus.R

set.seed(12345)
res <- simulateResiduals(m_final)

png(filename = file.path("Manuscript_Figures", "Fig_S4.png"),
    width = 3600,
    height = 2400,
    res = 300)
plot(res)

dev.off()









