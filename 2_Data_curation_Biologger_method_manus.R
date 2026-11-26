##################################
##
## Jacobson et al. First use of ##
##
##################################

## Script: 2_analysis_tt_methods_manus.R
## This script reads in data generated from script 1_data.R, whihc in turn read in raw data files etc.


#rm(list = ls()) #clear workspace (if needed)

## Install needed packages:

#install.packages(c("tidyverse",
#                   "janitor",
#                   "lubridate",
#                   "flextable",
#                    "officer"))


# Load needed packages:
library(tidyverse)
library(janitor)
library(lubridate)
library(flextable)
library(officer)

# Define directories relative to the project folder
outputdir <- file.path("output")

runHAT = TRUE

timezone <- "Europe/Berlin"

# Make a folder for generated tables:
tabledir <- file.path("Manuscript_Tables")
dir.create(tabledir, recursive = TRUE, showWarnings = FALSE)

#### LOAD DATA ####

### Pilot trial data

datadir <- file.path(
  outputdir,
  c("MHL1024 - run 1",
    "MHL1024 - run 2",
    "MHL1060 - run 1",
    "MHL1060 - run 2")
)

### Loop to read in and combined the .HAT files with the ECG data we want:

if (runHAT == TRUE) {

  # Set data directories
 datadir <- file.path(outputdir, 
            c("MHL1024 - run 1",
              "MHL1024 - run 2",
              "MHL1060 - run 1",
              "MHL1060 - run 2"))

  # Empty list to store data
  alldata.list = list()

  # Loop through directories
  for (i in datadir) {

    # Find all HAT files
    files.all = list.files(i, full.names = TRUE)

    files = files.all[grepl("\\.HAT$", files.all,
                            ignore.case = TRUE)]

    # Loop through individual files
    for (j in files) {

      cat("Reading file:", j, "\n")

      # Read HAT data
      tagdata = read.table(
        file = j,
        sep = "\t",
        skip = 15,
        header = FALSE,
        col.names = c("id", "date", "time", "voltage"),
        stringsAsFactors = FALSE,
        quote = "",
        comment.char = ""
      )

      # Preserve original time string
      tagdata$time_raw = tagdata$time

      # Combine date and time
      datetime_raw = paste(tagdata$date, tagdata$time)

      # Replace decimal comma with decimal point
      datetime_raw = gsub(",", ".", datetime_raw, fixed = TRUE)

      # Convert datetime while retaining milliseconds
      tagdata$datetime = as.POSIXct(
        datetime_raw,
        format = "%d.%m.%y %H:%M:%OS",
        tz = timezone
      )

      # Check for failed datetime conversions
      if (any(is.na(tagdata$datetime))) {
        stop(paste("Datetime conversion failed in:", j))
      }

      # Remove separate date and time columns
      tagdata$date = NULL
      tagdata$time = NULL

      # Extract tag number
      tagnumber = gsub(".*MHL", "", basename(j))
      tagnumber = gsub("\\.HAT$", "", tagnumber)

      tagdata$tagnr = tagnumber

      # Assign location
      location = basename(i)

      tagdata$location = location

      # Add data to list
      alldata.list = append(alldata.list, list(tagdata))

    }
  }

  # Combine all data
  d.hat_raw_pilot = bind_rows(alldata.list)

  # Remove temporary list
  rm(alldata.list)

  # Create output directory if necessary
  if (!dir.exists(outputdir)) {
    dir.create(outputdir, recursive = TRUE)
  }

  # Save data as a .csv file
write.csv(
  d.hat_raw_pilot,
  file = file.path(outputdir, "hat_raw_pilot.csv"),
  row.names = FALSE
)

  # Confirm successful import
  cat("HAT file import completed successfully!\n")

}

## Now, the generated .csv file stored in output can be loaded in Script 4_Figures_Biologger_methods_manus.R


#### Trap and Transport tagging sites ####

d.heartrate <- read.csv(file = file.path(outputdir, "heartrate_data.csv")) %>%
  mutate(datetime = as.POSIXct(datetime, tz = timezone,
                               format = "%Y-%m-%d %H:%M:%S")) %>%
  # Filter NA datetime, as well as the dead and sick eels from the control
  filter(!is.na(datetime),
         !(location == "Control" & tagnr %in% c(633, 635, 643))) %>%
  # Filter out duplicate rows
  distinct()

d.tagging <- read.csv(file = file.path(outputdir, "tagging_data_cleaned.csv"), sep=";") %>%
  rename(tagnr = biologger_nr,
         date = datum) %>%
  filter(!is.na(surgeon),
         !(eel_nr == 21 & location == "Glan"), # Filter out one eel that got euthanised shortly after tagging
         !(is.na(surgeon) & location == "Vanern2"), # Filter out one eel that never woke up after surgery
         !(location == "Control" & tagnr %in% c(633, 635, 643)))

############
### 1 - DATA FILTERING ####
############
### 1.1 - Filter out low-quality data from the HRV data #####

# List which Quality Index values we want to keep. 0 = highest quality, 3 = poorest quality
# Keeping only QI of 0 keeps the highest quality data, but with extra checks a QI of 1 might also be worthwhile to keep
#QI.include = c(0,1)
QI.include = c(0)

mad.rejection = 3 #rejection criterion for the MAD filtering (filter out outliers based on median absolute deviation) 

d.heartrate_filtered <- d.heartrate %>%
  mutate(
    hr = as.numeric(hr),
    datetime = as.POSIXct(datetime),
    
    # Observations that survive the HRV filter
    valid_hrv = temperature < 12 | hrv_sdnn != -1
  ) %>%
  
  # Calculate MAD from ONLY observations that survive:
  # QI = 0 AND the HRV filter
  group_by(location, date) %>%
  mutate(
    median_hr = median(
      hr[qi == 0 & valid_hrv],
      na.rm = TRUE
    ),
    mad = mad(
      hr[qi == 0 & valid_hrv],
      na.rm = TRUE
    ),
    mad.distance = (hr - median_hr) / mad
  ) %>%
  ungroup() %>%
  
  # Duplicate each observation into each cumulative dataset
  tidyr::crossing(
    filter_level = c(
      "QI = 0-3",
      "QI = 0-2",
      "QI = 0-1",
      "QI = 0",
      "QI = 0 + HRV",
      "QI = 0 + HRV + MAD < 3"
    )
  ) %>%
  
  # Keep observations that belong to each stage
  filter(
    case_when(filter_level == "QI = 0-3" ~
               qi <= 3,
              filter_level == "QI = 0-2" ~
               qi <= 2,
      
      filter_level == "QI = 0-1" ~
        qi <= 1,
      
      filter_level == "QI = 0" ~
        qi == 0,
      
      filter_level == "QI = 0 + HRV" ~
        qi == 0 & valid_hrv,
      
      filter_level == "QI = 0 + HRV + MAD < 3" ~
        qi == 0 &
        valid_hrv &
        abs(mad.distance) < 3
    )
  ) %>%
  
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
    )
  )

write_tsv(d.heartrate_filtered, file.path(outputdir, "heartrate_filtered.tsv"))

total_n = nrow(d.heartrate)

# Table 2, main text
Table_2<-d.heartrate_filtered %>% 
  group_by(filter_level) %>% 
   summarise(number = n(),
             percentage = n()/total_n*100,
             Min_hr=min(hr),
             Quantile_10_hr=quantile(hr, probs= 0.1),
             #Quantile_20_hr=quantile(hr, probs= 0.2),
             Median=quantile(hr, probs= 0.5),
             #Quantile_80_hr=quantile(hr, probs= 0.8),
             Quantile_90_hr=quantile(hr, probs= 0.9),
             Max_hr=max(hr))
      
Table_2 # should be a total of 194967 number of recordings for QI=0-3, 28012 for the last one.

ft_Table_2<-flextable(Table_2)

## Save as a word-file:

save_as_docx("Table 2" = ft_Table_2, path = file.path(tabledir, "Table_2.docx"))

## Save as an image-file:
save_as_image(ft_Table_2, path = file.path(tabledir, "Table_2.png"))


## Tagging summary ####

head(d.tagging)
head(d.heartrate)

str(d.tagging)
str(d.heartrate)
unique(d.tagging$location) # The empty on should not be included.
unique(d.heartrate$location)

unique(d.tagging$surgeon)
unique(d.heartrate$location)

## Summary of tagged eel per tagging event:



## Combine with heart-rate data:

## Effect of surgeon ###
sort(unique(d.tagging$surgeon))

d.quality_surgery <- left_join(d.tagging, d.heartrate,  by = c("location", "tagnr")) %>%
  filter(!surgeon%in%c("Birgitta+Andreas", "Philip")) %>% # filter out surgeons with only 1 tagging
  mutate(surgeon = case_when(surgeon %in% c("Andreas") ~ "1",
                             surgeon %in% c("Birgitta") ~ "2",
                             surgeon %in% c("Elin") ~ "3",
                             surgeon == "Albin" ~ "4",
                             surgeon == "John" ~ "5",
                             T ~ surgeon)) %>%
 filter(location != "") # one row for an eel thath never received a biologger

sort(unique(d.quality_surgery$surgeon))
sort(unique(d.quality_surgery$location))

head(d.quality_surgery)

write_tsv(d.quality_surgery, file.path(outputdir,"quality_surgery.tsv"))


### Battery usage: ####

# This section is commented out because it takes a very long time to run and rwads in alot of files. Instead, the final summary file is loaded directly into the script.

#List all MDT files (estimated battery use)
# When I (Philip) run this script, I need to use this path:
# mdt_files <- list.files("\\\\storage-dh.slu.se\\restricted$\\Ålen\\T&T projekt HaV 2022-2024\\T&T projekt HaV 2024\\Biologger projekt 2024\\Analys\\Data\\Raw tag data", pattern = "\\.MDT$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
# mdt_files <- list.files("//storage-dh.slu.se/restricted$/Ålen/T&T projekt HaV 2022-2024/T&T projekt 2024/Biologger projekt 2024/Analys/Data/Raw tag data", pattern = "\\.MDT$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
# mdt_files <- list.files("X:\\Ålen\\T&T projekt HaV 2022-2024\\T&T projekt HaV 2024\\Biologger projekt 2024\\Analys\\Data\\Raw tag data", pattern = "\\.MDT$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)

#List all MIT files (actual battery used)
# When I (Philip) run this script via restricted, I need to use this path:
#mit_files <- list.files("\\\\storage-dh.slu.se\\restricted$\\Ålen\\T&T projekt HaV 2022-2024\\T&T projekt HaV 2024\\Biologger projekt 2024\\Analys\\Data\\Raw tag data", pattern = "\\.MIT$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
#mit_files <- list.files("//storage-dh.slu.se/restricted$/Ålen/T&T projekt HaV 2022-2024/T&T projekt 2024/Biologger projekt 2024/Analys/Data/Raw tag data", pattern = "\\.MIT$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
#mit_files <- list.files("X:\\Ålen\\T&T projekt HaV 2022-2024\\T&T projekt HaV 2024\\Biologger projekt 2024\\Analys\\Data\\Raw tag data", pattern = "\\.MIT$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)

# Keep only MDT files with a matching MIT filename 
#mdt_names <- tools::file_path_sans_ext(basename(mdt_files)) 
#mit_names <- tools::file_path_sans_ext(basename(mit_files))
#mdt_files <- mdt_files[mdt_names %in% mit_names]

#Read all MDT files
#mdt_file_contents <- lapply(mdt_files, readLines, warn = FALSE)


# Function for readings estimated battery life from all files
#read_mdt_battery <- function(contents) {
  
#  parse_one <- function(x) {
    
    # Find tag number from "Recorder number"
   # tag <- str_sub(x[grep("Recorder number             : ", x)], 
                       #  -7,-1)
    
    # Find measurement start time, allow for different formats for time notation (probably caused by different pc settings)
   # start_time <- x[grep("Measurement start time", x, fixed = TRUE)][1] 
   # start_time <- sub( "^[^:]*:\\s*", "", start_time ) 
   # start_time_text <- start_time 
   # start_time <- as.POSIXct( start_time_text, format = "%d/%m/%Y %H:%M:%S" ) 
   # if (is.na(start_time)) { 
   #   start_time <- as.POSIXct( start_time_text, format = "%Y-%m-%d %H:%M:%S" ) 
   # }

    # Find Cycle 1
   # start <- grep("Cycle 1", x, fixed = TRUE)
    
   # if (length(start) == 0) {
   #   stop("Could not find 'Cycle 1' for tag ", tag)
   # }
    
    # Everything after the Cycle 1 header
   # tab <- x[(start[1] + 1):length(x)]
    
    # Keep only lines that start with a sequence number,
    # e.g. "1/1", "2/2", "10/5"
   # tab <- tab[grepl("^\\s*\\d+/\\d+", tab)]
    
    # Read the whitespace-separated table
   # dat <- read.table(
   #   text = tab,
   #  header = FALSE,
   #  sep = "",
   #   stringsAsFactors = FALSE
   # )
    
# Create table data 
  #  battery_data <- data.frame( 
  #    tag = tag, 
  #    cycle = dat[[1]],
  #    date_time_text = paste(dat[[2]], dat[[3]]), 
  #  batt_used = dat[[4]],
  #  mem_used = dat[[5]],
  #  temp_number = dat[[6]],
  #  hrt_number = dat[[7]],
  #  act_number = as.numeric(dat[[8]])
  #  ) 

    # Correct for different notations for datetime
  #  battery_data$date_time <- as.POSIXct( battery_data$date_time_text, format = "%d/%m/%Y %H:%M:%S" ) 
  #  missing <- is.na(battery_data$date_time) 
  #  if (any(missing)) { 
  #    battery_data$date_time[missing] <- as.POSIXct( battery_data$date_time_text[missing], format = "%Y-%m-%d %H:%M:%S" ) 
  #  }

  # battery_data$date_time_text = NULL
    
    # Add measurement start as first observation 
  #  start_row <- data.frame(
  #    tag = tag, 
  #    cycle = "0/0",
  #    date_time = start_time, 
  #    batt_used = 0,
  #    mem_used = 0,
  #    temp_number = 0,
  #    hrt_number = 0,
  #    act_number = 0

  #  ) 
    
    # Combine start point and battery observations 
   # rbind(start_row, battery_data)
  # }
  
 # dplyr::bind_rows(lapply(contents, parse_one))
# }

# Extract data from MDT files on estimated battery used
# d.mdt_raw <- read_mdt_battery(mdt_file_contents) 

# save output 
# write_tsv(d.mdt_raw, "output/data_mdt_estimatedbatterylife.tsv")

# load output:
 d.mdt_raw <- read_tsv(file.path(outputdir, "data_mdt_estimatedbatterylife.tsv"))

 head(d.mdt_raw) # Here is the file with all data genereated in the loop above

########

# Read all MIT files
# mit_file_contents <- lapply(mit_files, readLines, warn = FALSE)

# Function for extracting the relevant text from the MIT files

#f.extract <- function(textfile) {
  # Recorder number
 # tag_num <- str_sub(textfile[grep("Recorder number           : ", textfile)], 
  #                       -7,-1)
  
  # Recording start datetime
  #date_start <- str_sub(textfile[grep("Measurement start time   : ", textfile)], 
   #                         -19,-1)
  
  # Recorder connection to PC datetime
  #date_end <- str_sub(textfile[grep("PC connection time       : ", textfile)], 
   #                         -19,-1)
  
  # Battery life start
  #battery_start <- str_sub(textfile[grep("At initiation time", textfile)], 
   #                            -4,-1)
  
  # Battery life end
  #battery_end <- str_sub(textfile[grep("At connection time", textfile)], 
   #                          -4,-1)
  
  # Memory used
  #memory_used <- str_sub(textfile[grep("Memory used Byte", textfile)], 
   #                          -2,-1)
  
  #Number of heart rate measurements
  #num_hr_measured <- str_sub(textfile[grep("Measurements           Number", textfile)+3], 
   #                          25,28)
  
  # Number of activity measurements
  #num_act_measured <- str_sub(textfile[grep("Measurements           Number", textfile)+4], 
   #                          25,28)
  
  # Return extracted values as a list
  #return(c(tag_num, date_start, date_end, battery_start, battery_end, memory_used, num_hr_measured, num_act_measured))
#}

# Run the extraction function on all read MIT files
#l.extracted <- lapply(mit_file_contents, f.extract)

# Convert extracted data list into dataframe
#d.mit_raw <- data.frame(
 # do.call(rbind, l.extracted),  # Convert list to dataframe
 # stringsAsFactors = FALSE
# ) 

# Rename columns based on extracted fields
# colnames(d.mit_raw) <- c("tag_num", "date_start", "date_end", "battery_start", "battery_end", "memory_used", "num_hr_measured", "num_act_measured")

# save output 
# write_tsv(d.mit_raw, "output/data_mit_observedbatterylife.tsv")

# Load output:
  d.mit_raw <- read_tsv(file.path(outputdir, "data_mit_observedbatterylife.tsv"))
 head(d.mit_raw) 

##### Import done

# Get the mdt and mit data in the correct format
d.mdt = d.mdt_raw %>%
  # Assign locations based on datetime
  mutate(
     location = case_when( # assign location based on tagging date
           date_time > "2023-06-07 09:00:00" & date_time < "2023-06-23 09:00:00" ~ "control",
           date_time > "2023-05-15 08:00:00"  & date_time < "2023-06-02 08:00:00" ~ "glan1",
           date_time > "2023-10-8 12:00:00"  & date_time < "2023-10-26 12:00:00" ~ "glan2",
           date_time > "2023-06-26 09:00:00"  & date_time < "2023-07-12 09:00:00" ~ "vanern1",
           date_time > "2024-07-28 09:30:00"  & date_time < "2024-08-14 09:30:00" ~ "vanern2",
           TRUE ~ NA
         )
  ) %>%
  filter(
    !tag %in% c("MAL6553", "AL65535"), #filter out the broken tag
    !(tag == "MAL0650" & location == "control"), # filter out the eel that escaped and died during the control
    !(location == "control" & tag %in% c("MAL0633", "MAL0635", "MAL0643")), # filter out the eel that died / were sick during the control
    !is.na(location), # filter out NA locations (those were filler cycles programmed in the tags at the end, with as high a measurement interval as possible to retain battery life until the tag could be switched off)
    !(location == "glan1" & cycle == "4/4") # filter out the last programmed cycle for Glan, as the tags were switched off before that cycle could run (it was a backup high-frequency cycle in case the T&T date was going te be delayed by a day)
  ) %>%
  # Aggregate data by location, to match MIT file data format
  group_by(tag, location) %>%
  summarise(battery_used = max(batt_used), 
            date_time = max(date_time),
            memory_used = max(mem_used),
            num_hr_measured = max(hrt_number),
            num_act_measured = max(act_number, na.rm = TRUE))
  
d.mit = d.mit_raw %>%
  mutate(battery_start = as.numeric(gsub(",", ".", battery_start)), # change to numeric, change decimal sep from comma to period
         battery_end = as.numeric(gsub(",", ".", battery_end)), # change to numeric, change decimal sep from comma to period
         battery_used = battery_start - battery_end,
         date_start = parse_date_time(date_start, orders = c("Ymd HMS", "dmy HMS")), # datetime format is in two different formats, use this function to be able to convert from character to one POSIXct object
         date_end = parse_date_time(date_end, orders = c("Ymd HMS", "dmy HMS")), # datetime format is in two different formats, use this function to be able to convert from character to one POSIXct object
         memory_used = as.numeric(memory_used),
         num_hr_measured = as.numeric(num_hr_measured),
         num_act_measured = as.numeric(num_act_measured),
         location = case_when( # assign location based on tagging date
           date_start > "2023-06-06 09:00:00" & date_start < "2023-06-10 09:00:00" ~ "control",
           date_start > "2023-05-15 08:00:00"  & date_start < "2023-05-19 08:00:00" ~ "glan1",
           date_start > "2023-10-8 12:00:00"  & date_start < "2023-10-12 12:00:00" ~ "glan2",
           date_start > "2023-06-25 09:00:00"  & date_start < "2023-06-29 09:00:00" ~ "vanern1",
           date_start > "2024-07-28 09:30:00"  & date_start < "2024-08-01 09:30:00" ~ "vanern2",
           TRUE ~ NA
         )) %>%
  filter(
    !tag_num %in% c("MAL6553", "AL65535"), #filter out the broken tag
    !(tag_num == "MAL0650" & location == "control"), # filter out the eel that escaped and died during the control
    !(location == "control" & tag_num %in% c("MAL0633", "MAL0635", "MAL0643")) # filter out the eel that died / were sick during the control
    ) %>% 
  # Filter out duplicate data by tag and location
  group_by(tag_num, location) %>% 
  slice_head(n = 1) %>%
  ungroup()

head(d.mit)

# Combine data
d.battery = d.mit %>%
  transmute(tag = tag_num, 
            location,
            battery_used,
            memory_used,
            num_hr_measured,
            num_act_measured,
            data = "observed"
          ) %>%
  bind_rows(d.mdt %>%
    transmute(
      tag,
      location,
      battery_used,
      memory_used,
      num_hr_measured,
      num_act_measured,
      data = "predicted"
    ))

# save output for script 5_battery_usage.R
head(d.battery)
tail(d.battery)
write_tsv(d.battery, file.path(outputdir,"data_battery_memory_use.tsv"))
write_tsv(d.mit, file.path(outputdir,"d_battery_usage.tsv"))

###########################################################################
#### Temperature data #####

## Load temp-logger data from the corfs:

d.templogger_raw <- read.csv(file = file.path(outputdir, "Temp_data_all_events.csv"))
head(d.templogger_raw) # looks good

d.templogger <- d.templogger_raw %>%
  clean_names() %>%
  transmute(datetime = as.POSIXct(paste(full_date, time), format = "%Y-%m-%d %H:%M:%S"),
         location = case_when(
          event == "Glan May" ~ "Glan",
          event == "Glan October" ~ "Glan2",
          event == "Solab June" ~ "Control",
          event == "Vanern JuneJuly" ~ "Vanern",
          TRUE ~ NA),
          temperature = temp,
          logger,
          method = "external")

# Merge with heart rate data
d.temperature <- d.heartrate %>%
  # reduce heart rate data to only hourly data
  filter(lubridate::minute(datetime) == 0) %>%
  transmute(datetime,
            logger = tagnr,
            location,
            temperature,
            method = "biologger"
            ) %>%
  # Remove first four and last one hour of data of biologgers, to remove readings before the tag was put in the water, and readings after the corf was lifted out of the water
  group_by(location, logger) %>%
  filter(datetime < max(datetime, na.rm = TRUE) - hours(1),
         datetime > min(datetime, na.rm = TRUE) + hours(4)) %>%
  ungroup() %>%
  bind_rows(d.templogger) %>%
  # Create a unique id for each logger and location combination
   mutate(
    deployment = interaction(logger, location, drop = TRUE)
  ) %>%
  # Remove all instances where either no biologger or external temp logger data exists
    group_by(location, datetime) %>%
    filter(
      any(method == "biologger"),
      any(method == "external")
    ) %>%
    ungroup() 

head(d.temperature)

# Create mean values per datetime and logger type
d.temperature_mean = d.temperature %>%
 group_by(location, datetime, method) %>%
  summarise(
    temperature = mean(temperature, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = method,
    values_from = temperature
  ) %>%
  filter(
    !is.na(biologger),
    !is.na(external)
  ) %>%
  mutate(
    difference = biologger - external
  )

head(d.temperature_mean) # looks good!

## Save the df for script 3_figures_methods_manus.R

write_tsv(d.temperature, file.path(outputdir, "temperature.tsv"))
write_tsv(d.temperature_mean, file.path(outputdir, "temperature_difference.tsv"))

### Activity #####
 
#### Activity data from the .DAT files

### Extract the accelaration data and save as .csv:

d.activity_raw <- read.csv(file = file.path(outputdir, "dat_raw.csv"))

head(d.activity_raw)

d.activity<-d.activity_raw %>% 
            # Fix date format
            mutate(datetime = as.POSIXct(datetime,format="%d.%m.%Y %H:%M:%OS", tz = timezone)) %>% 
            # Keep only Glan2 obersvations (the only time activity was monitored), remova NA activity (activity was only monitored during corf period)
             filter(
              !is.na(avg_ea),
              location=="Glan2")

d.activity_check<-d.activity_raw %>% 
            # Fix date format
            mutate(datetime = as.POSIXct(datetime,format="%d.%m.%Y %H:%M:%OS", tz = timezone)) %>% 
            # Keep only Glan2 obersvations (the only time activity was monitored), remova NA activity (activity was only monitored during corf period)
             filter(location=="Glan2")

head(d.activity)

sort(unique(d.activity$tagnr))

write_tsv(d.activity, file.path(outputdir, "activity.tsv"))

## For the results section text:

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

activity_range <- activity_summary |> 
  summarise(min_p25 = min(p25, na.rm = TRUE),
            max_p25 = max(p25, na.rm = TRUE),
            min_median = min(median_activity, na.rm = TRUE),
            max_median = max(median_activity, na.rm = TRUE),
            min_p75 = min(p75, na.rm = TRUE),
            max_p75 = max(p75, na.rm = TRUE))

activity_range #(p25 = 1-6, median = 2-9, p75 = 2-14)


