library(stringr)
library(tidyverse)
library(lubridate)


### Battery life and memory used
## Import files from Script 2_Data_curation_Biologger_method_manus.R

d.mit <- read_tsv(file.path(outputdir, "d_battery_usage.tsv")) # Data on battery usage per tag, used for Table 4

d.battery = read_delim("output/data_battery_memory_use.tsv") %>% # Summary data for predicted vs observed battery and memoery use, used for Table 5
  mutate(
  location = recode_values(
    location,
    "control" ~ "1",
    "glan1" ~ "2A",
    "glan2" ~ "2B",
    "vanern1" ~ "3A",
    "vanern2" ~ "3B"
    )
  )


## Battery usage, Table 4:

head(d.mit)

Table_4_data <- d.mit %>%
  group_by(tag_num) %>%
  mutate(
    Times_used = n_distinct(location)
  ) %>%
  ungroup() %>%
  filter(Times_used %in% c(4, 5)) %>% # To filter out the normal sens-tags
  mutate(
    location = recode(location,
                      "glan1" = "2A",
                      "control" = "1",
                      "vanern1" = "3A",
                      "glan2" = "2B",
                      "vanern2" = "3B"),
    location_order = case_when(
      Times_used == 5 ~ match(location, c("2A", "1", "3A", "2B", "3B")),
      Times_used == 4 ~ match(location, c("2A", "3A", "2B", "3B"))
    )
  ) %>%
  arrange(tag_num, location_order)


head(Table_4_data) # looks good

# Make the calculation:

Table_4 <- Table_4_data %>%
  select(tag_num, Times_used, location, location_order,
         battery_start, battery_end) %>%
  pivot_longer(cols = c(battery_start, battery_end),
              names_to = "Period",
              values_to = "battery_remaining") %>%
  mutate(Period = recode(Period,
                    battery_start = "Start",
                    battery_end = "End"),
    Period = factor(Period, levels = c("Start", "End"))) %>%
  group_by(Times_used, location, location_order, Period) %>%
  summarise(mean_battery = mean(battery_remaining, na.rm = TRUE),
           sd_battery = sd(battery_remaining, na.rm = TRUE),
           .groups = "drop") %>%
  filter(Times_used > 3) %>%
  arrange(desc(Times_used), location_order, Period) %>%
  group_by(Times_used) %>%
  mutate(battery_loss = mean_battery - lag(mean_battery, default = 100)) %>%
  ungroup() %>%
  mutate(`% battery (± SD)` = sprintf("%.1f (%.2f)", mean_battery, sd_battery),
         `% loss` = sprintf("%.1f", battery_loss)) %>%
  select(`Times used` = Times_used,
         `Tagging event` = location,
          Period,
          `% battery (± SD)`,
          `% loss`)

Table_4 # There we go!

## Save Table 4

ft_Table_4 <- flextable(Table_4) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  autofit()

ft_Table_4 # Looks good!

save_as_docx("Table 4" = ft_Table_4,
  path = file.path(tabledir, "Table_4.docx"))

save_as_image(ft_Table_4,
              path = file.path(tabledir, "Table_4.png"))

###############################

# Table 5: Observed vs predicted:

#Battery
d.battery_diff <- d.battery %>%
  select(tag, location, data, battery_used) %>%
  pivot_wider(names_from = data,
    values_from = battery_used) %>%
  mutate(
    difference = observed - predicted,
    # Add tag type to differentiate between high and normal sensitivity tags
    tag_type = if_else( 
      grepl("^MHL", tag), 
      "MHL", 
      "MAL"))

d.battery_diff

d.battery_diff_summary_table <- d.battery %>%
  select(tag, location, data, battery_used) %>%
  pivot_wider(names_from = data,
              values_from = battery_used) %>%
  mutate(difference = observed - predicted,
    # Add tag type to differentiate between high and normal sensitivity tags
    tag_type = if_else( grepl("^MHL", tag), "MHL", "MAL")) |> 
      group_by(location) |> 
     summarise(mean_diff_battery=mean(difference),
               sd_diff_battery=sd(difference),
               n=n_distinct(tag)) |> 
     mutate(mean_diff_battery = round(mean_diff_battery, 2),
            sd_diff_battery = round(sd_diff_battery, 2))

d.battery_diff_summary_table # Half of table 5.

## Memory data:

# Memory
d.memory_diff <- d.battery %>%
  select(tag, location, data, memory_used) %>%
  pivot_wider(
    names_from = data,
    values_from = memory_used
  ) %>%
  mutate(
    difference = observed - predicted,
    # Add tag type to differentiate between high and normal sensitivity tags
    tag_type = if_else( 
      grepl("^MHL", tag), 
      "MHL", 
      "MAL" 
    )
  )

d.memory_diff

d.memory_diff_summary_table <- d.memory_diff %>%
      group_by(location) |> 
       group_by(location) |> 
     summarise(mean_diff_memory=mean(difference),
               sd_diff_memory=sd(difference),
               n=n_distinct(tag)) |> 
     mutate(mean_diff_memory = round(mean_diff_memory, 2),
            sd_diff_memory = round(sd_diff_memory, 2))

d.memory_diff_summary_table 

### Combine the two dfs and make table 5 for the manuscript:


Table_5 <- data.frame(`Tagging event` = d.battery_diff_summary_table$location,
                      `Mean observed – predicted battery use % (± SD)` =
                         ifelse(d.battery_diff_summary_table$location == "1", "-",sprintf("%.2f (%.2f)",
                              d.battery_diff_summary_table$mean_diff_battery,
                              d.battery_diff_summary_table$sd_diff_battery)),
                       `Mean observed – predicted memory use % (± SD)` =
                          ifelse(d.memory_diff_summary_table$location == "1", "-", sprintf("%.0f (%.0f)",
                              d.memory_diff_summary_table$mean_diff_memory,
                              d.memory_diff_summary_table$sd_diff_memory)),
                      `Number of tags (n)` = d.battery_diff_summary_table$n, check.names = FALSE)

# Add asterisk to 2B
Table_5$`Number of tags (n)`[Table_5$`Tagging event` == "2B"] <- "56*"

ft_Table_5 <- flextable(Table_5) %>%
  theme_booktabs() %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  autofit()

ft_Table_5 # Looks good!

## Save Table_5

save_as_docx("Table_5" = ft_Table_5,
             path = file.path(tabledir, "Table_5.docx"))

save_as_image(ft_Table_5,
              path = file.path(tabledir, "Table_5.png"))

###########################