library(readxl)
library(dplyr)
library(lubridate)
library(ggplot2)
library(scales)
library(tidyr)
library(patchwork)
library(ggbreak)
library(emmeans)
library(ggpattern)

Sys.setlocale("LC_TIME", "en_US.UTF-8")

setwd("/home/gospozha/haifa/cayman/P.astreoides_physiology/loggers/")


#### Temperature ####

# Function to process temperature data
process_temp_file <- function(filename, source_label, linetype_value, color_value) {
  read.csv(filename, skip = 3) %>%
    mutate(
      datetime = mdy_hms(.[[2]]),
      Temp = as.numeric(.[[3]]),
      date = as_date(datetime)
    ) %>%
    filter(!is.na(date), !is.na(Temp)) %>%
    group_by(date) %>%
    summarise(mean_temp = mean(Temp, na.rm = TRUE)) %>%
    mutate(Location = source_label, line_type = linetype_value, color = color_value)
}

# Replace with your actual file names and location labels
df1 <- process_temp_file("CoralCity_10m_temp.csv",  "Coral City, 10m",'solid', '#f75f55')
df2 <- process_temp_file("CoralCity_45m_temp.csv",  "Coral City, 40m", 'solid', "#00A9FF")
df3 <- process_temp_file("Marthas_10m_temp.csv", "Martha’s Finyard, 10m", 'twodash', "#f75f55")
df4 <- process_temp_file("Marthas40m_temp.csv", "Martha’s Finyard, 40m", 'twodash', "#00A9FF")

# Combine all
all_temp <- bind_rows(df1, df2, df3, df4)

# Plot
temp <- ggplot(all_temp, aes(x = date, y = mean_temp, group = Location)) +
  geom_line(aes(color = Location, linetype = Location), size = 0.3) +
  scale_color_manual(values = setNames(all_temp$color, all_temp$Location)) +
  scale_linetype_manual(values = setNames(all_temp$line_type, all_temp$Location)) +
  scale_x_date(date_labels = "%m/%y", date_breaks = "1 month") +
  labs(title = "Daily average temperature",
       x = "Date (MM/YY)",
       y = "Temperature (°C)",
       color = "Location",
       linetype = "Location") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

temp
# Save
#ggsave("temp.jpg", temp, width = 6, height = 4)

# Mean temp for July
# Extract Location and Depth from the combined column
all_data <- all_temp %>%
  separate(Location, into = c("Location", "Depth"), sep = ", ") %>%
  mutate(Depth = trimws(Depth))

# Filter only July 2023
temp_july <- all_data %>%
  filter(month(date) == 7 & year(date) == 2023)

# Compute mean PAR per Location and Depth
mean_temp <- temp_july %>%
  group_by(Location, Depth) %>%
  summarise(mean_temp = mean(mean_temp, na.rm = TRUE))

# View result
print(mean_temp)

# A tibble: 4 × 3
# Groups:   Location [2]
#Location         Depth mean_temp
#<chr>            <chr>     <dbl>
# 1 Coral City       10m        30.8
# 2 Coral City       45m        29.6
# 3 Martha’s Finyard 10m        30.2
# 4 Martha’s Finyard 40m        29.7


#### additional PAR and temp for 2022 ####

#### Temperature ####

# Function to process temperature data
process_temp_file2 <- function(filename, source_label, linetype_value, color_value) {
  read.csv(filename, skip = 3) %>%
    mutate(
      datetime = mdy_hm(.[[2]]),
      Temp = as.numeric(.[[3]]),
      date = as_date(datetime)
    ) %>%
    filter(!is.na(date), !is.na(Temp)) %>%
    group_by(date) %>%
    summarise(mean_temp = mean(Temp, na.rm = TRUE)) %>%
    mutate(Location = source_label, line_type = linetype_value, color = color_value)
}

# Replace with your actual file names and location labels
df5 <- process_temp_file2("Marthas_12m_070122-092122.csv", "Martha’s Finyard, 10m", 'twodash', "#f75f55")
df6 <- process_temp_file2("Marthas_36m_070122-092222.csv", "Martha’s Finyard, 40m", 'twodash', "#00A9FF")

# Combine all
all_temp2 <- bind_rows(df5, df6)

# Plot
temp <- ggplot(all_temp2, aes(x = date, y = mean_temp, group = Location)) +
  geom_line(aes(color = Location, linetype = Location), size = 0.3) +
  scale_color_manual(values = setNames(all_temp2$color, all_temp2$Location)) +
  scale_linetype_manual(values = setNames(all_temp2$line_type, all_temp2$Location)) +
  scale_x_date(date_labels = "%m/%y", date_breaks = "1 month") +
  labs(title = "Daily average temperature",
       x = "Date (MM/YY)",
       y = "Temperature (°C)",
       color = "Location",
       linetype = "Location") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

temp
# Save
#ggsave("temp.jpg", temp, width = 6, height = 4)

# Mean temp for September

# Extract Location and Depth from the combined column
all_temp2 <- all_temp2 %>%
  separate(Location, into = c("Location", "Depth"), sep = ", ") %>%
  mutate(Depth = trimws(Depth))

# Filter only July 2023
temp_sep <- all_temp2 %>%
  filter(month(date) == 9 & year(date) == 2022)

# Compute mean PAR per Location and Depth
mean_temp <- temp_sep%>%
  group_by(Location, Depth) %>%
  summarise(mean_temp = mean(mean_temp, na.rm = TRUE))

# View result
print(mean_temp)
# A tibble: 2 × 3
# Groups:   Location [1]
#Location         Depth mean_temp
#<chr>            <chr>     <dbl>
#  1 Martha’s Finyard 10m        30.1
#2 Martha’s Finyard 40m        29.9


#### midday average par ####

process_par_file <- function(filename, source_label, linetype_value, color_value,
                             start_h = 12, end_h = 14) {
  read_excel(filename, skip = 5) %>%
    dplyr::slice(-1) %>%
    mutate(
      datetime = ymd_hms(`Colombia Time`),
      PAR = as.numeric(PAR),
      date = as_date(datetime),
      hour = hour(datetime)
    ) %>%
    filter(!is.na(date), !is.na(PAR)) %>%
    # keep only the midday window [start_h, end_h)
    filter(hour >= start_h, hour < end_h) %>%
    group_by(date) %>%
    summarise(midday_mean_PAR = mean(PAR, na.rm = TRUE), .groups = "drop") %>%
    mutate(Location = source_label, line_type = linetype_value, color = color_value)
}


# Process all four files (12:00–14:00)
df1 <- process_par_file("CC_10m_PAR.xlsx", "Coral City, 10m", 'solid', '#f75f55', 12, 14)
df2 <- process_par_file("CC_40m_PAR.xlsx", "Coral City, 40m", 'solid', "#00A9FF", 12, 14)
df3 <- process_par_file("MF_10m_PAR.xlsx", "Martha’s Finyard, 10m", 'twodash', "#f75f55", 12, 14)
df4 <- process_par_file("MF_40m_PAR.xlsx", "Martha’s Finyard, 40m", 'twodash', "#00A9FF", 12, 14)

# Process all four files
df5 <- process_par_file("PAR_12m_July22_Sept22.xlsx", "Martha’s Finyard, 10m", 'twodash', "#f75f55", 12, 14)
df6 <- process_par_file("PAR_36m_july22_Sept22.xlsx", "Martha’s Finyard, 40m", 'twodash', "#00A9FF", 12, 14)

# Combine them
all_data2 <- bind_rows( df5, df6)

all_data <- bind_rows(df1, df2, df3, df4)

PAR_midday <- ggplot(all_data, aes(x = date, y = midday_mean_PAR, color = Location, linetype = Location)) +
  geom_line(size = 0.3) +
  scale_color_manual(values = setNames(all_data$color, all_data$Location)) +
  scale_linetype_manual(values = setNames(all_data$line_type, all_data$Location)) +
  scale_x_date(date_labels = "%m/%y", date_breaks = "1 month") +
  labs(title = "Midday average PAR",
       x = "Date (MM/YY)",
       y = expression(PAR~(mu*mol~m^{-2}~s^{-1}))) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

PAR_midday

# Mean midday PAR

# Extract Location and Depth from the combined column
all_data <- all_data %>%
  separate(Location, into = c("Location", "Depth"), sep = ", ") %>%
  mutate(Depth = trimws(Depth))

# Filter only July 2023
par_july <- all_data %>%
  filter(month(date) == 7 & year(date) == 2023)

# Compute mean PAR per Location and Depth
mean_par_july <- par_july %>%
  group_by(Location, Depth) %>%
  summarise(mean_PAR = mean(midday_mean_PAR, na.rm = TRUE))

# View result
print(mean_par_july)
# A tibble: 4 × 3
# Groups:   Location [2]
#Location         Depth mean_PAR
#<chr>            <chr>    <dbl>
#1 Coral City       10m      310 
#2 Coral City       40m      45.4
#3 Martha’s Finyard 10m      430 
#4 Martha’s Finyard 40m      137 

# Filter only nov 22
all_data2 <- all_data2 %>%
  separate(Location, into = c("Location", "Depth"), sep = ", ") %>%
  mutate(Depth = trimws(Depth))

par_nov <- all_data2 %>%
  filter(month(date) == 9 & year(date) == 2022)

# Compute mean PAR per Location and Depth
mean_par_nov <- par_nov %>%
  group_by(Location, Depth) %>%
  summarise(mean_PAR = mean(midday_mean_PAR, na.rm = TRUE))

# View result
print(mean_par_nov)


# Location         Depth mean_PAR
# <chr>            <chr>    <dbl>
#   1 Martha’s Finyard 10m       455.
# 2 Martha’s Finyard 40m       190.
restore_location <- function(dat) {
  if ("Depth" %in% names(dat)) {
    dat <- tidyr::unite(
      dat, "Location", Location, Depth, sep = ", "
    )
  }
  dat
}

all_data <- restore_location(all_data)
all_data2 <- restore_location(all_data2)
all_temp2 <- restore_location(all_temp2)
#### joining data from winter and summer ####
all_data
all_data2
all_data3 <- bind_rows( all_data, all_data2)


# Keep historical data in the figure, but determine the actual monitoring gap
# from both variables rather than deleting observations using fixed dates.
all_temp3 <- bind_rows(all_temp, all_temp2)
recorded_dates <- sort(unique(c(
  all_data3$date[is.finite(all_data3$midday_mean_PAR)],
  all_temp3$date[is.finite(all_temp3$mean_temp)]
)))
gap_start <- max(recorded_dates[year(recorded_dates) == 2022]) + 1
gap_end <- min(recorded_dates[year(recorded_dates) == 2023]) - 1
stopifnot(is.finite(as.numeric(gap_start)),
          is.finite(as.numeric(gap_end)), gap_start < gap_end)

# No observations are masked. Group by year in the plots so that lines
# do not connect the two separate monitoring periods.
all_data3_gapfixed <- all_data3

PAR <- ggplot(all_data3_gapfixed, aes(x = date, y = midday_mean_PAR,
                             color = Location, linetype = Location,
                             group = interaction(Location, year(date)))) +
  geom_line(size = 0.3) +
  # vertical lines to mark break
  geom_vline(xintercept = as.numeric(gap_start), linetype = "dashed", color = "gray") +
  geom_vline(xintercept = as.numeric(gap_end), linetype = "dashed", color = "gray") +
  scale_color_manual(values = setNames(all_data3$color, all_data3$Location)) +
  scale_linetype_manual(values = setNames(all_data3$line_type, all_data3$Location)) +
  scale_x_date(
    date_labels = "%m/%y", 
    date_breaks = "1 month", 
    expand = c(0,0)
  ) +
  scale_x_break(c(gap_start, gap_end)) +   # axis break
  labs(#title = "Midday average PAR",
       x = "Date (MM/YY)",
       y = expression(PAR~(mu*mol~m^{-2}~s^{-1}))) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.title.x.top = element_blank()
  )
PAR


all_temp
all_temp2
all_temp3 <- bind_rows( all_temp, all_temp2)

temp <- ggplot(all_temp3, aes(x = date, y = mean_temp,
                             color = Location, linetype = Location,
                             group = interaction(Location, year(date)))) +
  geom_line(size = 0.3) +
  # vertical lines to mark break
  geom_vline(xintercept = as.numeric(gap_start), linetype = "dashed", color = "gray") +
  geom_vline(xintercept = as.numeric(gap_end), linetype = "dashed", color = "gray") +
  scale_color_manual(values = setNames(all_temp3$color, all_temp3$Location)) +
  scale_linetype_manual(values = setNames(all_temp3$line_type, all_temp3$Location)) +
  scale_x_date(
    date_labels = "%m/%y", 
    date_breaks = "1 month", 
    expand = c(0,0)
  ) +
  scale_x_break(c(gap_start, gap_end)) +   # axis break
  labs(#title = "Daily average temperature",
       x = "Date (MM/YY)",
       y = "Temperature (°C)",
       color = "Location",
       linetype = "Location") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.title.x.top = element_blank()
  )
temp


#### combined plots  ####

combined <- (PAR / temp) 
combined <- combined + plot_layout(widths = c(1.4, 0.6)) +
 # plot_annotation(tag_levels = "B") +
  plot_layout(heights = c(1, 1)) +
  theme(plot.margin = margin(10, 10, 10, 10))
combined

ggsave("combined_loggers_midday2.pdf", combined, width = 6, height = 4)



#### plots for revision ####
fig_theme <- theme_minimal(base_size = 7) +
  theme(
    text = element_text(size = 7),
    
    axis.title = element_text(size = 7),
    axis.text = element_text(size = 6),
    axis.text.x = element_text(size = 6, angle = 45, hjust = 1),
    
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    
    strip.text = element_text(size = 6),
    
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    axis.title.x.top = element_blank()
  )

PAR <- ggplot(all_data3_gapfixed, aes(x = date, y = midday_mean_PAR,
                                      color = Location, linetype = Location,
                                      group = interaction(Location, year(date)))) +
  geom_line(linewidth = 0.23) +
  geom_vline(xintercept = as.numeric(gap_start), linetype = "dashed", color = "gray") +
  geom_vline(xintercept = as.numeric(gap_end), linetype = "dashed", color = "gray") +
  scale_color_manual(values = setNames(all_data3$color, all_data3$Location)) +
  scale_linetype_manual(values = setNames(all_data3$line_type, all_data3$Location)) +
  scale_x_date(
    date_labels = "%m/%y",
    date_breaks = "1 month",
    expand = c(0, 0)
  ) +
  scale_x_break(c(gap_start, gap_end)) +
  labs(
    x = NULL,
    y = expression(PAR~(mu*mol~m^{-2}~s^{-1})),
    color = "Location",
    linetype = "Location"
  ) +
  fig_theme+ 
  theme(
    legend.position = "none"
  )

temp <- ggplot(all_temp3, aes(x = date, y = mean_temp,
                              color = Location, linetype = Location,
                                      group = interaction(Location, year(date)))) +
  geom_line(linewidth = 0.23) +
  geom_vline(xintercept = as.numeric(gap_start), linetype = "dashed", color = "gray") +
  geom_vline(xintercept = as.numeric(gap_end), linetype = "dashed", color = "gray") +
  scale_color_manual(values = setNames(all_temp3$color, all_temp3$Location)) +
  scale_linetype_manual(values = setNames(all_temp3$line_type, all_temp3$Location)) +
  scale_x_date(
    date_labels = "%m/%y",
    date_breaks = "1 month",
    expand = c(0, 0)
  ) +
  scale_x_break(c(gap_start, gap_end)) +
  labs(
    x = "Date (MM/YY)",
    y = "Temperature (°C)",
    color = "Location",
    linetype = "Location"
  ) +
   fig_theme+ 
   theme(
     legend.position = "none"
   )

combined <- (PAR / temp) 
combined <- combined +
  #plot_layout(heights = c(1, 1.4)) +
  # plot_annotation(tag_levels = "B") +
  plot_layout(heights = c(1, 1)) 
combined

ggsave(
  "Fig_environment2.pdf",
  combined,
  width = 9,
  height = 7.5,
  units = "cm",
  device = cairo_pdf
)

ggsave(
  "PAR_panel.pdf",
  PAR,
  width = 9,
  height = 3.2,
  units = "cm",
  device = cairo_pdf
)

ggsave(
  "temp_panel.pdf",
  temp,
  width = 9,
  height = 3.2,
  units = "cm",
  device = cairo_pdf
)
#### Tables S1 and S2: common observation dates during the experiment ####

# Use the same dates at all four site-depth combinations, separately for
# PAR and temperature. Restrict dates to the experimental period.
experiment_start <- as.Date("2022-11-27")
experiment_end <- as.Date("2023-07-09")
expected_locations <- c("Coral City, 10m", "Coral City, 40m",
                        "Martha’s Finyard, 10m", "Martha’s Finyard, 40m")

common_logger_dates <- function(data, value_col) {
  dat <- data %>%
    ungroup() %>%
    dplyr::filter(date >= experiment_start, date <= experiment_end,
           Location %in% expected_locations,
           is.finite(.data[[value_col]]))

  # Each location should already contain one observation per day.
  stopifnot(!anyDuplicated(dat[c("date", "Location")]))

  # Retain only days for which all four locations have valid data.
  common_dates <- dat %>%
    group_by(date) %>%
    summarise(n_locations = n_distinct(Location), .groups = "drop") %>%
    dplyr::filter(n_locations == length(expected_locations)) %>%
    dplyr::select(date)

  if (nrow(common_dates) == 0L) {
    stop(paste("No common dates for", value_col))
  }
  semi_join(dat, common_dates, by = "date")
}

# Print available dates before restricting to the common period.
logger_coverage <- function(data, value_col) {
  data %>%
    ungroup() %>%
    filter(is.finite(.data[[value_col]])) %>%
    group_by(Location, year = year(date)) %>%
    summarise(first_date = min(date), last_date = max(date),
              n_days = n_distinct(date), .groups = "drop")
}

print(logger_coverage(all_data3, "midday_mean_PAR"))
print(logger_coverage(all_temp3, "mean_temp"))

par_common <- common_logger_dates(all_data3, "midday_mean_PAR")
temp_common <- common_logger_dates(all_temp3, "mean_temp")

# Exact dates and sample sizes for the revised manuscript.
common_period <- function(data, variable) {
  data %>%
    summarise(variable = variable, first_date = min(date),
              last_date = max(date), n_days = n_distinct(date),
              n_missing_days = as.integer(max(date) - min(date)) + 1L - n_days)
}
common_periods <- bind_rows(common_period(par_common, "PAR"),
                            common_period(temp_common, "Temperature"))
print(common_periods)

# Monthly ranges below are calculated only from matched observation days.
# Exclude months with fewer than two matched days from range summaries.


# PAR 
par_summary <- par_common %>%
  separate(Location, into = c("site", "depth"), sep = ", ") %>%
  mutate(depth = as.numeric(gsub("m", "", depth)),
         month = format(date, "%Y-%m")) %>%
  group_by(site, depth) %>%
  summarise(
    max_PAR_val  = max(midday_mean_PAR, na.rm = TRUE),
    month_max_PAR = month[which.max(midday_mean_PAR)],   # which.max on the original vector
    min_PAR_val  = min(midday_mean_PAR, na.rm = TRUE),
    month_min_PAR = month[which.min(midday_mean_PAR)],
    mean_PAR     = mean(midday_mean_PAR, na.rm = TRUE),
    sd_PAR = sd(midday_mean_PAR, na.rm = TRUE),
    n = sum(!is.na(midday_mean_PAR)),
    se_PAR = sd_PAR / sqrt(n),
    ci_lower = mean_PAR - 1.96 * se_PAR,
    ci_upper = mean_PAR + 1.96 * se_PAR,
    .groups = "drop"
  ) %>%
  rename(max_PAR = max_PAR_val, min_PAR = min_PAR_val)

# 2. Calculate monthly delta PAR
par_monthly_delta <- par_common %>%
  separate(Location, into = c("site", "depth"), sep = ", ") %>%
  mutate(
    depth = as.numeric(gsub("m", "", depth)),
    date = as.Date(date),
    month = format(date, "%Y-%m")
  ) %>%
  group_by(site, depth, month) %>%
  filter(n_distinct(date) >= 2L) %>%
  summarise(
    monthly_delta_PAR = max(midday_mean_PAR, na.rm = TRUE) - min(midday_mean_PAR, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(site, depth) %>%
  summarise(
    mean_delta_PAR = mean(monthly_delta_PAR, na.rm = TRUE),
    sd_delta_PAR = sd(monthly_delta_PAR, na.rm = TRUE),
    n_delta = n(),
    se_delta_PAR = sd_delta_PAR / sqrt(n_delta),
    .groups = "drop"
  )

# 3. Join the two tables
par_overall <- left_join(par_summary, par_monthly_delta, by = c("site", "depth"))

write.csv2(par_overall, "par.midday_common.csv", row.names = FALSE)
#  TEMPERATURE DATA 
temp_summary <- temp_common %>%
  separate(Location, into = c("site", "depth"), sep = ", ") %>%
  mutate(depth = as.numeric(gsub("m", "", depth)),
         month = format(date, "%Y-%m")) %>%
  group_by(site, depth) %>%
  summarise(
    min_temp = min(mean_temp, na.rm = TRUE),
    month_min_temp = month[which.min(mean_temp)],
    max_temp = max(mean_temp, na.rm = TRUE),
    month_max_temp = month[which.max(mean_temp)],
    mean_temp_val = mean(mean_temp, na.rm = TRUE),
    sd_temp = sd(mean_temp, na.rm = TRUE),
    n = sum(!is.na(mean_temp)),
    se_temp = sd_temp / sqrt(n),
    .groups = "drop"
  )

# 2. Calculate monthly delta temp
temp_monthly_delta <- temp_common %>%
  separate(Location, into = c("site", "depth"), sep = ", ") %>%
  mutate(depth = as.numeric(gsub("m", "", depth)),
         date = as.Date(date),
         month = format(date, "%Y-%m")
  ) %>%
  group_by(site, depth, month) %>%
  filter(n_distinct(date) >= 2L) %>%
  summarise(
    monthly_delta_temp = max(mean_temp, na.rm = TRUE) - min(mean_temp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(site, depth) %>%
  summarise(
    mean_delta_temp = mean(monthly_delta_temp, na.rm = TRUE),
    sd_delta_temp = sd(monthly_delta_temp, na.rm = TRUE),
    n_delta = n(),
    se_delta_temp = sd_delta_temp / sqrt(n_delta),
    .groups = "drop"
  )

temp_overall <- left_join(temp_summary, temp_monthly_delta, by = c("site", "depth"))
write.csv2(temp_overall, "temp_common.csv", row.names = FALSE)


print(par_overall, n = Inf, width = Inf)
print(temp_overall, n = Inf, width = Inf)
write.csv2(common_periods, "logger_common_periods.csv", row.names = FALSE)

par_overall2 <- par_overall %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

temp_overall2 <- temp_overall %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
write.csv2(temp_overall2, "temp_common.csv", row.names = FALSE)
write.csv2(par_overall2, "par.midday_common.csv", row.names = FALSE)
#### Statistical comparison of environmental conditions ####

library(nlme)

logger_contrasts <- list(
  "MF vs CC at 10 m" = c(
    "Martha’s Finyard, 10m", "Coral City, 10m"
  ),
  "MF vs CC at 40 m" = c(
    "Martha’s Finyard, 40m", "Coral City, 40m"
  ),
  "10 m vs 40 m at CC" = c(
    "Coral City, 10m", "Coral City, 40m"
  ),
  "10 m vs 40 m at MF" = c(
    "Martha’s Finyard, 10m", "Martha’s Finyard, 40m"
  )
)

test_logger_differences <- function(data, value_col) {
  
  wide <- data %>%
    dplyr::select(date, Location, all_of(value_col)) %>%
    pivot_wider(
      names_from = Location,
      values_from = all_of(value_col)
    ) %>%
    arrange(date) %>%
    mutate(day = as.numeric(date - min(date)))
  
  results <- lapply(names(logger_contrasts), function(label) {
    
    groups <- logger_contrasts[[label]]
    
    dat <- wide %>%
      mutate(
        difference = .data[[groups[1]]] - .data[[groups[2]]]
      )
    
    model <- gls(
      difference ~ 1,
      data = dat,
      correlation = corAR1(form = ~ day),
      method = "REML"
    )
    
    stats <- summary(model)$tTable
    
    tibble(
      comparison = label,
      n_days = nrow(dat),
      mean_difference = mean(dat$difference),
      estimate = stats[1, "Value"],
      SE = stats[1, "Std.Error"],
      t_value = stats[1, "t-value"],
      p_value = stats[1, "p-value"],
      AR1 = as.numeric(
        coef(model$modelStruct$corStruct,
             unconstrained = FALSE)
      )
    )
  })
  
  bind_rows(results) %>%
    mutate(
      p_adjusted = p.adjust(p_value, method = "holm")
    )
}

# PAR
par_stats <- test_logger_differences(
  par_common, "midday_mean_PAR"
)

# Temperature
temp_stats <- test_logger_differences(
  temp_common, "mean_temp"
)

print(par_stats, width = Inf)
print(temp_stats, width = Inf)

write.csv2(
  par_stats,
  "PAR_statistics.csv",
  row.names = FALSE
)

write.csv2(
  temp_stats,
  "Temperature_statistics.csv",
  row.names = FALSE
)