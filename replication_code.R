# =============================================================================
# Replication code for "International outbreak databases and routine epidemiological
# surveillance in the Democratic Republic of the Congo: a comparison, 2016–2019."
#
# What you need:
#   analysis_province_month.csv   one row per province, month and disease
#   analysis_national_month.csv   one row per month and disease (whole country)
#   event_records.csv             one row per outbreak record (39 records)
#
# Important columns in analysis_province_month.csv:
#   cases_adj      suspected cases, adjusted for weeks without a report
#   deaths_adj     deaths, adjusted the same way
#   pop            population of the province
#   ev_any_w2      1 = an outbreak record naming this province was active this month
#                  (from its start month to two months later); 0 = no record
#   ev_any_w3      the same, but using the end date given by the source
#   ev_any_allprov_w2  the same as ev_any_w2, but records naming no province count in every province
# =============================================================================

library(dplyr)
library(readr)

# -----------------------------------------------------------------------------
# Step 1. Read the data
# -----------------------------------------------------------------------------
province_month <- read_csv("analysis_province_month.csv", show_col_types = FALSE)
national_month <- read_csv("analysis_national_month.csv", show_col_types = FALSE)
records        <- read_csv("event_records.csv", show_col_types = FALSE)

# Readable disease names
disease_names <- c(cholera = "Cholera", measles = "Measles", yellow_fever = "Yellow fever",
                   viral_haemorrhagic_fever = "Ebola (VHF)", acute_flaccid_paralysis = "Polio (AFP)",
                   meningitis = "Meningitis", mpox = "Mpox", malaria = "Malaria", typhoid = "Typhoid")
province_month$disease_name <- disease_names[province_month$disease]
national_month$disease_name <- disease_names[national_month$disease]

# The five diseases that had outbreak records in 2016-2019
diseases_with_records <- c("Cholera", "Measles", "Yellow fever", "Ebola (VHF)", "Polio (AFP)")

# Records use different disease names: translate them to the routine names
records$disease_name <- recode(records$disease, "Ebola" = "Ebola (VHF)", "Polio" = "Polio (AFP)")

# Quick checks: we expect 39 records, 17 outbreaks and 1248 province-months per disease
#nrow(records)
#n_distinct(records$event_id)
#province_month %>% count(disease_name)


# -----------------------------------------------------------------------------
# Step 2. Disease composition
# -----------------------------------------------------------------------------
# 2a. Outbreak records and outbreaks per disease
records %>%
  group_by(disease_name) %>%
  summarise(records = n(),
            outbreaks = n_distinct(event_id),
            sources = n_distinct(source))

# 2b. Suspected cases and deaths per disease in routine surveillance
cases_per_disease <- province_month %>%
  group_by(disease_name) %>%
  summarise(cases = sum(cases, na.rm = TRUE),
            deaths = sum(deaths, na.rm = TRUE))
cases_per_disease

# 2c. Share of cases among the seven diseases covered by both types of source
seven <- c(diseases_with_records, "Meningitis", "Mpox")
cases_per_disease %>%
  filter(disease_name %in% seven) %>%
  mutate(share_of_cases = round(100 * cases / sum(cases), 1),
         share_of_deaths = round(100 * deaths / sum(deaths), 1))


# -----------------------------------------------------------------------------
# Step 3. Temporal concordance (Table 1)
# -----------------------------------------------------------------------------
# We keep the five diseases with records and the province-months with routine data.
data <- province_month %>%
  filter(disease_name %in% diseases_with_records, !is.na(cases_adj))

# 3a. Share of all cases that occurred in months with an outbreak record
share_of_cases <- data %>%
  group_by(disease_name) %>%
  summarise(record_months = sum(ev_any_w2),
            cases_in_record_months = sum(cases_adj[ev_any_w2 == 1]),
            all_cases = sum(cases_adj),
            share_of_cases = round(100 * cases_in_record_months / all_cases, 1))
share_of_cases

# 3b. Within-province ratio
# For each province with at least one record month (and at least one other month):
#   mean cases in months with a record / mean cases in months without one.
# Then take the median over these provinces.
ratio_per_province <- data %>%
  group_by(disease_name, province) %>%
  filter(any(ev_any_w2 == 1), any(ev_any_w2 == 0)) %>%
  summarise(mean_with_record = mean(cases_adj[ev_any_w2 == 1]),
            mean_without_record = mean(cases_adj[ev_any_w2 == 0]),
            .groups = "drop") %>%
  mutate(ratio = mean_with_record / mean_without_record) %>%
  filter(is.finite(ratio))                 # drop provinces with no cases in other months

within_province_ratio <- ratio_per_province %>%
  group_by(disease_name) %>%
  summarise(provinces = n(),
            median_ratio = round(median(ratio), 2))
within_province_ratio

# 3c. The 10% of province-months with the most cases: how many had a record?
top_months <- data %>%
  group_by(disease_name) %>%
  mutate(top_10_percent = cases_adj >= quantile(cases_adj, 0.9) & cases_adj > 0) %>%
  summarise(top_months = sum(top_10_percent),
            top_months_with_record = sum(top_10_percent & ev_any_w2 == 1))
top_months

# Table 1: the three measures together
table1 <- share_of_cases %>%
  select(disease_name, share_of_cases) %>%
  left_join(within_province_ratio, by = "disease_name") %>%
  left_join(top_months, by = "disease_name")
table1


# -----------------------------------------------------------------------------
# Step 4. Timing: when did records start compared with the case peak?
# -----------------------------------------------------------------------------
# For every record that names provinces and starts in 2016-2019, and for every
# named province, find the month with the most cases within 6 months before or
# after the record start. Lag = record start minus that month (negative = record first).

month_number <- function(ym) as.integer(substr(ym, 1, 4)) * 12 + as.integer(substr(ym, 6, 7))

timing <- records %>%
  filter(timing_use == 1, geo == "province", substr(start, 1, 4) >= "2016",
         disease_name %in% diseases_with_records) %>%
  tidyr::separate_rows(provinces, sep = ";") %>%       # one row per record and province
  rename(province = provinces)

timing$lag <- NA
for (i in seq_len(nrow(timing))) {
  nearby <- data %>%
    filter(disease_name == timing$disease_name[i],
           province == timing$province[i],
           abs(month_number(ym) - month_number(timing$start[i])) <= 6)
  if (nrow(nearby) > 0 && max(nearby$cases_adj) > 0) {
    peak_month <- nearby$ym[which.max(nearby$cases_adj)]
    timing$lag[i] <- month_number(timing$start[i]) - month_number(peak_month)
  }
}

timing %>%
  group_by(disease_name) %>%
  summarise(record_provinces = n(),
            median_lag = median(lag, na.rm = TRUE),
            q1 = quantile(lag, 0.25, na.rm = TRUE),
            q3 = quantile(lag, 0.75, na.rm = TRUE))


# -----------------------------------------------------------------------------
# Step 5. Geographical concordance
# -----------------------------------------------------------------------------
# 5a. Which provinces were named in records of each disease?
named_provinces <- records %>%
  filter(geo == "province") %>%
  tidyr::separate_rows(provinces, sep = ";") %>%
  distinct(disease_name, province = provinces) %>%
  mutate(named = 1)

# 5b. Cumulative incidence per province (cases per 100,000 over 2016-2019)
province_totals <- province_month %>%
  filter(disease_name %in% diseases_with_records) %>%
  group_by(disease_name, province) %>%
  summarise(cases = sum(cases_adj, na.rm = TRUE),
            population = mean(pop),
            record_months = sum(ev_any_w2),
            .groups = "drop") %>%
  mutate(incidence = cases / population * 100000) %>%
  left_join(named_provinces, by = c("disease_name", "province")) %>%
  mutate(named = ifelse(is.na(named), 0, 1)) %>%
  group_by(disease_name) %>%
  mutate(rank = rank(-incidence, ties.method = "first")) %>%   # 1 = highest incidence
  ungroup()

# 5c. Share of cases in named provinces, top-5 named, and Spearman correlation
province_totals %>%
  group_by(disease_name) %>%
  summarise(provinces_named = sum(named),
            share_of_cases_named = round(100 * sum(cases[named == 1]) / sum(cases), 1),
            top5_named = sum(rank <= 5 & named == 1),
            spearman_rho = round(cor(incidence, record_months, method = "spearman"), 2),
            p_value = round(cor.test(incidence, record_months, method = "spearman", exact = FALSE)$p.value, 3))


# -----------------------------------------------------------------------------
# Step 6. Additional analyses
# -----------------------------------------------------------------------------
# A small helper that repeats Step 3a and 3b for any record column and any count.
# record_column: which 0/1 column says "record active" ; count_column: cases_adj or deaths_adj
concordance <- function(d, record_column, count_column) {
  d$record <- d[[record_column]]
  d$count  <- d[[count_column]]
  d <- d %>% filter(!is.na(count))

  share <- d %>%
    group_by(disease_name) %>%
    summarise(share = round(100 * sum(count[record == 1]) / sum(count), 1))

  ratio <- d %>%
    group_by(disease_name, province) %>%
    filter(any(record == 1), any(record == 0)) %>%
    summarise(r = mean(count[record == 1]) / mean(count[record == 0]), .groups = "drop") %>%
    filter(is.finite(r)) %>%
    group_by(disease_name) %>%
    summarise(median_ratio = round(median(r), 2))

  left_join(share, ratio, by = "disease_name")
}

# 6a. Record window: the sources' own end dates instead of start + 2 months
concordance(data, "ev_any_w3", "cases_adj")

# 6b. Seasonality: compare record months only with the same calendar months in other years
data %>%
  group_by(disease_name, province) %>%
  filter(any(ev_any_w2 == 1)) %>%
  summarise(record_mean = mean(cases_adj[ev_any_w2 == 1]),
            same_months_other_years = mean(cases_adj[ev_any_w2 == 0 & month %in% month[ev_any_w2 == 1]]),
            .groups = "drop") %>%
  mutate(ratio = record_mean / same_months_other_years) %>%
  filter(is.finite(ratio)) %>%
  group_by(disease_name) %>%
  summarise(median_ratio = round(median(ratio), 2))

# 6c. Deaths instead of suspected cases
deaths_data <- province_month %>% filter(disease_name %in% diseases_with_records)
concordance(deaths_data, "ev_any_w2", "deaths_adj")

# 6d. Records naming no province counted in every province
concordance(data, "ev_any_allprov_w2", "cases_adj")

# 6e. National level: all records, with or without a province
national_month %>%
  filter(disease_name %in% diseases_with_records) %>%
  group_by(disease_name) %>%
  summarise(share_start_plus_2 = round(100 * sum(cases_adj[ev_any_w2 == 1]) / sum(cases_adj), 1),
            ratio_start_plus_2 = round(mean(cases_adj[ev_any_w2 == 1]) / mean(cases_adj[ev_any_w2 == 0]), 2),
            share_end_date     = round(100 * sum(cases_adj[ev_any_w3 == 1]) / sum(cases_adj), 1),
            ratio_end_date     = round(mean(cases_adj[ev_any_w3 == 1]) / mean(cases_adj[ev_any_w3 == 0]), 2))

# 6f. Coarser units: whole province-years instead of province-months
province_years <- province_month %>%
  filter(disease_name %in% seven, !is.na(cases_adj)) %>%
  group_by(disease_name, province, year) %>%
  summarise(cases = sum(cases_adj),
            had_record = any(ev_any_w2 == 1),
            at_least_one_case = sum(cases) > 0,
            .groups = "drop")

province_years %>%
  group_by(disease_name) %>%
  summarise(years_with_record = sum(had_record),
            share_of_cases = round(100 * sum(cases[had_record]) / sum(cases), 1),
            years_with_at_least_one_case = sum(at_least_one_case),
            all_province_years = n())
