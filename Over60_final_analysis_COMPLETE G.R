# Analysis script
usePackage <- function(p) 
{
  if (!is.element(p, installed.packages()[,1]))
    install.packages(p, dep = TRUE)
  library(p, character.only = TRUE)
}

usePackage("dplyr"); usePackage("tidyr"); usePackage("vroom")
usePackage("tictoc"); usePackage("ggplot2"); usePackage("gnm")
usePackage("knitr");  usePackage("readr");  usePackage("viridis")
usePackage("kableExtra")

# Output path
out_path <- "data/"

#Standard error
se <- function(x) sd(x)/sqrt(length(x))

#Non-clustered proportions + CIs
summ_se_tab <- function(x) {
  means <- mean(x)
  ses <- se(x)
  ci_lower <- means - (ses*1.96)
  ci_upper <- means + (ses*1.96)
  summ_ses_tabs <- round(data.frame(mean=means, lower_ci=ci_lower, upper_ci=ci_upper),digits=4)*100
  return(summ_ses_tabs)
}

#Non-clustered proportions + CIs + others
summ_se_tab_full <- function(x) {
  means <- mean(x)
  mins <- min(x)
  maxs <- max(x)
  meds <- median(x)
  ses <- se(x)
  ci_lower <- means - (ses*1.96)
  ci_upper <- means + (ses*1.96)
  summ_ses_tabs <- round(data.frame(mean=means, lower_ci=ci_lower, upper_ci=ci_upper,median=meds,min=mins,max=maxs),digits=4)
  return(summ_ses_tabs)
}		

tic()
seasonal_data <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_PARTIAL_VACCINATED_COHORT_V4_v2.txt")
toc()

tic()
flat_data_full <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_FLAT_v2.txt")
toc()

tic()
flat_data <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_PARTIAL_VACCINATED_COHORT_FLAT.txt")
toc()

tic()
flat_data_never <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_NEVER_VACCINATED_COHORT_FLAT.txt")
toc()

tic()
flat_data_fully <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_seasonal_influenza_vaccine_dataset_selected_seasons_full_season_after_reg_no_transfers_FULLY_VACCINATED_COHORT_FLAT.txt")
toc()

colSums(is.na(seasonal_data[, c(
  "days_antibiotic_exposure_sept_to_apr",
  "rti_days_antibiotic_exposure_sept_to_apr",
  "uti_days_antibiotic_exposure_sept_to_apr"
)]))

# Cleaning
flat_data$pracid <- as.factor(flat_data$pracid)
flat_data$male <- ifelse(flat_data$gender=="M", 1, 0)
flat_data$female <- ifelse(flat_data$gender=="F", 1, 0)
flat_data$imd_most_deprived <- ifelse(flat_data$e2019_imd_5=="most_deprived", 1, 0)
flat_data$imd_second_most_deprived <- ifelse(flat_data$e2019_imd_5=="second_most_deprived", 1, 0)
flat_data$imd_third_least_deprived <- ifelse(flat_data$e2019_imd_5=="third_least_deprived", 1, 0)
flat_data$imd_second_least_deprived <- ifelse(flat_data$e2019_imd_5=="second_least_deprived", 1, 0)
flat_data$imd_least_deprived <- ifelse(flat_data$e2019_imd_5=="least_deprived", 1, 0)
flat_data$imd_missing <- ifelse(flat_data$e2019_imd_5=="missing", 1, 0)
flat_data$rural <- ifelse(flat_data$e2011_urban_rural=="rural", 1, 0)
flat_data$urban <- ifelse(flat_data$e2011_urban_rural=="urban", 1, 0)
flat_data$rural_urban_unknown <- ifelse(flat_data$e2011_urban_rural=="missing", 1, 0)
flat_data$ethnic_asian <- ifelse(flat_data$summarised_ethnicity=="Asian", 1, 0)
flat_data$ethnic_black <- ifelse(flat_data$summarised_ethnicity=="Black", 1, 0)
flat_data$ethnic_mixed <- ifelse(flat_data$summarised_ethnicity=="Mixed", 1, 0)
flat_data$ethnic_other <- ifelse(flat_data$summarised_ethnicity=="Other", 1, 0)
flat_data$ethnic_unknown <- ifelse(flat_data$summarised_ethnicity=="Unknown", 1, 0)
flat_data$ethnic_white <- ifelse(flat_data$summarised_ethnicity=="White", 1, 0)
flat_data$prac_region <- ifelse(is.na(flat_data$prac_region), "prac_missing", flat_data$prac_region)
flat_data$prac_region <- gsub(" ", "_", flat_data$prac_region)
flat_data$prac_east_midlands <- ifelse(flat_data$prac_region=="East_Midlands", 1, 0)
flat_data$prac_east_of_england <- ifelse(flat_data$prac_region=="East_of_England", 1, 0)
flat_data$prac_london <- ifelse(flat_data$prac_region=="London", 1, 0)
flat_data$prac_north_east <- ifelse(flat_data$prac_region=="North_East", 1, 0)
flat_data$prac_north_west <- ifelse(flat_data$prac_region=="North_West", 1, 0)
flat_data$prac_south_central <- ifelse(flat_data$prac_region=="South_Central", 1, 0)
flat_data$prac_south_west <- ifelse(flat_data$prac_region=="South_West", 1, 0)
flat_data$prac_west_midlands <- ifelse(flat_data$prac_region=="West_Midlands", 1, 0)
flat_data$prac_yorkshire_and_humber <- ifelse(flat_data$prac_region=="Yorkshire_And_The_Humber", 1, 0)
flat_data$prac_missing <- ifelse(flat_data$prac_region=="prac_missing", 1, 0)
pneumovacc <- subset(seasonal_data, pneumococcal_vaccine==1)
flat_data$pneumococcal_vaccinated <- ifelse(flat_data$patientid %in% pneumovacc$patientid, 1, 0)
herpesvacc <- subset(seasonal_data, herpes_zoster_vaccine==1)
flat_data$herpes_zoster_vaccinated <- ifelse(flat_data$patientid %in% herpesvacc$patientid, 1, 0)
abpresc <- subset(seasonal_data, antibiotic_prescription_presence==1)
flat_data$antibiotic_prescribed <- ifelse(flat_data$patientid %in% abpresc$patientid, 1, 0)

# Excluding death in season seasons
seasonal_data <- subset(seasonal_data, death_in_season==0)
nrow(seasonal_data)

# Seasons available
pt_seasons <- data.frame(table(seasonal_data$patientid))
names(pt_seasons) <- c("patientid", "seasons_available")

vaccinated_seasons <- subset(seasonal_data, flu_vaccinated==1)
vaccinated_seasons2 <- data.frame(table(vaccinated_seasons$patientid))
names(vaccinated_seasons2) <- c("patientid", "seasons_vaccinated")

seasons_merge <- merge(pt_seasons, vaccinated_seasons2, by="patientid", all.x=TRUE)
seasons_merge$seasons_vaccinated[is.na(seasons_merge$seasons_vaccinated)] <- 0
seasons_merge$proportion_seasons_flu_vaccinated <- round((seasons_merge$seasons_vaccinated / seasons_merge$seasons_available), digits=4)

flat_data$seasons_available <- NULL	
flat_data$seasons_vaccinated <- NULL	
flat_data$proportion_seasons_flu_vaccinated <- NULL	
seasonal_data$seasons_available <- NULL	
seasonal_data$seasons_vaccinated <- NULL	
seasonal_data$proportion_seasons_flu_vaccinated <- NULL	

flat_data <- merge(flat_data, seasons_merge, by="patientid")
flat_data <- subset(flat_data, proportion_seasons_flu_vaccinated>0)
flat_data <- subset(flat_data, proportion_seasons_flu_vaccinated<1)
nrow(flat_data)

seasonal_data <- merge(seasonal_data, seasons_merge, by="patientid")
seasonal_data <- subset(seasonal_data, proportion_seasons_flu_vaccinated>0)
seasonal_data <- subset(seasonal_data, proportion_seasons_flu_vaccinated<1)
nrow(seasonal_data)
length(unique(seasonal_data$patientid))

died <- subset(seasonal_data, death_in_season==1)
flat_data$died <- ifelse(flat_data$patientid %in% died$patientid, 1, 0)

vaccinated_seasons <- subset(seasonal_data, flu_vaccinated==1)   
unvaccinated_seasons <- subset(seasonal_data, flu_vaccinated==0)   

baseline <- data.frame(
  n_patients = length(unique(flat_data$patientid)), 
  n_practices = length(unique(flat_data$pracid)),
  n_patient_seasons_available = nrow(seasonal_data),
  n_patient_seasons_flu_vaccinated = nrow(vaccinated_seasons),
  n_patients_pneumococcal_vaccinated = sum(flat_data$pneumococcal_vaccinated),
  n_patients_herpes_zoster_vaccinated = sum(flat_data$herpes_zoster_vaccinated),
  n_patients_antibiotic_prescribed = sum(flat_data$antibiotic_prescribed),
  n_antibiotic_prescribing_seasons = sum(seasonal_data$antibiotic_prescription_presence),
  n_antibiotic_prescriptions = sum(seasonal_data$n_antibiotic_prescriptions_per_season),
  n_ab_script_patient = round(sum(seasonal_data$n_antibiotic_prescriptions_per_season) / nrow(flat_data), digits=2),
  n_ab_script_patient_season = round(sum(seasonal_data$n_antibiotic_prescriptions_per_season) / nrow(seasonal_data), digits=2),
  n_days_antibiotic_exposure = sum(seasonal_data$days_antibiotic_exposure),
  n_expos_patient = round(sum(seasonal_data$days_antibiotic_exposure) / nrow(flat_data), digits=2),
  n_expos_patient_season = round(sum(seasonal_data$days_antibiotic_exposure) / nrow(seasonal_data), digits=2),
  n_patients_died_during_observation = sum(flat_data$died)
)

kable(baseline, col.names = c(
  "n patients", "n practices", "n patient-seasons", "n flu vaccinated patient-seasons",
  "n patients pneumococcal vaccinated", "n patients herpes zoster vaccinated",
  "1+ antibiotic prescriptions during observation", "n antibiotic prescribing patient-seasons",
  "n antibiotic prescriptions", "Mean antibiotic scripts / patient",
  "Mean antibiotic scripts / patient-season", "total days of antibiotic exposure",
  "Mean days exposed / patient", "Mean days exposed / patient-season",
  "n patients died during observation"
))

seasonal_data$flu_vaccinated <- as.factor(seasonal_data$flu_vaccinated)
seasonal_data$gender <- as.factor(seasonal_data$gender)
seasonal_data$e2019_imd_5 <- as.factor(seasonal_data$e2019_imd_5)
seasonal_data$e2011_urban_rural <- as.factor(seasonal_data$e2011_urban_rural)
seasonal_data$flu_at_risk_presence <- as.factor(seasonal_data$flu_at_risk_presence)
seasonal_data$flu_vaccinated_under_65 <- as.factor(seasonal_data$flu_vaccinated_under_65)
seasonal_data$flu_vaccinated_at_64 <- as.factor(seasonal_data$flu_vaccinated_at_64)
seasonal_data$herpes_zoster_vaccine <- as.factor(seasonal_data$herpes_zoster_vaccine)
seasonal_data$pneumococcal_vaccine <- as.factor(seasonal_data$pneumococcal_vaccine)
seasonal_data$flu_at_risk_count <- as.factor(seasonal_data$flu_at_risk_count)

seasonal_data$e2011_urban_rural <- relevel(seasonal_data$e2011_urban_rural, ref="urban")
seasonal_data$e2019_imd_5 <- relevel(seasonal_data$e2019_imd_5, ref="most_deprived")
seasonal_data$flu_at_risk_count <- relevel(seasonal_data$flu_at_risk_count, ref="0")

seasonal_data$age_in_season_centered <- scale(seasonal_data$age_in_season)
seasonal_data$interaction_count_centered <- scale(seasonal_data$interaction_count)
seasonal_data$combined_sum_comorbidity_score_centered <- scale(seasonal_data$combined_sum_comorbidity_score)
seasonal_data$flu_vacc_days_since_season_start_centered <- scale(seasonal_data$flu_vacc_days_since_season_start)
seasonal_data$individual_flu_vacc_adopt_lag_centered <- scale(seasonal_data$individual_flu_vacc_adopt_lag)
seasonal_data$individual_practice_flu_vacc_adopt_lag_centered <- scale(seasonal_data$individual_practice_flu_vacc_adopt_lag)
seasonal_data$uptake_65over_centered <- scale(seasonal_data$uptake_65over)
seasonal_data$effectiveness_all_centered <- scale(seasonal_data$effectiveness_all)
seasonal_data$peak_ili_rate_100k_popn_centered <- scale(seasonal_data$peak_ili_rate_100k_popn)
seasonal_data$total_flu_case_rate_100k_popn_centered <- scale(seasonal_data$total_flu_case_rate_100k_popn)
seasonal_data$proportion_seasons_flu_vaccinated_centered <- scale(seasonal_data$proportion_seasons_flu_vaccinated)
seasonal_data$n_respiratory_infection_observations_per_season_14days_less_concatenated_centered <- scale(seasonal_data$n_respiratory_infection_observations_per_season_14days_less_concatenated)
seasonal_data$n_urinary_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr_centered <- scale(seasonal_data$n_urinary_tract_infection_observations_per_season_14days_less_concatenated_sept_to_apr)
seasonal_data$n_acute_gastroenteritis_observations_per_season_14days_less_concatenated_sept_to_apr_centered <- scale(seasonal_data$n_acute_gastroenteritis_observations_per_season_14days_less_concatenated_sept_to_apr)

seasonal_data$age_in_season_65 <- seasonal_data$age_in_season - 65

tic()
seasonal_data_2010 <- vroom("P:\\CPRD_over_sixty_raw_datasets\\First_round_processed_data\\Extract_A\\Extract_A_2010_prescribing.txt")
toc()

seasonal_data_2010_keep <- seasonal_data_2010 %>% 
  semi_join(seasonal_data, by = "patientid")

seasonal_all <- bind_rows(seasonal_data, seasonal_data_2010_keep)

seasonal_all_step1 <- seasonal_all[order(seasonal_all$patientid, seasonal_all$flu_season), ]

seasonal_all_step3 <- seasonal_all_step1 %>%
  mutate(
    days_antibiotic_exposure_out_after = days_antibiotic_exposure - days_antibiotic_exposure_sept_to_apr,
    season_year = as.integer(gsub("_season", "", flu_season))
  )

seasonal_all_step5 <- seasonal_all_step3 %>%
  arrange(patientid, season_year) %>%
  group_by(patientid) %>%
  mutate(row_index = row_number()) %>%
  left_join(
    seasonal_all_step3 %>%
      arrange(patientid, season_year) %>%
      group_by(patientid) %>%
      mutate(row_index = row_number() + 1) %>%
      select(patientid, row_index, days_antibiotic_exposure_out_after) %>%
      rename(days_antibiotic_exposure_out = days_antibiotic_exposure_out_after),
    by = c("patientid", "row_index")
  ) %>%
  select(-row_index)

seasonal_all_final <- seasonal_all_step5 %>%
  select(-season_year)

# Check NAs in first seasons
first_seasons <- seasonal_all_step5 %>%
  arrange(patientid, season_year) %>%
  group_by(patientid) %>%
  slice(1) %>%
  ungroup()

na_count <- sum(is.na(first_seasons$days_antibiotic_exposure_out))
total_patients <- nrow(first_seasons)
cat("NA count for first seasons:", na_count, "\n")
cat("Total number of patients:", total_patients, "\n")

seasonal_all_final2 <- seasonal_all_final %>%
  filter(!is.na(days_antibiotic_exposure_out))

summary(seasonal_all_final2$days_antibiotic_exposure_out)

seasonal_all_final3 <- seasonal_all_final2 %>%
  mutate(
    days_antibiotic_exposure_out = pmin(days_antibiotic_exposure_out, 123, na.rm = FALSE)
  )

seasonal_all_final4 <- seasonal_all_final3 %>%
  group_by(patientid) %>%
  filter(any(flu_vaccinated == 1) & any(flu_vaccinated == 0)) %>%
  ungroup()

vacc_prop_check <- seasonal_all_final4 %>%
  mutate(flu_vaccinated_num = as.numeric(as.character(flu_vaccinated))) %>%
  group_by(patientid) %>%
  summarise(prop_vaccinated = mean(flu_vaccinated_num)) %>%
  ungroup()

seasonal_data <- seasonal_all_final4

################## Anchored comorbidity score

first_season_comorbidity <- seasonal_data %>%
  filter(flu_season != "2010_season") %>%
  mutate(season_year = as.integer(gsub("_season", "", flu_season))) %>%
  arrange(patientid, season_year) %>%
  group_by(patientid) %>%
  slice(1) %>%
  ungroup() %>%
  select(patientid, baseline_comorbidity_score = combined_sum_comorbidity_score)

seasonal_data <- seasonal_data %>%
  left_join(first_season_comorbidity, by = "patientid") %>%
  mutate(
    combined_sum_comorbidity_score_anchored = pmax(combined_sum_comorbidity_score, baseline_comorbidity_score)
  )

message("Check anchored >= baseline for all rows: ",
        all(seasonal_data$combined_sum_comorbidity_score_anchored >= 
              seasonal_data$baseline_comorbidity_score))

################## Create intervals

seasonal_data <- seasonal_data %>%
  mutate(
    interval_cens_sept = if_else(available_time_in_season >= 242, 242, available_time_in_season),
    loginterval_cens_sept = log(interval_cens_sept),
    interval_cens_oct = if_else(available_time_in_season >= 212, 212, available_time_in_season),
    loginterval_cens_oct = log(interval_cens_oct),
    interval_cens_nov = if_else(available_time_in_season >= 181, 181, available_time_in_season),
    loginterval_cens_nov = log(interval_cens_nov),
    interval_cens_dec = if_else(available_time_in_season >= 151, 151, available_time_in_season),
    loginterval_cens_dec = log(interval_cens_dec),
    interval_cens_jan = if_else(available_time_in_season >= 120, 120, available_time_in_season),
    loginterval_cens_jan = log(interval_cens_jan)
  )

seasonal_data$patientid2 <- as.factor(seasonal_data$patientid)

#### Descriptives
flat_data <- flat_data %>%
  semi_join(seasonal_all_final4, by = "patientid")

table(flat_data$gender)
prop.table(table(flat_data$gender))
table(flat_data$e2019_imd_5)
prop.table(table(flat_data$e2019_imd_5))
table(flat_data$prac_region)
prop.table(table(flat_data$prac_region))
table(flat_data$e2011_urban_rural)
prop.table(table(flat_data$e2011_urban_rural))
summary(flat_data$median_age_in_season)
summary(flat_data$median_interaction_count)
# summary(flat_data$median_combined_sum_comorbidity_score) # recalculated for anchored comorbidity score

# Per-patient median anchored comorbidity score (analysis seasons only)
median_anchored_comorbidity <- seasonal_data %>%
  filter(flu_season != "2010_season") %>%
  group_by(patientid) %>%
  summarise(
    median_anchored_comorbidity_score = median(combined_sum_comorbidity_score_anchored, na.rm = TRUE),
    .groups = "drop"
  )

# Summarise for Table 1 (median [IQR] and mean (SD))
summary_anchored_comorbidity <- median_anchored_comorbidity %>%
  summarise(
    median = median(median_anchored_comorbidity_score, na.rm = TRUE),
    q25    = quantile(median_anchored_comorbidity_score, 0.25, na.rm = TRUE),
    q75    = quantile(median_anchored_comorbidity_score, 0.75, na.rm = TRUE),
    mean   = mean(median_anchored_comorbidity_score, na.rm = TRUE),
    sd     = sd(median_anchored_comorbidity_score, na.rm = TRUE)
  )

cat(sprintf("Median [IQR]: %.1f [%.1f, %.1f]\n",
            summary_anchored_comorbidity$median,
            summary_anchored_comorbidity$q25,
            summary_anchored_comorbidity$q75)) # Median [IQR]: 0.0 [0.0, 1.0]

cat(sprintf("Mean (SD):    %.2f (%.2f)\n",
            summary_anchored_comorbidity$mean,
            summary_anchored_comorbidity$sd)) # Mean (SD):    0.55 (1.11)

################## FIGURE 1

seasonal_data <- seasonal_data %>%
  mutate(flu_vaccinated = as.numeric(as.character(flu_vaccinated)))

season_summary <- seasonal_data %>%
  group_by(flu_season) %>%
  summarise(
    percentage_vaccinated   = mean(flu_vaccinated, na.rm = TRUE) * 100,
    percentage_prescription = mean(antibiotic_prescription_presence, na.rm = TRUE) * 100,
    vaccine_effectiveness   = first(effectiveness_all[!is.na(effectiveness_all)])
  ) %>%
  ungroup() %>%
  mutate(
    flu_season = gsub("_season", "", flu_season),
    flu_season = factor(flu_season, levels = c("2011","2012","2013","2014","2015","2016","2017","2018"))
  )

ggplot(season_summary, aes(x = flu_season)) +
  geom_line(aes(y = percentage_vaccinated, linetype = "Vaccination Rate"), size = 1, group = 1) +
  geom_line(aes(y = percentage_prescription, linetype = "Prescription Rate"), size = 1, group = 1) +
  geom_line(aes(y = vaccine_effectiveness, linetype = "Vaccine Effectiveness"), size = 1, group = 1) +
  geom_point(aes(y = percentage_vaccinated, shape = "Vaccination Rate"), size = 4) +
  geom_point(aes(y = percentage_prescription, shape = "Prescription Rate"), size = 4) +
  geom_point(aes(y = vaccine_effectiveness, shape = "Vaccine Effectiveness"), size = 4) +
  scale_y_continuous(name = "Percentage (%)", limits = c(0, 100), breaks = seq(0, 100, by = 20)) +
  scale_linetype_manual(
    values = c("Vaccination Rate" = "solid", "Prescription Rate" = "dashed", "Vaccine Effectiveness" = "dotdash"),
    name = "Measure"
  ) +
  scale_shape_manual(
    values = c("Vaccination Rate" = 16, "Prescription Rate" = 17, "Vaccine Effectiveness" = 15),
    name = "Measure"
  ) +
  labs(x = "Flu Season", title = "Trends in Vaccination, Prescription Rates,\nAnd Vaccine Effectiveness\nSeptember 2011 – August 2019") +
  theme_minimal() +
  theme(axis.title.y = element_text(color = "black"), legend.title = element_text(size = 10), legend.text = element_text(size = 9))

ggsave(
  filename = paste0(out_path, "MANUSCRIPT Figure 1.png"),
  width = 10, height = 6, units = "in", dpi = 300
)

seasonal_data <- seasonal_data %>%
  mutate(flu_vaccinated = factor(flu_vaccinated, levels = c(0, 1)))

################## SUPPLEMENTARY FIGURE 1

available_in_each_season <- seasonal_data %>%
  group_by(flu_season) %>%
  summarise(
    individuals_available = n_distinct(patientid),
    median_age = median(age_in_season, na.rm = TRUE)
  )

max_individuals <- max(available_in_each_season$individuals_available, na.rm = TRUE)
max_median_age <- max(available_in_each_season$median_age, na.rm = TRUE)

ggplot(available_in_each_season, aes(x = flu_season)) +
  geom_bar(aes(y = individuals_available), stat = "identity", fill = "skyblue", alpha = 0.7) +
  geom_line(aes(y = median_age * max_individuals / max_median_age, group = 1), color = "darkred", linewidth = 1) +
  geom_point(aes(y = median_age * max_individuals / max_median_age), color = "darkred", size = 2) +
  scale_y_continuous(
    name = "Individuals Available",
    sec.axis = sec_axis(~ . * max_median_age / max_individuals, name = "Median Age in Season")
  ) +
  scale_x_discrete(labels = function(x) gsub("_season", "", x)) +
  labs(title = "Individuals Available and Median Age by Flu Season", x = "Flu Season") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.y.right = element_text(color = "darkred"),
    axis.text.y.right = element_text(color = "darkred")
  )

ggsave(
  filename = paste0(out_path, "SUPPLEMENTARY Figure 1.png"),
  width = 10, height = 6, units = "in", dpi = 300
)

################## Modelling helpers

fit_and_summarise <- function(formula, data, n_coefs) {
  model <- gnm(formula,
               data = data,
               family = poisson(link = "log"),
               eliminate = patientid2)
  
  coefs <- coef(model)
  X <- model.matrix(model)
  dof <- nrow(X) - ncol(X)
  coefs_var <- vcov(model)
  halfCI <- qt(0.975, dof) * sqrt(diag(coefs_var))
  
  ci_matrix <- exp(matrix(c(coefs - halfCI, coefs + halfCI), nrow = n_coefs))
  colnames(ci_matrix) <- c("lower_95", "upper_95")
  
  irr <- exp(coefs)
  
  list(model = model, irr = irr, ci = ci_matrix)
}

extract_all_coefs <- function(result, model_label) {
  irr <- result$irr
  ci <- result$ci
  
  data.frame(
    covariate = names(irr),
    model = model_label,
    irr = as.numeric(irr),
    lower = as.numeric(ci[, "lower_95"]),
    upper = as.numeric(ci[, "upper_95"])
  )
}

# Build two HTML tables (one per timeframe), outcomes as columns, 2dp
build_primary_html <- function(results, out_path) {
  
  primary_long <- bind_rows(
    lapply(c("all", "rti", "uti"), function(outcome) {
      lapply(c("sept", "jan"), function(month) {
        key <- paste0(outcome, "_", month)
        extract_all_coefs(results[[key]], outcome) %>%
          mutate(month = month)
      }) %>% bind_rows()
    })
  ) %>%
    mutate(irr_fmt = sprintf("%.2f (%.2f–%.2f)", irr, lower, upper))
  
  month_specs <- list(
    list(code = "sept", label = "September–April", file = "primary_results_sept.html"),
    list(code = "jan",  label = "January–April",   file = "primary_results_jan.html")
  )
  
  for (spec in month_specs) {
    
    tbl <- primary_long %>%
      filter(month == spec$code) %>%
      select(covariate, model, irr_fmt) %>%
      mutate(
        model = factor(model,
                       levels = c("all", "rti", "uti"),
                       labels = c("All Prescribing", "RTI-Related", "UTI-Related"))
      ) %>%
      pivot_wider(names_from = model, values_from = irr_fmt)
    
    html <- tbl %>%
      kable(
        format = "html",
        col.names = c("Covariate", "All Prescribing", "RTI-Related", "UTI-Related"),
        align = c("l", "r", "r", "r"),
        caption = paste0("Primary Analysis: Covariate IRRs (95% CI) — ", spec$label)
      ) %>%
      kable_styling(
        bootstrap_options = c("striped", "hover", "condensed"),
        full_width = FALSE,
        font_size = 12
      )
    
    save_kable(html, file = paste0(out_path, spec$file))
    message("Table saved to ", out_path, spec$file)
  }
}

# Build sensitivity HTML tables (sept and jan, outcomes as columns, 2dp)
build_sensitivity_html <- function(results_a, results_b, label_a, label_b,
                                   caption_text, filename) {
  
  sens_long <- bind_rows(
    lapply(c("all", "rti", "uti"), function(outcome) {
      lapply(c("sept", "jan"), function(month) {
        key <- paste0(outcome, "_", month)
        bind_rows(
          extract_all_coefs(results_a[[key]], label_a) %>%
            mutate(outcome = outcome, month = month),
          extract_all_coefs(results_b[[key]], label_b) %>%
            mutate(outcome = outcome, month = month)
        )
      }) %>% bind_rows()
    })
  ) %>%
    mutate(irr_fmt = sprintf("%.2f (%.2f–%.2f)", irr, lower, upper))
  
  month_specs <- list(
    list(code = "sept", label = "September–April"),
    list(code = "jan",  label = "January–April")
  )
  
  for (spec in month_specs) {
    
    tbl <- sens_long %>%
      filter(month == spec$code) %>%
      select(outcome, covariate, model, irr_fmt) %>%
      mutate(
        outcome = factor(outcome,
                         levels = c("all", "rti", "uti"),
                         labels = c("All Prescribing", "RTI-Related", "UTI-Related"))
      ) %>%
      pivot_wider(names_from = outcome, values_from = irr_fmt)
    
    # Group by model (label_a / label_b)
    tbl_a <- tbl %>% filter(model == label_a) %>% select(-model)
    tbl_b <- tbl %>% filter(model == label_b) %>% select(-model)
    
    html_a <- tbl_a %>%
      kable(
        format = "html",
        col.names = c("Covariate", "All Prescribing", "RTI-Related", "UTI-Related"),
        align = c("l", "r", "r", "r"),
        caption = paste0(caption_text, " — ", label_a, " (", spec$label, ")")
      ) %>%
      kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                    full_width = FALSE, font_size = 12)
    
    html_b <- tbl_b %>%
      kable(
        format = "html",
        col.names = c("Covariate", "All Prescribing", "RTI-Related", "UTI-Related"),
        align = c("l", "r", "r", "r"),
        caption = paste0(caption_text, " — ", label_b, " (", spec$label, ")")
      ) %>%
      kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                    full_width = FALSE, font_size = 12)
    
    month_tag <- spec$code
    fname_a <- paste0(out_path, gsub("\\.html$", paste0("_", month_tag, "_", gsub("[^a-zA-Z]", "", label_a), ".html"), filename))
    fname_b <- paste0(out_path, gsub("\\.html$", paste0("_", month_tag, "_", gsub("[^a-zA-Z]", "", label_b), ".html"), filename))
    
    save_kable(html_a, file = fname_a)
    save_kable(html_b, file = fname_b)
    message("Tables saved for ", spec$label)
  }
}

################## Model config

months <- c("sept", "oct", "nov", "dec", "jan")

month_suffix <- c(
  sept = "_sept_to_apr",
  oct  = "_oct_to_apr",
  nov  = "_nov_to_apr",
  dec  = "_dec_to_apr",
  jan  = "_jan_to_apr"
)

outcome_map <- list(
  all = "days_antibiotic_exposure",
  rti = "rti_days_antibiotic_exposure",
  uti = "uti_days_antibiotic_exposure"
)

rhs <- "flu_vaccinated + flu_season + herpes_zoster_vaccine + pneumococcal_vaccine + interaction_count + combined_sum_comorbidity_score_anchored + ifelse(flu_vaccinated==\"1\",1,0):age_in_season_65 + days_antibiotic_exposure_out"

n_coefs_main <- 14

################## Fit main models

results_main <- list()

for (outcome_name in names(outcome_map)) {
  for (month in months) {
    dv <- paste0(outcome_map[[outcome_name]], month_suffix[[month]])
    offset_var <- paste0("loginterval_cens_", month)
    form <- as.formula(paste0(dv, " ~ ", rhs, " + offset(", offset_var, ")"))
    key <- paste0(outcome_name, "_", month)
    message("Fitting: ", key)
    results_main[[key]] <- fit_and_summarise(form, seasonal_data, n_coefs_main)
    gc()
  }
}

################## FIGURE 2: Primary results

label_map <- c(
  "All" = "All Prescribing",
  "RTI" = "RTI-Related Prescribing",
  "UTI" = "UTI-Related Prescribing"
)

pos <- position_dodge(width = 0.5)

bind_rows(
  lapply(names(results_main), function(key) {
    parts <- strsplit(key, "_")[[1]]
    data.frame(
      outcome_type = parts[1],
      month        = parts[2],
      IRR          = results_main[[key]]$irr[1],
      Lower        = results_main[[key]]$ci[1, "lower_95"],
      Upper        = results_main[[key]]$ci[1, "upper_95"]
    )
  })
) %>%
  mutate(
    outcome_type = factor(outcome_type, levels = c("all","rti","uti"), labels = c("All","RTI","UTI")),
    timeframe = factor(
      paste0(factor(month, levels = c("sept","oct","nov","dec","jan"),
                          labels = c("September","October","November","December","January")), "–April"),
      levels = paste0(c("September","October","November","December","January"), "–April")
    )
  ) %>%
  ggplot(aes(x = timeframe, y = IRR, color = outcome_type, shape = outcome_type)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), position = pos, width = 0.15) +
  geom_point(position = pos, size = 3) +
  scale_color_viridis_d(labels = label_map) +
  scale_shape_discrete(labels = label_map) +
  labs(
    title = "Effect of Flu Vaccine on Antibiotic Use (IRR)",
    x = "Timeframe",
    y = "Incidence Rate Ratio (IRR) for Days Prescribed",
    color = "Prescribing Type",
    shape = "Prescribing Type"
  ) +
  theme_minimal(base_size = 12)

ggsave(
  filename = paste0(out_path, "Figure 2 v3.png"),
  width = 12, height = 7, units = "in", dpi = 300
)

################## Primary HTML tables

build_primary_html(results_main, out_path)

################## Sensitivity: no HZV

rhs_no_hzv <- "flu_vaccinated + flu_season + pneumococcal_vaccine + interaction_count + combined_sum_comorbidity_score_anchored + ifelse(flu_vaccinated==\"1\",1,0):age_in_season_65 + days_antibiotic_exposure_out"

results_main_no_hzv <- list()

for (outcome_name in names(outcome_map)) {
  for (month in months) {
    dv <- paste0(outcome_map[[outcome_name]], month_suffix[[month]])
    offset_var <- paste0("loginterval_cens_", month)
    form <- as.formula(paste0(dv, " ~ ", rhs_no_hzv, " + offset(", offset_var, ")"))
    key <- paste0(outcome_name, "_", month)
    message("Fitting (no HZV): ", key)
    results_main_no_hzv[[key]] <- fit_and_summarise(form, seasonal_data, 13)
    gc()
  }
}

################## Compare: main vs no-HZV (plot)

comparison_df <- bind_rows(
  lapply(names(results_main), function(key) {
    parts <- strsplit(key, "_")[[1]]
    data.frame(outcome = parts[1], month = parts[2], model = "Main (with HZV)",
               irr = results_main[[key]]$irr[1],
               lower = results_main[[key]]$ci[1, "lower_95"],
               upper = results_main[[key]]$ci[1, "upper_95"])
  }),
  lapply(names(results_main_no_hzv), function(key) {
    parts <- strsplit(key, "_")[[1]]
    data.frame(outcome = parts[1], month = parts[2], model = "Sensitivity (no HZV)",
               irr = results_main_no_hzv[[key]]$irr[1],
               lower = results_main_no_hzv[[key]]$ci[1, "lower_95"],
               upper = results_main_no_hzv[[key]]$ci[1, "upper_95"])
  })
) %>%
  mutate(
    outcome = factor(outcome, levels = c("all","rti","uti"),
                     labels = c("All Prescribing","RTI-Related","UTI-Related")),
    month = factor(month, levels = c("sept","oct","nov","dec","jan"),
                   labels = c("September","October","November","December","January")),
    timeframe = factor(paste0(month, "–April"),
                       levels = paste0(c("September","October","November","December","January"), "–April"))
  )

pos <- position_dodge(width = 0.4)

ggplot(comparison_df, aes(x = timeframe, y = irr, color = model, shape = model)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = pos, width = 0.2) +
  geom_point(position = pos, size = 3) +
  facet_wrap(~ outcome, ncol = 1, scales = "free_y") +
  scale_color_viridis_d() +
  labs(title = "Flu Vaccine IRR: Main Analysis vs Sensitivity (no HZV)",
       x = "Timeframe", y = "Incidence Rate Ratio (IRR)",
       color = "Model", shape = "Model") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "bottom", strip.text = element_text(face = "bold"))

ggsave(
  filename = paste0(out_path, "sensitivity_no_hzv_plot.png"),
  width = 12, height = 10, units = "in", dpi = 300
)

build_sensitivity_html(
  results_main, results_main_no_hzv,
  "Main (with HZV)", "Sensitivity (no HZV)",
  caption_text = "Covariate IRRs (95% CI): Main vs No HZV",
  filename = "covariate_comparison_no_hzv.html"
)

################## Sensitivity: unadjusted

rhs_unadjusted <- "flu_vaccinated"

results_main_unadjusted <- list()

for (outcome_name in names(outcome_map)) {
  for (month in months) {
    dv <- paste0(outcome_map[[outcome_name]], month_suffix[[month]])
    offset_var <- paste0("loginterval_cens_", month)
    form <- as.formula(paste0(dv, " ~ ", rhs_unadjusted, " + offset(", offset_var, ")"))
    key <- paste0(outcome_name, "_", month)
    message("Fitting (unadjusted): ", key)
    results_main_unadjusted[[key]] <- fit_and_summarise(form, seasonal_data, 1)
    gc()
  }
}

################## Compare: main vs unadjusted (plot)

comparison_df_unadjusted <- bind_rows(
  lapply(names(results_main), function(key) {
    parts <- strsplit(key, "_")[[1]]
    data.frame(outcome = parts[1], month = parts[2], model = "Main (fully adjusted)",
               irr = results_main[[key]]$irr[1],
               lower = results_main[[key]]$ci[1, "lower_95"],
               upper = results_main[[key]]$ci[1, "upper_95"])
  }),
  lapply(names(results_main_unadjusted), function(key) {
    parts <- strsplit(key, "_")[[1]]
    data.frame(outcome = parts[1], month = parts[2], model = "Unadjusted (vaccine only)",
               irr = results_main_unadjusted[[key]]$irr[1],
               lower = results_main_unadjusted[[key]]$ci[1, "lower_95"],
               upper = results_main_unadjusted[[key]]$ci[1, "upper_95"])
  })
) %>%
  mutate(
    outcome = factor(outcome, levels = c("all","rti","uti"),
                     labels = c("All Prescribing","RTI-Related","UTI-Related")),
    month = factor(month, levels = c("sept","oct","nov","dec","jan"),
                   labels = c("September","October","November","December","January")),
    timeframe = factor(paste0(month, "–April"),
                       levels = paste0(c("September","October","November","December","January"), "–April"))
  )

ggplot(comparison_df_unadjusted, aes(x = timeframe, y = irr, color = model, shape = model)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = pos, width = 0.2) +
  geom_point(position = pos, size = 3) +
  facet_wrap(~ outcome, ncol = 1, scales = "free_y") +
  scale_color_viridis_d() +
  labs(title = "Flu Vaccine IRR: Fully Adjusted vs Unadjusted",
       x = "Timeframe", y = "Incidence Rate Ratio (IRR)",
       color = "Model", shape = "Model") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "bottom", strip.text = element_text(face = "bold"))

ggsave(
  filename = paste0(out_path, "sensitivity_unadjusted_plot.png"),
  width = 12, height = 10, units = "in", dpi = 300
)

build_sensitivity_html(
  results_main, results_main_unadjusted,
  "Main (fully adjusted)", "Unadjusted (vaccine only)",
  caption_text = "Covariate IRRs (95% CI): Fully Adjusted vs Unadjusted",
  filename = "covariate_comparison_unadjusted.html"
)

# Unadjusted model: flu vaccine IRR summary table across timeframes
unadjusted_summary <- bind_rows(
  lapply(months, function(month) {
    key <- paste0("all_", month)
    irr   <- results_main_unadjusted[[key]]$irr[1]
    lower <- results_main_unadjusted[[key]]$ci[1, "lower_95"]
    upper <- results_main_unadjusted[[key]]$ci[1, "upper_95"]

    key_rti <- paste0("rti_", month)
    irr_rti   <- results_main_unadjusted[[key_rti]]$irr[1]
    lower_rti <- results_main_unadjusted[[key_rti]]$ci[1, "lower_95"]
    upper_rti <- results_main_unadjusted[[key_rti]]$ci[1, "upper_95"]

    key_uti <- paste0("uti_", month)
    irr_uti   <- results_main_unadjusted[[key_uti]]$irr[1]
    lower_uti <- results_main_unadjusted[[key_uti]]$ci[1, "lower_95"]
    upper_uti <- results_main_unadjusted[[key_uti]]$ci[1, "upper_95"]

    data.frame(
      Timeframe     = paste0(factor(month,
                               levels = c("sept","oct","nov","dec","jan"),
                               labels = c("September","October","November","December","January")),
                             "\u2013April"),
      All_Prescribing = sprintf("%.2f (%.2f\u2013%.2f)", irr,     lower,     upper),
      RTI_Related     = sprintf("%.2f (%.2f\u2013%.2f)", irr_rti, lower_rti, upper_rti),
      UTI_Related     = sprintf("%.2f (%.2f\u2013%.2f)", irr_uti, lower_uti, upper_uti)
    )
  })
)

html_unadjusted <- unadjusted_summary %>%
  kable(
    format     = "html",
    col.names  = c("Timeframe",
                   "All Prescribing IRR (95% CI)",
                   "RTI-Related IRR (95% CI)",
                   "UTI-Related IRR (95% CI)"),
    align      = c("l", "r", "r", "r"),
    caption    = "Unadjusted influenza vaccine IRR (95% CI) by seasonal timeframe"
  ) %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width        = FALSE,
    font_size         = 12
  )

save_kable(html_unadjusted,
           file = paste0(out_path, "unadjusted_vaccine_irr_by_timeframe.html"))

# see all packages and versions 
sessionInfo()