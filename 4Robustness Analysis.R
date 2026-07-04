library(fixest)
library(data.table)
library(openxlsx)

df <- fread("D:/data.csv",
            encoding = "UTF-8")
cat(paste0("Data dimensions: ", nrow(df), " rows, ", ncol(df), " columns\n"))

df[, `:=`(
  cityid  = as.factor(cityid),
  year    = as.factor(year),
  week    = as.factor(week),
  temp_sq = temp_avg^2,
  log_pop = log(total_population + 1)
)]

df_clean <- na.omit(df)
cat(paste0("Cleaned data: ", nrow(df_clean), " rows\n"))
cat("\nSample size by city size category:\n")
print(table(df_clean$citysize))

setFixest_nthreads(parallel::detectCores())

wb <- createWorkbook()

########################################
# Group 1: Large_metropolitan_area
########################################
df_large <- df_clean[citysize == "Large_metropolitan_area"]
cat(paste0("\n========== Large_metropolitan_area (", nrow(df_large), " rows) ==========\n"))

model_large <- fepois(
  cases ~ temp_avg + temp_sq
  + precip_total + pressure_avg + wind_avg
  + humidity_avg
  + nightlight_density + calculated_density
  + flood_occurred
  + flood_lag2
  + flood_lag4
  + flood_lag6  + flood_lag8  + flood_lag10
  + flood_lag12
  + flood_lag14 + flood_lag16 + flood_lag18
  + flood_lag20 + flood_lag22 + flood_lag24
  | cityid^season2 + year^province,
  data   = df_large,
  offset = ~log_pop,
  vcov   = ~cityid,
  lean   = TRUE,
  notes  = FALSE
)
print(summary(model_large))

coef_large          <- as.data.frame(summary(model_large)$coeftable)
coef_large$IRR      <- exp(coef_large$Estimate)
ci_large            <- confint(model_large, level = 0.95)
coef_large$CI_lower <- exp(ci_large[, 1])
coef_large$CI_upper <- exp(ci_large[, 2])
addWorksheet(wb, "Large_metropolitan_area")
writeData(wb, "Large_metropolitan_area", coef_large, rowNames = TRUE)

########################################
# Group 2: Metropolitan_area
########################################
df_metro <- df_clean[citysize == "Metropolitan_area"]
cat(paste0("\n========== Metropolitan_area (", nrow(df_metro), " rows) ==========\n"))

model_metro <- fepois(
  cases ~ temp_avg + temp_sq
  + precip_total + pressure_avg + wind_avg
  + humidity_avg
  + nightlight_density + calculated_density
  + flood_occurred
  + flood_lag2
  + flood_lag4
  + flood_lag6  + flood_lag8  + flood_lag10
  + flood_lag12
  + flood_lag14 + flood_lag16 + flood_lag18
  + flood_lag20 + flood_lag22 + flood_lag24
  | cityid^season2 + year^province,
  data   = df_metro,
  offset = ~log_pop,
  vcov   = ~cityid,
  lean   = TRUE,
  notes  = FALSE
)
print(summary(model_metro))

coef_metro          <- as.data.frame(summary(model_metro)$coeftable)
coef_metro$IRR      <- exp(coef_metro$Estimate)
ci_metro            <- confint(model_metro, level = 0.95)
coef_metro$CI_lower <- exp(ci_metro[, 1])
coef_metro$CI_upper <- exp(ci_metro[, 2])
addWorksheet(wb, "Metropolitan_area")
writeData(wb, "Metropolitan_area", coef_metro, rowNames = TRUE)

########################################
# Group 3: Medium_sized_urban_area
########################################
df_medium <- df_clean[citysize == "Medium_sized_urban_area"]
cat(paste0("\n========== Medium_sized_urban_area (", nrow(df_medium), " rows) ==========\n"))

model_medium <- fepois(
  cases ~ temp_avg + temp_sq
  + precip_total + pressure_avg + wind_avg
  + humidity_avg
  + nightlight_density + calculated_density
  + flood_occurred
  + flood_lag2
  + flood_lag4
  + flood_lag6  + flood_lag8  + flood_lag10
  + flood_lag12
  + flood_lag14 + flood_lag16 + flood_lag18
  + flood_lag20 + flood_lag22 + flood_lag24
  | cityid^season2 + year^province,
  data   = df_medium,
  offset = ~log_pop,
  vcov   = ~cityid,
  lean   = TRUE,
  notes  = FALSE
)
print(summary(model_medium))

coef_medium          <- as.data.frame(summary(model_medium)$coeftable)
coef_medium$IRR      <- exp(coef_medium$Estimate)
ci_medium            <- confint(model_medium, level = 0.95)
coef_medium$CI_lower <- exp(ci_medium[, 1])
coef_medium$CI_upper <- exp(ci_medium[, 2])
addWorksheet(wb, "Medium_sized_urban_area")
writeData(wb, "Medium_sized_urban_area", coef_medium, rowNames = TRUE)

########################################
# Group 4: Small_urban_area
########################################
df_small <- df_clean[citysize == "Small_urban_area"]
cat(paste0("\n========== Small_urban_area (", nrow(df_small), " rows) ==========\n"))

model_small <- fepois(
  cases ~ temp_avg + temp_sq
  + precip_total + pressure_avg + wind_avg
  + humidity_avg
  + nightlight_density + calculated_density
  + flood_occurred
  + flood_lag2
  + flood_lag4
  + flood_lag6  + flood_lag8  + flood_lag10
  + flood_lag12
  + flood_lag14 + flood_lag16 + flood_lag18
  + flood_lag20 + flood_lag22 + flood_lag24
  | cityid^season2 + year^province,
  data   = df_small,
  offset = ~log_pop,
  vcov   = ~cityid,
  lean   = TRUE,
  notes  = FALSE
)
print(summary(model_small))

coef_small          <- as.data.frame(summary(model_small)$coeftable)
coef_small$IRR      <- exp(coef_small$Estimate)
ci_small            <- confint(model_small, level = 0.95)
coef_small$CI_lower <- exp(ci_small[, 1])
coef_small$CI_upper <- exp(ci_small[, 2])
addWorksheet(wb, "Small_urban_area")
writeData(wb, "Small_urban_area", coef_small, rowNames = TRUE)

########################################
# Save Results
########################################
out_path <- "D:/model_result_by_citysize.xlsx"
saveWorkbook(wb, out_path, overwrite = TRUE)
cat(paste0("\nResults saved to ", out_path, "\n"))