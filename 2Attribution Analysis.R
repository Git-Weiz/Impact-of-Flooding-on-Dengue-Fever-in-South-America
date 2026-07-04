library(data.table)
library(dplyr)
library(fixest)
library(sf)
library(ggplot2)
library(scales)


data <- copy(as.data.table(df_clean))

data[, year    := as.integer(as.character(year))]
data[, week    := as.integer(as.character(week))]
data[, cases   := as.numeric(cases)]
data[, cityid  := as.character(cityid)]
data[, country := as.character(country)]

data[, date := as.Date(
  paste(year, week, 1, sep = "-"),
  format = "%Y-%W-%u"
)]
data[, year_month := format(date, "%Y-%m")]
data[, month      := as.integer(format(date, "%m"))]

output_dir <- "D:/"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)


flood_vars <- c(
  "flood_occurred",
  "flood_lag2",  "flood_lag4",
  "flood_lag6",  "flood_lag8",  "flood_lag10",
  "flood_lag12",
  "flood_lag14", "flood_lag16", "flood_lag18",
  "flood_lag20", "flood_lag22", "flood_lag24"
)
K <- length(flood_vars)

theta    <- coef(model)[flood_vars]
Sigma    <- vcov(model)[flood_vars, flood_vars]

theta_se     <- sqrt(diag(Sigma))
z_crit       <- qnorm(0.975)
coef_summary <- data.frame(
  variable = flood_vars,
  theta    = round(theta,                     6),
  se       = round(theta_se,                  6),
  lower    = round(theta - z_crit * theta_se, 6),
  upper    = round(theta + z_crit * theta_se, 6)
)
cat("=== Flood Lag Coefficients θ_l (Point Estimate & 95% CI) ===\n")
print(coef_summary)


CHUNK_SIZE <- 500000L
N          <- nrow(data)
n_chunks   <- ceiling(N / CHUNK_SIZE)

data[, `:=`(
  eta_point = 0.0, eta_se    = 0.0,
  eta_lower = 0.0, eta_upper = 0.0,
  af_point  = 0.0, af_lower  = 0.0, af_upper  = 0.0,
  ac_point  = 0.0, ac_lower  = 0.0, ac_upper  = 0.0
)]

for (chunk_idx in seq_len(n_chunks)) {
  row_start <- (chunk_idx - 1L) * CHUNK_SIZE + 1L
  row_end   <- min(chunk_idx * CHUNK_SIZE, N)
  idx       <- row_start:row_end
  
  F_chunk <- as.matrix(data[idx, ..flood_vars])
  
  eta_pt  <- as.numeric(F_chunk %*% theta)
  FSigma  <- F_chunk %*% Sigma
  var_eta <- rowSums(FSigma * F_chunk)
  se_eta  <- sqrt(pmax(var_eta, 0))
  
  eta_lo  <- eta_pt - z_crit * se_eta
  eta_hi  <- eta_pt + z_crit * se_eta
  
  af_pt   <- 1 - exp(-eta_pt)
  se_af   <- exp(-eta_pt) * se_eta
  af_lo   <- af_pt - z_crit * se_af
  af_hi   <- af_pt + z_crit * se_af
  
  Y_chunk <- data$cases[idx]
  ac_pt   <- Y_chunk * af_pt
  ac_lo   <- Y_chunk * af_lo
  ac_hi   <- Y_chunk * af_hi
  
  set(data, idx, "eta_point", eta_pt)
  set(data, idx, "eta_se",    se_eta)
  set(data, idx, "eta_lower", eta_lo)
  set(data, idx, "eta_upper", eta_hi)
  set(data, idx, "af_point",  af_pt)
  set(data, idx, "af_lower",  af_lo)
  set(data, idx, "af_upper",  af_hi)
  set(data, idx, "ac_point",  ac_pt)
  set(data, idx, "ac_lower",  ac_lo)
  set(data, idx, "ac_upper",  ac_hi)
  
  if (chunk_idx %% 5 == 0 || chunk_idx == n_chunks) {
    cat(sprintf("  Processed %d / %d chunks (%d / %d rows)\n",
                chunk_idx, n_chunks, row_end, N))
  }
}
cat("Delta method calculation complete.\n")

cat("\n=== AF_it Descriptive Statistics ===\n"); print(summary(data$af_point))
cat("\n=== AC_it Descriptive Statistics ===\n"); print(summary(data$ac_point))


obs_level <- data[, .(
  cityid, country, year, week, date, cases,
  eta_point, eta_se, eta_lower, eta_upper,
  af_point, af_lower, af_upper,
  ac_point, ac_lower, ac_upper
)]


country_level <- data[, .(
  total_cases    = sum(cases,    na.rm = TRUE),
  ac_total_point = sum(ac_point, na.rm = TRUE),
  ac_total_lower = sum(ac_lower, na.rm = TRUE),
  ac_total_upper = sum(ac_upper, na.rm = TRUE),
  n_cities       = uniqueN(cityid),
  n_weeks        = uniqueN(paste(year, week))
), by = country]

country_level[, `:=`(
  af_point_pct = 100 * ac_total_point / total_cases
)]
country_level[, `:=`(
  af_lower_pct = 100 * ac_total_lower / total_cases,
  af_upper_pct = 100 * ac_total_upper / total_cases
)]
setorder(country_level, -ac_total_point)

cat("\n=== Country-level Attribution Summary ===\n")
print(country_level[, .(country, total_cases, ac_total_point,
                        af_point_pct, af_lower_pct, af_upper_pct)])


global_level <- data.table(
  total_observations = nrow(data),
  total_cities       = uniqueN(data$cityid),
  total_countries    = uniqueN(data$country),
  study_period       = paste(min(data$year), "-", max(data$year)),
  total_cases        = sum(data$cases,    na.rm = TRUE),
  ac_global_point    = sum(data$ac_point, na.rm = TRUE),
  ac_global_lower    = sum(data$ac_lower, na.rm = TRUE),
  ac_global_upper    = sum(data$ac_upper, na.rm = TRUE)
)
global_level[, `:=`(
  af_global_pct = 100 * ac_global_point / total_cases
)]
global_level[, `:=`(
  af_lower_pct = 100 * ac_global_lower / total_cases,
  af_upper_pct = 100 * ac_global_upper / total_cases
)]

cat("\n", rep("=", 55), "\n", sep = "")
cat("【Global Attribution Results】\n")
cat(rep("=", 55), "\n")
cat(sprintf("Study Period     : %s\n",   global_level$study_period))
cat(sprintf("Total Countries  : %d\n",   global_level$total_countries))
cat(sprintf("Total Cities     : %d\n",   global_level$total_cities))
cat(sprintf("Total Cases      : %s\n",
            format(round(global_level$total_cases), big.mark = ",")))
cat(sprintf("Attributable Cases : %s (%.2f%%)\n",
            format(round(global_level$ac_global_point), big.mark = ","),
            global_level$af_global_pct))
cat(sprintf("95%% CI      : [%s, %s] ([%.2f%%, %.2f%%])\n",
            format(round(global_level$ac_global_lower), big.mark = ","),
            format(round(global_level$ac_global_upper), big.mark = ","),
            global_level$af_lower_pct,
            global_level$af_upper_pct))


agg_attribution <- function(dt, by_cols, z = z_crit) {
  
  result <- dt[, .(
    cases_sum    = sum(cases,    na.rm = TRUE),
    ac_sum       = sum(ac_point, na.rm = TRUE),
    ac_lower     = sum(ac_lower, na.rm = TRUE),
    ac_upper     = sum(ac_upper, na.rm = TRUE)
  ), by = by_cols]
  
  result[, `:=`(
    counterfactual = cases_sum - ac_sum,
    cf_lower       = cases_sum - ac_upper,
    cf_upper       = cases_sum - ac_lower,
    af_frac        = ac_sum / cases_sum
  )]
  
  result[, `:=`(
    af_lower_pct  = 100 * ac_lower / cases_sum,
    af_upper_pct  = 100 * ac_upper / cases_sum,
    af_yearly_pct = 100 * af_frac
  )]
  
  result
}


week_global  <- agg_attribution(data, c("year", "week", "date"))[order(date)]
week_country <- agg_attribution(data, c("country", "year", "week", "date"))[
  order(country, date)]


month_global <- agg_attribution(data, c("year", "month", "year_month"))[,
                                                                        date := as.Date(paste0(year_month, "-01"))][order(date)]
month_country <- agg_attribution(data, c("country", "year", "month", "year_month"))[,
                                                                                    date := as.Date(paste0(year_month, "-01"))][order(country, date)]


year_global  <- agg_attribution(data, "year")[order(year)]
year_country <- agg_attribution(data, c("country", "year"))[order(country, year)]

cat("\n=== Annual Global Attribution (CI Validation) ===\n")
print(year_global[, .(year, cases_sum, ac_sum,
                      af_yearly_pct, af_lower_pct, af_upper_pct)])
cat(sprintf("af_lower_pct NA Count: %d / %d\n",
            sum(is.na(year_global$af_lower_pct)), nrow(year_global)))
cat(sprintf("Average CI Width (pct points): %.4f\n",
            mean(year_global$af_upper_pct - year_global$af_lower_pct, na.rm = TRUE)))


city_level <- agg_attribution(data, "cityid")[order(-ac_sum)]
setnames(city_level,
         c("cases_sum", "ac_sum", "ac_lower", "ac_upper"),
         c("total_cases", "ac_total_point", "ac_total_lower", "ac_total_upper"))
city_level[, af_point_pct := 100 * af_frac]
for (v in c("af_point_pct", "af_lower_pct", "af_upper_pct")) {
  city_level[is.nan(get(v)), (v) := NA_real_]
}
city_level[, cityid := as.character(cityid)]


country_colors <- c(
  "Brazil"     = "#1B6CA8",
  "Peru"       = "#C0392B",
  "Colombia"   = "#8E44AD",
  "Argentina"  = "#16A085",
  "Mexico"     = "#D35400"
)


p_week <- ggplot(week_global, aes(x = date)) +
  geom_ribbon(aes(ymin = cf_lower, ymax = cf_upper),
              fill = "#A9DFBF", alpha = 0.25) +
  geom_ribbon(aes(ymin = counterfactual, ymax = cases_sum),
              fill = "#AED6F1", alpha = 0.50) +
  geom_line(aes(y = cases_sum),
            color = "#1B6CA8", linewidth = 0.55) +
  geom_line(aes(y = counterfactual),
            color = "#1E8449", linewidth = 0.55, linetype = "dashed") +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y",
               expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(labels = comma) +
  labs(
    title    = "Weekly Observed vs. Counterfactual Dengue Cases (All Countries)",
    subtitle = "Blue area: flood-attributable cases; Green band: 95% CI of counterfactual",
    x = "Year", y = "Weekly Cases",
    caption  = "Solid blue: observed; Dashed green: counterfactual (no-flood)\nCI = sum of row-level Delta-method CIs"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title         = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle      = element_text(size = 9.5, color = "grey45", hjust = 0.5,
                                      margin = margin(b = 6)),
    plot.caption       = element_text(size = 8.5, color = "grey55", hjust = 0.5,
                                      margin = margin(t = 8)),
    axis.text          = element_text(size = 9,  color = "grey20"),
    axis.title         = element_text(size = 10, color = "grey20"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3,
                                      linetype = "dashed"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.background    = element_rect(fill = "white", color = NA),
    plot.margin        = margin(10, 15, 10, 15)
  )


p_month_country <- ggplot(month_country, aes(x = date)) +
  geom_ribbon(aes(ymin = counterfactual, ymax = cases_sum,
                  fill = country), alpha = 0.30) +
  geom_line(aes(y = cases_sum,      color = country), linewidth = 0.55) +
  geom_line(aes(y = counterfactual, color = country),
            linewidth = 0.45, linetype = "dashed") +
  scale_color_manual(values = country_colors, name = "Country") +
  scale_fill_manual(values  = country_colors, name = "Country") +
  scale_x_date(date_breaks = "3 years", date_labels = "%Y",
               expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(labels = comma) +
  facet_wrap(~country, scales = "free_y", ncol = 1) +
  labs(
    title   = "Monthly Observed vs. Counterfactual Dengue Cases by Country",
    x = "Year", y = "Monthly Cases",
    caption = "Solid: observed; Dashed: counterfactual (no-flood); Shaded: attributable cases"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.caption       = element_text(size = 8, color = "grey55", hjust = 0.5,
                                      margin = margin(t = 8)),
    strip.text         = element_text(face = "bold", size = 10),
    strip.background   = element_rect(fill = "grey95", color = NA),
    legend.position    = "none",
    axis.text          = element_text(size = 8, color = "grey20"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3,
                                      linetype = "dashed"),
    panel.grid.major.x = element_blank(),
    plot.background    = element_rect(fill = "white", color = NA),
    plot.margin        = margin(10, 15, 10, 15)
  )



year_country_plot <- as.data.frame(year_country) %>%
  dplyr::mutate(
    af_yearly_pct = 100 * ac_sum   / cases_sum,
    af_lower_pct  = 100 * ac_lower / cases_sum,
    af_upper_pct  = 100 * ac_upper / cases_sum
  ) %>%
  dplyr::select(country, year, af_yearly_pct, af_lower_pct, af_upper_pct)

year_global_plot <- as.data.frame(year_global) %>%
  dplyr::mutate(
    country       = "All Countries",
    af_yearly_pct = 100 * ac_sum   / cases_sum,
    af_lower_pct  = 100 * ac_lower / cases_sum,
    af_upper_pct  = 100 * ac_upper / cases_sum
  ) %>%
  dplyr::select(country, year, af_yearly_pct, af_lower_pct, af_upper_pct)

year_combined <- dplyr::bind_rows(year_country_plot, year_global_plot)

cat(sprintf("\nyear_combined rows           : %d\n", nrow(year_combined)))
cat(sprintf("af_lower_pct NA count        : %d / %d\n",
            sum(is.na(year_combined$af_lower_pct)), nrow(year_combined)))
cat(sprintf("af_upper_pct NA count        : %d / %d\n",
            sum(is.na(year_combined$af_upper_pct)), nrow(year_combined)))
cat(sprintf("Average CI width (pct points): %.4f\n",
            mean(year_combined$af_upper_pct - year_combined$af_lower_pct, na.rm = TRUE)))

stopifnot(
  "af_lower_pct all NA, check column names" =
    !all(is.na(year_combined$af_lower_pct)),
  "af_upper_pct all NA, check column names" =
    !all(is.na(year_combined$af_upper_pct))
)

p_year_af <- ggplot(year_combined,
                    aes(x = year, y = af_yearly_pct,
                        color = country, fill = country)) +
  geom_hline(yintercept = 0, color = "grey60",
             linewidth = 0.4, linetype = "dashed") +
  geom_ribbon(aes(ymin = af_lower_pct, ymax = af_upper_pct),
              alpha = 0.20, color = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8, shape = 21, fill = "white", stroke = 0.8) +
  scale_x_continuous(breaks = pretty(year_combined$year, n = 8)) +
  scale_y_continuous(labels = function(x) paste0(round(x, 1), "%")) +
  scale_color_manual(
    values = c(country_colors, "All Countries" = "grey20"), name = NULL) +
  scale_fill_manual(
    values = c(country_colors, "All Countries" = "grey20"), name = NULL) +
  labs(
    title    = "Annual Flood Attributable Fraction by Country",
    subtitle = "Ribbons show 95% confidence intervals (Delta method)",
    x        = "Year",
    y        = "Attributable Fraction (%)",
    caption  = "AF = AC / Y × 100%; CI via Delta method"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title         = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle      = element_text(size = 9.5, color = "grey45", hjust = 0.5,
                                      margin = margin(b = 6)),
    plot.caption       = element_text(size = 8.5, color = "grey55", hjust = 0.5,
                                      margin = margin(t = 8)),
    legend.position    = "right",
    legend.text        = element_text(size = 9),
    axis.text          = element_text(size = 9,  color = "grey20"),
    axis.title         = element_text(size = 10, color = "grey20"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3,
                                      linetype = "dashed"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.background    = element_rect(fill = "white", color = NA),
    plot.margin        = margin(10, 15, 10, 15)
  )


shp <- st_read("D:/country5_merge.shp",
               quiet = TRUE)
shp$cityid <- as.character(shp$cityid)
shp_attr   <- left_join(shp, as.data.frame(city_level), by = "cityid")

p_spatial_ac <- ggplot(shp_attr) +
  geom_sf(aes(fill = ac_total_point), color = "white", linewidth = 0.05) +
  scale_fill_gradientn(
    colors   = c("#F7FBFF","#C6DBEF","#6BAED6","#2171B5","#08306B"),
    na.value = "grey85",
    name     = "Flood-Attributable\nCases (Total)",
    labels   = comma
  ) +
  labs(
    title    = "Spatial Distribution of Flood-Attributable Dengue Cases",
    subtitle = "Cumulative attributable cases across the study period"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14, hjust = 0.5,
                                   margin = margin(b = 4)),
    plot.subtitle   = element_text(size = 10, color = "grey45", hjust = 0.5,
                                   margin = margin(b = 8)),
    legend.position = "right",
    legend.title    = element_text(size = 9, face = "bold"),
    legend.text     = element_text(size = 8),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(10, 15, 10, 15)
  )

p_spatial_af <- ggplot(shp_attr) +
  geom_sf(aes(fill = af_point_pct), color = "white", linewidth = 0.05) +
  scale_fill_gradientn(
    colors   = c("#FFF5F0","#FCBBA1","#FB6A4A","#CB181D","#67000D"),
    na.value = "grey85",
    name     = "Attributable\nFraction (%)",
    labels   = function(x) paste0(round(x, 1), "%")
  ) +
  labs(
    title    = "Spatial Distribution of Flood Attributable Fraction",
    subtitle = "AF (%) = Flood-attributable cases / Total cases × 100"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 14, hjust = 0.5,
                                   margin = margin(b = 4)),
    plot.subtitle   = element_text(size = 10, color = "grey45", hjust = 0.5,
                                   margin = margin(b = 8)),
    legend.position = "right",
    legend.title    = element_text(size = 9, face = "bold"),
    legend.text     = element_text(size = 8),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(10, 15, 10, 15)
  )


ggsave(paste0(output_dir, "01_weekly_timeseries.png"),
       p_week,          width = 13, height = 5,  dpi = 300, bg = "white")
ggsave(paste0(output_dir, "02_monthly_by_country.png"),
       p_month_country, width = 12, height = 16, dpi = 300, bg = "white")
ggsave(paste0(output_dir, "03_annual_AF_by_country.png"),
       p_year_af,       width = 12, height = 6,  dpi = 300, bg = "white")
ggsave(paste0(output_dir, "04_spatial_AC.png"),
       p_spatial_ac,    width = 12, height = 8,  dpi = 300, bg = "white")
ggsave(paste0(output_dir, "05_spatial_AF.png"),
       p_spatial_af,    width = 12, height = 8,  dpi = 300, bg = "white")


write.csv(as.data.frame(obs_level),
          paste0(output_dir, "01_obs_level_attribution.csv"),     row.names = FALSE)
write.csv(as.data.frame(city_level),
          paste0(output_dir, "02_city_level_attribution.csv"),    row.names = FALSE)
write.csv(as.data.frame(country_level),
          paste0(output_dir, "03_country_level_attribution.csv"), row.names = FALSE)
write.csv(as.data.frame(global_level),
          paste0(output_dir, "04_global_attribution.csv"),        row.names = FALSE)
write.csv(as.data.frame(week_global),
          paste0(output_dir, "05_weekly_global.csv"),             row.names = FALSE)
write.csv(as.data.frame(week_country),
          paste0(output_dir, "06_weekly_by_country.csv"),         row.names = FALSE)
write.csv(as.data.frame(month_global),
          paste0(output_dir, "07_monthly_global.csv"),            row.names = FALSE)
write.csv(as.data.frame(month_country),
          paste0(output_dir, "08_monthly_by_country.csv"),        row.names = FALSE)
write.csv(as.data.frame(year_global),
          paste0(output_dir, "09_annual_global.csv"),             row.names = FALSE)
write.csv(as.data.frame(year_country),
          paste0(output_dir, "10_annual_by_country.csv"),         row.names = FALSE)
write.csv(coef_summary,
          paste0(output_dir, "11_coefficients.csv"),              row.names = FALSE)


cat("\n", rep("=", 60), "\n", sep = "")
cat("【Attribution Analysis Complete - Delta Method Confidence Intervals】\n")
cat(rep("=", 60), "\n")
cat(sprintf("Study Period       : %s\n",  global_level$study_period))
cat(sprintf("Total Countries    : %d\n",  global_level$total_countries))
cat(sprintf("Total Cities       : %d\n",  global_level$total_cities))
cat(sprintf("Total Observations (Weeks): %s\n",
            format(global_level$total_observations, big.mark = ",")))
cat(sprintf("Total Cases        : %s\n",
            format(round(global_level$total_cases), big.mark = ",")))
cat(sprintf("Attributable Cases : %s (%.2f%%)\n",
            format(round(global_level$ac_global_point), big.mark = ","),
            global_level$af_global_pct))
cat(sprintf("95%% CI        : [%s, %s] ([%.2f%%, %.2f%%])\n",
            format(round(global_level$ac_global_lower), big.mark = ","),
            format(round(global_level$ac_global_upper), big.mark = ","),
            global_level$af_lower_pct,
            global_level$af_upper_pct))
cat(sprintf("\nResults saved to   : %s\n", output_dir))
cat(rep("=", 60), "\n")