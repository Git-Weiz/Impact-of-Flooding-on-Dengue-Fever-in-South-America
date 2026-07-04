library(data.table)
library(dplyr)
library(ggplot2)
library(scales)

required_objs <- c("city_level", "year_country", "data", "output_dir")
missing <- required_objs[!sapply(required_objs, exists)]
if (length(missing) > 0) {
  stop(paste("The following objects do not exist. Please run attribution code first:",
             paste(missing, collapse = ", ")))
}

cat("\n", rep("=", 55), "\n", sep = "")
cat("【A. Gini Coefficient and Lorenz Curve】\n")
cat(rep("=", 55), "\n")

gini_calc <- function(x) {
  x <- x[!is.na(x) & x >= 0]
  n <- length(x)
  if (n == 0) return(NA_real_)
  x <- sort(x)
  2 * sum(x * seq_len(n)) / (n * sum(x)) - (n + 1) / n
}

city_df <- as.data.frame(city_level) %>%
  filter(!is.na(ac_total_point), total_cases > 0) %>%
  mutate(
    af_pct   = 100 * ac_total_point / total_cases,
    ac_abs   = ac_total_point
  )

gini_af  <- gini_calc(city_df$af_pct)
gini_ac  <- gini_calc(city_df$ac_abs)

cat(sprintf("City-level Gini (AF%%)        : %.4f\n", gini_af))
cat(sprintf("City-level Gini (AC)          : %.4f\n", gini_ac))
cat("(0 = perfect equality, 1 = perfect concentration)\n\n")

lorenz_data <- function(x, label) {
  x <- sort(x[!is.na(x) & x >= 0])
  n <- length(x)
  data.frame(
    cum_pop    = c(0, seq_len(n) / n),
    cum_share  = c(0, cumsum(x) / sum(x)),
    variable   = label
  )
}

lorenz_af <- lorenz_data(city_df$af_pct, "Attributable Fraction (%)")
lorenz_ac <- lorenz_data(city_df$ac_abs, "Attributable Cases")
lorenz_eq <- data.frame(cum_pop = c(0,1), cum_share = c(0,1),
                        variable = "Perfect Equality")

lorenz_all <- bind_rows(lorenz_af, lorenz_ac, lorenz_eq)

p_lorenz <- ggplot(lorenz_all,
                   aes(x = cum_pop, y = cum_share,
                       color = variable, linetype = variable)) +
  geom_line(linewidth = 0.9) +
  geom_ribbon(
    data = lorenz_af,
    aes(x = cum_pop, ymin = cum_pop, ymax = cum_share),
    fill = "#2171B5", alpha = 0.12, inherit.aes = FALSE
  ) +
  annotate("text", x = 0.25, y = 0.70,
           label = sprintf("Gini (AF%%)  = %.3f", gini_af),
           size = 5.5, color = "#1B6CA8", hjust = 0) +
  annotate("text", x = 0.25, y = 0.63,
           label = sprintf("Gini (AC)   = %.3f", gini_ac),
           size = 5.5, color = "#C0392B", hjust = 0) +
  scale_color_manual(
    values   = c("Attributable Fraction (%)" = "#1B6CA8",
                 "Attributable Cases"        = "#C0392B",
                 "Perfect Equality"          = "grey50"),
    name = NULL
  ) +
  scale_linetype_manual(
    values   = c("Attributable Fraction (%)" = "solid",
                 "Attributable Cases"        = "solid",
                 "Perfect Equality"          = "dashed"),
    name = NULL
  ) +
  scale_x_continuous(labels = percent_format(accuracy = 1),
                     name = "Cumulative Share of Cities") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     name = "Cumulative Share of Flood-Attributable Burden") +
  theme_classic(base_size = 17) +
  theme(
    legend.position = c(0.22, 0.88),
    legend.background = element_rect(fill = "white", color = "grey85"),
    legend.text     = element_text(size = 17),
    panel.grid.major = element_line(color = "grey93", linewidth = 0.3,
                                    linetype = "dashed"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(10, 15, 10, 15)
  )

ggsave(paste0(output_dir, "06_lorenz_curve.png"),
       p_lorenz, width = 9, height = 7, dpi = 300, bg = "white")
cat("Figure 6 saved: 06_lorenz_curve.png\n")

cat("\n", rep("=", 55), "\n", sep = "")
cat("【B. Concentration Index (Relationship with Economic Level)】\n")
cat(rep("=", 55), "\n")

econ_vars <- c("nightlight_density")
available_econ <- econ_vars[econ_vars %in% names(df_clean)]

if (length(available_econ) == 0) {
  cat("  Using nightlight_density as economic proxy variable.\n\n")
  
  econ_proxy <- as.data.table(df_clean) %>%
    group_by(cityid) %>%
    summarise(econ_proxy = mean(nightlight_density, na.rm = TRUE),
              .groups = "drop")
  proxy_label <- "Nightlight Density (Economic Proxy)"
} else {
  cat(sprintf("Using economic variable: %s\n", available_econ[1]))
  econ_proxy <- as.data.table(df_clean) %>%
    group_by(cityid) %>%
    summarise(econ_proxy = mean(.data[[available_econ[1]]], na.rm = TRUE),
              .groups = "drop")
  proxy_label <- available_econ[1]
}

city_econ <- city_df %>%
  left_join(econ_proxy, by = "cityid") %>%
  filter(!is.na(econ_proxy), !is.na(af_pct))

ci_calc <- function(health, econ) {
  n    <- length(health)
  rank <- rank(econ) / n
  mu   <- mean(health)
  ci   <- 2 * cov(health, rank) / mu
  return(ci)
}

ci_af <- ci_calc(city_econ$af_pct,  city_econ$econ_proxy)
ci_ac <- ci_calc(city_econ$ac_abs,  city_econ$econ_proxy)

cat(sprintf("Concentration Index (AF%%, by economic level): %.4f\n", ci_af))
cat(sprintf("Concentration Index (AC,  by economic level): %.4f\n", ci_ac))
cat("\nInterpretation:\n")
cat("  CI > 0 : Attributable burden concentrated in wealthier cities\n")
cat("  CI < 0 : Attributable burden concentrated in poorer cities\n")
cat("  CI = 0 : Attributable burden unrelated to economic level\n\n")

n_bins <- 10

city_econ_binned <- city_econ %>%
  mutate(
    econ_bin = ntile(econ_proxy, n_bins)
  ) %>%
  group_by(econ_bin) %>%
  summarise(
    af_pct_mean = mean(af_pct, na.rm = TRUE),
    ac_sum      = sum(ac_abs,  na.rm = TRUE),
    n_cities    = n(),
    .groups = "drop"
  ) %>%
  arrange(econ_bin)

make_cc <- function(health, label) {
  n <- length(health)
  data.frame(
    cum_pop    = c(0, seq_len(n) / n),
    cum_health = c(0, cumsum(health) / sum(health)),
    variable   = label
  )
}

cc_af <- make_cc(city_econ_binned$af_pct_mean, "Attributable Fraction (%)")
cc_ac <- make_cc(city_econ_binned$ac_sum,      "Attributable Cases")
cc_eq <- data.frame(cum_pop    = c(0, 1),
                    cum_health = c(0, 1),
                    variable   = "Perfect Equality")

p_concentration <- ggplot(bind_rows(cc_af, cc_ac, cc_eq),
                          aes(x = cum_pop, y = cum_health,
                              color = variable, linetype = variable)) +
  geom_line(linewidth = 0.9) +
  geom_ribbon(
    data = cc_af,
    aes(x = cum_pop, ymin = cum_pop, ymax = cum_health),
    fill = "#2171B5", alpha = 0.10, inherit.aes = FALSE
  ) +
  geom_ribbon(
    data = cc_ac,
    aes(x = cum_pop, ymin = cum_pop, ymax = cum_health),
    fill = "#C0392B", alpha = 0.08, inherit.aes = FALSE
  ) +
  annotate("text", x = 0.05, y = 0.92,
           label = sprintf("CI (AF%%) = %.3f", ci_af),
           size = 5.5, color = "#1B6CA8", hjust = 0) +
  annotate("text", x = 0.05, y = 0.85,
           label = sprintf("CI (AC)   = %.3f", ci_ac),
           size = 5.5, color = "#C0392B", hjust = 0) +
  scale_color_manual(
    values = c("Attributable Fraction (%)" = "#1B6CA8",
               "Attributable Cases"        = "#C0392B",
               "Perfect Equality"          = "grey50"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c("Attributable Fraction (%)" = "solid",
               "Attributable Cases"        = "solid",
               "Perfect Equality"          = "dashed"),
    name = NULL
  ) +
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    name   = "Cumulative Share of Cities\n(Ranked by Nightlight Density, Low → High)"
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    name   = "Cumulative Share of Flood-Attributable Burden"
  ) +
  theme_classic(base_size = 17) +
  theme(
    legend.background = element_rect(fill = "white", color = "grey85"),
    legend.text      = element_text(size = 17),
    panel.grid.major = element_line(color = "grey93", linewidth = 0.3,
                                    linetype = "dashed"),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.margin      = margin(10, 15, 10, 15)
  )

ggsave(paste0(output_dir, "07_concentration_curve.png"),
       p_concentration, width = 9, height = 7, dpi = 300, bg = "white")
cat("Figure 7 saved: 07_concentration_curve.png\n")

cat("\n", rep("=", 55), "\n", sep = "")
cat("【C. Annual Spatial Gini Coefficient】\n")
cat(rep("=", 55), "\n")

city_year <- as.data.table(data)[
  , .(
    total_cases = sum(cases,    na.rm = TRUE),
    ac_point    = sum(ac_point, na.rm = TRUE)
  ), by = .(cityid, year)
][total_cases > 0
][, af_pct := 100 * ac_point / total_cases]

yearly_gini <- city_year %>%
  group_by(year) %>%
  summarise(
    gini_af     = gini_calc(af_pct),
    gini_ac     = gini_calc(ac_point),
    n_cities    = n(),
    mean_af     = mean(af_pct,   na.rm = TRUE),
    median_af   = median(af_pct, na.rm = TRUE),
    .groups = "drop"
  )

cat("\nAnnual Gini Coefficient:\n")
print(as.data.frame(yearly_gini))

trend_af <- lm(gini_af ~ year, data = yearly_gini)
trend_ac <- lm(gini_ac ~ year, data = yearly_gini)

cat("\nGini Coefficient (AF%) Time Trend:\n")
cat(sprintf("  Slope = %.5f, p = %.4f\n",
            coef(trend_af)[2],
            summary(trend_af)$coefficients[2, 4]))

cat("\nGini Coefficient (AC) Time Trend:\n")
cat(sprintf("  Slope = %.5f, p = %.4f\n",
            coef(trend_ac)[2],
            summary(trend_ac)$coefficients[2, 4]))

yearly_gini_long <- yearly_gini %>%
  select(year, gini_af, gini_ac) %>%
  tidyr::pivot_longer(
    cols      = c(gini_af, gini_ac),
    names_to  = "variable",
    values_to = "gini"
  ) %>%
  mutate(variable = recode(variable,
                           gini_af = "Attributable Fraction (%)",
                           gini_ac = "Attributable Cases"))

p_gini_trend <- ggplot(yearly_gini_long,
                       aes(x = year, y = gini, color = variable)) +
  geom_smooth(aes(fill = variable),
              method = "lm", se = TRUE, alpha = 0.12,
              linewidth = 0.5, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2, shape = 21, fill = "white", stroke = 0.9) +
  scale_color_manual(
    values = c("Attributable Fraction (%)" = "#1B6CA8",
               "Attributable Cases"        = "#C0392B"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Attributable Fraction (%)" = "#1B6CA8",
               "Attributable Cases"        = "#C0392B"),
    name = NULL
  ) +
  scale_x_continuous(breaks = pretty(yearly_gini$year, n = 8)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = number_format(accuracy = 0.01),
    name   = "Gini Coefficient"
  ) +
  labs(
    x = "Year"
  ) +
  theme_classic(base_size = 18) +
  theme(
    legend.position = "top",
    legend.text     = element_text(size = 18),
    panel.grid.major = element_line(color = "grey93", linewidth = 0.3,
                                    linetype = "dashed"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(10, 15, 10, 15)
  )

ggsave(paste0(output_dir, "08_gini_trend.png"),
       p_gini_trend, width = 10, height = 6, dpi = 300, bg = "white")
cat("\nFigure 8 saved: 08_gini_trend.png\n")

city_year_country <- as.data.table(data)[, .(
  total_cases = sum(cases,    na.rm = TRUE),
  ac_point    = sum(ac_point, na.rm = TRUE)
), by = .(cityid, country, year)
][total_cases > 0
][, af_pct := 100 * ac_point / total_cases]

yearly_gini_country <- city_year_country %>%
  group_by(country, year) %>%
  summarise(
    gini_af  = gini_calc(af_pct),
    gini_ac  = gini_calc(ac_point),
    n_cities = n(),
    .groups  = "drop"
  )

country_colors <- c(
  "Colombia"  = "#C0392B",
  "Peru"      = "#E8A598",
  "Mexico"    = "#1B6CA8",
  "Brazil"    = "#5BA8D4",
  "Argentina" = "#A8CEDD"
)

p_gini_country <- ggplot(yearly_gini_country,
                         aes(x = year, y = gini_af, color = country)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8, shape = 21, fill = "white", stroke = 0.8) +
  scale_color_manual(values = country_colors) +
  scale_x_continuous(breaks = pretty(yearly_gini_country$year, n = 6)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = number_format(accuracy = 0.01),
    name   = "Gini Coefficient (AF%)"
  ) +
  labs(
    x = "Year"
  ) +
  theme_classic(base_size = 18) +
  theme(
    legend.position  = "right",
    legend.title     = element_blank(),
    panel.grid.major = element_line(color = "grey93", linewidth = 0.3,
                                    linetype = "dashed"),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.margin      = margin(10, 15, 10, 15)
  )

ggsave(paste0(output_dir, "09_gini_by_country.png"),
       p_gini_country, width = 10, height = 6, dpi = 300, bg = "white")
cat("Figure 9 saved: 09_gini_by_country.png\n")

p_gini_country_ac <- ggplot(yearly_gini_country,
                            aes(x = year, y = gini_ac, color = country)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8, shape = 21, fill = "white", stroke = 0.8) +
  scale_color_manual(values = country_colors) +
  scale_x_continuous(breaks = pretty(yearly_gini_country$year, n = 6)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = number_format(accuracy = 0.01),
    name   = "Gini Coefficient (AC)"
  ) +
  labs(
    x = "Year"
  ) +
  theme_classic(base_size = 18) +
  theme(
    legend.position  = "right",
    legend.title     = element_blank(),
    panel.grid.major = element_line(color = "grey93", linewidth = 0.3,
                                    linetype = "dashed"),
    plot.background  = element_rect(fill = "white", color = NA),
    plot.margin      = margin(10, 15, 10, 15)
  )

ggsave(paste0(output_dir, "15_gini_by_country_ac.png"),
       p_gini_country_ac, width = 10, height = 6, dpi = 300, bg = "white")
cat("Figure 15 saved: 15_gini_by_country_ac.png\n")

write.csv(city_econ %>% select(cityid, af_pct, ac_abs, econ_proxy),
          paste0(output_dir, "12_city_inequality_data.csv"), row.names = FALSE)
write.csv(as.data.frame(yearly_gini),
          paste0(output_dir, "13_annual_gini.csv"),          row.names = FALSE)
write.csv(as.data.frame(yearly_gini_country),
          paste0(output_dir, "14_annual_gini_by_country.csv"), row.names = FALSE)

cat("\n", rep("=", 55), "\n", sep = "")
cat("【Inequality Analysis Complete】\n")
cat(rep("=", 55), "\n")
cat(sprintf("Overall Gini Coefficient (AF%%)        : %.4f\n", gini_af))
cat(sprintf("Overall Gini Coefficient (AC)          : %.4f\n", gini_ac))
cat(sprintf("Concentration Index (AF%%)             : %.4f\n", ci_af))
cat(sprintf("Concentration Index (AC)               : %.4f\n", ci_ac))
cat(sprintf("Gini Time Trend (AF%%)                 : Slope=%.5f, p=%.4f\n",
            coef(trend_af)[2],
            summary(trend_af)$coefficients[2, 4]))
cat(sprintf("\nResults saved to : %s\n", output_dir))
cat(rep("=", 55), "\n")