library(fixest)
library(data.table)
library(openxlsx)


df <- fread("D:/five_country_dengue_monthly_seasonal_province_lag5.csv",
            encoding = "UTF-8")
cat(paste0("Data dimensions: ", nrow(df), " rows, ", ncol(df), " columns\n"))


df[, `:=`(
  cityid = as.factor(cityid),
  year = as.factor(year),
  week = as.factor(week),
  temp_sq = temp_avg^2,
  log_pop = log(total_population + 1)
)]

cat("\nMissing values:\n")
print(colSums(is.na(df)))

df_clean <- na.omit(df)
cat(paste0("\nCleaned data: ", nrow(df_clean), " rows\n"))

setFixest_nthreads(parallel::detectCores())

cat("\nRunning model...\n")
model <- fepois(
  cases ~ temp_avg + temp_sq  
  
  + precip_total + pressure_avg + wind_avg 
  + humidity_avg 
  + nightlight_density + calculated_density
  + flood_occurred
  + flood_lag2
  + flood_lag4 
  + flood_lag6 + flood_lag8 + flood_lag10
  + flood_lag12 
  + flood_lag14 + flood_lag16 + flood_lag18 + flood_lag20 + flood_lag22 + flood_lag24
  |
    cityid^season2 + year^province,
  data = df_clean,
  offset = ~log_pop,
  vcov = ~cityid,
  lean = TRUE,
  notes = FALSE
)

cat("\n========== Model Results ==========\n")
print(summary(model))


library(tidyverse)
library(scales)

coef_vec <- coef(model)
ci_mat   <- confint(model)
se_vec   <- fixest::se(model)
pval_vec <- fixest::pvalue(model)

plot_df <- data.frame(
  variable = names(coef_vec),
  estimate = as.numeric(coef_vec),
  se       = as.numeric(se_vec),
  ci_low   = as.numeric(ci_mat[, 1]),
  ci_high  = as.numeric(ci_mat[, 2]),
  p_value  = as.numeric(pval_vec)
) %>%
  filter(str_detect(variable, "^flood")) %>%
  mutate(
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      p_value < 0.1   ~ ".",
      TRUE            ~ ""
    )
  )

cat("=== Verify significance markers ===\n")
print(plot_df[, c("variable", "estimate", "p_value", "sig")])

plot_df_clean <- plot_df %>%
  mutate(
    clean_label = case_when(
      variable == "flood_occurred" ~ "Immediate Impact",
      str_detect(variable, "^flood_lag") ~ paste0("Lag ", str_remove(variable, "flood_lag"), " weeks"),
      TRUE ~ as.character(variable)
    ),
    clean_label = factor(clean_label, levels = c(
      "Immediate Impact",
      paste0("Lag ", seq(2, 24, by = 2), " weeks")
    )),
    direction = ifelse(estimate >= 0, "positive", "negative"),
    sig_level = case_when(
      sig == "***" ~ 3,
      sig == "**"  ~ 2,
      sig == "*"   ~ 1,
      TRUE         ~ 0
    )
  )


n_rows <- nlevels(plot_df_clean$clean_label)
bg_df  <- data.frame(
  ymin = seq(0.5, n_rows - 0.5, by = 2),
  ymax = seq(1.5, n_rows + 0.5, by = 2),
  xmin = -Inf,
  xmax =  Inf
)

x_lo <- min(plot_df_clean$ci_low,  na.rm = TRUE) * 1.18
x_hi <- max(plot_df_clean$ci_high, na.rm = TRUE) * 1.18


col_pos  <- "#1B6CA8"
col_neg  <- "#C0392B"
col_zero <- "grey25"

p <- ggplot(plot_df_clean,
            aes(x = estimate, y = clean_label)) +
  
  geom_rect(
    data = bg_df,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill  = "grey96",
    color = NA
  ) +
  
  geom_vline(
    xintercept = 0,
    color      = col_zero,
    linewidth  = 0.23,
    linetype   = "solid"
  ) +
  
  annotate("rect",
           xmin = 0,    xmax =  Inf,
           ymin = -Inf, ymax =  Inf,
           fill = "#EBF5FB", alpha = 0.35) +
  annotate("rect",
           xmin = -Inf, xmax = 0,
           ymin = -Inf, ymax =  Inf,
           fill = "#FDEDEC", alpha = 0.35) +
  
  geom_errorbarh(
    aes(xmin = ci_low, xmax = ci_high,
        color = direction),
    height    = 0.28,
    linewidth = 0.25
  ) +
  
  geom_point(
    aes(color = direction,
        size  = sig_level),
    shape  = 21,
    fill   = "white",
    stroke = 0.4
  ) +
  
  geom_point(
    aes(color = direction,
        size  = sig_level * 0.38),
    shape = 16
  ) +
  
  geom_text(
    aes(x     = ci_high,
        label = sig,
        color = direction),
    hjust    = -0.45,
    vjust    = 0.45,
    size     = 2.47,
    fontface = "bold"
  ) +
  
  scale_color_manual(
    values = c("positive" = col_pos, "negative" = col_neg)
  ) +
  scale_size_continuous(range = c(0.78, 1.49)) +
  
  scale_x_continuous(
    limits = c(x_lo, x_hi),
    labels = number_format(accuracy = 0.01),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    expand = expansion(add = c(0.6, 0.6))
  ) +
  
  labs(
    x = "Coefficient Estimate (95% CI)",
    y = NULL
  ) +
  
  theme_classic(base_size = 7) +
  theme(
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.line.x        = element_line(color = "grey40", linewidth = 0.14),
    axis.ticks.x       = element_line(color = "grey60", linewidth = 0.12),
    axis.ticks.length  = unit(1.24, "pt"),
    axis.text.y        = element_text(size = 7, color = "grey15",
                                      hjust = 1, margin = margin(r = 1.4)),
    axis.text.x        = element_text(size = 7, color = "grey20"),
    axis.title.x       = element_text(size = 7, color = "grey20",
                                      margin = margin(t = 2.8)),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.grid.major.x = element_line(color = "grey88", linewidth = 0.12,
                                      linetype = "dashed"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "none"
  )

ggsave(
  "D:/flood_lag_coefficients_refined_model.png",
  p,
  width  = 9,
  height = 6,
  units  = "cm",
  dpi    = 500,
  bg     = "white"
)
cat("✅ PNG saved\n")