# Setup 
## Load packages
library(mochi) ### for data simulation function
library(ggplot2) ### for plotting
library(ggconc) ### for concentration curve geometry

# Wrapper function to simulate data 
dat_fun <- function(sigma2U, ci = 0.5) {
  sim_mochi_data(
    var_error = sigma2U, 
    var_exposure = 0.6, ## fixed: Var(X) = 0.6
    diff_exposure_error = FALSE, ## fixed: nondifferential errors
    approx_disparity = ci,
    n = 100000, ## fixed: N = 100000 to showcase setting at scale
    val_prop = 0.1 ## fixed: n/N = 0.1
  ) |> 
    dplyr::mutate(
      error_var = sigma2U, 
      conc_ind = ci
    )
}

# Create dataframe with data for different sigma2U and ci values 
temp <- do.call(what = dplyr::bind_rows, 
                args = lapply(X = c(0.25, 1, 3), FUN = dat_fun)) |> 
  dplyr::bind_rows(
    do.call(what = dplyr::bind_rows, 
            args = lapply(X = c(0.25, 1, 3), FUN = dat_fun, ci = -0.5))
  ) |> 
  dplyr::bind_rows(
    do.call(what = dplyr::bind_rows, 
            args = lapply(X = c(0.25, 1, 3), FUN = dat_fun, ci = 0))
  ) 

# Create concentration curves grouped by sigma2U
temp |> 
  dplyr::mutate(conc_ind = paste("Concentration Index =", conc_ind)) |> 
  ggplot() +
  geom_concentration(aes(x = Xstar, y = Y, color = factor(error_var)), 
                     rank_ascend = FALSE, round_rank = 0) +
  geom_concentration(aes(x = X, y = Y, color = "Error-Free"),
                     rank_ascend = FALSE, round_rank = 0) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  scale_color_manual(values = c("Error-Free" = "#5B8FE8",
                                "0.25" = "#EFFC8C",
                                "1" = "#F3AE83",
                                "3" = "#E85362FF"),
                     name = "Error Variance:", 
                     breaks = c("Error-Free", "0.25", "1", "3")) +
  coord_equal() +
  theme_minimal(base_size = 16) +
  labs(x = "Cumulative Proportion of Observations (Ranked by Disadvantage)",
       y = "Cumulative Proportion of Health Outcome") + 
  theme(axis.title = element_text(face = "bold"), 
        legend.title = element_text(face = "bold"), 
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5), 
        strip.background = element_rect(fill = "black"), 
        strip.text = element_text(face = "bold", color = "white"), 
        legend.position = "top") + 
  scale_x_continuous(labels = scales::label_percent()) + 
  scale_y_continuous(labels = scales::label_percent()) + 
  facet_wrap(~conc_ind)
ggsave("~/Documents/mochi/figures/sim_sett_conc_curve_with_errors.png", width = 10, height = 7, units = "in")
