
library(pmsampsize)
library(samplesizedev)
library(pmsims)
# devtools::install_github("mpavlou/samplesizedev")
# require(samplesizedev)
# devtools::install_github("pmsims-package/pmsims")


sample_sizes <- function(params,
                         prev,
                         cstat_max,
                         cstat_target,
                         slope_target,
                         seed = 123) {

  t0 = Sys.time()
  #[1] pmsampsize (MAPE = 0.05 though, I'd prefer 0.02 as in Pavlou 2025)

  n_pmsamp = pmsampsize::pmsampsize(
    type = "b",
    parameters = params,
    prevalence = prev,
    cstatistic = cstat_max,
    shrinkage = slope_target
  )
  rsq = n_pmsamp$rsquared
  print(n_pmsamp)

  t1 = Sys.time()
  print(t1-t0)

  # [2] samplesizedev
  # 2a) on average
  print("Samplesizedev: slope, mean")

  onave = samplesizedev::samplesizedev(
    outcome = "Binary",
    S = slope_target,
    p = params,
    c = cstat_max,
    phi = prev
  )
  print(onave)
  t2a = Sys.time()
  print(t2a-t1)

  # 2b) assurance P(slope > )
  print("Samplesizedev: slope, assurance")
  assur = samplesizedev::samplesizedev(
    outcome = "Binary",
    p = params,
    c = cstat_max,
    phi = prev,
    parallel = TRUE,
    PAP_s = 0.8, #prob
    l_s = slope_target,
    u_s = 2.0
  )
  print(assur)
  t2b = Sys.time()
  print(t2b-t2a)

  # 2c) MAPE < 0.05 on average
  print("Samplesizedev: MAPE, mean")
  mape2 = samplesizedev::samplesizedev(
    outcome = "Binary",
    p = params,
    MAPE = 0.02,
    c = cstat_max,
    phi = prev
  )
  mape5 = samplesizedev::samplesizedev(
    outcome = "Binary",
    p = params,
    MAPE = 0.05,
    c = cstat_max,
    phi = prev
  )
  print(mape2)
  print(mape5)
  t2c = Sys.time()
  print(t2c-t2b)

  # [3] pmsims

  # 3a) calibration slope, mean
  print("Pmsims: slope, mean")
  {set.seed(seed)

    pmsims_slope_mean <- pmsims::simulate_binary(
      signal_parameters = params,
      noise_parameters  = 0,
      predictor_type = "continuous",
      outcome_prevalence = prev,
      large_sample_cstatistic = cstat_max,
      model = "glm",
      metric = "calibration_slope",
      minimum_acceptable_performance = slope_target,
      n_reps_total = 1000,
      mean_or_assurance = "mean"
    )}

  print(pmsims_slope_mean)
  t3a = Sys.time()
  print(t3a-t2c)

  # 3b) calibration slope. assurance
  print("Pmsims: slope, assurance")
  {set.seed(seed)

    pmsims_slope_assur <- pmsims::simulate_binary(
      signal_parameters = params,
      noise_parameters  = 0,
      predictor_type = "continuous",
      outcome_prevalence = prev,
      large_sample_cstatistic = cstat_max,
      model = "glm",
      metric = "calibration_slope",
      minimum_acceptable_performance = slope_target,
      n_reps_total = 1000,
      mean_or_assurance = "assurance"
    )}
  print(pmsims_slope_assur)
  t3b = Sys.time()
  print(t3b-t3a)

  # 3c) AUC, mean
  print("Pmsims: auc, mean")
  {set.seed(seed)

    pmsims_auc_mean <- pmsims::simulate_binary(
      signal_parameters = params,
      noise_parameters  = 0,
      predictor_type = "continuous",
      outcome_prevalence = prev,
      large_sample_cstatistic = cstat_max,
      model = "glm",
      metric = "auc", #!!!!!
      minimum_acceptable_performance = cstat_target,
      n_reps_total = 1000,
      mean_or_assurance = "mean"
    )}

  print(pmsims_auc_mean)
  t3c = Sys.time()
  print(t3c-t3b)

  # 3d) AUC, assurance
  print("Pmsims: auc, assurance")
  {set.seed(seed)

    pmsims_auc_assur <- pmsims::simulate_binary(
      signal_parameters = params,
      noise_parameters  = 0,
      predictor_type = "continuous",
      outcome_prevalence = prev,
      large_sample_cstatistic = cstat_max,
      model = "glm",
      metric = "auc", #!!!!!
      minimum_acceptable_performance = cstat_target,
      n_reps_total = 1000,
      mean_or_assurance = "assurance"
    )}

  print(pmsims_auc_assur)
  t3d = Sys.time()
  print(t3d-t3c)

  ns = data.frame(
    outcome_prev = prev,
    n_params = params,
    expected_cstat = cstat_max,
    target_cstat = cstat_target,
    expected_r2_CS = rsq,
    target_slope = slope_target,
    n_pmsampsize = n_pmsamp$sample_size,
    n_ssdev_s_mean = onave$sim,
    n_ssdev_s_assur= assur$sim,
    n_ssdev_mape2 = mape2$actual,
    n_ssdev_mape5 = mape5$actual,
    n_pmsims_s_mean = pmsims_slope_mean$min_n,
    n_pmsims_s_assur = pmsims_slope_assur$min_n,
    n_pmsims_auc_mean = pmsims_auc_mean$min_n,
    n_pmsims_auc_assur = pmsims_auc_assur$min_n
  )
  print(t(ns))
  print(paste("Total time", t3d-t0, sep =":"))

  output = list()
  output$n = t(ns)
  output$r1 = n_pmsamp
  output$r2a= onave
  output$r2b= assur
  output$r2c= mape
  output$r3a= pmsims_slope_mean
  output$r3b= pmsims_slope_assur
  output$r3c= pmsims_auc_mean
  output$r3d= pmsims_auc_mean
  output$time = c(t3d-t0, t1-t0, t2a-t1, t2b-t2a, t2c-t2b, t3a-t2c, t3b-t3a, t3c-t3b, t3d-t3b)
}

# Kalaycioglu 2025, MINAP
case_study_1 <- sample_sizes(
  params = 10,
  prev = 0.063,
  cstat_max = 0.82,
  cstat_target = 0.82-0.02,
  slope_target = 0.9,
  seed = 123
)

# Kalaycioglu 2025, HF dataset
case_study_2 <- sample_sizes(
  params = 44,
  prev = 0.113,
  cstat_max = 0.86,
  cstat_target = 0.86-0.02,
  slope_target = 0.9,
  seed = 123
)

#Silvey & Liu average
case_study_3 <- sample_sizes(
  params = 17,
  prev = 0.25,
  cstat_max = 0.80,
  cstat_target = 0.80-0.02,
  slope_target = 0.9,
  seed = 123
)

sessionInfo()

# > sessionInfo()
# R version 4.3.1 (2023-06-16 ucrt)
# Platform: x86_64-w64-mingw32/x64 (64-bit)
# Running under: Windows 11 x64 (build 26100)
#
# Matrix products: default
#
#
# locale:
#   [1] LC_COLLATE=English_United Kingdom.utf8  LC_CTYPE=English_United Kingdom.utf8
# [3] LC_MONETARY=English_United Kingdom.utf8 LC_NUMERIC=C
# [5] LC_TIME=English_United Kingdom.utf8
#
# time zone: Europe/London
# tzcode source: internal
#
# attached base packages:
#   [1] stats     graphics  grDevices utils     datasets  methods   base
#
# other attached packages:
#   [1] pmsims_0.5.0          samplesizedev_1.0.0.0 pmsampsize_1.1.2
# [4] tidyr_1.3.0           ggplot2_4.0.0         dplyr_1.1.2
#
# loaded via a namespace (and not attached):
#   [1] crayon_1.5.3       vctrs_0.6.3        cli_3.6.1          rlang_1.1.1
# [5] purrr_1.0.1        generics_0.1.3     textshaping_0.3.6  S7_0.2.0
# [9] glue_1.6.2         labeling_0.4.3     ragg_1.2.5         scales_1.4.0
# [13] fansi_1.0.4        grid_4.3.1         tibble_3.2.1       lifecycle_1.0.4
# [17] compiler_4.3.1     RColorBrewer_1.1-3 pkgconfig_2.0.3    rstudioapi_0.15.0
# [21] lattice_0.21-8     systemfonts_1.0.4  farver_2.1.1       R6_2.5.1
# [25] tidyselect_1.2.1   utf8_1.2.3         splines_4.3.1      pillar_1.9.0
# [29] magrittr_2.0.3     Matrix_1.6-5       tools_4.3.1        withr_3.0.1
# [33] gtable_0.3.6       survival_3.7-0
# >
