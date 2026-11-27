#### Tests for coh_immunization.R module ####
#### Prepare data for all the tests ####
data("cohortdata")

# sample cohort to make tests faster - take a bigger sample
sample_size <- 15000 # Minimum sample size that contains outcomes
set.seed(123) # use fixed seed
sample_indices <- sample(nrow(cohortdata), sample_size)
sample_cohort <- cohortdata[sample_indices, ]
rownames(sample_cohort) <- NULL

vaccineff_data <- make_vaccineff_data(
  data_set = sample_cohort,
  outcome_date_col = "death_date",
  censoring_date_col = "death_other_causes",
  vacc_date_col = "vaccine_date_2",
  vaccinated_status = "v",
  unvaccinated_status = "u",
  immunization_delay = 15,
  end_cohort = as.Date("2021-12-31"),
  match = FALSE
)

# avoid warnings from p_value in this test
output <- capture_warnings(estimate_vaccineff(vaccineff_data, at = 180))
ve <- output$result

#### Tests for plot_loglog() ####
# log-log curves come from the Kaplan-Meier estimates, so they are not
# forced to be parallel as curves predicted by the Cox model are
test_that("`plot_loglog`: uses Kaplan-Meier estimates", {
  plt <- plot(ve, type = "loglog")
  km <- ve$kaplan_meier
  km <- km[km$time > 0 & km$surv > 0 & km$surv < 1, ]

  expect_identical(plt$labels$y, "-Log[-Log[Surv.]]")
  expect_equal(plt$data$loglog, -log(-log(km$surv)))
  expect_true(all(is.finite(plt$data$loglog)))

  # gap between groups is not constant over time
  v <- plt$data[plt$data$strata == "v", ]
  u <- plt$data[plt$data$strata == "u", ]
  times <- intersect(v$time, u$time)
  gap <- v$loglog[match(times, v$time)] - u$loglog[match(times, u$time)]
  expect_gt(diff(range(gap)), 0.1)
})

#### Tests for plot_survival() ####
# test to test default options
test_that("`plot_survival`: default params", {
  plt <- plot_survival(
    km = ve$kaplan_meier,
    percentage = TRUE,
    cumulative = FALSE
  )

  expect_identical(plt$labels$y, "Survival probability")
  expect_true(
    all(levels(plt$data$strata) %in% c("v", "u"))
  )
})

# test to test integer scale y axis
test_that("`plot_survival`: integer scale", {
  plt <- plot_survival(
    km = ve$kaplan_meier,
    percentage = FALSE,
    cumulative = TRUE
  )

  expect_s3_class(ggplot2::layer_scales(plt)$y, "ScaleContinuous")
})

# test to test non-percentage
test_that("`plot_survival`: test for features cumulative TRUE", {
  plt <- plot_survival(
    km = ve$kaplan_meier,
    percentage = TRUE,
    cumulative = TRUE
  )

  expect_identical(plt$labels$y, "Cumulative incidence")
})
