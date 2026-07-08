# try to consistently produce an empty matrix which should trigger a warning (if interactive)

test_that("warning/message is generated if any matrix is empty", {
  if (interactive()) {
    expect_warning(generate_data(n_beh = 4, n_ids = 6, dyad_sd = 1, indi_sd = 1, beh_intercepts = runif(4, -100, -90),
                                 behav_types = c("count", "prop", "dur_gamma", "dur_beta")))
  } else {
    expect_message(generate_data(n_beh = 4, n_ids = 6, dyad_sd = 1, indi_sd = 1, beh_intercepts = runif(4, -100, -90),
                                 behav_types = c("count", "prop", "dur_gamma", "dur_beta")))
  }

})


test_that("generated beta proportions don't go near 1", {
  vals <- numeric(100)
  for (i in seq_along(vals)) {
    d <- generate_data(n_beh = 1, behav_types = "dur_beta")
    vals[i] <- max(d$standat$interactions_cont)
  }
  expect_lt(max(vals), 1 - 1e-16)
})


# make sure data are generated such that make_prior doesn't return Inf
has_inf <- data.frame(run = 1:100, count = NA, prop = NA, gamma = NA, beta = NA)
for (i in 1:100) {
  x <- suppressWarnings(generate_data(n_beh = 4, n_ids = 12, dyad_sd = 2, indi_sd = 1, beh_intercepts = runif(4, 0, 10),
                behav_types = c("count", "prop", "dur_gamma", "dur_beta")))
  if (!x$input_data$empty) {
    aux <- x$standat$prior_matrix[, 1]
    has_inf$count[i] <- is.infinite(aux[1])
    has_inf$prop[i] <- is.infinite(aux[2])
    has_inf$gamma[i] <- is.infinite(aux[3])
    has_inf$beta[i] <- is.infinite(aux[4])
  }
}

has_inf <- na.omit(has_inf)

test_that("no infinite values for priors", {
  expect_true(all(!has_inf$count))
  expect_true(all(!has_inf$prop))
  expect_true(all(!has_inf$gamma))
  expect_true(all(!has_inf$beta))
})


# error is thrown if dimensions of intercepts and SDs and correlations don't match
test_that("dimension mismatches are detected", {
  expect_error(generate_data(n_beh = 2, dyad_sd = 2, indi_sd = 1, beh_intercepts = c(3)))
  m1 <- matrix(c(0.3, -0.5, -0.5, 0.5), ncol = 2)
  m2 <- matrix(c(0.5, 0.5, 0.5, 0.5), ncol = 2)
  expect_error(generate_data(n_beh = 3, dyad_sd = m1, indi_sd = m2, beh_intercepts = c(3, 0)))
  expect_error(generate_data(n_beh = 2, dyad_sd = 1, indi_sd = m2, beh_intercepts = c(3, 0)))
  expect_error(generate_data(n_beh = 1, dyad_sd = m1, indi_sd = m2, beh_intercepts = c(3, 0)))

})

test_that("error is thrown when inappropriate correlation matrix is supplied", {
  # valid
  cors_dyad <- matrix(c(0.3, 0.3, 0.3, 0.3), ncol = 2)
  # invalid 1
  cors_indi <- matrix(c(-0.3, 0.7, 0.7, 1.3), ncol = 2)

  expect_error(generate_data(n_ids = 7, n_beh = 2,
                      behav_types = c("count", "prop"),
                      indi_sd = cors_indi,
                      dyad_sd = cors_dyad))

  # invalid 2
  cors_indi <- matrix(c(0.3, 1.7, 1.7, 1.3), ncol = 2)
  expect_error(generate_data(n_ids = 7, n_beh = 2,
                             behav_types = c("count", "prop"),
                             indi_sd = cors_indi,
                             dyad_sd = cors_dyad))


})


test_that("num_non_target drops the correct unobservable dyads", {
  n_ids <- 15
  n_nt  <- 5
  
  for (i in 1:20) {
    x <- suppressWarnings(
      # generate_data(n_ids = n_ids, n_beh = 1, behav_types = "count",
      #               indi_sd = 1.2, dyad_sd = 1.6, beh_intercepts = 1,
      #               num_non_target = n_nt)
        generate_data(n_beh = 4, n_ids = n_ids, dyad_sd = 2, indi_sd = 1, 
                      beh_intercepts = runif(4, 0, 10),
                      behav_types = c("count", "prop", "dur_gamma", "dur_beta"), 
                      num_non_target = n_nt)
      
    )
    standat <- x$standat
    if (!x$input_data$empty) {
      expect_equal(nrow(standat$removed_dyads), n_nt * (n_nt - 1) * 0.5)
      # and the surviving dyad count matches
      expect_equal(standat$n_dyads, n_ids * (n_ids - 1) * 0.5 - n_nt * (n_nt - 1) * 0.5)
      
      # every per-dyad element is subset consistently to n_dyads
      expect_length(standat$id1, standat$n_dyads)
      expect_length(standat$id2, standat$n_dyads)
      expect_equal(nrow(standat$interactions), standat$n_dyads)
      expect_equal(nrow(standat$obseff), standat$n_dyads)
      
      # dropped dyads leave no holes / zero effort behind
      expect_false(any(is.na(standat$interactions)))
      expect_false(any(standat$obseff == 0))
      
      # the flag itself is correct
      expect_equal(sum(!x$input_data$indi_data$is_focal), n_nt)
    }
  }
  

})

test_that("num_non_target = 0 leaves data unchanged", {
  x <- suppressWarnings(
    generate_data(n_ids = 12, n_beh = 1, behav_types = "count",
                  indi_sd = 1, dyad_sd = 1, beh_intercepts = 1,
                  num_non_target = 0)
  )
  expect_equal(x$standat$n_dyads, choose(12, 2))
  expect_equal(nrow(x$standat$removed_dyads), 0)
  expect_true(all(x$input_data$indi_data$is_focal))
})

test_that("error if too few focal individuals", {
  n_ids <- 12
  num_non_target <- 9
  # leaves only 3
  expect_error(generate_data(n_ids = n_ids, n_beh = 1, behav_types = "count",
                             indi_sd = 1, dyad_sd = 1, beh_intercepts = 1,
                             num_non_target = num_non_target)
  )
  
  
})
  



test_that("stan data from simulated data contains the correct list elements", {
  x <- suppressWarnings(generate_data(n_beh = 2, n_ids = 12, dyad_sd = 1, indi_sd = 1, beh_intercepts = runif(2, 0, 10),
                                      behav_types = c("count", "prop")))
  standat <- x$standat
  expect_true("id1" %in% names(standat))
  expect_true("id2" %in% names(standat))
  expect_true("interactions" %in% names(standat))
  expect_true("interactions_cont" %in% names(standat))
  expect_true("n_beh" %in% names(standat))
  expect_true("n_ids" %in% names(standat))
  expect_true("n_dyads" %in% names(standat))
  expect_true("dyads_navi" %in% names(standat))
  expect_true("gamma_shape_pos" %in% names(standat))
  expect_true("gamma_shape_n" %in% names(standat))
  expect_true("beta_shape_pos" %in% names(standat))
  expect_true("beta_shape_n" %in% names(standat))
  expect_true("obseff" %in% names(standat))
  expect_true("obseff_int" %in% names(standat))
  expect_true("prior_matrix" %in% names(standat))
  expect_true("prior_matrix2" %in% names(standat))
  expect_true("id_codes" %in% names(standat))
  expect_true("beh_names" %in% names(standat))
  expect_true("behav_types" %in% names(standat))
})


