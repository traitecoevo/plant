
test_that("Can set birth rate splines correctly", {
  p0 <- testing_parameters("FF16")
  
  # two species
  lmas <- trait_matrix(c(0.0825, 0.125), "lma")
  
  # constant birth rates
  x <- seq(0, 200)
  
  # need exactly one birth_rate spline for each species
  birth_rates <- list(
    species1 = list(x = x, y = 1 + sin(x))
  )
  expect_error(add_strategies(p0, lmas, birth_rate = birth_rates), "Must provide exactly one birth rate input for each species")
  
  birth_rates <- list(
    species1 = list(x = x, y = 1 + sin(x)),
    species2 = list(x = x, y = 1 + sin(x)),
    species3 = list(x = x, y = 1 + sin(x))
  )
  expect_error(add_strategies(p0, lmas, birth_rate = birth_rates), "Must provide exactly one birth rate input for each species")
  
  # cannot have types other than numeric/list
  birth_rates <- list(
    species1 = list(x = x, y = 1 + sin(x)),
    species2 = "hello"
  )
  expect_error(add_strategies(p0, lmas, birth_rate = birth_rates), "Invalid type in birth_rate - need either a list with x, y control points or a numeric")
  
  birth_rates <- list(
    species1 = list(x = x, y = 1 + sin(x)),
    species2 = 2
  )
  
  p1 <- add_strategies(p0, lmas, birth_rate = birth_rates)
  
  # no longer stored in parameters
  expect_null(p1$birth_rate)
  expect_equal(p1$strategies[[1]]$birth_rate_x, x)
  expect_equal(p1$strategies[[1]]$birth_rate_y,  1 + sin(x))
  expect_true(p1$strategies[[1]]$is_variable_birth_rate)
  expect_false(p1$strategies[[2]]$is_variable_birth_rate)
  
  
  # strategy 1 (variable)
  s1 <- Species("FF16", "FF16_Env")(p1$strategies[[1]])

  k = c(1, 2, 3)
  expect_equal(s1$extrinsic_drivers$evaluate("birth_rate", 200), 1 + sin(200))
  expect_equal(s1$extrinsic_drivers$evaluate_range("birth_rate", k), 1 + sin(k))
  expect_equal(s1$extrinsic_drivers$get_names(), c("birth_rate"))
  
  # strategy 2 (constant)
  s2 <- Species("FF16", "FF16_Env")(p1$strategies[[2]])
  
  expect_equal(s2$extrinsic_drivers$evaluate("birth_rate", 200), 2)
  expect_equal(s2$extrinsic_drivers$evaluate_range("birth_rate", k), c(2, 2, 2))
  expect_equal(s2$extrinsic_drivers$get_names(), c("birth_rate"))
})

test_that("a varying birth rate is read as straight lines when asked", {
  p <- add_strategies(testing_parameters("FF16"), trait_matrix(0.0825, "lma"),
                      birth_rate = list(list(x = c(0, 1, 3), y = c(1, 3, 2))))
  s <- p$strategies[[1]]
  expect_identical(s$birth_rate_interpolation, "monotone")
  s$birth_rate_interpolation <- "linear"
  sp <- Species("FF16", "FF16_Env")(s)
  ## Halfway along each span, the mean of its two ends.
  expect_identical(sp$extrinsic_drivers$evaluate_range("birth_rate",
                                                       c(0.5, 2)),
                   c(2, 2.5))
  s$birth_rate_interpolation <- "cubic"
  expect_error(Species("FF16", "FF16_Env")(s), "\"monotone\" or \"linear\"")
})

test_that("a strategy saved before birth_rate_interpolation reads as monotone", {
  p <- testing_parameters("FF16")
  p <- add_strategies(p, trait_matrix(0.0825, "lma"))
  saved <- unclass(p)
  saved$strategies[[1]] <- unclass(saved$strategies[[1]])
  saved$strategies[[1]]$birth_rate_interpolation <- NULL
  back <- Parameters("FF16", "FF16_Env")(saved)
  expect_identical(back$strategies[[1]]$birth_rate_interpolation, "monotone")
})
