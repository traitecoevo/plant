# The reverse sweep over a landscape-patch-runner trajectory's census row.

test_that("a trajectory's census row is swept at several entries at once", {
  ## A declared trajectory of two species on the birth-date coordinate, which
  ## the sweep needs, from a release of the first species' seed. One sweep
  ## carries three seeds, each over three recorded entries. lma moves all three
  ## columns, through leaf construction and the trade-offs' leaf turnover: leaf
  ## area directly, the density through growth-dependent mortality, the seed
  ## produced through growth. hmat sets the height at which plants turn to
  ## reproduction, so it moves the seed produced.
  hmat0 <- add_strategies(testing_parameters("FF16"),
                          trait_matrix(0.0825, "lma"))$strategies[[1L]]$pars$hmat
  trajectory <- function(lma = 0.0825, hmat = hmat0) {
    p <- testing_parameters("FF16")
    p$fitness_weighting <- "none"
    p$max_patch_lifetime <- 30
    p$node_schedule_times <- list()
    p <- add_strategies(p, trait_matrix(c(lma, hmat), c("lma", "hmat")),
                        birth_rate = 20)
    p <- add_strategies(p, trait_matrix(0.05, "lma"), birth_rate = 5)
    p$node_schedule_times <- list(seq(0, 30 - 1e-9, by = 0.25),
                                  seq(0, 30 - 1e-9, by = 0.25))
    scn <- landscape_scenario(p, stand_replacing(), coordinate = "birth_date")
    ## The newborn's height solved tightly enough that a difference in a trait
    ## is not floored by it.
    scn$control$offspring_height_tol <- 1e-12
    x <- landscape(scn,
                   dispersal = plant:::offspring_dispersal(dispersed = 0.5,
                                                store_lifetime = 10,
                                                arrivals = "prescribed"))
    sc <- x$patches[[1L]]
    plant:::declared_trajectory(c(0.5, 0.2), sc,
                                plant:::dispersal_per_species(x[["dispersal"]], 2L),
                                plant:::prescribed_rain(sc$p))
  }
  census <- trajectory()
  lpr <- attr(census, "patch_runner")
  expect_false(is.null(lpr))
  census <- as.data.frame(census)
  attr(census, "patch_runner") <- NULL

  ## The columns the state sets, which the store and the clock are not.
  state <- setdiff(colnames(census), c("time", "age", grep("^store_", colnames(census),
                                                            value = TRUE)))
  n <- nrow(census)
  rows <- c(n %/% 3L, 2L * n %/% 3L, n)
  times <- census$time[rows]
  a <- c(0.5, -1, 2)
  one <- function(column, w) {
    m <- matrix(0, length(rows), length(state), dimnames = list(NULL, state))
    m[, column] <- w
    as.vector(t(m))
  }
  seed <- list(leaf_area = one("leaf_area", a),
               density = one("density_1", a),
               offspring = one("offspring_1", c(0, 0, 1)))

  runner <- lpr$cpp$replay(1L, times[[3L]])
  model <- plant:::extract_RcppR6_template_types(
    runner, "DeterministicPatchRunner")[[1L]]
  res <- plant:::trajectory_census_seeded_sweep(runner, model, seed, times,
                                                rep(0, 2L))
  expect_true(all(vapply(res$refusal, is.null, logical(1L))))
  ## The values are the census's own, to the last bit.
  values <- matrix(res$values, nrow = length(rows), byrow = TRUE,
                   dimnames = list(NULL, state))
  expect_identical(unname(values), unname(as.matrix(census[rows, state])))

  traits <- c("1.lma", "1.hmat")
  b <- plant:::census_backend(runner)
  all_traits <- b$trait_names(runner)
  raw <- matrix(unlist(res$gradient), nrow = length(seed), byrow = TRUE,
                dimnames = list(names(seed), all_traits))
  chained <- plant:::node_census_chain(
    runner, traits, plant:::param_hyperpar(runner$parameters), "reverse",
    function(columns, mode) list(gradient = raw[, columns, drop = FALSE],
                                 refusal = NULL),
    all_traits)
  grad <- chained$gradient
  expect_null(chained$refusal)
  expect_true(all(grad[, "1.lma"] != 0))
  expect_true(grad["offspring", "1.hmat"] != 0)

  ## Central differences of the same summaries over the census itself.
  summary_of <- function(d) {
    d <- as.data.frame(d)
    c(leaf_area = sum(a * d$leaf_area[rows]), density = sum(a * d$density_1[rows]),
      offspring = d$offspring_1[rows[[3L]]])
  }
  fd <- function(trait, h) {
    at <- function(s) {
      args <- list(lma = 0.0825, hmat = hmat0)
      args[[trait]] <- args[[trait]] * (1 + s)
      summary_of(do.call(trajectory, args))
    }
    (at(h) - at(-h)) / (2 * h * c(lma = 0.0825, hmat = hmat0)[[trait]])
  }
  for (trait in c("lma", "hmat")) {
    d <- fd(trait, 1e-5)
    g <- grad[, paste0("1.", trait)]
    ## A difference in lma is noisier than one in hmat, the solver's steps
    ## moving with it, so it is checked more loosely.
    expect_equal(unname(g), unname(d),
                 tolerance = if (trait == "lma") 1e-3 else 1e-5, info = trait)
  }

  ## A seed row must give one weight per output at every time.
  expect_error(plant:::trajectory_census_seeded_sweep(
    runner, model, list(1), times, rep(0, 2L)), "seed row")
})
