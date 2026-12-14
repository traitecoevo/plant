## landscape_gradient(): how a declared graph's outputs change with traits,
## on its held structure.

test_that("the solve's tangent in a crossing age matches a difference", {
  ## Constant trajectories with a column x = age - shift gated at 2.3, so the
  ## crossing sits at 2.3 + shift: the outputs' tangent in the crossing age
  ## against a central difference in the shift.
  ages <- seq(0, 120, by = 0.5)
  make <- function(shift) {
    d <- data.frame(age = ages, x = ages - shift, offspring_1 = ages^1.5,
                    density_1 = 1)
    list(A = d, B = d)
  }
  disturbance <- plant:::hazard_age(function(age) 0.3 + 0.002 * age)
  tr <- list(
    plant:::transition("fork", plant:::hazard_gated(disturbance, "x", 2.3, "below",
                                                   max = 1), to = "B", from = "A"),
    plant:::transition("back", plant:::hazard_gated(disturbance, "x", 2.3, "above",
                                                   max = 1), to = "A", from = "A"),
    plant:::transition("other", 0.05, to = "B", from = "A"),
    plant:::transition("recover", 0.1, to = "A", from = "B"))
  classify <- function(d) ifelse(d$age < 5, "young", "old")
  held <- function(shift) {
    census <- make(shift)
    g <- plant:::declared_solve(census, tr)
    plant:::declared_held(list(census = census, P = g$P, transitions = g$arrows),
                          tr, classify)
  }
  at <- held(0.1)
  expect_length(at$crossings, 1L)
  eps <- 1e-5
  difference <- (held(0.1 + eps)$value - held(0.1 - eps)$value) / (2 * eps)
  expect_equal(at$crossings[[1L]]$d, difference, tolerance = 1e-8)
})

test_that("a gate on a store reads seed produced through the store's recurrence", {
  ## The store follows the patch runner's recurrence from seed produced; the
  ## seeds on seed produced against differences of the outputs in it, row by
  ## row.
  ages <- seq(0, 60, by = 0.5)
  dispersed <- 0.3
  lifetime <- 10
  store_of <- function(t, c) {
    s <- numeric(length(t))
    for (r in 2:length(t)) {
      k <- (t[r] - t[r - 1]) / lifetime
      s[r] <- s[r - 1] * exp(-k) + (1 - dispersed) * (c[r] - c[r - 1]) *
        -expm1(-k) / k
    }
    s
  }
  c0 <- 0.02 * ages^2
  make <- function(c) {
    d <- data.frame(age = ages, time = ages, offspring_1 = c, density_1 = 1)
    d$store_1 <- store_of(d$time, c)
    d
  }
  disturbance <- plant:::hazard_age(function(age) 0.3 + 0.002 * age)
  tr <- list(
    plant:::transition("fork", plant:::hazard_gated(disturbance, "store_1", 1, "below",
                                                   max = 1), to = "B", from = "A"),
    plant:::transition("back", plant:::hazard_gated(disturbance, "store_1", 1, "above",
                                                   max = 1), to = "A", from = "A"),
    plant:::transition("recover", 0.1, to = "A", from = "B"))
  held <- function(c) {
    census <- list(A = make(c), B = make(c0))
    g <- plant:::declared_solve(census, tr)
    plant:::declared_held(list(census = census, P = g$P, transitions = g$arrows),
                          tr)
  }
  at <- held(c0)
  seeds <- plant:::declared_seeds(at, list(A = make(c0), B = make(c0)),
                                  list(dispersed = dispersed,
                                       store_lifetime = lifetime))$A
  for (r in c(2L, 5L, 8L, 30L)) {
    eps <- 1e-6
    up <- c0
    up[r] <- up[r] + eps
    dn <- c0
    dn[r] <- dn[r] - eps
    difference <- (held(up)$value - held(dn)$value) / (2 * eps)
    row <- match(ages[r], seeds$times)
    sweep <- vapply(seeds$seeds, function(m) {
      if (is.na(row)) 0 else m[row, "offspring_1"]
    }, numeric(1))
    expect_equal(sweep, difference, tolerance = 1e-7, info = r)
  }
})

test_that("a declared graph's gradient matches a difference on its structure", {
  ## A fork gated on the store, which reads the stand's seed output, under a
  ## prescribed rain: the gradient in hmat against a one-sided difference
  ## small enough that no crossing leaves the interval it is in.
  p0 <- testing_parameters("FF16")
  p0$fitness_weighting <- "none"
  graph <- function(hmat) {
    q <- add_strategies(p0, trait_matrix(c(0.0825, hmat), c("lma", "hmat")),
                        birth_rate = 20)
    q$node_schedule_times <- list(sort(unique(c(
      q$node_schedule_times[[1]], seq(0, q$max_patch_lifetime - 1e-9,
                                      by = 0.5)))))
    disturbance <- plant:::hazard_age(function(age) 0.03 + 0 * age)
    sc <- scenario(q, control = control(node_density_coordinate = "birth_date"),
                   events = events(
      plant:::transition("early", plant:::hazard_gated(disturbance, "store_1", 5,
                                                      "below", max = 0.03),
                         to = "bare"),
      plant:::transition("late", plant:::hazard_gated(disturbance, "store_1", 5,
                                                     "above", max = 0.03),
                         to = "seeded")))
    land <- landscape(sc, dispersal = plant:::offspring_dispersal(
      dispersed = 0.5, store_lifetime = 10, arrivals = "prescribed"))
    run(land, as = plant:::declared_graph(
      start_points = list(bare = 0, seeded = 10)))
  }
  hmat <- add_strategies(p0, trait_matrix(0.0825, "lma"),
                         birth_rate = 20)$strategies[[1]]$pars$hmat
  res <- graph(hmat)
  g <- plant:::landscape_gradient(res, traits = "1.hmat")
  expect_gt(length(plant:::declared_held(res, plant:::scenario_transitions(
    res$landscape$patches[[1]]))$crossings), 0L)
  h <- 1e-6 * hmat
  value <- function(r) {
    plant:::declared_held(r, plant:::scenario_transitions(
      r$landscape$patches[[1]]))$value
  }
  ## The held structure reproduces the solve it differentiates.
  v <- value(res)
  expect_equal(unname(v[c("share:bare", "share:seeded")]),
               res$start_points$share, tolerance = 1e-12)
  expect_equal(unname(v[["offspring_production:1"]]),
               unname(res$offspring_production[[1L]]), tolerance = 1e-12)
  expect_equal(g$value, v, tolerance = 1e-14)
  difference <- (value(graph(hmat + h)) - v) / h
  for (f in names(difference)) {
    expect_gt(abs(difference[[f]]), 1e-6)
    expect_equal(g$gradient[f, "1.hmat"], difference[[f]], tolerance = 1e-4,
                 info = f)
  }
})

test_that("the gradient refuses a hazard on the state that moves with it", {
  ## An arrival only where a species is absent is an indicator of the state,
  ## held as recorded; a hazard proportional to density is not.
  census <- list(A = data.frame(age = 0:5, time = 0:5,
                                density_1 = c(0, 0, 1, 2, 3, 4)))
  absent <- plant:::transition("arrival", plant:::hazard_state(
    function(s) 0.005 * (s$density_1 <= 0), 0.005), to = "A")
  gated <- plant:::transition("disturbance", plant:::hazard_gated(
    0.1, "density_1", 2, "below"), to = "A")
  thinning <- plant:::transition("thinning", plant:::hazard_state(
    function(s) 0.01 * s$density_1, 1), to = "A")
  expect_true(plant:::declared_check_state_hazards(list(absent, gated), census))
  expect_error(plant:::declared_check_state_hazards(list(absent, thinning),
                                                    census),
               "moves with the census")
})

test_that("what the gradient refuses", {
  census <- list(A = data.frame(age = 0:5))
  expect_error(plant:::landscape_gradient(list()), "declared trajectory graph")
})

## ---- the sweep it rests on --------------------------------------------------
## The reverse sweep over a trajectory's census rows, which the gradient seeds.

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
