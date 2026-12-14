## landscape_gradient(): how a declared graph's outputs change with traits, on its held structure.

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
  fire <- plant:::hazard_age(function(age) 0.3 + 0.002 * age)
  tr <- list(
    plant:::transition("fork", plant:::hazard_gated(fire, "x", 2.3, "below",
                                                   max = 1), to = "B", from = "A"),
    plant:::transition("back", plant:::hazard_gated(fire, "x", 2.3, "above",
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
  fire <- plant:::hazard_age(function(age) 0.3 + 0.002 * age)
  tr <- list(
    plant:::transition("fork", plant:::hazard_gated(fire, "store_1", 1, "below",
                                                   max = 1), to = "B", from = "A"),
    plant:::transition("back", plant:::hazard_gated(fire, "store_1", 1, "above",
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
    fire <- plant:::hazard_age(function(age) 0.03 + 0 * age)
    sc <- scenario(q, control = control(node_density_coordinate = "birth_date"),
                   events = events(
      plant:::transition("early", plant:::hazard_gated(fire, "store_1", 5,
                                                      "below", max = 0.03),
                         to = "bare"),
      plant:::transition("late", plant:::hazard_gated(fire, "store_1", 5,
                                                     "above", max = 0.03),
                         to = "seeded")))
    land <- landscape(sc, dispersal = plant:::offspring_dispersal(
      dispersed = 0.5, store_lifetime = 10, arrivals = "prescribed"))
    run(land, as = plant:::trajectory_graph(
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
  gated <- plant:::transition("fire", plant:::hazard_gated(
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
