# A lattice: patches on a regular grid, joined to their neighbours by rows of
# a landscape's flows table.

cells <- matrix(sprintf("r%dc%d", row(diag(3)), col(diag(3))), 3, 3)

# Where seed lands, [to, from], as a landscape is scored by it.
seed_shares <- function(flows, patches = cells) {
  offspring_shares(flows, setNames(rep(1, length(patches)), as.vector(patches)))
}

test_that("a lattice's seed stays or lands evenly on the patches beside", {
  f <- lattice_flows(cells, "offspring", neighbours = 4, stay = 0.2)
  expect_s3_class(f, "plant_flows")
  expect_named(f, c("from", "to", "type", "out_of", "into", "weight"))
  s <- seed_shares(f)
  ## A corner has two neighbours, an edge three, the centre four.
  expect_equal(s[c("r2c1", "r1c2"), "r1c1"], c(r2c1 = 0.4, r1c2 = 0.4))
  expect_equal(s[c("r1c1", "r3c1", "r2c2"), "r2c1"], rep(0.8 / 3, 3),
               ignore_attr = TRUE)
  expect_equal(s[c("r1c2", "r2c1", "r3c2", "r2c3"), "r2c2"], rep(0.2, 4),
               ignore_attr = TRUE)
  expect_equal(unname(diag(s)), rep(0.2, 9))
  ## A reflecting edge loses nothing; no diagonal is joined.
  expect_equal(unname(colSums(s)), rep(1, 9))
  expect_equal(s["r2c2", "r1c1"], 0)

  ## With eight neighbours the diagonals are joined too.
  s8 <- seed_shares(lattice_flows(cells, "offspring"))
  expect_equal(s8[, "r2c2"], c(rep(1 / 8, 4), 0, rep(1 / 8, 4)),
               ignore_attr = TRUE)
  expect_equal(s8[c("r2c1", "r1c2", "r2c2"), "r1c1"], rep(1 / 3, 3),
               ignore_attr = TRUE)
})

test_that("an absorbing edge loses the shares beyond it; a periodic one has none", {
  s <- seed_shares(lattice_flows(cells, "offspring", boundary = "absorbing"))
  ## Each neighbour gets an eighth: a corner keeps 3 of 8, an edge 5.
  expect_equal(unname(colSums(s)),
               c(3, 5, 3, 5, 8, 5, 3, 5, 3) / 8)

  ## On a torus every patch has eight neighbours and seed moves alike both ways.
  s <- seed_shares(lattice_flows(cells, "offspring", boundary = "periodic"))
  expect_equal(unname(colSums(s)), rep(1, 9))
  expect_equal(unname(rowSums(s)), rep(1, 9))
  expect_equal(unname(s), unname(t(s)))
  expect_equal(s[c("r3c3", "r3c1", "r1c3"), "r1c1"], rep(1 / 8, 3),
               ignore_attr = TRUE)

  ## A narrow torus meets the same patch on both sides, and itself above and
  ## below: one flow for each pair, its shares summed.
  pair <- matrix(c("a", "b"), 1, 2)
  f <- lattice_flows(pair, "offspring", neighbours = 4, boundary = "periodic")
  expect_equal(f$from, c("a", "a", "b", "b"))
  expect_equal(f$to, c("a", "b", "a", "b"))
  expect_equal(f$weight, rep(0.5, 4))
})

test_that("a lattice is the rows flow() writes for the same graph", {
  transect <- matrix(c("west", "mid", "east"), 1, 3)
  by_hand <- flow(c("west", "west", "mid", "mid", "mid", "east", "east"),
                  c("west", "mid", "west", "mid", "east", "mid", "east"),
                  "offspring", weight = c(0.6, 0.4, 0.2, 0.6, 0.2, 0.4, 0.6))
  expect_equal(lattice_flows(transect, "offspring", neighbours = 4,
                             stay = 0.6),
               by_hand)
})

test_that("a resource runs downhill, down the steepest slope or split by slope", {
  ## A slope falling to the right, and a little downwards.
  elevation <- col(cells) * -0.1 + row(cells) * -0.01
  f <- lattice_flows(cells, "resource", neighbours = 4, elevation = elevation)
  expect_equal(f$from, c("r1c1", "r2c1", "r3c1", "r1c2", "r2c2", "r3c2",
                         "r1c3", "r2c3"))
  expect_equal(f$to, c("r1c2", "r2c2", "r3c2", "r1c3", "r2c3", "r3c3",
                       "r2c3", "r3c3"))
  expect_equal(f$weight, rep(1, 8))
  ## The foot of the slope passes nothing on, and the flows lead one way.
  expect_false("r3c3" %in% f$from)
  expect_silent(landscape_order(as.vector(cells), f))

  ## Split by slope: a share to every lower neighbour, the steeper the more,
  ## a diagonal's drop over sqrt(2). `weight` of what is shed is routed.
  s <- lattice_flows(cells, "resource", elevation = elevation,
                     routing = "slope", weight = 0.9)
  from_corner <- s[s$from == "r1c1", ]
  slopes <- c(r2c1 = 0.01, r1c2 = 0.1, r2c2 = 0.11 / sqrt(2))
  expect_equal(from_corner$to, names(slopes))
  expect_equal(from_corner$weight, unname(0.9 * slopes / sum(slopes)))
  expect_equal(as.vector(tapply(s$weight, s$from, sum)), rep(0.9, 8))
  expect_silent(landscape_order(as.vector(cells), s))

  ## Neighbours tied for steepest share evenly; level ground passes nothing.
  peak <- matrix(c(0, 0, 0, 0, 1, 0, 0, 0, 0), 3, 3)
  f <- lattice_flows(cells, "resource", neighbours = 4, elevation = peak)
  expect_equal(f$from, rep("r2c2", 4))
  expect_equal(f$weight, rep(0.25, 4))
  flat <- lattice_flows(cells, "resource", elevation = matrix(0, 3, 3))
  expect_equal(nrow(flat), 0)
  expect_s3_class(flat, "plant_flows")

  ## A pit takes in and passes nothing on.
  pit <- 1 - peak
  expect_false("r2c2" %in% lattice_flows(cells, "resource",
                                         elevation = pit)$from)

  ## Joined around a torus, the left edge runs down to the right one.
  f <- lattice_flows(cells, "resource", neighbours = 4, boundary = "periodic",
                     elevation = matrix(c(3, 2, 1), 3, 3, byrow = TRUE))
  expect_equal(f$to[f$from == "r1c1"], "r1c3")
  expect_equal(f$to[f$from == "r1c3"], character(0))

  ## The pools the flows leave and reach are passed on.
  f <- lattice_flows(cells, "resource", elevation = elevation, out_of = 1,
                     into = 2)
  expect_true(all(f$out_of == 1L & f$into == 2L))
})

test_that("rows and columns lie as the matrix of names lays them out", {
  oblong <- matrix(letters[1:6], 2, 3)   # a c e / b d f
  s <- seed_shares(lattice_flows(oblong, "offspring", neighbours = 4), oblong)
  expect_equal(s[c("d", "e"), "f"], c(d = 0.5, e = 0.5))
  expect_equal(s[c("a", "d", "e"), "c"], rep(1 / 3, 3), ignore_attr = TRUE)
  expect_equal(unname(colSums(s)), rep(1, 6))
})

test_that("steepest descent reads a diagonal's slope over its length", {
  corner <- function(diagonal) {
    e <- matrix(0, 3, 3)
    e[1, 1] <- 1
    e[2, 1] <- e[1, 2] <- 0.9
    e[2, 2] <- diagonal
    f <- lattice_flows(cells, "resource", elevation = e)
    f[f$from == "r1c1", c("to", "weight")]
  }
  ## A drop of 0.15 on the diagonal is steeper than 0.1 beside; 0.12 is not.
  expect_equal(corner(0.85)$to, "r2c2")
  expect_equal(corner(0.88)$to, c("r2c1", "r1c2"))
  expect_equal(corner(0.88)$weight, c(0.5, 0.5))
  ## A tie that rounding splits is still a tie.
  expect_equal(corner(1 - 0.1 * sqrt(2))$weight, rep(1 / 3, 3))

  ## An edge passes no resource off the lattice, so absorbing and
  ## reflecting edges route alike.
  e <- col(cells) * -0.1 + row(cells) * -0.01
  for (routing in c("steepest", "slope")) {
    expect_identical(
      lattice_flows(cells, "resource", elevation = e, routing = routing,
                    boundary = "absorbing"),
      lattice_flows(cells, "resource", elevation = e, routing = routing))
  }

  ## A pit takes in what its neighbours shed.
  pit <- matrix(c(1, 1, 1, 1, 0, 1, 1, 1, 1), 3, 3)
  expect_setequal(lattice_flows(cells, "resource", elevation = pit)$to,
                  "r2c2")

  ## On a torus two rows high, above and below are one patch: it takes the
  ## shares of both directions.
  pm <- matrix(paste0("p", 1:6), 2, 3)
  e <- matrix(0, 2, 3)
  e[1, 1] <- 1
  f <- lattice_flows(pm, "resource", neighbours = 4, boundary = "periodic",
                     elevation = e)
  expect_equal(f$to, c("p2", "p3", "p5"))
  expect_equal(f$weight, c(0.5, 0.25, 0.25))
})

test_that("a lattice refuses what it cannot lay out", {
  elevation <- matrix(0, 3, 3)
  expect_error(lattice_flows(as.vector(cells), "offspring"), "character matrix")
  expect_error(lattice_flows(matrix(c("a", "a"), 1, 2), "offspring"),
               "each name its own")
  expect_error(lattice_flows(matrix("a"), "offspring"), "two patches or more")
  expect_error(lattice_flows(cells, "seed"), "`type` is the kind of flow")
  expect_error(lattice_flows(cells, "offspring", neighbours = 6), "4, the")
  expect_error(lattice_flows(cells, "offspring", boundary = "open"))
  expect_error(lattice_flows(cells, "offspring", stay = 1.5), "`stay`")
  expect_error(lattice_flows(cells, "offspring", elevation = elevation),
               "takes no `elevation`")
  expect_error(lattice_flows(cells, "offspring", weight = 0.5),
               "takes no `weight`")
  expect_error(lattice_flows(cells, "offspring", out_of = 2),
               "takes no `out_of` or `into`")
  expect_error(lattice_flows(cells, "resource", elevation = elevation,
                             stay = 0.1),
               "takes no `stay`")
  expect_error(lattice_flows(cells, "resource"), "needs `elevation`")
  ## Refused whether or not any flow would be written.
  expect_error(lattice_flows(cells, "resource", elevation = elevation,
                             out_of = -1),
               "indices, counted from 1")
  expect_error(lattice_flows(cells, "resource", elevation = elevation[1:2, ]),
               "the shape of `patches`")
  expect_error(lattice_flows(cells, "resource", elevation = elevation,
                             routing = "d8"),
               "`routing`")
  expect_error(lattice_flows(cells, "resource", elevation = elevation,
                             weight = 2),
               "`weight`")
})

test_that("a landscape on a lattice runs and is scored by its flows", {
  p <- testing_parameters("FF16")
  p$max_patch_lifetime <- 10
  p$node_schedule_times <- list()
  sc <- scenario(add_strategies(p, trait_matrix(0.0825, "lma")))
  square <- matrix(c("a", "b", "c", "d"), 2, 2)
  land <- landscape(setNames(rep(list(sc), 4), as.vector(square)),
                    lattice_flows(square, "offspring", stay = 0.5,
                                  boundary = "periodic"))
  res <- run(land)
  ## Alike patches, and seed that never leaves the lattice: the landscape's
  ## ratio is each patch's.
  expect_equal(res$net_reproduction_ratios,
               res$patches$a$net_reproduction_ratios, ignore_attr = TRUE)
  expect_gt(res$net_reproduction_ratios, 0)
})
