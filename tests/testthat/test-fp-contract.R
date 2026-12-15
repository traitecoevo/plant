## plant compiles with no fused multiply-add (plant/numerics/fp_contract.h): a
## run at double and its replay through an active scalar's operators must do
## the same arithmetic, and a compiler that fuses one and not the other leaves
## them an ulp apart. The header turns contraction off per compiler, and this
## asks the compiled code which arithmetic it got.

test_that("compiled code does not fuse a multiply and an add", {
  ## (1 + e)(1 - e) is 1 - e^2, which at e = 2^-27 lies halfway between two
  ## doubles and rounds to 1. A separate multiply and add therefore give
  ## exactly 0, and a fused one, which keeps the product whole, gives -2^-54.
  e <- 2^-27
  expect_identical(plant:::test_multiply_add(1 + e, 1 - e, -1), 0)
})
