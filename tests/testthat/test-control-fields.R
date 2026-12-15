test_that("Control's help page describes every field the constructor sets", {
  documented <- control_fields()$field
  expect_setequal(documented, names(unclass(Control())))
  expect_false(anyDuplicated(documented) > 0)
  expect_false(any(control_fields()$meaning == ""))
})

test_that("the page's defaults are the constructor's", {
  x <- control_fields()
  defaults <- unclass(Control())
  expect_identical(x$default[x$field == "ode_tol_rel"],
                   format(defaults$ode_tol_rel))
  expect_identical(x$default[x$field == "node_density_coordinate"],
                   "\"auto\"")
})
