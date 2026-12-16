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

test_that("the installed help page shows each field's default", {
  # The page is written by roxygen from control_fields(), so a default changed
  # in src/control.cpp reaches it only when the documentation is regenerated.
  # The installed page is what a user reads, so it is the one checked.
  rd <- tools::Rd_db("plant")[["Control.Rd"]]
  expect_false(is.null(rd))
  page <- paste(as.character(rd, deparse = TRUE), collapse = "")
  x <- control_fields()
  shown <- sprintf("\\item{\\code{%s}}{Default \\code{%s}", x$field, x$default)
  stale <- x$field[!vapply(shown, grepl, logical(1), x = page, fixed = TRUE)]
  expect_identical(stale, character(0))
})
