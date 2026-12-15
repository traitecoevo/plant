## What each field of a Control means. The defaults are not written here: they
## are read from a live Control(), whose C++ constructor (src/control.cpp) is
## their only source, when roxygen writes the help page. The page is therefore
## right as of the last `make roxygen`; test-control-fields.R fails when a field
## has no row here, or when the installed page shows a default other than the
## constructor's, which is what a page not regenerated after a change looks like.
control_fields <- function() {
  rows <- list(
    c("function_integration_rule", "points",
      "The Gauss-Kronrod rule (15, 21, 31, 41 or 51 points) used for every integral over a crown or a leaf profile.",
      "Rarely; raise it only to check that a result does not depend on it."),
    c("shading_model", "",
      "How a crown is lit: \"deep-crown\" integrates photosynthesis over the crown's depth, \"mean-light\" photosynthesises once at the crown's mean light, \"crown-centre\" once at its centre, and \"ppa\" uses discrete light layers (FF16 only). Empty means each model's own choice, deep-crown for FF16 and mean-light for TF24.",
      "To compare canopy approximations. \"ppa\" is experimental."),
    c("ppa_layer_optical_depth", "optical depth",
      "With \"ppa\" shading, the thickness of one light layer; 0.5 is one unit of leaf area index at FF16's default extinction coefficient.",
      "Only with \"ppa\" shading."),
    c("ppa_layer_smoothing", "fraction of a layer",
      "With \"ppa\" shading, the share of each layer over which light ramps smoothly to the next; towards 0 the profile becomes a hard step the adaptive stepper cannot integrate.",
      "Only with \"ppa\" shading."),
    c("offspring_height_tol", "m, or canopy openness",
      "Tolerance of two root-finds: a newborn's height (in m), and the light compensation point (in canopy openness, from 0 to 1). Fitness magnifies the error in the height, so it is kept far below what the height itself needs.",
      "Rarely; loosening it makes fitness differences at small trait steps jump."),
    c("node_gradient_eps", "m",
      "Step of the finite difference of a cohort's growth rate with respect to height, which the height coordinate's density rate needs.",
      "Only when running in the height coordinate."),
    c("node_gradient_direction", "",
      "Direction of that difference: -1 backward, 1 forward, 0 central.",
      "Only when running in the height coordinate."),
    c("node_gradient_richardson", "",
      "Whether that difference is refined by Richardson extrapolation.",
      "Only when running in the height coordinate."),
    c("node_gradient_richardson_depth", "steps",
      "How many Richardson steps refine it.",
      "Only when running in the height coordinate."),
    c("node_density_coordinate", "",
      "The coordinate a cohort's density is carried in: \"birth_date\", \"height\", or \"auto\" for the model's own choice. The two agree only for a model whose growth depends on size alone.",
      "To compare the coordinates; leave it at \"auto\" otherwise."),
    c("absorb_epsilon", "fraction",
      "With a value above zero, a cohort that has reached the height at which it puts all but this fraction of its maximum into reproduction is absorbed into one top cohort per species, so a stand that runs on can settle. Zero absorbs nothing.",
      "For a continuous patch (experimental)."),
    c("ode_step_size_initial", "years",
      "The stepper's first step.",
      "Rarely."),
    c("ode_step_size_min", "years",
      "The smallest step the stepper takes. It is a floor, not a refusal: a step that would need to be smaller is taken at this size.",
      "Lower it if a stiff stand needs smaller steps than this; raising it trades accuracy for time."),
    c("ode_step_size_max", "years",
      "The largest step the stepper takes.",
      "Lower it to resolve drivers that change faster than the steps would otherwise follow."),
    c("ode_tol_rel", "relative",
      "Relative error tolerance of each step, read in the root-mean-square norm over the whole state.",
      "The main accuracy setting, with ode_tol_abs. control_accurate() tightens both."),
    c("ode_tol_abs", "state units",
      "Absolute error tolerance of each step.",
      "With ode_tol_rel."),
    c("ode_a_y", "",
      "Weight of the state itself in the error scale of each step.",
      "Rarely."),
    c("ode_a_dydt", "",
      "Weight of the step times the state's rate in the error scale of each step.",
      "Rarely."),
    c("ode_soil_substep", "",
      "Whether TF24's soil is substepped where a step is past the stepper's stability limit on it. A step that spans a change in rain is substepped whatever this is.",
      "For TF24 runs whose soil forces very small steps; control_tf24() sets it."),
    c("ode_soil_substep_tol", "relative",
      "The relative tolerance that chooses the soil's substeps; the absolute is 1e-4 of it.",
      "Only with ode_soil_substep."),
    c("ode_tol_scale_soil", "multiplier",
      "Multiplies the tolerance on TF24's soil layers, so above 1 loosens it.",
      "Set it to 1 for a run whose soil water is the result of interest; control_accurate() does."),
    c("ode_soil_uptake_response", "",
      "Whether a step that substeps TF24's soil lets the uptake from each layer follow the layer's own water through the substeps, using the slopes each plant's leaf gives. Off, the uptake is held on a line in time across the step, and roots that move water between dry layers hold the step to about a day.",
      "Leave it on, but off for a run to be differentiated, which the gradient refuses with it on; off also reproduces runs made before plant 3.0.0."),
    c("fixed_time_step", "years",
      "Above zero, the deterministic runner takes forward Euler steps of this size instead of adaptive steps. Zero means adaptive.",
      "To compare with a fixed-step model (experimental)."),
    c("schedule_nsteps", "passes",
      "The most passes schedule refinement makes.",
      "Raise it if run(refine_schedule = TRUE) stops before the schedule meets schedule_eps."),
    c("schedule_eps", "relative",
      "Schedule refinement splits the interval below any cohort whose error exceeds this.",
      "Lower it for a more accurate fitness; control_accurate() does."),
    c("schedule_verbose", "",
      "Whether schedule refinement reports each pass.",
      "To watch a refinement that is slow."),
    c("gradient_curvature_floor", "",
      "The smallest leaf profit curvature a TF24 stand gradient divides by; below it the water rows of the gradient are refused.",
      "Rarely."),
    c("GSS_tol_abs", "MPa",
      "Tolerance of the leaf's golden-section fallback search (TF24).",
      "Rarely."),
    c("vulnerability_curve_ncontrol", "points",
      "Control points of the spline over a TF24 leaf's vulnerability curve; phylloptim's default.",
      "Rarely."),
    c("ci_abs_tol", "",
      "Tolerance of the leaf's solve for internal CO2 on phylloptim's Medlyn route; TF24's own leaf solve does not read it.",
      "Rarely."),
    c("ci_niter", "iterations",
      "The most iterations of that solve, on the same route.",
      "Rarely."),
    c("stochastic_death_interval", "years",
      "The stochastic runner draws deaths at every multiple of this interval; between draws a plant that has died still shades the living.",
      "Lower it when shade-driven deaths matter (experimental runner)."),
    c("stochastic_patch_area", "m^2",
      "The ground area of a stochastic patch. Its mean differs from the deterministic stand by more the smaller the area.",
      "Raise it to bring the stochastic mean closer to the deterministic stand (experimental runner)."))
  ret <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(ret) <- c("field", "unit", "meaning", "change")
  defaults <- unclass(Control())
  ret$default <- vapply(ret$field, function(f) {
    v <- defaults[[f]]
    if (is.character(v)) sprintf("\"%s\"", v) else format(v)
  }, character(1))
  ret
}

## The Rd section listing every field, for Control's help page.
control_fields_section <- function() {
  x <- control_fields()
  escape <- function(s) gsub("%", "\\\\%", s)
  unit <- ifelse(x$unit == "", "", sprintf(" (%s)", x$unit))
  items <- sprintf("\\item{\\code{%s}}{Default \\code{%s}%s. %s %s}",
                   x$field, escape(x$default), escape(unit),
                   escape(x$meaning), escape(paste("When to change it:", x$change)))
  c("@section Fields:",
    "Every field, with its default as the C++ constructor sets it.",
    "\\describe{", items, "}")
}
