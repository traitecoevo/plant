#include <plant/numerics/fp_contract.h>
#include <plant/control.h>
#include <plant/util.h>
#include <phylloptim/leaf_model.hpp>

namespace plant {

Control::Control() {
  // These defaults are the pragmatic "fast-ish" settings used for essentially
  // all of plant's runs, and this constructor is their only source.
  // control_accurate() in R tightens ode_tol_rel/abs, ode_step_size_max and
  // schedule_eps for a high-accuracy run.

  // Number of points used when numerically intergrating a function
  // using Gauss-Kronrod quadrature. Rules defined in qk_rules.cpp
  function_integration_rule = 21;

  // Crown shading model (see Control header). Empty = each model's own
  // default (FF16 -> deep-crown, TF24 -> mean-light), so default behaviour is
  // unchanged for both.
  shading_model = "";

  // PPA canopy layer thickness in optical-depth units (see Control header).
  ppa_layer_optical_depth = 0.5;
  // PPA layer-boundary smoothing fraction (see Control header).
  ppa_layer_smoothing = 0.3;

  // The seed-height root-find stops at this. Its error moves in steps as a
  // trait moves, and fitness magnifies it (an elasticity of ~250 in FF16), so at
  // 1e-8 a difference of fitness at a relative step of 1e-4 jumps by ~0.2.
  offspring_height_tol = 1e-12;

  node_gradient_eps = 1e-6;
  node_gradient_direction = -1;
  node_gradient_richardson = false;
  node_gradient_richardson_depth = 4;
  node_density_coordinate = "auto";
  absorb_epsilon = 0.0;

  ode_step_size_initial = 1e-6;
  ode_step_size_min = 1e-6;
  ode_step_size_max = 5;
  // odelia's step-size rule reads the error in the RMS norm over the whole
  // state, so a stand's few fast-changing cohorts are bounded more loosely
  // than these values say; 1e-5 gives the accuracy the worst-component rule
  // gave at 1e-4, for no more steps.
  ode_tol_rel       = 1e-5;
  ode_tol_abs       = 1e-5;
  ode_a_y           = 1.0;
  ode_a_dydt        = 0.0;
  ode_soil_substep  = false;
  ode_soil_substep_tol = 1e-9;
  // The soil layers' tolerance, three times the rest: at the default root
  // profile this saves 13-23% of the attempted steps and moves a stand's
  // offspring by under 1%. control_accurate() sets it back to one.
  ode_tol_scale_soil = 3.0;
  ode_soil_uptake_response = true;

  // 0 = adaptive RKCK (default); > 0 selects fixed-step forward Euler with this
  // spacing in years (see control.h).
  fixed_time_step   = 0.0;

  schedule_nsteps   = 20;
  schedule_eps      = 2e-2;
  schedule_verbose  = false;


  // Measured rather than chosen: over 5625 solved leaf states spanning stem_c
  // 0.4 to 2.68, stem_b 2.5 to 6.0, beta2 0.5 to 3.0, radiation 15 to 2000 and
  // soil potentials 0.1 to 5.5, every one of the 1351 interior points had a
  // strictly negative curvature and the smallest magnitude was 0.0623. This sits
  // sixty times below that, so it separates a divergence from the range the
  // model occupies rather than narrowing what answers.
  //
  // ⚠️ The MAGNITUDE claim above is what this number rests on, and it holds. The
  // SIGN claim -- "every one strictly negative" -- does not: a TF24 stand run for
  // a century refuses on an interior point whose curvature is +34.414226, and no
  // floor admits that point. The sweep was over static leaf states in the box
  // named above; a stand integrated for 105 years reaches operating points
  // outside it. So the guard's sign limb is live in practice and
  // is not a defensive branch -- which is why it says something different from the
  // floor limb when it fires.
  gradient_curvature_floor = 1e-3;

  // phylloptim's own default. It is the tolerance of the golden-section fallback
  // only; the collar solve's precision is the leaf's fixed collar_root_tol.
  GSS_tol_abs = 1e-3;
  // The leaf's own choice, read rather than restated: every stand builds its leaf
  // through here, so a copy that drifted from phylloptim's default would be the
  // resolution every TF24 run and the whole reverse sweep use.
  vulnerability_curve_ncontrol = phylloptim::Leaf::ncontrol_default;
  ci_abs_tol = 1e-3;
  ci_niter = 1e3;
  // See control.h.
  stochastic_death_interval = 0.01;
  stochastic_patch_area = 100.0;
}

// Written so that a NaN fails it.
void validate_ode_tolerances(const Control& control) {
  if (!(control.ode_tol_scale_soil > 0.0)) {
    util::stop("ode_tol_scale_soil must be positive");
  }
  if (!(control.ode_soil_substep_tol > 0.0)) {
    util::stop("ode_soil_substep_tol must be positive");
  }
}

}
