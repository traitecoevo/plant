// -*-c++-*-
#ifndef PLANT_PLANT_FF16_MODEL_H_
#define PLANT_PLANT_FF16_MODEL_H_

#include <plant/gradients/census.h>
#include <plant/gradients/clamp_sites.h>
#include <plant/models/model.h>
#include <plant/models/ff16_environment.h>
#include <plant/numerics/qag.h>
#include <plant/models/canopy_shape.h>
#include <plant/models/ff16_production_kernel.h>
#include <plant/numerics/with_slope.h>
#include <odelia/ode_util.hpp>
#include <odelia/implicit_node.hpp>
#include <array>
#include <cmath>
#include <string_view>
#include <type_traits>
#include <utility>

namespace plant {

// Biological (user-settable) parameters for the FF16 model. Held as a value
// member `pars` on FF16_Model and exposed to R as a nested RcppR6 list class
// (so R access is `s$pars$lma`). Derived/precomputed quantities (eta_c,
// height_0, canopy_shape, ...) are NOT here -- they are outputs of
// prepare_strategy() and stay as plain members on the strategy.
//
// Templated on the scalar S so that a gradient can be taken with respect to
// every member: ad_parameter_fields below lists them, and the sizeof assert
// after the struct makes that list total.
template <typename S = double>
struct FF16_Pars {
  using value_type = S;

  // * Core traits
  S lma       = 0.1978791;  // Leaf mass per area [kg / m2]
  S rho       = 608.0;      // Wood density [kg/m3]
  S hmat      = 16.5958691; // Height at maturation [m]
  S omega     = 3.8e-5;     // Seed mass [kg]
  // * Individual allometry
  // Canopy shape parameter
  S eta       = 12.0; // [dimensionless]
  // Sapwood area per leaf area
  // Ratio sapwood area area to leaf area
  S theta     = 1.0/4669; // [dimensionless]
  // Height - leaf mass scaling
  S a_l1        = 5.44; // height with 1m2 leaf [m]
  S a_l2        = 0.306; // dimensionless scaling of height with leaf area
  // Root mass per leaf area
  S a_r1        = 0.07;  //[kg / m2]
  // Coarse (structural) root mass per unit sapwood mass. Coarse roots are
  // treated as the below-ground continuation of the sapwood cylinder, so they
  // inherit its height scaling and the structural root:shoot ratio is
  // size-invariant. Zero by default: the pool is absent unless switched on, so
  // FF16 reproduces the published model (Falster et al. 2016).
  S a_cr1       = 0.0;   // [dimensionless]
  // Ratio of bark area : sapwood area
  S a_b1         = 0.17; // [dimensionless]

  // * Production
  // Ratio of leaf dark respiration to leaf mass [mol CO2 / yr  / kg]
  // =  [mol CO2 / m2 / yr]  |  (39.27 = 21000 * 0.00187) | narea * photosynthesis_per_nitrogen
  //    / [kg(leaf) / m2 ]   |    / (0.1978791)           | lma
  // Hard coded in value of lma here so that this value doesn't change
  // if that trait changes above.
  S r_l    = 39.27 / 0.1978791;
  // Root respiration per mass [mol CO2 / yr / kg]
  S r_r    = 217.0;
  // Sapwood respiration per stem mass  [mol CO2 / yr / kg]
  // = respiration per volume [mol CO2 / m3 / yr]
  // /  wood density [kg/m3]
  S r_s    = 4012.0 / 608.0;
  // Bark respiration per stem mass
  // assumed to be twice rate of sapwood
  // (NOTE that there is a re-parametrisation here relative to the paper
  // -- r_b is defined (new) as 2*r_s, whereas the paper assumes a
  // fixed multiplication by 2)
  // Spelled out rather than as 2.0 * r_s: r_b and r_s are two independent
  // fields (the hyperparameter function sets each), and the literal keeps the
  // default readable in a struct whose members are a template scalar.
  S r_b    = 2.0 * (4012.0 / 608.0);
  // Coarse-root respiration per mass [mol CO2 / yr / kg]
  // Coarse roots are woody, so this defaults to the sapwood rate, spelled out
  // as r_b is. As with r_b, this is a default, not a link: setting r_s
  // afterwards does not move it.
  S r_cr   = 4012.0 / 608.0;
  // Carbon conversion parameter
  S a_y    = 0.7;
  // Constant converting assimilated CO2 to dry mass [kg / mol]
  // (12E-3 / 0.49)
  S a_bio  = 2.45e-2;
  // Leaf turnover [/yr]
  S k_l    =  0.4565855;
  // Bark turnover [/yr]
  S k_b    = 0.2;
  // Sapwood turnover [/yr]
  S k_s           = 0.2;
  // Root turnover [/yr]
  S k_r    = 1.0;
  // Coarse-root turnover [/yr]
  // Woody, so this defaults to the sapwood rate (k_s) rather than the
  // fine-root one; spelled out, as r_b is, so it is a default and not a link.
  S k_cr   = 0.2;
  // Parameters of the hyperbola for annual LRC
  S a_p1   = 151.177775377968; // [mol CO2 / yr / m2]
  S a_p2   = 0.204716166503633; // [dimensionless]

  // * Seed production
  // Accessory cost of reproduction
  S a_f3  = 3.0 *  3.8e-5; // [kg per seed]
  // Maximum allocation to reproduction
  S a_f1   = 1.0; //[dimensionless]
  // Size range across which individuals mature
  S a_f2   = 50; // [dimensionless]
  // Reproductive allocation as a reaction norm on light (see
  // fraction_allocation_reproduction). Both default to 0, which recovers the
  // height-only logistic exactly; L = 1 (full sun) likewise recovers it for
  // any values.
  // Shade delay: shading raises the effective height at maturation,
  //   hmat_eff = hmat * (1 + a_f4 * (1 - L)),
  // so a suppressed plant defers reproduction to a greater height (a_f4 > 0)
  // or brings it forward (-1 < a_f4 < 0).
  S a_f4   = 0.0; // [dimensionless]
  // Shade cap: shading scales the maximum allocation by L^a_f5, so a
  // suppressed plant caps reproductive allocation below a_f1.
  S a_f5   = 0.0; // [dimensionless]
  // Return concavity: allocation u buys seed at u * (1 - a_f6 * u), so seed
  // output per unit of production is maximised at u = 1 / (2 a_f6). Defaults
  // to 0, the linear return of the original model. Meaningful for
  // 0 <= a_f6 <= 1, where the return is non-negative for every u in [0, 1].
  S a_f6   = 0.0; // [dimensionless]
  // The sensed-cue rule (see fraction_allocation_reproduction). The plant's
  // effective maturation height responds to two cues, carbon headroom
  // (eta_h = net production / gross production) and canopy openness L at the
  // top of its own crown, above a floor:
  //   hmat_eff = hmat * F(r, a_f9),
  //   r = (g(eta_h) / g(a_f10))^a_f7 * ((1 + a_f8) / (1 - a_f8))^(1 - L)
  // with g a smooth positive part and F a smooth maximum. a_f7 = a_f8 = a_f9
  // = 0 recovers the height-only logistic exactly.
  // Headroom response: elasticity of the effective maturation height to
  // carbon headroom. Positive: a plant with little to spare matures smaller.
  S a_f7   = 0.0; // [dimensionless]
  // Shade response, in (-1, 1): 0 is none, towards -1 a shaded plant matures
  // as early as the floor allows, towards 1 it never matures in shade. In deep
  // shade (L = 0) it matches the shade delay through a_f4 = 2 a_f8 / (1 - a_f8).
  // An alternative to a_f4: a strategy with both non-zero is refused.
  S a_f8   = 0.0; // [dimensionless]
  // Floor on the effective maturation height, as a fraction of hmat. Read
  // through its eighth power, so a negative value is the floor of its
  // magnitude.
  S a_f9   = 0.0; // [dimensionless]
  // Reference headroom: that of an open-grown plant of the default traits at
  // 15.8 m, the best fixed maturation height at the default site under the
  // default disturbance regime (net 11.563 over gross 70.166 kg per year). A
  // constant of the rule, not a trait: it fixes
  // what hmat means once a_f7 is non-zero (the maturation height in full sun
  // at this headroom).
  S a_f10  = 0.164795740984129; // [dimensionless]
  // The marginal-return rules (see fraction_allocation_reproduction_return).
  // Under them allocation switches where the marginal return on growth,
  // d(net production) / d(live mass), falls to a threshold, and height does
  // not enter:
  //   allocation = a_f1 / (1 + exp(a_f2 * (return - a_f11) / a_f13))
  // Threshold marginal return, of either sign: at zero a plant grows until
  // its production stops rising, below zero it grows past that. The default
  // is the local marginal return of the plant that defines a_f10 (open-grown,
  // default traits, 15.8 m), which is close to that plant's own death rate
  // under the default disturbance regime. Not read while a_f12 is 0.
  S a_f11  = 0.0456816614091784; // [/ yr]
  // Which allocation rule the strategy reads: 0 the height rule with its
  // cues (a_f4 to a_f10), 1 the local marginal return (the next unit of leaf
  // is assumed to see the light the crown sees now), 2 the marginal return
  // with light gain (the next unit of leaf sees the light the taller crown
  // would reach in the stand as it is). A selector, read through its passive
  // value only: it carries no derivative.
  S a_f12  = 0.0; // [dimensionless]
  // The scale on which the marginal-return rules' switch is as sharp as a_f2
  // says: a constant of the rule, not a trait. At 0.25 / yr the switch of an
  // open-grown plant of the default traits is about as sharp in height as the
  // height rule's at the same a_f2 (there the return falls by about 0.017 / yr
  // for each metre near 16 m). Not read while a_f12 is 0.
  S a_f13  = 0.25; // [/ yr]

  // * Mortality parameters
  // Probability of survival during dispersal
  S S_D   = 0.25; // [dimensionless]
  // Parameter for seedling survival
  S a_d0    = 0.1; //[kg / yr / m2]
  // Baseline for intrinsic mortality
  S d_I    = 0.01; // [ / yr]
  // Baseline rate for growth-related mortality
  S a_dG1    = 5.5; // [ / yr]
  // Risk coefficient for dry mass production (per area)
  S a_dG2    = 20.0;// [yr m2 / kg ]

  // Germination
  S recruitment_decay = 0.0;

  // * Light capture parameters
  S k_I = 0.5;

  // One registered parameter: where it lives and what its column is called.
  using ad_parameter = pars_field<FF16_Pars, S>;
  using no_gradient = plant::no_gradient;

  // The parameters no gradient exists for, each with the sentence that says why.
  // Each is excluded by name rather than given a silent zero, so asking for one
  // errors in these words. Nothing else is excluded: every other member reaches
  // a rate, the seed's residual or the fitness metrics' own reading -- S_D
  // multiplies the net reproduction ratio directly, and a_f1 to a_f13 reach
  // fecundity_dt, which the fitness metrics read and the census does not,
  // so their census columns are zero on any trajectory rather than absent.
  static constexpr std::array undifferentiable{
      no_gradient{"eta",
                  "the canopy profile's u^eta reaches u = 0, where the recorded "
                  "derivative u^eta*log(u) is 0*(-inf) and the guard returns a "
                  "constant zero instead, so a row here would be a silently "
                  "wrong zero rather than a NaN; and at the specialised eta "
                  "values the profile is a multiplication chain eta does not "
                  "appear in at all"},
      no_gradient{"a_f12",
                  "it selects which allocation rule a strategy reads (0, 1 or "
                  "2) and is not a quantity: the rules it chooses between are "
                  "different functions, with nothing between them to "
                  "differentiate along"}};

  // Every member above, in declaration order. field_ptrs() and both
  // ad_parameter_* projections read this, so a member reaches all of them or
  // none, and the sizeof assert below makes the list total.
#define PLANT_FF16_AD_PARAMETER(x) ad_parameter{&FF16_Pars::x, #x}
  static constexpr std::array ad_parameter_fields{
      PLANT_FF16_AD_PARAMETER(lma),
      PLANT_FF16_AD_PARAMETER(rho),
      PLANT_FF16_AD_PARAMETER(hmat),
      PLANT_FF16_AD_PARAMETER(omega),
      PLANT_FF16_AD_PARAMETER(eta),
      PLANT_FF16_AD_PARAMETER(theta),
      PLANT_FF16_AD_PARAMETER(a_l1),
      PLANT_FF16_AD_PARAMETER(a_l2),
      PLANT_FF16_AD_PARAMETER(a_r1),
      PLANT_FF16_AD_PARAMETER(a_cr1),
      PLANT_FF16_AD_PARAMETER(a_b1),
      PLANT_FF16_AD_PARAMETER(r_l),
      PLANT_FF16_AD_PARAMETER(r_r),
      PLANT_FF16_AD_PARAMETER(r_s),
      PLANT_FF16_AD_PARAMETER(r_b),
      PLANT_FF16_AD_PARAMETER(r_cr),
      PLANT_FF16_AD_PARAMETER(a_y),
      PLANT_FF16_AD_PARAMETER(a_bio),
      PLANT_FF16_AD_PARAMETER(k_l),
      PLANT_FF16_AD_PARAMETER(k_b),
      PLANT_FF16_AD_PARAMETER(k_s),
      PLANT_FF16_AD_PARAMETER(k_r),
      PLANT_FF16_AD_PARAMETER(k_cr),
      PLANT_FF16_AD_PARAMETER(a_p1),
      PLANT_FF16_AD_PARAMETER(a_p2),
      PLANT_FF16_AD_PARAMETER(a_f3),
      PLANT_FF16_AD_PARAMETER(a_f1),
      PLANT_FF16_AD_PARAMETER(a_f2),
      PLANT_FF16_AD_PARAMETER(a_f4),
      PLANT_FF16_AD_PARAMETER(a_f5),
      PLANT_FF16_AD_PARAMETER(a_f6),
      PLANT_FF16_AD_PARAMETER(a_f7),
      PLANT_FF16_AD_PARAMETER(a_f8),
      PLANT_FF16_AD_PARAMETER(a_f9),
      PLANT_FF16_AD_PARAMETER(a_f10),
      PLANT_FF16_AD_PARAMETER(a_f11),
      PLANT_FF16_AD_PARAMETER(a_f12),
      PLANT_FF16_AD_PARAMETER(a_f13),
      PLANT_FF16_AD_PARAMETER(S_D),
      PLANT_FF16_AD_PARAMETER(a_d0),
      PLANT_FF16_AD_PARAMETER(d_I),
      PLANT_FF16_AD_PARAMETER(a_dG1),
      PLANT_FF16_AD_PARAMETER(a_dG2),
      PLANT_FF16_AD_PARAMETER(recruitment_decay),
      PLANT_FF16_AD_PARAMETER(k_I)
  };
#undef PLANT_FF16_AD_PARAMETER

  // Every entry of the table, which is the whole parameter set: a rebind carries
  // it across a scalar change. ad_parameters() is the subset with a column.
  // Read off the two lists by plant/models/pars_table.h; see there for what each is.
  std::vector<S*> field_ptrs() {
    return pars_table::field_ptrs(*this, ad_parameter_fields);
  }
  static constexpr size_t field_count = ad_parameter_fields.size();
  static constexpr bool has_column(std::string_view name) {
    return pars_table::has_column(name, undifferentiable);
  }
  static constexpr size_t column_count =
      pars_table::column_count(ad_parameter_fields, undifferentiable);
  // A name matching no member excludes nothing, so the two counts stop adding
  // up: a parameter renamed or removed, or one listed twice, is a compile error
  // here rather than a list entry that has quietly stopped excluding anything.
  static_assert(column_count + undifferentiable.size() == field_count,
                "undifferentiable names a parameter ad_parameter_fields does "
                "not carry, or names one twice");
  static constexpr std::array<ad_parameter, column_count> ad_parameter_columns =
      pars_table::columns<column_count>(ad_parameter_fields, undifferentiable);
  static constexpr const auto& ad_parameter_table() { return ad_parameter_fields; }
};

// Every member of FF16_Pars is an S, so one added without extending
// ad_parameter_fields changes this size and is refused rather than dropped.
static_assert(sizeof(FF16_Pars<double>) ==
              FF16_Pars<double>::field_count * sizeof(double),
              "FF16_Pars has a member ad_parameter_fields does not list");

// Templated on the scalar S the state, the traits and everything derived from
// them carry; double is production, and the whole model is in this header so
// that one body serves both. The double path is bit-identical to the model as
// it stood in src/ff16_strategy.cpp: every expression is transcribed in its
// operand order.
template <typename S = double>
class FF16_Model: public Model<FF16_Environment<S>> {
public:
  using value_type = S;

  typedef std::shared_ptr<FF16_Model> ptr;
  FF16_Model();

  // Scientific version. Bump only when equations or default parameters change
  // the simulation output for identical inputs, never for a refactor or a
  // performance, interface or serialisation change: a bump invalidates logpile's
  // cache for this model (model_version(), model_id()). Each bump, and what it
  // moved, is in NEWS.md.
  static constexpr int scientific_version = 4;

  // Fixed integer slots for the hot ODE rate path, used instead of
  // state_index.at("...") / aux_index.at("...") string-map lookups (those map
  // lookups are too slow for this path). These MUST stay in sync with
  // the order of state_names() and aux_names() below: *_INDEX is the position
  // of that name in state_names(), *_AUX_INDEX the position in aux_names(). If
  // you add/reorder a name there, update these constants (refresh_indices()
  // still validates the named maps used by the R-facing paths).
  static constexpr int AREA_HEARTWOOD_INDEX = 3;
  static constexpr int MASS_HEARTWOOD_INDEX = 4;
  static constexpr int COMPETITION_EFFECT_AUX_INDEX = 0;
  static constexpr int HEIGHT_INVERSE_AUX_INDEX = 1;
  static constexpr int NET_MASS_PRODUCTION_DT_AUX_INDEX = 2;
  static constexpr int AREA_SAPWOOD_AUX_INDEX = 3;
  static constexpr int FRACTION_ALLOCATION_REPRODUCTION_AUX_INDEX = 4;
  static constexpr int MARGINAL_RETURN_AUX_INDEX = 5;

  // Overrides ----------------------------------------------

  // update this when the length of state_names changes
  static size_t state_size () { return 5; }
  // update this when the length of aux_names changes
  size_t aux_size () { return aux_names().size(); }

  static std::vector<std::string> state_names() {
    return  std::vector<std::string>({
      "height",
      "mortality",
      "fecundity",
      "area_heartwood",
      "mass_heartwood"
      });
  }

  std::vector<std::string> aux_names() {
    std::vector<std::string> ret({
      "competition_effect",
      "height_inverse",
      "net_mass_production_dt"
    });
    // add the associated computation to compute_rates and compute there
    if (this->collect_all_auxiliary) {
      ret.push_back("area_sapwood");
      // The fraction of net production allocated to reproduction, as
      // compute_rates applied it (zero where net production is not positive).
      ret.push_back("fraction_allocation_reproduction");
      // The marginal return on growth the strategy's allocation rule reads
      // [1 / yr]: the local one, except under a_f12 = 2 (with light gain).
      ret.push_back("marginal_return");
    }
    return ret;
  }

  // Each species' net reproduction ratio and offspring production are offered
  // as differentiable stand metrics beside the census
  // (DeterministicPatchRunner::stand_metrics).
  // Declared here because the fecundity channel is refereed for this model:
  // test-ff16-fitness-gradient.R checks every route into it against a pinned
  // central difference.
  static constexpr bool differentiable_fitness = true;

  // The metrics a census of this model sums, in the order it reports them: the
  // same three TF24 declares, read off this model's own slots.
  static const auto& census_metrics() {
    using strategy = FF16_Model<S>;
    static constexpr std::array<census_metric<strategy>, 3> metrics{{
      {"leaf_area",
       [](const strategy& p, const Internals<S>& vars) -> S {
         return p.area_leaf(vars.state(HEIGHT_INDEX));
       }},
      {"mass_above_ground",
       [](const strategy& p, const Internals<S>& vars) -> S {
         const S height = vars.state(HEIGHT_INDEX);
         const S area_leaf = p.area_leaf(height);
         return p.mass_above_ground(
             p.mass_leaf(area_leaf),
             p.mass_bark(p.area_bark(area_leaf), height),
             p.mass_sapwood(p.area_sapwood(area_leaf), height),
             vars.state(MASS_HEARTWOOD_INDEX));
       }},
      {"area_stem",
       [](const strategy& p, const Internals<S>& vars) -> S {
         return p.area_stem_of(vars);
       }},
    }};
    return metrics;
  }

  // The per-cohort quantities a node census reports beside the census metrics
  // (DeterministicPatchRunner::node_quantity_names), the same two TF24 declares.
  static const auto& node_metrics() {
    using strategy = FF16_Model<S>;
    static constexpr std::array<census_metric<strategy>, 2> metrics{{
      {"height",
       [](const strategy&, const Internals<S>& vars) -> S {
         return vars.state(HEIGHT_INDEX);
       }},
      {"diameter_stem",
       [](const strategy& p, const Internals<S>& vars) -> S {
         return p.diameter_stem(p.area_stem_of(vars));
       }},
    }};
    return metrics;
  }

  // A cohort's stem area, read off its states: what the census sums and what
  // its diameter is taken from.
  S area_stem_of(const Internals<S>& vars) const {
    const S leaf = area_leaf(vars.state(HEIGHT_INDEX));
    return area_stem(area_bark(leaf), area_sapwood(leaf),
                     vars.state(AREA_HEARTWOOD_INDEX));
  }

  using ad_parameter = typename FF16_Pars<S>::ad_parameter;

  // The birth rate a constant-birth-rate species is run at, held at the
  // working scalar so that it is a gradient column: it reaches the inflow
  // condition (the density every cohort is born at) and the offspring
  // integral's scalars. A variable birth rate is a driver read as a double and
  // carries no column, so that species' gradient has one column fewer rather
  // than a zero that reads as an answer. Set by prepare_strategy() from
  // birth_rate_y, carried by assign_from().
  S birth_rate_ = 1.0;
  bool has_birth_rate_column() const { return !this->is_variable_birth_rate; }
  S birth_rate_at(double t) const {
    return has_birth_rate_column()
             ? birth_rate_
             : S(this->extrinsic_drivers.evaluate("birth_rate", t));
  }

  // How many gradient columns one of these carries, for a caller sizing a batch.
  size_t ad_column_count() const {
    return FF16_Pars<S>::column_count + (has_birth_rate_column() ? 1 : 0);
  }

  // Addresses of the parameters a gradient can be taken with respect to, in the
  // order ad_parameter_names() gives: the parameter table's columns, then the
  // birth rate where it is one. The strategy is shared and the fields do not
  // move, so take them once per gradient evaluation.
  std::vector<S*> ad_parameters() {
    return pars_table::column_ptrs(
        pars, has_birth_rate_column() ? &birth_rate_ : nullptr);
  }

  // The name each gradient column carries, one per ad_parameters() entry and in
  // that order. Which parameters are left out, and why, is `undifferentiable`.
  std::vector<std::string> ad_parameter_names() {
    return pars_table::column_names<FF16_Pars<S>>(has_birth_rate_column());
  }

  // The parameters no gradient exists for, each with the sentence that says
  // why, so a caller asking for one is refused in those words rather than told
  // the name is unknown.
  static std::vector<no_gradient> undifferentiable_reasons() {
    return pars_table::undifferentiable<FF16_Pars<S>>();
  }


  void refresh_indices();


  // FF16 Methods  ----------------------------------------------

  // Leaf area from height
  // Inline (header) so it can inline into the hot competition/assimilation
  // paths that reach it from templated Individual<FF16> code (no LTO build).
  S area_leaf(const S& height) const {
    // The expression lives in ff16_production_kernel.h, shared at every scalar.
    return ff16_area_leaf(pars.a_l1, pars.a_l2, height);
  }

  // Leaf mass from leaf area
  S mass_leaf(const S& area_leaf) const;

  // Area and mass of sapwood
  S area_sapwood(const S& area_leaf) const;
  S mass_sapwood(const S& area_sapwood, const S& height) const;

  // Area and mass of bark
  S area_bark(const S& area_leaf) const;
  S mass_bark (const S& area_bark, const S& height) const;

  S area_stem(const S& area_bark, const S& area_sapwood,
              const S& area_heartwood) const;
  S diameter_stem(const S& area_stem) const;

  // Mass of (fine) roots
  S mass_root(const S& area_leaf) const;

  // Mass of coarse (structural) roots, as a fraction of sapwood mass
  // (see FF16_Pars::a_cr1). Zero unless a_cr1 is set.
  S mass_coarse_root(const S& mass_sapwood) const;

  // Total mass
  S mass_live(const S& mass_leaf, const S& mass_bark,
              const S& mass_sapwood, const S& mass_root,
              const S& mass_coarse_root) const;

  S mass_total(const S& mass_leaf, const S& mass_bark, const S& mass_sapwood,
               const S& mass_heartwood, const S& mass_root,
               const S& mass_coarse_root) const;

  // Above-ground mass = leaf + all stem components (bark + sapwood +
  // heartwood); excludes both fine and coarse roots.
  S mass_above_ground(const S& mass_leaf, const S& mass_bark,
                      const S& mass_sapwood, const S& mass_heartwood) const;

  void compute_rates(const FF16_Environment<S>& environment,
                     Internals<S>& vars);

  // Inline (header): called per state-set / ODE-state update from templated
  // Individual<FF16> code, so inlining avoids a cross-TU call (no LTO build)
  // and lets the now-inline area_leaf fold in.
  void update_dependent_aux(const int index, Internals<S>& vars) {
    if (index == HEIGHT_INDEX) {
      const S& height = vars.state(HEIGHT_INDEX);
      vars.set_aux(COMPETITION_EFFECT_AUX_INDEX, area_leaf(height));
      vars.set_aux(HEIGHT_INVERSE_AUX_INDEX, 1.0 / height);
    }
  }

  // * Mass production
  // Gross annual CO2 assimilation. Thin dispatcher: forwards to the
  // shading-model implementation bound once in prepare_strategy(), so the
  // choice of crown model costs a single predicted indirect call per
  // derivative evaluation and never a string comparison.
  S assimilation(const FF16_Environment<S>& environment, const S& height,
                 const S& area_leaf, const S& height_inverse) {
    return (this->*assimilation_fn)(environment, height, area_leaf,
                                    height_inverse);
  }
  // Shading-model implementations of assimilation (selected in
  // prepare_strategy via assimilation_fn).
  //  - deep crown: integrate photosynthesis over crown depth (Yokozawa q).
  //  - crown top:  single evaluation of the light at the crown centre. Used by
  //                both crown-centre and PPA; they differ only in how the patch
  //                light profile is built (smooth vs stepped), which this read
  //                picks up transparently through the environment.
  S assimilation_deep_crown(const FF16_Environment<S>& environment,
                            const S& height, const S& area_leaf,
                            const S& height_inverse);
  //  - average light: integrate the light over crown depth to a leaf-area-
  //                weighted mean, then a single photosynthesis evaluation.
  S assimilation_average_light(const FF16_Environment<S>& environment,
                               const S& height, const S& area_leaf,
                               const S& height_inverse);
  S assimilation_crown_top(const FF16_Environment<S>& environment,
                           const S& height, const S& area_leaf,
                           const S& height_inverse);

  typedef S (FF16_Model::*assimilation_fn_t)(const FF16_Environment<S>&,
                                                const S&, const S&, const S&);
  // Bound once in prepare_strategy(); defaults to the deep-crown integral.
  assimilation_fn_t assimilation_fn = &FF16_Model::assimilation_deep_crown;

  // [Appendix S6] Per-leaf photosynthetic rate.
  S assimilation_leaf(const S& x) const;

  // Total maintenance respiration
  S respiration(const S& mass_leaf, const S& mass_sapwood,
                const S& mass_bark, const S& mass_root,
                const S& mass_coarse_root) const;

  // Total turnover
  S turnover(const S& mass_leaf, const S& mass_bark,
             const S& mass_sapwood, const S& mass_root,
             const S& mass_coarse_root) const;
  S turnover_sapwood(const S& mass) const;

  // Net production
  S net_mass_production_dt_A(const S& assimilation, const S& respiration,
                             const S& turnover) const;

  S net_mass_production_dt(const FF16_Environment<S>& environment,
                           const S& height, const S& area_leaf_,
                           const S& height_inverse);
  // Worker overload that also reports the sapwood intermediates so callers
  // (compute_rates) can reuse them instead of recomputing. Bit-identical: the
  // out-refs receive exactly the values the body already computed.
  S net_mass_production_dt(const FF16_Environment<S>& environment,
                           const S& height, const S& area_leaf_,
                           const S& height_inverse,
                           S& area_sapwood_, S& mass_sapwood_);
  // The same worker, also reporting gross assimilation, which the sensed-cue
  // allocation rule reads as the denominator of carbon headroom.
  S net_mass_production_dt(const FF16_Environment<S>& environment,
                           const S& height, const S& area_leaf_,
                           const S& height_inverse,
                           S& area_sapwood_, S& mass_sapwood_,
                           S& assimilation_);
  // Model-agnostic entry point used by Individual<FF16>: reads the
  // height state and the cached aux slots itself, so the generic Individual
  // does not need to know FF16's state/aux layout.
  S net_mass_production_dt(const FF16_Environment<S>& environment,
                           const Internals<S>& vars) {
    return net_mass_production_dt(environment, vars.state(HEIGHT_INDEX),
                                  vars.aux(COMPETITION_EFFECT_AUX_INDEX),
                                  vars.aux(HEIGHT_INVERSE_AUX_INDEX));
  }

  // Fraction of production allocated to reproduction.
  //
  // Two forms. The height-only form is the original FF16 logistic and is
  // exactly the case of the cue-aware form in which the plant is in full sun
  // with reference headroom; it is kept for callers with no environment in
  // hand. The cue-aware form reads canopy openness at the top of the plant's
  // own crown and the plant's carbon headroom (net over gross production), and
  // is what compute_rates uses.
  S fraction_allocation_reproduction(const S& height) const;
  S fraction_allocation_reproduction(const S& height,
                                     const FF16_Environment<S>& environment,
                                     const S& net_mass_production_dt,
                                     const S& assimilation) const;
  // Carbon headroom, net production over the dry-matter yield of gross
  // assimilation, and the smooth positive part the rule passes it through.
  S carbon_headroom(const S& net_mass_production_dt,
                    const S& assimilation) const {
    return net_mass_production_dt / (pars.a_bio * pars.a_y * assimilation);
  }
  static S headroom_guard(const S& eta_h) {
    using std::sqrt;
    return 0.5 * (eta_h + sqrt(eta_h * eta_h + 1e-4));
  }
  // Which allocation rule this strategy reads (see FF16_Pars::a_f12): 0 the
  // height rule with its cues, 1 the local marginal return, 2 the marginal
  // return with light gain. Read from the passive value, so the choice is the
  // same at every scalar and carries no derivative.
  int allocation_rule() const {
    return static_cast<int>(odelia::util::to_passive(pars.a_f12));
  }
  // Marginal return on growth, d(net production) / d(live mass) [1 / yr], of
  // a plant of this height whose gross assimilation is `assimilation`. Taken
  // as a central difference over height. Without light gain the assimilation
  // per unit leaf area is held as the plant grows, so only the allometry is
  // re-evaluated; with it, the crown integral is re-read from the
  // environment's light profile at the two neighbouring heights.
  S marginal_return(const FF16_Environment<S>& environment, const S& height,
                    const S& area_leaf, const S& assimilation,
                    bool with_light_gain);
  // Allocation under the marginal-return rules: a_f1 where the return is
  // below the threshold a_f11, none where it is above, switching over a_f13 /
  // a_f2 of return.
  S fraction_allocation_reproduction_return(const S& marginal_return) const;
  // Whether allocation reads a cue (light or headroom) and so is not a
  // function of height alone.
  bool allocation_reads_cues() const {
    using odelia::util::to_passive;
    return to_passive(pars.a_f4) != 0.0 || to_passive(pars.a_f5) != 0.0 ||
      to_passive(pars.a_f7) != 0.0 || to_passive(pars.a_f8) != 0.0 ||
      to_passive(pars.a_f9) != 0.0 || allocation_rule() != 0;
  }

  // The height above which this strategy allocates at least 1 - epsilon of its
  // maximum, a_f1, to reproduction: where a continuous patch's absorbing top
  // layer sits. Growth's share of surplus there is 1 - (1 - epsilon) a_f1,
  // within epsilon a_f1 of its floor -- and epsilon itself only where a_f1 is one.
  // The inverse of fraction_allocation_reproduction()'s logistic, and NaN where
  // the logistic does not rise with height (a_f2 <= 0) or hmat is not positive.
  // At the strategy's scalar, because the layer is pinned here and its height
  // moves with hmat and a_f2 under a gradient.
  // With allocation responding to light or headroom (a_f4, a_f5, a_f7, a_f8
  // or a_f9 non-zero) or read from the marginal return (a_f12 non-zero) no
  // single height has that property: a cohort above it in
  // shade allocates less, so the answer is NaN and the absorbing layer is
  // refused rather than placed where the full-sun logistic alone would put it.
  S asymptotic_height(double epsilon) const {
    using odelia::util::to_passive;
    if (allocation_reads_cues()) {
      return S(std::numeric_limits<double>::quiet_NaN());
    }
    if (!(to_passive(pars.hmat) > 0.0) || !(to_passive(pars.a_f2) > 0.0)) {
      return S(std::numeric_limits<double>::quiet_NaN());
    }
    return pars.hmat * (1.0 + std::log((1.0 - epsilon) / epsilon) / pars.a_f2);
  }
  // Rate of offspring production
  S fecundity_dt(const S& net_mass_production_dt,
                 const S& fraction_allocation_reproduction) const;

  // Leaf area per unit live mass, d a_l / d m_live
  S darea_leaf_dmass_live(const S& area_leaf) const;

  // change in height per change in leaf area
  S dheight_darea_leaf(const S& area_leaf) const;
  // d(leaf area)/d(height), for a caller pulling a leaf-area adjoint back.
  S darea_leaf_dheight(const S& area_leaf) const {
    return 1.0 / dheight_darea_leaf(area_leaf);
  }
  // Mass of leaf needed for new unit area leaf, d m_l / d a_l
  const S& dmass_leaf_darea_leaf(const S& area_leaf) const;
  // Mass of stem needed for new unit area leaf, d m_s / d a_l
  S dmass_sapwood_darea_leaf(const S& area_leaf) const;
  // Overloads taking a precomputed pow(area_leaf, a_l2): compute_rates needs
  // this term for both the height rate and the live-mass partition, so it
  // evaluates the (non-integer, libm) pow once and shares it.
  S darea_leaf_dmass_live(const S& area_leaf,
                          const S& area_leaf_pow_a_l2) const;
  S dheight_darea_leaf(const S& area_leaf, const S& area_leaf_pow_a_l2) const;
  S dmass_sapwood_darea_leaf(const S& area_leaf,
                             const S& area_leaf_pow_a_l2) const;
  // Mass of bark needed for new unit area leaf, d m_b / d a_l
  S dmass_bark_darea_leaf(const S& area_leaf) const;
  // Mass of root needed for new unit area leaf, d m_r / d a_l
  const S& dmass_root_darea_leaf(const S& area_leaf) const;
  // Mass of coarse root needed for new unit area leaf, d m_cr / d a_l.
  // == a_cr1 * dmass_sapwood_darea_leaf, so it carries the same height scaling.
  S dmass_coarse_root_darea_leaf(const S& area_leaf) const;
  S mass_heartwood_dt(const S& mass_sapwood) const;

  S mass_live_given_height(const S& height) const;
  S height_given_mass_leaf(const S& mass_leaf_) const;


  S mortality_dt(const S& productivity_area, const S& cumulative_mortality) const;
  const S& mortality_growth_independent_dt() const;
  S mortality_growth_dependent_dt(const S& productivity_area) const;

  // The seed's height, written at birth. On double this is the height the
  // Individual was constructed with; on an active scalar it is declared by its
  // own residual so that it carries the seed mass's and the allometry's
  // derivative -- see seed_geometry().
  void set_initial_states(const FF16_Environment<S>& environment,
                          Internals<S>& vars);

  // Survival of seedlings during establishment, from the carbon a
  // seedling produces at birth size. This form works that carbon out.
  S establishment_probability(const FF16_Environment<S>& environment);
  // The same, for a newborn whose rates have just been computed. A newborn is
  // already at birth size, so compute_rates has left that carbon in aux and the
  // production need not be computed there twice.
  S establishment_probability(const FF16_Environment<S>& environment,
                              const Internals<S>& vars) {
    return establishment_probability(environment,
                                     vars.aux(NET_MASS_PRODUCTION_DT_AUX_INDEX));
  }
  // The equation the two above share. The seed's leaf area is derived once by
  // whichever caller has it: on an active scalar seed_geometry() is an
  // implicit node per call, and the one-argument form had made two.
  S establishment_probability(const FF16_Environment<S>& environment,
                              const S& net_mass_production_dt_);
  S establishment_probability(const FF16_Environment<S>& environment,
                              const S& net_mass_production_dt_,
                              const S& seed_area_leaf);

  // * Competitive environment
  // Total projected leaf area above height `z` for a given plant
  // Inline (header) so the per-node hot competition path called from
  // Individual<FF16>::compute_competition can inline these tiny helpers
  // instead of paying a cross-TU call each iteration (no LTO build).
  S compute_competition(const S& z, const S& area_leaf_,
                        const S& height_inverse) const {
    return compute_competition_by_ratio(z * height_inverse, area_leaf_);
  }
  S compute_competition_by_ratio(const S& z_over_height,
                                 const S& area_leaf_) const {
    return pars.k_I * area_leaf_ * canopy_shape.leaf_area_above(z_over_height);
  }
  // Model-agnostic entry point used by Individual<FF16>: reads the
  // cached competition_effect (= area_leaf) and height_inverse aux slots
  // itself. Inline (header) to keep the per-node hot competition path free of
  // a cross-TU call (no LTO build).
  S compute_competition(const S& z, const Internals<S>& vars) const {
    return compute_competition(z, vars.aux(COMPETITION_EFFECT_AUX_INDEX),
                               vars.aux(HEIGHT_INVERSE_AUX_INDEX));
  }

  // The competition contribution and its vertical derivative from one pass, so
  // u^eta is evaluated once. The first entry is bit-for-bit the one
  // compute_competition() returns.
  with_slope<S>
  compute_competition_and_slope(const S& z, const Internals<S>& vars) const {
    const S& area_leaf_ = vars.aux(COMPETITION_EFFECT_AUX_INDEX);
    const S& height_inverse = vars.aux(HEIGHT_INVERSE_AUX_INDEX);
    if constexpr (odelia::CarriesAdjoint<S>) {
      // Above the crown both are zero whatever scales them, and scaling a
      // passive zero by active factors records statements for nothing. The
      // signs are the ones the product below gives a positive scale.
      using odelia::util::to_passive;
      if (canopy_shape.smooth_profile() &&
          to_passive(z) * to_passive(height_inverse) > 1.0) {
        return {S(0.0), S(-0.0)};
      }
    }
    const S scale = pars.k_I * area_leaf_;
    const std::pair<S, S> Qq =
      canopy_shape.Q_and_q(z * height_inverse, z, height_inverse);
    return {scale * Qq.first, -(scale * Qq.second)};
  }

  // The aim is to find a plant height that gives the correct seed mass.
  double height_seed(void) const;

  // The seed's height and leaf area at the current scalar.
  //
  // Preparation solves the height in plain arithmetic and cannot run at an active
  // scalar, so on a differentiated path the height is declared by the residual that
  // defines it -- live mass equals seed mass -- and the leaf area is derived from
  // the height it returns. The two come from one call because the leaf area's own
  // partials in the allometric constants and its chain through the height are the
  // same channel: taking either with the other fixed mixes them.
  struct SeedGeometry { S height; S area_leaf; };
  SeedGeometry seed_geometry() const {
    if constexpr (std::is_same_v<S, double>) {
      return {height_0, area_leaf_0};
    } else {
      // The slope is read, not taken here: prepare_strategy takes it once by a
      // tangent through the same residual, and this runs per rate evaluation.
      const S h = odelia::implicit_value<S>(
        height_0, dmass_dheight_0,
        [this](const S& y) -> S {
          return mass_live_given_height(y) - pars.omega;
        });
      return {h, area_leaf(h)};
    }
  }

  // Set constants within FF16_Model
  void prepare_strategy();

  // Another strategy's values, written into this one. prepare_strategy() is
  // refused at an active scalar, so what it produced is carried rather than
  // rebuilt. A rebind hands back a fresh strategy, so anything it leaves default
  // has to be set here rather than left alone.
  template <class S1>
  void assign_from(const FF16_Model<S1>& src) {
    // Qualified: these are the base's, and an unqualified name is not looked up
    // in a dependent base.
    this->birth_rate_x = src.birth_rate_x;
    this->birth_rate_y = src.birth_rate_y;
    this->is_variable_birth_rate = src.is_variable_birth_rate;
    this->collect_all_auxiliary = src.collect_all_auxiliary;
    this->size_0 = src.size_0;
    this->control = src.control;
    this->name = src.name;
    this->extrinsic_drivers = src.extrinsic_drivers;

    FF16_Pars<S1> from_pars = src.pars;
    std::vector<S1*> from = from_pars.field_ptrs();
    std::vector<S*> to = pars.field_ptrs();
    // Both lists come from the same table at two scalars, so this says the
    // rebind still describes the same struct.
    util::check_length(from.size(), to.size());
    util::check_length(to.size(), FF16_Pars<S>::field_count);
    for (size_t i = 0; i < from.size(); ++i) {
      *to[i] = S(odelia::util::to_passive(*from[i]));
    }

    // eta carries no column, so the shape factor is carried passive, as the
    // canopy shape's own eta is.
    eta_c = S(odelia::util::to_passive(src.eta_c));
    birth_rate_ = S(odelia::util::to_passive(src.birth_rate_));
    bind_shading_model(src.shading_model_);
    height_0 = src.height_0;
    dmass_dheight_0 = src.dmass_dheight_0;
    area_leaf_0 = S(odelia::util::to_passive(src.area_leaf_0));
    function_integrator = src.function_integrator;
    crown = src.crown;

    // Shared, not copied: a clamp on this path fires inside a per-unit copy that
    // is then discarded, so the count has to land in storage the run still owns.
    clamps.differentiated = src.clamps.differentiated;

    // The index maps and the slot numbers are a function of the names, so they
    // are derived rather than carried.
    refresh_indices();
  }

  // This strategy at another scalar, carrying no derivative -- assign_from takes
  // every parameter through to_passive.
  template <class U>
  FF16_Model<U> rebind() const {
    FF16_Model<U> out;
    out.assign_from(*this);
    return out;
  }

  // Birth height of a (germinated) seed. Model-agnostic accessor used by
  // the templated Individual; here height_0 is derived in prepare_strategy().
  double initial_height() const { return height_0; }

  // Every active value this strategy holds: the whole parameter table and the
  // constant birth rate. Nothing else on it carries a derivative between rate
  // evaluations.
  template <class F>
  void for_each_active(F&& f) {
    for (const ad_parameter& field : pars.ad_parameter_table()) {
      f(pars.*field.at);
    }
    f(birth_rate_);
  }

  // Biological (user-settable) parameters; see FF16_Pars above.
  FF16_Pars<S> pars;

  // Crown shading model, resolved once from control.shading_model in
  // prepare_strategy() and carried across a rebind.
  ShadingModel shading_model_ = ShadingModel::DeepCrown;

  // Derived / precomputed in prepare_strategy() (NOT user-set) -------------
  // Crown shape factor, precomputed from pars.eta
  S eta_c     = NA_REAL; // [dimensionless]
  CanopyShape<S> canopy_shape;
  // Height and leaf area of a (germinated) seed
  double height_0  = NA_REAL;
  // dM/dh at the seed height above, which is what closes the implicit function
  // theorem on it in seed_geometry. NA_REAL until prepare_strategy runs, so a
  // strategy that skipped it stops in implicit_value's own dF/dy guard rather
  // than returning a number.
  double dmass_dheight_0 = NA_REAL;
  S area_leaf_0;

  // For integrating functions with using Gauss-Kronrod quadrature
  quadrature::QK function_integrator;
  crown_rule crown;

  // The clamp sites this strategy reaches: the growth cutoff at zero net
  // production. The list is shared with every model's, so the light field's
  // site, which the environment reaches, reads beside it.
  clamp_counter clamps;
  void note_clamp(int site) {
    if constexpr (std::is_same_v<S, double>) {
      ++clamps.forward[site];
    } else {
      ++(*clamps.differentiated)[site];
    }
  }

private:
  // Bind the competition profile and the assimilation implementation to one
  // shading model. Called by prepare_strategy() from the Control string and by
  // assign_from() from the source's resolved model, so the two cannot drift.
  void bind_shading_model(ShadingModel shading_model) {
    shading_model_ = shading_model;
    // canopy_shape also selects the competition contribution: smooth Q for every
    // model except flat-top-box, which casts a step (see CanopyShape).
    canopy_shape.initialise(pars.eta, shading_model);
    switch (shading_model) {
    case ShadingModel::DeepCrown:
      assimilation_fn = &FF16_Model::assimilation_deep_crown;
      break;
    case ShadingModel::MeanLight:
      assimilation_fn = &FF16_Model::assimilation_average_light;
      break;
    case ShadingModel::CrownCentre:
    case ShadingModel::FlatTopBox:
    case ShadingModel::FlatTopSoftBox:
    case ShadingModel::PPA:
      // All evaluate assimilation at the crown centre. They differ in the light
      // profile they read: crown-centre from the smooth profile, flat-top-box / -soft-
      // box from a profile built with (hard / smoothed) box competition, PPA from
      // a stepped profile.
      assimilation_fn = &FF16_Model::assimilation_crown_top;
      break;
    }
  }
};

template <typename S>
typename FF16_Model<S>::ptr make_strategy_ptr(FF16_Model<S> s);

// ---- Definitions ---------------------------------------------------------

template <typename S>
FF16_Model<S>::FF16_Model() {
  this->collect_all_auxiliary = false;
  // build the string state/aux name to index map
  refresh_indices();
  this->name = "FF16";
}

template <typename S>
void FF16_Model<S>::refresh_indices () {
    // Create and fill the name to state index maps
  this->state_index = std::map<std::string,int>();
  this->aux_index   = std::map<std::string,int>();
  std::vector<std::string> aux_names_vec = aux_names();
  std::vector<std::string> state_names_vec = state_names();
  for (size_t i = 0; i < state_names_vec.size(); i++) {
    this->state_index[state_names_vec[i]] = i;
  }
  for (size_t i = 0; i < aux_names_vec.size(); i++) {
    this->aux_index[aux_names_vec[i]] = i;
  }
  check_state_layout(this->state_index, state_size(), "FF16");
}

// area_leaf() is defined inline in the class (hot path).

// Leaf mass from leaf area
template <typename S>
S FF16_Model<S>::mass_leaf(const S& area_leaf) const {
  return area_leaf * pars.lma;
}

// Area and mass of sapwood
template <typename S>
S FF16_Model<S>::area_sapwood(const S& area_leaf) const {
  return area_leaf * pars.theta;
}

template <typename S>
S FF16_Model<S>::mass_sapwood(const S& area_sapwood, const S& height) const {
  return area_sapwood * height * eta_c * pars.rho;
}

// Area and mass of bark
template <typename S>
S FF16_Model<S>::area_bark(const S& area_leaf) const {
  return pars.a_b1 * area_leaf * pars.theta;
}

template <typename S>
S FF16_Model<S>::mass_bark(const S& area_bark, const S& height) const {
  return area_bark * height * eta_c * pars.rho;
}

template <typename S>
S FF16_Model<S>::area_stem(const S& area_bark, const S& area_sapwood,
                              const S& area_heartwood) const {
  return area_bark + area_sapwood + area_heartwood;
}

template <typename S>
S FF16_Model<S>::diameter_stem(const S& area_stem) const {
  using std::sqrt;
  return sqrt(4 * area_stem / M_PI);
}

// Mass of (fine) roots
template <typename S>
S FF16_Model<S>::mass_root(const S& area_leaf) const {
  return pars.a_r1 * area_leaf;
}

// Mass of coarse (structural) roots
template <typename S>
S FF16_Model<S>::mass_coarse_root(const S& mass_sapwood) const {
  return pars.a_cr1 * mass_sapwood;
}

// Total mass
// The coarse-root term is appended, not interleaved, so that with the default
// a_cr1 = 0 the sum is bit-identical to the expression without it (x + 0.0 == x
// exactly, and the association order of the other terms is untouched).
template <typename S>
S FF16_Model<S>::mass_live(const S& mass_leaf, const S& mass_bark,
                              const S& mass_sapwood, const S& mass_root,
                              const S& mass_coarse_root) const {
  return mass_leaf + mass_sapwood + mass_bark + mass_root + mass_coarse_root;
}

template <typename S>
S FF16_Model<S>::mass_total(const S& mass_leaf, const S& mass_bark,
                               const S& mass_sapwood, const S& mass_heartwood,
                               const S& mass_root,
                               const S& mass_coarse_root) const {
  return mass_leaf + mass_bark + mass_sapwood +  mass_heartwood + mass_root +
    mass_coarse_root;
}

template <typename S>
S FF16_Model<S>::mass_above_ground(const S& mass_leaf, const S& mass_bark,
                                      const S& mass_sapwood, const S& mass_heartwood) const {
  return mass_leaf + mass_bark + mass_sapwood + mass_heartwood;
}

// update_dependent_aux() is defined inline in the class (hot path).

// one-shot update of the model's ODE variables
// i.e. setting rates of ode vars from the state and updating aux vars
template <typename S>
void FF16_Model<S>::compute_rates(const FF16_Environment<S>& environment,
                                     Internals<S>& vars) {
  using std::pow;

  const S& height = vars.state(HEIGHT_INDEX);
  const S& area_leaf_ = vars.aux(COMPETITION_EFFECT_AUX_INDEX);
  const S& height_inverse = vars.aux(HEIGHT_INVERSE_AUX_INDEX);

  // Reuse the sapwood intermediates the worker already computes (for
  // respiration/turnover) rather than recomputing them below; bit-identical.
  S area_sapwood_, mass_sapwood_, assimilation_;
  const S net_mass_production_dt_ =
    net_mass_production_dt(environment, height, area_leaf_, height_inverse,
                           area_sapwood_, mass_sapwood_, assimilation_);

  // store the aux sate
  vars.set_aux(NET_MASS_PRODUCTION_DT_AUX_INDEX, net_mass_production_dt_);

  // Heartwood forms from sapwood turnover whatever the sign of production, as
  // TF24's does: it converts sapwood rather than adding growth, and a rate that
  // stopped at the cutoff would jump there. FF16 holds live mass at P <= 0, so
  // the converted sapwood is replaced at no cost and above-ground mass and stem
  // area keep rising while production is negative. Heartwood area grows as k_s
  // times the sapwood area the worker returned.
  vars.set_rate(AREA_HEARTWOOD_INDEX, pars.k_s * area_sapwood_);
  vars.set_rate(MASS_HEARTWOOD_INDEX, mass_heartwood_dt(mass_sapwood_));
  if (this->collect_all_auxiliary) {
    vars.set_aux(AREA_SAPWOOD_AUX_INDEX, area_sapwood_);
  }

  if (net_mass_production_dt_ > 0) {

    // Reproductive allocation reads the plant's own light environment and
    // carbon headroom (see fraction_allocation_reproduction).
    // Under the marginal-return rules (a_f12 = 1, 2) it reads the return on
    // growth instead. The choice of rule is structural: it is the same at
    // every scalar, and the height rule's path is the one it always was.
    const int allocation_rule_ = allocation_rule();
    const S marginal_return_ = allocation_rule_ == 0 ? S(0.0) :
      marginal_return(environment, height, area_leaf_, assimilation_,
                      allocation_rule_ == 2);
    const S fraction_allocation_reproduction_ = allocation_rule_ == 0 ?
      fraction_allocation_reproduction(height, environment,
                                       net_mass_production_dt_, assimilation_) :
      fraction_allocation_reproduction_return(marginal_return_);
    if (this->collect_all_auxiliary) {
      vars.set_aux(FRACTION_ALLOCATION_REPRODUCTION_AUX_INDEX,
                   fraction_allocation_reproduction_);
      // For the record under the height rule, which does not read it.
      vars.set_aux(MARGINAL_RETURN_AUX_INDEX, allocation_rule_ == 0 ?
                   marginal_return(environment, height, area_leaf_,
                                   assimilation_, false) : marginal_return_);
    }
    // dheight_darea_leaf and the sapwood/bark terms in darea_leaf_dmass_live all
    // share pow(area_leaf, pars.a_l2); evaluate this libm pow once and reuse it for
    // both rates rather than paying it twice per node per step.
    const S area_leaf_pow_a_l2 = pow(area_leaf_, pars.a_l2);
    const S darea_leaf_dmass_live_ = darea_leaf_dmass_live(area_leaf_, area_leaf_pow_a_l2);
    // The fraction of production allocated to growth, from the reproduction
    // fraction held above rather than evaluated again.
    const S fraction_allocation_growth_ = 1.0 - fraction_allocation_reproduction_;
    const S area_leaf_dt = net_mass_production_dt_ * fraction_allocation_growth_ * darea_leaf_dmass_live_;

    vars.set_rate(HEIGHT_INDEX, dheight_darea_leaf(area_leaf_, area_leaf_pow_a_l2) * area_leaf_dt);
    vars.set_rate(FECUNDITY_INDEX,
      fecundity_dt(net_mass_production_dt_, fraction_allocation_reproduction_));
  } else {
    // A counted site, though both rates reach zero here continuously: it is a
    // kink, not a jump, so a cohort crossing it leaves the run's slope one-sided
    // and does not move the run by a step. Counted so a gradient taken where
    // suppressed cohorts sit says so.
    note_clamp(CLAMP_PRODUCTION_CUTOFF);
    vars.set_rate(HEIGHT_INDEX, S(0.0));
    vars.set_rate(FECUNDITY_INDEX, S(0.0));
    if (this->collect_all_auxiliary) {
      vars.set_aux(FRACTION_ALLOCATION_REPRODUCTION_AUX_INDEX, S(0.0));
      vars.set_aux(MARGINAL_RETURN_AUX_INDEX,
                   marginal_return(environment, height, area_leaf_,
                                   assimilation_, allocation_rule() == 2));
    }
  }
  // Instantaneous mortality rate
  vars.set_rate(MORTALITY_INDEX,
      mortality_dt(net_mass_production_dt_ / area_leaf_, vars.state(MORTALITY_INDEX)));
}

// Gross annual CO2 assimilation -- deep-crown model.
// Integrate photosynthesis over crown depth: for a given height in the crown,
// take photosynthesis at that depth multiplied by the amount of leaf there.
template <typename S>
S FF16_Model<S>::assimilation_deep_crown(const FF16_Environment<S>& environment,
                                            const S& height,
                                            const S& area_leaf,
                                            const S& /* height_inverse */) {
  return area_leaf * environment.light_availability.crown_integral(
      height, crown,
      [](const auto& E, const auto& a_p1, const auto& a_p2) {
        return ff16_assimilation_leaf(a_p1, a_p2, E);
      },
      pars.a_p1, pars.a_p2);
}

// Gross annual CO2 assimilation -- mean-light model.
// Integrate the *light* over crown depth, weighted by the leaf-area density q
// (which integrates to one over the crown), to get the leaf-area-weighted mean
// light the crown experiences, then take a single photosynthesis evaluation of
// that mean. This sits between deep-crown (which integrates the concave
// photosynthetic rate itself) and crown-centre (a single point evaluation): it
// captures the mean light exactly but ignores the curvature of photosynthesis
// across the within-crown light distribution.
template <typename S>
S FF16_Model<S>::assimilation_average_light(const FF16_Environment<S>& environment,
                                               const S& height,
                                               const S& area_leaf,
                                               const S& /* height_inverse */) {
  const S mean_light = environment.light_availability.crown_integral(
      height, crown, [](const auto& E) { return E; });
  return area_leaf * assimilation_leaf(mean_light);
}

// Gross annual CO2 assimilation -- crown-top model (crown-centre and PPA).
// Leaf area is treated as a thin layer at the crown centre, so a single
// evaluation of the light environment there replaces the crown-depth integral.
// The crown-centre and PPA models share this code: under crown-centre the environment
// returns the smooth light profile, under PPA it returns the stepped (layered)
// profile, so the only difference between them lives in the environment build.
// (height_inverse is unused but kept for a common dispatch signature.)
template <typename S>
S FF16_Model<S>::assimilation_crown_top(const FF16_Environment<S>& environment,
                                           const S& height,
                                           const S& area_leaf,
                                           const S& /* height_inverse */) {
  const S E = environment.get_environment_at_height(height * eta_c);
  return area_leaf * assimilation_leaf(E);
}

// Photosynthetic rate per leaf area
// `x` is openness, ranging from 0 to 1.
template <typename S>
S FF16_Model<S>::assimilation_leaf(const S& x) const {
  return ff16_assimilation_leaf(pars.a_p1, pars.a_p2, x);
}

// Total maintenance respiration
// NOTE: In contrast with Falster ref model, we do not normalise by pars.a_y*pars.a_bio.
template <typename S>
S FF16_Model<S>::respiration(const S& mass_leaf, const S& mass_sapwood,
                                const S& mass_bark, const S& mass_root,
                                const S& mass_coarse_root) const {
  return ff16_respiration(mass_leaf, mass_sapwood, mass_bark, mass_root,
                          mass_coarse_root,
                          pars.r_l, pars.r_s, pars.r_b, pars.r_r, pars.r_cr);
}

// Total turnover
template <typename S>
S FF16_Model<S>::turnover(const S& mass_leaf, const S& mass_bark,
                             const S& mass_sapwood, const S& mass_root,
                             const S& mass_coarse_root) const {
   return ff16_turnover(mass_leaf, mass_bark, mass_sapwood, mass_root,
                        mass_coarse_root,
                        pars.k_l, pars.k_b, pars.k_s, pars.k_r, pars.k_cr);
}

template <typename S>
S FF16_Model<S>::turnover_sapwood(const S& mass) const {
  return pars.k_s * mass;
}

// Net production
//
// NOTE: Translation of variable names from the Falster 2011.  Everything
// before the minus sign is their N, our `net_mass_production_dt` is their P.
template <typename S>
S FF16_Model<S>::net_mass_production_dt_A(const S& assimilation, const S& respiration,
                                             const S& turnover) const {
  return ff16_net_production_A(pars.a_bio, pars.a_y, assimilation, respiration, turnover);
}

template <typename S>
S FF16_Model<S>::net_mass_production_dt(const FF16_Environment<S>& environment,
                                           const S& height, const S& area_leaf_,
                                           const S& height_inverse) {
  S area_sapwood_, mass_sapwood_;
  return net_mass_production_dt(environment, height, area_leaf_, height_inverse,
                                area_sapwood_, mass_sapwood_);
}

template <typename S>
S FF16_Model<S>::net_mass_production_dt(const FF16_Environment<S>& environment,
                                           const S& height, const S& area_leaf_,
                                           const S& height_inverse,
                                           S& area_sapwood_, S& mass_sapwood_) {
  S assimilation_;
  return net_mass_production_dt(environment, height, area_leaf_, height_inverse,
                                area_sapwood_, mass_sapwood_, assimilation_);
}

template <typename S>
S FF16_Model<S>::net_mass_production_dt(const FF16_Environment<S>& environment,
                                           const S& height, const S& area_leaf_,
                                           const S& height_inverse,
                                           S& area_sapwood_, S& mass_sapwood_,
                                           S& assimilation_) {
  const S mass_leaf_    = mass_leaf(area_leaf_);
  area_sapwood_ = area_sapwood(area_leaf_);
  mass_sapwood_ = mass_sapwood(area_sapwood_, height);
  const S area_bark_    = area_bark(area_leaf_);
  const S mass_bark_    = mass_bark(area_bark_, height);
  const S mass_root_    = mass_root(area_leaf_);
  const S mass_coarse_root_ = mass_coarse_root(mass_sapwood_);
  assimilation_ =
    assimilation(environment, height, area_leaf_, height_inverse);
  const S respiration_ =
    respiration(mass_leaf_, mass_sapwood_, mass_bark_, mass_root_,
                mass_coarse_root_);
  const S turnover_ =
    turnover(mass_leaf_, mass_bark_, mass_sapwood_, mass_root_,
             mass_coarse_root_);
  return net_mass_production_dt_A(assimilation_, respiration_, turnover_);
}

// Marginal return on growth: the change in net production per unit of live
// mass added, as a central difference over a relative step of 1e-4 in height
// (every live mass is a function of height). `with_light_gain` decides what
// the extra leaf is assumed to see: the light the crown sees now (gross
// assimilation per unit leaf area held), or the light the taller or shorter
// crown reaches in the environment's profile (the crown integral re-read).
// In full sun the two are the same.
template <typename S>
S FF16_Model<S>::marginal_return(const FF16_Environment<S>& environment,
                                    const S& height, const S& area_leaf_,
                                    const S& assimilation_,
                                    bool with_light_gain) {
  const double step = 1e-4;
  const S assimilation_per_area = assimilation_ / area_leaf_;
  S production[2];
  S live[2];
  for (int i = 0; i < 2; ++i) {
    const S h = height * (i == 0 ? 1.0 - step : 1.0 + step);
    const S al = area_leaf(h);
    const S ml = mass_leaf(al);
    const S ms = mass_sapwood(area_sapwood(al), h);
    const S mb = mass_bark(area_bark(al), h);
    const S mr = mass_root(al);
    const S mcr = mass_coarse_root(ms);
    const S a = with_light_gain ?
      assimilation(environment, h, al, S(1.0 / h)) :
      S(al * assimilation_per_area);
    production[i] =
      net_mass_production_dt_A(a, respiration(ml, ms, mb, mr, mcr),
                               turnover(ml, mb, ms, mr, mcr));
    live[i] = mass_live(ml, mb, ms, mr, mcr);
  }
  return (production[1] - production[0]) / (live[1] - live[0]);
}

// Allocation under the marginal-return rules (a_f12 = 1, 2):
//   a_f1 / (1 + exp(a_f2 * (return - a_f11) / a_f13))
// none while the return is above the threshold a_f11, a_f1 / 2 at it, a_f1
// below. The switch is on the difference, scaled by the constant a_f13, and
// not on the ratio, because the threshold selection favours can be at or
// below zero. A seedling's return is far above any threshold, so the
// exponent is saturated smoothly at 600, z / (1 + (z / 600)^8)^(1/8):
// unchanged to 1e-13 for |z| < 20, and exp and its derivative stay finite
// everywhere.
template <typename S>
S FF16_Model<S>::fraction_allocation_reproduction_return(
    const S& marginal_return_) const {
  using std::exp;
  using std::sqrt;
  const S z = pars.a_f2 * (marginal_return_ - pars.a_f11) / pars.a_f13;
  const S q = z / 600.0;
  const S q2 = q * q;
  const S q4 = q2 * q2;
  const S saturated = z / sqrt(sqrt(sqrt(1.0 + q4 * q4)));
  return pars.a_f1 / (1.0 + exp(saturated));
}

// Fraction of production allocated to reproduction
template <typename S>
S FF16_Model<S>::fraction_allocation_reproduction(const S& height) const {
  using std::exp;
  return pars.a_f1 / (1.0 + exp(pars.a_f2 * (1.0 - height / pars.hmat)));
}

// Fraction of production allocated to reproduction, as a reaction norm on the
// plant's own light environment and carbon headroom.
//
// The August form (a_f4, a_f5), kept unchanged:
//
//   RA(H, L) = a_f1 * L^a_f5 / (1 + exp(a_f2 * (1 - H / hmat_eff)))
//   hmat_eff = hmat * (1 + a_f4 * (1 - L))
//
// The sensed-cue rule (a_f7 to a_f10) multiplies hmat_eff by F(r, a_f9):
//
//   r = (g(eta_h) / g(a_f10))^a_f7 * ((1 + a_f8) / (1 - a_f8))^(1 - L)
//   g(x) = (x + sqrt(x^2 + 0.01^2)) / 2          a smooth positive part
//   F(r, phi) = r * (1 + (phi / r)^8)^(1/8)      a smooth max(r, phi)
//
// L is canopy openness at the top of the plant's own crown: one value that
// does not depend on the shading model in force, and the closest match to what
// the apical meristem senses. eta_h is carbon headroom, net production over
// the dry-matter yield of gross assimilation. The shade factor is 1 in full
// sun for any a_f8, the headroom factor is 1 at eta_h = a_f10 for any a_f7,
// and F(r, 0) = r exactly, so at a_f7 = a_f8 = a_f9 = 0 the rule is the August
// form and at a_f4 = a_f5 = 0 as well it is the height-only logistic.
//
// Nesting. On the double path two short-circuits keep earlier output bit for
// bit: with every cue parameter at zero the height-only logistic is returned
// (and neither the environment read nor a pow() is paid), and with only the
// sensed-cue parameters at zero the August expression is evaluated as it was.
//
// The short-circuits are on the double path only. At an active scalar a branch
// on a parameter's value is a derivative decision: taken at the defaults it
// would drop the parameters from the recorded computation and give their
// gradient columns as exactly zero at the very point where selection on them
// is asked about. The active path always records the general expression, whose
// value at the defaults is the same. That expression is written so that it is
// exact and has finite derivatives there: the floor's eighth power is formed
// by squaring (no derivative of a power at zero), and the shade term is
// (1 - L) * (log(1 + a_f8) - log(1 - a_f8)).
//
// Called by compute_rates only where net production is positive, so
// assimilation is positive and headroom lies in (0, 1).
template <typename S>
S FF16_Model<S>::fraction_allocation_reproduction(
    const S& height, const FF16_Environment<S>& environment,
    const S& net_mass_production_dt, const S& assimilation) const {
  using std::exp;
  using std::log;
  using std::pow;
  using std::sqrt;
  if constexpr (std::is_same_v<S, double>) {
    if (pars.a_f7 == 0.0 && pars.a_f8 == 0.0 && pars.a_f9 == 0.0) {
      if (pars.a_f4 == 0.0 && pars.a_f5 == 0.0) {
        return fraction_allocation_reproduction(height);
      }
      const S L = environment.get_environment_at_height(height);
      const S hmat_eff = pars.hmat * (1.0 + pars.a_f4 * (1.0 - L));
      return pars.a_f1 * pow(L, pars.a_f5) /
        (1.0 + exp(pars.a_f2 * (1.0 - height / hmat_eff)));
    }
  }
  const S L = environment.get_environment_at_height(height);
  const S eta_h = carbon_headroom(net_mass_production_dt, assimilation);
  const S log_r =
    pars.a_f7 * (log(headroom_guard(eta_h)) - log(headroom_guard(pars.a_f10))) +
    (1.0 - L) * (log(1.0 + pars.a_f8) - log(1.0 - pars.a_f8));
  const S r = exp(log_r);
  const S q = pars.a_f9 / r;
  const S q2 = q * q;
  const S q4 = q2 * q2;
  const S floored = r * sqrt(sqrt(sqrt(1.0 + q4 * q4)));
  const S hmat_eff = pars.hmat * (1.0 + pars.a_f4 * (1.0 - L)) * floored;
  return pars.a_f1 * pow(L, pars.a_f5) /
    (1.0 + exp(pars.a_f2 * (1.0 - height / hmat_eff)));
}

// Rate of offspring production
//
//   f = dB/dt * u * (1 - a_f6 * u) / (omega + a_f3)
//
// a_f6 is the return concavity: the seed bought by an allocation u is
// u (1 - a_f6 u), maximised at u = 1 / (2 a_f6). At a_f6 = 0 the double path
// short-circuits to the linear return; the general expression reduces exactly
// there too (u * (1 - 0 * u) == u), and the active path always records it, so
// a_f6's gradient column is not dropped at its default (see
// fraction_allocation_reproduction for why).
template <typename S>
S FF16_Model<S>::fecundity_dt(const S& net_mass_production_dt,
                                 const S& fraction_allocation_reproduction) const {
  if constexpr (std::is_same_v<S, double>) {
    if (pars.a_f6 == 0.0) {
      return net_mass_production_dt * fraction_allocation_reproduction /
        (pars.omega + pars.a_f3);
    }
  }
  return net_mass_production_dt * fraction_allocation_reproduction *
    (1.0 - pars.a_f6 * fraction_allocation_reproduction) /
    (pars.omega + pars.a_f3);
}

template <typename S>
S FF16_Model<S>::darea_leaf_dmass_live(const S& area_leaf) const {
  using std::pow;
  return darea_leaf_dmass_live(area_leaf, pow(area_leaf, pars.a_l2));
}

template <typename S>
S FF16_Model<S>::darea_leaf_dmass_live(const S& area_leaf,
                                          const S& area_leaf_pow_a_l2) const {
  // dmass_bark_darea_leaf(area_leaf) == pars.a_b1 * dmass_sapwood_darea_leaf(area_leaf),
  // so compute the shared pow(area_leaf, pars.a_l2) term once rather than twice.
  const S dmass_sapwood_darea_leaf_ =
    dmass_sapwood_darea_leaf(area_leaf, area_leaf_pow_a_l2);
  // dmass_coarse_root_darea_leaf == a_cr1 * dmass_sapwood_darea_leaf, so it
  // reuses the same shared term as bark. Appended last so that at the default
  // a_cr1 = 0 the denominator is bit-identical to the sum without it.
  return 1.0/(  dmass_leaf_darea_leaf(area_leaf)
              + dmass_sapwood_darea_leaf_
              + pars.a_b1 * dmass_sapwood_darea_leaf_
              + dmass_root_darea_leaf(area_leaf)
              + pars.a_cr1 * dmass_sapwood_darea_leaf_);
}

template <typename S>
S FF16_Model<S>::dheight_darea_leaf(const S& area_leaf) const {
  using std::pow;
  return pars.a_l1 * pars.a_l2 * pow(area_leaf, pars.a_l2 - 1);
}

template <typename S>
S FF16_Model<S>::dheight_darea_leaf(const S& area_leaf,
                                       const S& area_leaf_pow_a_l2) const {
  // pow(area_leaf, pars.a_l2 - 1) == pow(area_leaf, pars.a_l2) / area_leaf, so reuse the
  // shared power instead of a second libm pow (a reciprocal-multiply reorder,
  // so not bit-identical to the single-argument form).
  return pars.a_l1 * pars.a_l2 * area_leaf_pow_a_l2 / area_leaf;
}

// Mass of leaf needed for new unit area leaf, d m_l / d a_l
template <typename S>
const S& FF16_Model<S>::dmass_leaf_darea_leaf(const S& /* area_leaf */) const {
  return pars.lma;
}

// Mass of stem needed for new unit area leaf, d m_s / d a_l
template <typename S>
S FF16_Model<S>::dmass_sapwood_darea_leaf(const S& area_leaf) const {
  using std::pow;
  return dmass_sapwood_darea_leaf(area_leaf, pow(area_leaf, pars.a_l2));
}

template <typename S>
S FF16_Model<S>::dmass_sapwood_darea_leaf(const S& /* area_leaf */,
                                             const S& area_leaf_pow_a_l2) const {
  return pars.rho * eta_c * pars.a_l1 * pars.theta * (pars.a_l2 + 1.0) * area_leaf_pow_a_l2;
}

// Mass of bark needed for new unit area leaf, d m_b / d a_l
template <typename S>
S FF16_Model<S>::dmass_bark_darea_leaf(const S& area_leaf) const {
  return pars.a_b1 * dmass_sapwood_darea_leaf(area_leaf);
}

// Mass of root needed for new unit area leaf, d m_r / d a_l
template <typename S>
const S& FF16_Model<S>::dmass_root_darea_leaf(const S& /* area_leaf */) const {
  return pars.a_r1;
}

// Mass of coarse root needed for new unit area leaf, d m_cr / d a_l
template <typename S>
S FF16_Model<S>::dmass_coarse_root_darea_leaf(const S& area_leaf) const {
  return pars.a_cr1 * dmass_sapwood_darea_leaf(area_leaf);
}

template <typename S>
S FF16_Model<S>::mass_heartwood_dt(const S& mass_sapwood) const {
  return turnover_sapwood(mass_sapwood);
}


template <typename S>
S FF16_Model<S>::mass_live_given_height(const S& height) const {
  S area_leaf_ = area_leaf(height);
  const S mass_sapwood_ = mass_sapwood(area_sapwood(area_leaf_), height);
  return mass_leaf(area_leaf_) +
         mass_bark(area_bark(area_leaf_), height) +
         mass_sapwood_ +
         mass_root(area_leaf_) +
         mass_coarse_root(mass_sapwood_);
}

template <typename S>
S FF16_Model<S>::height_given_mass_leaf(const S& mass_leaf) const {
  using std::pow;
  return pars.a_l1 * pow(mass_leaf / pars.lma, pars.a_l2);
}

template <typename S>
S FF16_Model<S>::mortality_dt(const S& productivity_area,
                                 const S& cumulative_mortality) const {

  // A hazard that is non-finite or held at establishment_failure_hazard no
  // longer moves; see mortality_hazard_live().
  if (mortality_hazard_live(cumulative_mortality)) {
    return
      mortality_growth_independent_dt() +
      mortality_growth_dependent_dt(productivity_area);
 } else {
    // Mortality probability is 1, so the rate calculations have nothing left to
    // describe and the state does not move again.
    return 0.0;
  }
}

template <typename S>
const S& FF16_Model<S>::mortality_growth_independent_dt() const {
  return pars.d_I;
}

template <typename S>
S FF16_Model<S>::mortality_growth_dependent_dt(const S& productivity_area) const {
  using std::exp;
  return pars.a_dG1 * exp(-pars.a_dG2 * productivity_area);
}

// The seed's height is written here, not inherited from the height an
// Individual was constructed with. Construction runs in plain arithmetic and an
// active strategy receives its results rather than deriving them, so a height
// that arrives that way carries no trait derivative and every rate the newborn
// goes on to have inherits the loss. Declaring it by its own residual at this
// point puts it where the parameters are already differentiable inputs, and the
// value written is the same one either way.
template <typename S>
void FF16_Model<S>::set_initial_states(const FF16_Environment<S>& environment,
                                          Internals<S>& vars) {
  (void)environment;
  const SeedGeometry seed = seed_geometry();
  vars.set_state(HEIGHT_INDEX, seed.height);
  // A height written into vars leaves the slots it determines holding what the
  // constructor's plain height derived, which is the same number carrying no
  // derivative. Re-deriving them costs one allometry and is the only thing that
  // puts the seed's row into the leaf area every rate at birth size is scaled by.
  update_dependent_aux(HEIGHT_INDEX, vars);
}

// Survival of seedlings during establishment
template <typename S>
S FF16_Model<S>::establishment_probability(const FF16_Environment<S>& environment) {
  const SeedGeometry seed = seed_geometry();
  return establishment_probability(
    environment,
    net_mass_production_dt(environment, seed.height, seed.area_leaf,
                           1.0 / seed.height),
    seed.area_leaf);
}

template <typename S>
S FF16_Model<S>::establishment_probability(const FF16_Environment<S>& environment,
                                              const S& net_mass_production_dt_) {
  return establishment_probability(environment, net_mass_production_dt_,
                                   seed_geometry().area_leaf);
}

// Every form above ends here. The carbon is birth-size carbon either way,
// whatever height the caller's plant happens to be at.
template <typename S>
S FF16_Model<S>::establishment_probability(const FF16_Environment<S>& environment,
                                              const S& net_mass_production_dt_,
                                              const S& seed_area_leaf) {
  using std::exp;

  S decay_over_time = exp(-pars.recruitment_decay * environment.time);

  if (net_mass_production_dt_ > 0) {
    const S tmp = pars.a_d0 * seed_area_leaf / net_mass_production_dt_;
    return 1.0 / (tmp * tmp + 1.0) * decay_over_time;
  } else {
    return 0.0;
  }
}

// compute_competition() overloads and compute_competition_by_ratio() are
// defined inline in the class (per-node hot path).

// The aim is to find a plant height that gives the correct seed mass.
template <typename S>
double FF16_Model<S>::height_seed(void) const {

  // Note, these are not entirely correct bounds. Ideally we would use height
  // given *total* mass, not leaf mass, but that is difficult to calculate.
  // Using "height given leaf mass" will expand upper bound, but that's ok
  // most of time. Only issue is that could break with obscure parameter
  // values for LMA or height-leaf area scaling. Could instead use some
  // absolute maximum height for new seedling, e.g. 1m?
  const S
    h0 = height_given_mass_leaf(std::numeric_limits<double>::min()),
    h1 = height_given_mass_leaf(pars.omega);

  const double tol = this->control.offspring_height_tol;

  auto target = [&] (double x) mutable -> S {
    return mass_live_given_height(x) - pars.omega;
  };

  if constexpr (std::is_same_v<S, double>) {
    return odelia::root::toms748(target, h0, h1, {tol, tol});
  } else {
    // Recording the search would differentiate the iterate, whose path through
    // the bracket is not the root's, rather than the height at which mass_live
    // equals the seed mass. Declare it by the residual instead.
    static_assert(std::is_same_v<S, double>,
                  "height_seed() finds its root by iteration; an active scalar must "
                  "declare it through implicit_value on the residual.");
  }
}

template <typename S>
void FF16_Model<S>::prepare_strategy() {

  // The sensed-cue allocation rule's parameters, checked on their passive
  // values so that nothing here is on a differentiated path.
  {
    using odelia::util::to_passive;
    const double a_f4 = to_passive(pars.a_f4);
    const double a_f8 = to_passive(pars.a_f8);
    const double a_f9 = to_passive(pars.a_f9);
    const double a_f10 = to_passive(pars.a_f10);
    if (!(a_f8 > -1.0 && a_f8 < 1.0)) {
      util::stop("FF16's shade response a_f8 must lie strictly between -1 and "
                 "1, and is " + util::to_string(a_f8));
    }
    if (a_f4 != 0.0 && a_f8 != 0.0) {
      util::stop("FF16's a_f4 and a_f8 are two forms of one response of "
                 "maturation to shade, and a strategy sets at most one of them: "
                 "a_f4 is " + util::to_string(a_f4) + " and a_f8 is " +
                 util::to_string(a_f8));
    }
    // a_f9 enters the rule through its eighth power alone, so its sign is
    // immaterial (the floor is its magnitude) and a finite difference centred
    // on the default of zero is defined; only a non-finite value is refused.
    if (!util::is_finite(a_f9)) {
      util::stop("FF16's floor on the effective maturation height, a_f9, must "
                 "be finite, and is " + util::to_string(a_f9));
    }
    if (!(a_f10 > 0.0)) {
      util::stop("FF16's reference headroom a_f10 must be positive, and is " +
                 util::to_string(a_f10));
    }
    // The marginal-return rules: which rule, its threshold, and nothing set
    // that the chosen rule would silently ignore.
    const double a_f11 = to_passive(pars.a_f11);
    const double a_f12 = to_passive(pars.a_f12);
    if (!(a_f12 == 0.0 || a_f12 == 1.0 || a_f12 == 2.0)) {
      util::stop("FF16's allocation rule a_f12 must be 0 (height, with its "
                 "cues), 1 (local marginal return) or 2 (marginal return with "
                 "light gain), and is " + util::to_string(a_f12));
    }
    if (!util::is_finite(a_f11)) {
      util::stop("FF16's threshold marginal return a_f11 must be finite, and "
                 "is " + util::to_string(a_f11));
    }
    const double a_f13 = to_passive(pars.a_f13);
    if (!(util::is_finite(a_f13) && a_f13 > 0.0)) {
      util::stop("FF16's marginal-return scale a_f13 must be positive and "
                 "finite, and is " + util::to_string(a_f13));
    }
    if (a_f12 != 0.0 &&
        (a_f4 != 0.0 || to_passive(pars.a_f5) != 0.0 ||
         to_passive(pars.a_f7) != 0.0 || a_f8 != 0.0 || a_f9 != 0.0)) {
      util::stop("FF16's marginal-return rules (a_f12 = 1 or 2) do not read "
                 "the height rule's cues, so a_f4, a_f5, a_f7, a_f8 and a_f9 "
                 "must all be zero under them");
    }
  }

  // Set up the function_integrator
  function_integrator = quadrature::QK(
      // Gauss-Kronrod quadrature integeration rule (see qkrules)
      this->control.function_integration_rule);

  // Resolve the crown shading model once (string -> enum), then bind both hot
  // paths to it: canopy_shape handles competition (leaf_area_above), and
  // assimilation_fn selects the matching assimilation implementation. After
  // this, neither path compares the model string per call.
  bind_shading_model(
    shading_model_from_string(this->control.shading_model, ShadingModel::DeepCrown));

  eta_c = CanopyShape<S>::eta_c(pars.eta);
  crown = canopy_shape.unit_crown(function_integrator);
  // NOTE: Also pre-computing, though less trivial
  height_0 = height_seed();
  area_leaf_0 = area_leaf(height_0);
  // The residual seed_geometry closes is four composed allometries, so its slope
  // is not one term to write down: it is a tangent through the same expression,
  // taken here where the choice is visible and the scalar is already double.
  {
    using tangent = odelia::ode::tangent_scalar<double>;
    const FF16_Model<tangent> at_tangent = rebind<tangent>();
    tangent probe = height_0;
    odelia::ode::set_direction(probe, 1.0);
    dmass_dheight_0 = odelia::ode::derivative_along(
        at_tangent.mass_live_given_height(probe));
  }

  this->set_birth_rate_driver();
  if (!this->is_variable_birth_rate) {
    birth_rate_ = this->birth_rate_y[0];
  }
}

template <typename S>
typename FF16_Model<S>::ptr make_strategy_ptr(FF16_Model<S> s) {
  s.prepare_strategy();
  return std::make_shared<FF16_Model<S> >(s);
}

}

#endif
