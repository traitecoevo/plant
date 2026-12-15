## Post-process RcppR6's generated converters so that a Control or Parameters
## object, or a strategy missing a field listed in `strategy_fields` below,
## saved before that field was added still loads, with the field at its
## default. Run by `make RcppR6` after RcppR6::RcppR6(); safe to run twice.
##
## RcppR6 converts a list class by default-constructing the C++ object and then
## assigning every field from the R list, so a list missing a field fails with
## "Index out of bounds". New fields are opt-in and inert at their default, so
## an object that predates one means the default; reading it as such keeps old
## saved objects loadable (#661 review). Limited to the two classes saved and
## reloaded in practice, and to the strategy fields named, so a hand-built list
## still fails loudly on any other missing field.

path <- "inst/include/plant/RcppR6_post.hpp"
lines <- readLines(path)

starts <- grep("^template <> inline plant::(Control|Parameters<.*>) as\\(SEXP x\\) \\{$",
               lines)
if (length(starts) == 0L) {
  stop("no Control or Parameters converter found in ", path)
}
field <- "^(\\s*)(ret\\.\\w+ = Rcpp::as<.*>\\(xl\\[\"(\\w+)\"\\]\\);)$"
n <- 0L
for (s in starts) {
  i <- s
  while (!grepl("^\\s*return ret;$", lines[i])) {
    if (grepl(field, lines[i])) {
      lines[i] <- sub(field, "\\1if (xl.containsElementNamed(\"\\3\")) \\2",
                      lines[i])
      n <- n + 1L
    }
    i <- i + 1L
  }
}
## Fields added to every model's strategy after strategies were first saved
## inside a Parameters: missing, each is its default, in whichever converter it
## appears. Named one by one, so a strategy list missing any other field still
## fails loudly.
strategy_fields <- "birth_rate_interpolation"
for (f in strategy_fields) {
  if (!any(grepl(sprintf("ret.%s = Rcpp::as<", f), lines, fixed = TRUE))) {
    stop("no converter assigns ", f, " in ", path)
  }
  hit <- grep(sprintf("^(\\s*)ret\\.%s = Rcpp::as<.*>\\(xl\\[\"%s\"\\]\\);$", f, f),
              lines)
  lines[hit] <- sub(field, "\\1if (xl.containsElementNamed(\"\\3\")) \\2",
                    lines[hit])
  n <- n + length(hit)
}
## A Control saved before node_density_coordinate replaced the boolean
## node_density_in_birth_date (#516) carries the boolean. Tolerating the missing
## field alone would read it as "auto", which for a size-only model is the
## height coordinate whatever the boolean chose, so read the boolean as the
## explicit coordinate it named.
legacy <- c(
  "  // A Control saved before node_density_coordinate replaced the boolean",
  "  // node_density_in_birth_date carries the boolean: read it as the explicit",
  "  // coordinate it named, not as \"auto\".",
  "  if (!xl.containsElementNamed(\"node_density_coordinate\") &&",
  "      xl.containsElementNamed(\"node_density_in_birth_date\")) {",
  "    ret.node_density_coordinate =",
  "      Rcpp::as<bool>(xl[\"node_density_in_birth_date\"]) ? \"birth_date\" : \"height\";",
  "  }")
control <- grep("^template <> inline plant::Control as\\(SEXP x\\) \\{$", lines)
if (length(control) != 1L) {
  stop("expected one Control converter in ", path)
}
if (!any(grepl("node_density_in_birth_date\"]) ?", lines, fixed = TRUE))) {
  i <- control
  while (!grepl("^\\s*return ret;$", lines[i])) {
    i <- i + 1L
  }
  lines <- append(lines, legacy, after = i - 1L)
}
## A Parameters saved before fitness_weighting replaced patch_type (#428)
## carries patch_type. Read alone, it is an old saved object: its value is
## translated to the weighting it named. Beside a fitness_weighting, it is old
## code setting a field nothing reads any more, and is refused: tolerated
## silently, the run would report a fitness under the default weighting. This
## is the one place every route from R to C++ passes, add_strategies()'s
## validate() and an invader's parameters included.
legacy_patch_type <- c(
  "  // patch_type, renamed fitness_weighting: translated on an old saved",
  "  // object, refused beside the new field.",
  "  if (xl.containsElementNamed(\"patch_type\")) {",
  "    if (xl.containsElementNamed(\"fitness_weighting\")) {",
  "      Rcpp::stop(\"`p$patch_type` is now `p$fitness_weighting`, with \\\"patch_age\\\", \"",
  "                 \"\\\"none\\\" and \\\"window\\\" for \\\"meta-population\\\", \\\"fixed\\\" and \"",
  "                 \"\\\"fitness_window\\\": set that, and remove patch_type\");",
  "    }",
  "    const std::string old = Rcpp::as<std::string>(xl[\"patch_type\"]);",
  "    ret.fitness_weighting = old == \"meta-population\" ? \"patch_age\" :",
  "      old == \"fixed\" ? \"none\" : old == \"fitness_window\" ? \"window\" : old;",
  "  }")
if (!any(grepl("patch_type, renamed fitness_weighting", lines, fixed = TRUE))) {
  for (s in rev(grep("^template <> inline plant::Parameters<.*> as\\(SEXP x\\) \\{$", lines))) {
    i <- s
    while (!grepl("^\\s*ret\\.validate\\(\\);$", lines[i])) {
      i <- i + 1L
    }
    lines <- append(lines, legacy_patch_type, after = i - 1L)
  }
}
## TF24's `theta` became `theta_tip`, the Huber value of the terminal segment,
## when the Huber profile (theta_c) reached the stem's carbon budget. The rename
## is the gate (invariance criterion I11): a measured whole-stem or basal value
## handed over as `theta` must be refused, not read as a tip value. Beside a
## theta_tip, `theta` is old code setting a field nothing reads, and is refused.
## Alone, it is an object saved before the rename, which can only carry
## theta_c = 0 (anything else was refused then), where tip and whole stem are
## the same number: translated. With any other theta_c it is refused, since
## then the two differ and the list cannot say which it meant. This converter
## is the one place every route from R to C++ passes.
tf24_theta_tip <- c(
  "  // theta, renamed theta_tip: translated on an object saved before the",
  "  // rename (theta_c = 0, where the two coincide), refused otherwise.",
  "  if (xl.containsElementNamed(\"theta\")) {",
  "    if (xl.containsElementNamed(\"theta_tip\")) {",
  "      Rcpp::stop(\"TF24's `theta` is now `theta_tip`, the Huber value of the \"",
  "                 \"stem's terminal segment: set theta_tip, and remove theta\");",
  "    }",
  "    if (Rcpp::as<double>(xl[\"theta_c\"]) != 0.0) {",
  "      Rcpp::stop(\"TF24's `theta` is now `theta_tip`, the Huber value of the \"",
  "                 \"stem's terminal segment; with theta_c != 0 it differs from \"",
  "                 \"a whole-stem value, so give theta_tip explicitly\");",
  "    }",
  "    ret.theta_tip = Rcpp::as<double>(xl[\"theta\"]);",
  "  } else {",
  "    ret.theta_tip = Rcpp::as<double >(xl[\"theta_tip\"]);",
  "  }")
if (!any(grepl("theta, renamed theta_tip", lines, fixed = TRUE))) {
  s <- grep("^template <> inline plant::TF24_Pars<double> as\\(SEXP x\\) \\{$",
            lines)
  if (length(s) != 1L) {
    stop("expected one TF24_Pars converter in ", path)
  }
  i <- s
  target <- "  ret.theta_tip = Rcpp::as<double >(xl[\"theta_tip\"]);"
  while (lines[i] != target) {
    if (grepl("^\\s*return ret;$", lines[i])) {
      stop("no theta_tip field in the TF24_Pars converter in ", path)
    }
    i <- i + 1L
  }
  lines <- c(lines[seq_len(i - 1L)], tf24_theta_tip, lines[-seq_len(i)])
}
## Parameters carried patch_area until the stochastic patch's area moved to
## Control::stochastic_patch_area. Every Parameters saved before then carries
## it, almost always at 1, which is what the deterministic patch assumed: read
## that as nothing. Any other value was set for a stochastic run, and dropping
## it would run that at the default area without a word, so it is refused.
legacy_patch_area <- c(
  "  // patch_area, retired: 1 (what every deterministic run had) is ignored, and",
  "  // anything else is refused.",
  "  if (xl.containsElementNamed(\"patch_area\") &&",
  "      Rcpp::as<double>(xl[\"patch_area\"]) != 1.0) {",
  "    Rcpp::stop(\"`p$patch_area` is retired. A deterministic patch is per m2 \"",
  "               \"and has no area; set a stochastic patch's area with \"",
  "               \"control(stochastic_patch_area = ), and remove patch_area\");",
  "  }")
if (!any(grepl("patch_area, retired", lines, fixed = TRUE))) {
  for (s in rev(grep("^template <> inline plant::Parameters<.*> as\\(SEXP x\\) \\{$", lines))) {
    i <- s
    while (!grepl("^\\s*ret\\.validate\\(\\);$", lines[i])) {
      i <- i + 1L
    }
    lines <- append(lines, legacy_patch_area, after = i - 1L)
  }
}
writeLines(lines, path)
message("tolerated missing fields in ", length(starts), " converters (",
        n, " fields)")
