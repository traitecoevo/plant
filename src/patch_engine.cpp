#include <plant.h>

// What a seed held at the first of `time` keeps at each, one column per
// store lifetime.
// [[Rcpp::export]]
Rcpp::NumericMatrix seed_store_decay(std::vector<double> time,
                                     std::vector<double> lifetime) {
  Rcpp::NumericMatrix kept(time.size(), lifetime.size());
  for (size_t c = 0; c < lifetime.size(); ++c) {
    for (size_t r = 0; r < time.size(); ++r) {
      kept(r, c) = plant::patch_engine::store_kept(time[r] - time[0],
                                                   lifetime[c]);
    }
  }
  return kept;
}
