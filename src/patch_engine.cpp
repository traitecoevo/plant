#include <plant.h>

// The patch engine's store, for the graph's store rule in R. Per column of
// `produced`, the seed output since a trajectory's start at the census times
// `time`, the store along the trajectory had it started with none.
// [[Rcpp::export]]
Rcpp::NumericMatrix seed_store_along(std::vector<double> time,
                                     Rcpp::NumericMatrix produced,
                                     double dispersed, double lifetime) {
  plant::util::check_length(static_cast<size_t>(produced.nrow()), time.size());
  Rcpp::NumericMatrix store(produced.nrow(), produced.ncol());
  for (int c = 0; c < produced.ncol(); ++c) {
    const Rcpp::NumericMatrix::Column column = produced(Rcpp::_, c);
    const std::vector<double> along = plant::patch_engine::store_along(
        time, std::vector<double>(column.begin(), column.end()), 0.0,
        dispersed, lifetime);
    std::copy(along.begin(), along.end(), store(Rcpp::_, c).begin());
  }
  return store;
}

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
