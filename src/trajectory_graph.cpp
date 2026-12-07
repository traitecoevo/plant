#include <plant.h>

// How far start points lie apart, for each row of descriptors `a` against the
// descriptor `b`: the largest of their gaps per merging column (the first
// scale.size() columns), each difference on its scale, and per species'
// release (the rest), each difference relative to the larger of the two plus
// release_floor, the seed the rain brings over the release period, and zero
// where the two are equal. A release's effect on a stand depends on its size
// relative to the seed arriving beside it, not to the largest store, so
// releases of different sizes stay apart.
// [[Rcpp::export]]
std::vector<double> graph_distances(Rcpp::NumericMatrix a, std::vector<double> b,
                                    std::vector<double> scale,
                                    std::vector<double> release_floor) {
  const size_t n_state = scale.size();
  const size_t n_columns = n_state + release_floor.size();
  plant::util::check_length(static_cast<size_t>(a.ncol()), n_columns);
  plant::util::check_length(b.size(), n_columns);
  const int rows = a.nrow();
  std::vector<double> ret(static_cast<size_t>(rows));
  for (int r = 0; r < rows; ++r) {
    double largest = 0.0;
    for (size_t c = 0; c < n_columns; ++c) {
      const double x = a(r, static_cast<int>(c));
      double gap;
      if (c < n_state) {
        gap = std::abs(x - b[c]) / scale[c];
      } else if (x == b[c]) {
        gap = 0.0;
      } else {
        gap = std::abs(x - b[c]) / (std::max(x, b[c]) + release_floor[c - n_state]);
      }
      // As R's max(), a gap that is not a number is the distance.
      if (c == 0 || std::isnan(gap) || (!std::isnan(largest) && gap > largest)) {
        largest = gap;
      }
    }
    ret[static_cast<size_t>(r)] = largest;
  }
  return ret;
}
