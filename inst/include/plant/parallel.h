// -*-c++-*-
#ifndef PLANT_PLANT_PARALLEL_H_
#define PLANT_PLANT_PARALLEL_H_

#include <algorithm>
#include <cstddef>
#include <functional>

namespace plant {
namespace parallel {

// The threads behind for_each_range(), kept out of this header so that only
// src/parallel.cpp sees the library that provides them. The body is called
// once for each range, which is many cohorts, so the indirect call is not on
// any hot path.
using range_body = std::function<void(std::size_t, std::size_t, std::size_t)>;
// False in a process forked from the one that loaded the threading library,
// where its threads do not exist; a caller then does its work on one thread.
bool threads_available();
bool run_on_threads(std::size_t n, int workers, std::size_t grain,
                    const range_body& body);

// The one place plant shares a loop out between workers. Everything that rates
// cohorts on workers (Patch::compute_rates) goes through here, so what does the
// sharing is this header's business and nobody else's.
//
// `body(first, last, slot)` is called for consecutive ranges [first, last) that
// together cover [0, n), about `grain` long. `slot`, in [0, |workers|),
// names a worker: no two calls with one slot run at once, so a caller keeps
// one set of working copies per slot.
//
// Returns false if any call threw. The exception is dropped and ranges not yet
// begun are skipped: the caller is to run the whole of its work again on one
// thread, which raises whatever it raises there. An exception cannot leave a
// worker thread as it is, and one raised part-way through says nothing about
// which range a run on one thread would have stopped in.
//
// `workers` above 1 runs the ranges on that many threads (src/parallel.cpp).
//
// `workers` below -1 deals the ranges out over that many slots on the calling
// thread, the last range first. Nothing runs at once, but every range runs on
// a slot other than its neighbour's and in the opposite order to a plain loop,
// which is what shows, with no thread and so with no chance in it, whether a
// result depends on the copy it was computed on or on what was computed
// before it. The tests use it.
template <class Body>
bool for_each_range(std::size_t n, int workers, std::size_t grain, Body&& body) {
  grain = std::max<std::size_t>(grain, 1);
  if (workers > 1) {
    return run_on_threads(n, workers, grain, range_body(std::ref(body)));
  }
  const std::size_t ranges = (n + grain - 1) / grain;
  const std::size_t slots = std::max<std::size_t>(
      1, static_cast<std::size_t>(workers < 0 ? -workers : workers));
  for (std::size_t r = ranges; r-- > 0;) {
    const std::size_t first = r * grain;
    const std::size_t last = std::min(n, first + grain);
    try {
      body(first, last, r % slots);
    } catch (...) {
      return false;
    }
  }
  return true;
}

}  // namespace parallel
}  // namespace plant

#endif
