#include <plant/numerics/fp_contract.h>
#include <plant/parallel.h>
#include <atomic>
#include <cfenv>
#include <condition_variable>
#include <mutex>
#include <vector>

// The threads behind plant::parallel::for_each_range(): RcppParallel's
// parallelFor, which runs on TBB. This is the only file that knows it.
//
// Built with -DPLANT_PARALLEL_STD_THREADS, the threads are std::thread's
// instead, started and joined within the call. That build is for
// ThreadSanitizer, which cannot see TBB's own joins and so reports every
// write a worker made as racing with whatever the caller does afterwards
// (.claude/measurements.md). It is not built otherwise: starting threads at
// every rate evaluation costs more than a pool that keeps them.

namespace plant {
namespace parallel {
namespace {

// A thread's floating-point settings: how it rounds, and on x86 the precision
// its x87 unit keeps. x86-64 reads and writes its two control registers
// themselves, because the standard's environment is not bound to carry the
// x87 unit's precision.
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
struct float_settings {
  unsigned short x87 = 0;
  unsigned int sse = 0;
  void read() {
    __asm__ __volatile__("fnstcw %0" : "=m"(x87));
    __asm__ __volatile__("stmxcsr %0" : "=m"(sse));
  }
  void write() const {
    __asm__ __volatile__("fldcw %0" : : "m"(x87));
    __asm__ __volatile__("ldmxcsr %0" : : "m"(sse));
  }
};
#else
struct float_settings {
  std::fenv_t env;
  void read() { std::fegetenv(&env); }
  void write() const { std::fesetenv(&env); }
};
#endif

// Holds this thread at the caller's settings for one piece of work, and puts
// its own back after: the threads are a pool's, and other packages use it.
//
// A thread does not start with the settings of the one that hands it work, so
// without this a cohort is rated to different last digits on a worker than on
// the caller, and a run's result depends on its thread count.
struct at_float_settings {
  explicit at_float_settings(const float_settings& callers) {
    own_.read();
    callers.write();
  }
  ~at_float_settings() { own_.write(); }
  at_float_settings(const at_float_settings&) = delete;
  at_float_settings& operator=(const at_float_settings&) = delete;

private:
  float_settings own_;
};

}  // namespace
}  // namespace parallel
}  // namespace plant

#ifdef PLANT_PARALLEL_STD_THREADS

#include <thread>

namespace plant {
namespace parallel {

bool threads_available() { return true; }

bool run_on_threads(std::size_t n, int workers, std::size_t grain,
                    const range_body& body) {
  std::atomic<std::size_t> next{0};
  std::atomic<bool> failed{false};
  float_settings callers;
  callers.read();
  auto work = [&](std::size_t slot) {
    const at_float_settings held(callers);
    for (;;) {
      const std::size_t first = next.fetch_add(grain);
      if (first >= n || failed.load()) {
        return;
      }
      try {
        body(first, std::min(n, first + grain), slot);
      } catch (...) {
        failed.store(true);
      }
    }
  };
  std::vector<std::thread> threads;
  for (int slot = 1; slot < workers; ++slot) {
    threads.emplace_back(work, static_cast<std::size_t>(slot));
  }
  work(0);
  for (std::thread& t : threads) {
    t.join();
  }
  return !failed.load();
}

}  // namespace parallel
}  // namespace plant

#else

#include <RcppParallel.h>

namespace plant {
namespace parallel {

bool threads_available() {
  // TBB's threads do not survive a fork, and a child that reaches for them
  // can wait for ever (parallel::mclapply, future's multicore).
  return !RcppParallel::isProcessForkedChild();
}

namespace {

// One call of the body for each range parallelFor hands out, on a slot nothing
// else is using, with whatever the body throws caught here: an exception must
// not leave a worker thread.
//
// A range waits for a slot where none is free. TBB runs no more ranges at once
// than the thread count it was given, so under it nothing waits. RcppParallel's
// other backend (tinythread, chosen by RCPP_PARALLEL_BACKEND, and its default
// where a package is built without RCPP_PARALLEL_USE_TBB) takes no thread
// count and starts a thread for every core; the wait is what holds it to the
// workers asked for.
struct ranges : public RcppParallel::Worker {
  // Made on the thread that asks for the work, whose settings the ranges run at.
  ranges(const range_body& body, int workers) : body_(body) {
    callers_.read();
    for (int slot = workers; slot-- > 0;) {
      free_.push_back(static_cast<std::size_t>(slot));
    }
  }

  void operator()(std::size_t first, std::size_t last) override {
    if (failed_.load(std::memory_order_relaxed)) {
      return;
    }
    std::size_t slot = 0;
    {
      std::unique_lock<std::mutex> lock(slots_);
      slot_freed_.wait(lock, [this]() { return !free_.empty(); });
      slot = free_.back();
      free_.pop_back();
    }
    try {
      const at_float_settings held(callers_);
      body_(first, last, slot);
    } catch (...) {
      failed_.store(true, std::memory_order_relaxed);
    }
    {
      const std::lock_guard<std::mutex> lock(slots_);
      free_.push_back(slot);
    }
    slot_freed_.notify_one();
  }

  bool failed() const { return failed_.load(); }

private:
  const range_body& body_;
  float_settings callers_;
  std::mutex slots_;
  std::condition_variable slot_freed_;
  std::vector<std::size_t> free_;
  std::atomic<bool> failed_{false};
};

}  // namespace

bool run_on_threads(std::size_t n, int workers, std::size_t grain,
                    const range_body& body) {
  ranges work(body, workers);
  RcppParallel::parallelFor(0, n, work, grain, workers);
  return !work.failed();
}

}  // namespace parallel
}  // namespace plant

#endif
