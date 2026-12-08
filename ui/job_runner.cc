#include "job_runner.h"

#include <slint.h>

#include <stdexcept>
#include <utility>

// The default Emscripten build has no pthreads: std::thread then throws
// (with wasm exceptions) or aborts at construction, so the web build cannot
// own a worker. Jobs run inline on the caller instead and only the completion
// is deferred through post_, which keeps the UI contract: the busy flag stays
// set until the posted callback runs on the event loop.
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__)
#define FEM_JOB_RUNNER_SINGLE_THREADED 1
#endif

namespace {

JobRunner::Post slint_post() {
  return [](std::function<void()> callback) {
    // Thread-safe: Slint runs the callback on the thread owning the event loop.
    slint::invoke_from_event_loop(std::move(callback));
  };
}

} // namespace

JobRunner::JobRunner() : JobRunner(slint_post()) {}

JobRunner::JobRunner(Post post) : post_(std::move(post)) {
  if (!post_) {
    throw std::invalid_argument("JobRunner requires a post function");
  }
#ifndef FEM_JOB_RUNNER_SINGLE_THREADED
  worker_ = std::thread(&JobRunner::work, this);
#endif
}

JobRunner::~JobRunner() {
  {
    std::lock_guard lock(mutex_);
    stop_ = true;
  }
  wake_.notify_all();
  if (worker_.joinable()) {
    worker_.join();
  }
}

bool JobRunner::submit(std::function<void()> job, std::function<void()> on_finished) {
  if (!job) {
    return false;
  }
  {
    std::lock_guard lock(mutex_);
    if (busy_ || stop_) {
      return false;
    }
#ifdef FEM_JOB_RUNNER_SINGLE_THREADED
    busy_ = true;
#else
    job_ = std::move(job);
    on_finished_ = std::move(on_finished);
    has_job_ = true;
    busy_ = true;
#endif
  }
#ifdef FEM_JOB_RUNNER_SINGLE_THREADED
  job();
  {
    std::lock_guard lock(mutex_);
    busy_ = false;
  }
  if (on_finished) {
    post_(std::move(on_finished));
  }
#else
  wake_.notify_one();
#endif
  return true;
}

bool JobRunner::busy() const {
  std::lock_guard lock(mutex_);
  return busy_;
}

void JobRunner::work() {
  for (;;) {
    std::function<void()> job;
    std::function<void()> on_finished;
    {
      std::unique_lock lock(mutex_);
      wake_.wait(lock, [this] { return stop_ || has_job_; });
      if (!has_job_) {
        // stop_ was requested and nothing is pending: shut down cleanly.
        return;
      }
      job = std::move(job_);
      on_finished = std::move(on_finished_);
      job_ = nullptr;
      on_finished_ = nullptr;
      has_job_ = false;
    }

    job();

    {
      std::lock_guard lock(mutex_);
      busy_ = false;
    }
    if (on_finished) {
      post_(std::move(on_finished));
    }
  }
}
