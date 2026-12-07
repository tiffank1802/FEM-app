#pragma once

#include <condition_variable>
#include <functional>
#include <mutex>
#include <thread>

/// Runs long jobs off the UI thread and posts their completion back to it.
///
/// The UI thread owns the runner: `submit()` hands one job at a time to a
/// single worker thread, and the `on_finished` callback is never invoked on
/// that worker. It is handed to the injected `Post` function instead, which
/// defaults to `slint::invoke_from_event_loop` so it runs on the Slint UI
/// thread. Tests inject their own `Post` to observe completions without an
/// event loop.
///
/// `busy()` is cleared as soon as the job returns, before the completion is
/// posted, so callers must keep their own "job in flight" flag until the
/// callback runs. The destructor stops the worker and joins it: no thread is
/// ever detached, and a job already running is allowed to finish.
class JobRunner {
public:
  using Post = std::function<void(std::function<void()>)>;

  /// Posts completions through `slint::invoke_from_event_loop`.
  JobRunner();
  /// Uses `post` to deliver completions. Throws std::invalid_argument when
  /// `post` is empty.
  explicit JobRunner(Post post);
  ~JobRunner();

  JobRunner(const JobRunner &) = delete;
  JobRunner &operator=(const JobRunner &) = delete;

  /// Queue `job` for the worker thread. Returns false without starting
  /// anything when a job is already running (or after shutdown). A job must
  /// not throw: an exception escaping it terminates the worker.
  bool submit(std::function<void()> job, std::function<void()> on_finished = {});

  /// True while a job is queued or executing.
  bool busy() const;

private:
  void work();

  Post post_;
  std::thread worker_;
  mutable std::mutex mutex_;
  std::condition_variable wake_;
  std::function<void()> job_;
  std::function<void()> on_finished_;
  bool has_job_ = false;
  bool busy_ = false;
  bool stop_ = false;
};
