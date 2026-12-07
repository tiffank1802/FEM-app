#include <job_runner.h>

#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <functional>
#include <iostream>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

/// Stands in for the Slint event loop: completions are only queued here and
/// run when the test drains them on the main thread, like the UI thread would.
class PostQueue {
public:
  void post(std::function<void()> callback) {
    {
      std::lock_guard lock(mutex_);
      callbacks_.push_back(std::move(callback));
    }
    cv_.notify_all();
  }

  bool wait_for_one(std::chrono::milliseconds timeout = std::chrono::seconds(5)) {
    std::unique_lock lock(mutex_);
    return cv_.wait_for(lock, timeout, [this] { return !callbacks_.empty(); });
  }

  void drain() {
    std::vector<std::function<void()>> callbacks;
    {
      std::lock_guard lock(mutex_);
      callbacks.swap(callbacks_);
    }
    for (auto &callback : callbacks) {
      callback();
    }
  }

  std::size_t size() const {
    std::lock_guard lock(mutex_);
    return callbacks_.size();
  }

private:
  mutable std::mutex mutex_;
  std::condition_variable cv_;
  std::vector<std::function<void()>> callbacks_;
};

JobRunner::Post queue_post(PostQueue &queue) {
  return [&queue](std::function<void()> callback) { queue.post(std::move(callback)); };
}

// The job runs on the worker, but the completion only runs when the "UI
// thread" drains the queue - never on the worker itself.
void test_completion_is_posted_to_ui_thread() {
  PostQueue queue;
  const std::thread::id main_thread = std::this_thread::get_id();
  std::thread::id job_thread;
  std::thread::id callback_thread;
  bool callback_ran = false;

  {
    JobRunner runner(queue_post(queue));

    check(!runner.busy(), "runner starts idle");

    const bool accepted = runner.submit(
        [&job_thread] { job_thread = std::this_thread::get_id(); },
        [&callback_ran, &callback_thread] {
          callback_ran = true;
          callback_thread = std::this_thread::get_id();
        });
    check(accepted, "first job is accepted");
    check(runner.busy(), "runner is busy right after submit");

    check(queue.wait_for_one(), "completion is posted");
    check(!callback_ran, "completion has not run before the UI drains it");
    queue.drain();
    check(!runner.busy(), "runner is idle once the job returned");
  }

  check(callback_ran, "completion callback ran");
  check(job_thread != main_thread, "job ran on a worker thread");
  check(callback_thread == main_thread, "completion ran on the draining (UI) thread");
}

void test_rejects_second_job_while_busy() {
  PostQueue queue;
  std::mutex gate_mutex;
  std::condition_variable gate_cv;
  bool release = false;

  JobRunner runner(queue_post(queue));

  check(runner.submit(
            [&] {
              std::unique_lock lock(gate_mutex);
              gate_cv.wait(lock, [&release] { return release; });
            },
            [] {}),
        "blocking job is accepted");

  check(!runner.submit([] {}), "second job is rejected while one runs");
  check(runner.busy(), "runner stays busy after rejecting the second job");

  {
    std::lock_guard lock(gate_mutex);
    release = true;
  }
  gate_cv.notify_all();

  check(queue.wait_for_one(), "completion posted after the blocking job");
  queue.drain();

  check(runner.submit([] {}, [] {}), "runner accepts a job again once idle");
  check(queue.wait_for_one(), "completion posted for the next job");
  queue.drain();
}

// The destructor must wait for a running job and join the worker instead of
// detaching it.
void test_shutdown_waits_for_running_job() {
  PostQueue queue;
  bool job_finished = false;

  {
    JobRunner runner(queue_post(queue));
    check(runner.submit(
              [&job_finished] {
                std::this_thread::sleep_for(std::chrono::milliseconds(50));
                job_finished = true;
              },
              [] {}),
          "job is accepted");
  } // destructor: stop, finish the job, join

  check(job_finished, "destructor waited for the running job");
  check(queue.size() == 1, "completion was still posted during shutdown");
}

} // namespace

int main() {
  test_completion_is_posted_to_ui_thread();
  test_rejects_second_job_while_busy();
  test_shutdown_waits_for_running_job();

  if (failures == 0) {
    std::cout << "job runner tests passed\n";
  }
  return failures == 0 ? 0 : 1;
}
