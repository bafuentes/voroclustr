///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ThreadPool.h                                                  Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_THREAD_POOL_H_
#define _VOROCLUST_THREAD_POOL_H_

#include <condition_variable>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

class ThreadPool {
public:
    explicit ThreadPool(size_t num_threads);
    ~ThreadPool();

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    void queue_job(const std::function<void()>& job);
    void start();
    void stop();
    bool busy();
    void wait_idle();

private:
    void thread_loop();

    size_t _num_threads;
    bool _should_terminate;
    size_t _in_flight_jobs;

    std::mutex _queue_mutex;
    std::condition_variable _mutex_condition;
    std::condition_variable _done_condition;
    std::vector<std::thread> _threads;
    std::queue<std::function<void()>> _jobs;
    std::exception_ptr _first_exception;
};

#endif // _VOROCLUST_THREAD_POOL_H_
