///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ThreadPool.cpp                                                Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "ThreadPool.h"

ThreadPool::ThreadPool(size_t num_threads)
    : _num_threads(num_threads > 0 ? num_threads : 1),
      _should_terminate(false),
      _in_flight_jobs(0),
      _queue_mutex(),
      _mutex_condition(),
      _done_condition(),
      _threads(),
      _jobs(),
      _first_exception(nullptr)
{}

ThreadPool::~ThreadPool()
{
    stop();
}

void ThreadPool::start()
{
    if (!_threads.empty())
    {
        return;
    }
    _should_terminate = false;
    _first_exception = nullptr;
    _threads.reserve(_num_threads);
    for (size_t i = 0; i < _num_threads; i++)
    {
        _threads.emplace_back(&ThreadPool::thread_loop, this);
    }
}

void ThreadPool::thread_loop()
{
    while (true)
    {
        std::function<void()> job;
        {
            std::unique_lock<std::mutex> lock(_queue_mutex);
            _mutex_condition.wait(lock, [this] {
                return !_jobs.empty() || _should_terminate;
            });
            if (_should_terminate && _jobs.empty())
            {
                return;
            }
            job = std::move(_jobs.front());
            _jobs.pop();
        }

        try
        {
            job();
        }
        catch (...)
        {
            std::unique_lock<std::mutex> lock(_queue_mutex);
            if (!_first_exception)
            {
                _first_exception = std::current_exception();
            }
        }

        {
            std::unique_lock<std::mutex> lock(_queue_mutex);
            if (_in_flight_jobs > 0)
            {
                _in_flight_jobs--;
            }
            if (_in_flight_jobs == 0)
            {
                _done_condition.notify_all();
            }
        }
    }
}

void ThreadPool::queue_job(const std::function<void()>& job)
{
    {
        std::unique_lock<std::mutex> lock(_queue_mutex);
        _jobs.push(job);
        _in_flight_jobs++;
    }
    _mutex_condition.notify_one();
}

bool ThreadPool::busy()
{
    std::unique_lock<std::mutex> lock(_queue_mutex);
    return _in_flight_jobs > 0;
}

void ThreadPool::wait_idle()
{
    std::exception_ptr ex = nullptr;
    {
        std::unique_lock<std::mutex> lock(_queue_mutex);
        _done_condition.wait(lock, [this] {
            return _in_flight_jobs == 0;
        });
        if (_first_exception)
        {
            ex = _first_exception;
            _first_exception = nullptr;
        }
    }
    if (ex)
    {
        std::rethrow_exception(ex);
    }
}

void ThreadPool::stop()
{
    if (_threads.empty())
    {
        return;
    }
    {
        std::unique_lock<std::mutex> lock(_queue_mutex);
        _should_terminate = true;
    }
    _mutex_condition.notify_all();
    for (std::thread& t : _threads)
    {
        if (t.joinable())
        {
            t.join();
        }
    }
    _threads.clear();
}
