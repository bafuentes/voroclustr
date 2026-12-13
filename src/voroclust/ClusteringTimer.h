///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ClusteringTimer.h                                             Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_TIMER_H_
#define _VOROCLUST_TIMER_H_

#include <chrono>

class ClusteringTimer
{
public:
    ClusteringTimer();
    ~ClusteringTimer() = default;

    int start();
    int reset_timer();
    double report_timing() const;

private:
    std::chrono::steady_clock::time_point start_time_;
};

#endif // _VOROCLUST_TIMER_H_
