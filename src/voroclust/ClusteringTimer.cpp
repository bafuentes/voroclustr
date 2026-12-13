///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ClusteringTimer.cpp                                           Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "ClusteringTimer.h"

ClusteringTimer::ClusteringTimer()
{
    start();
}

int ClusteringTimer::start()
{
    start_time_ = std::chrono::steady_clock::now();
    return 0;
}

int ClusteringTimer::reset_timer()
{
    return start();
}

double ClusteringTimer::report_timing() const
{
    const auto now = std::chrono::steady_clock::now();
    return std::chrono::duration<double>(now - start_time_).count();
}
