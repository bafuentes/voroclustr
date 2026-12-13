///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  Configuration.h                                               Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_CONFIGURATION_H_
#define _VOROCLUST_CONFIGURATION_H_

#include <cstddef>

struct Configuration {
    double radius;
    double radius2;
    double detail_ceiling;
    double descent_limit;
    size_t max_clusters;
    double noise_threshold;
    bool use_data_tree;
    // Signed int to support <= 0 meaning omp_get_num_procs()
    int num_threads;
    bool verbose;
};

#endif // _VOROCLUST_CONFIGURATION_H_
