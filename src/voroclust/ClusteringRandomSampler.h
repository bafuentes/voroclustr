///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ClusteringRandomSampler.h                                     Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_RANDOM_SAMPLER_H_
#define _VOROCLUST_RANDOM_SAMPLER_H_

#include "ClusteringCommon.h"
#include <atomic>

class ClusteringRandomSampler
{
public:
    ClusteringRandomSampler();
    explicit ClusteringRandomSampler(size_t thread_id);
    explicit ClusteringRandomSampler(int seed);
    ~ClusteringRandomSampler() = default;

    void initiate_random_number_generator(unsigned long x);

    double generate_uniform_random_number();
    double generate_normal_random_number(double mean, double variance);

    int sample_uniformly_from_unit_box(size_t num_dim, double* dart);
    int sample_uniformly_from_box(size_t num_dim, const double* xmin, const double* xmax, double* dart);
    int sample_uniformly_from_unit_sphere(double* dart, size_t num_dim);
    int sample_uniformly_from_unit_variance_gaussian(double* dart, size_t num_dim);
    int sample_uniformly_from_unit_ball(double* dart, size_t num_dim);
    int sample_uniformly_from_simplex(double* dart, size_t num_dim, size_t num_corners, double** x);
    int sample_uniformly_from_simplex(double* dart, size_t num_dim, size_t num_corners, const double* x);
    size_t sample_uniformly_from_discrete_cdf(size_t num_cells, const double* cdf);

private:
    static std::atomic<size_t> numOfRandomSamplers;

    static constexpr size_t kQLen = 1220;
    double Q[kQLen];
    int indx;
    double cc;
    double c;  // current CSWB
    double zc; // current SWB borrow
    double zx; // SWB seed1
    double zy; // SWB seed2
};

#endif // _VOROCLUST_RANDOM_SAMPLER_H_
