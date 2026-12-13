///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ClusteringRandomSampler.cpp                                   Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "ClusteringRandomSampler.h"

std::atomic<size_t> ClusteringRandomSampler::numOfRandomSamplers{0};

ClusteringRandomSampler::ClusteringRandomSampler()
    : Q{}, indx(0), cc(0.0), c(0.0), zc(0.0), zx(0.0), zy(0.0)
{
    const size_t count = ++numOfRandomSamplers;
    size_t seed = static_cast<size_t>(std::time(nullptr));
#ifdef FIXED_RNG_SEED
    seed = 1234567890;
#endif
    if (static_cast<double>(count) > 0.001 * static_cast<double>(seed))
        seed += count;
    else
        seed /= count;

    initiate_random_number_generator(static_cast<unsigned long>(seed));
}

ClusteringRandomSampler::ClusteringRandomSampler(size_t thread_id)
    : Q{}, indx(0), cc(0.0), c(0.0), zc(0.0), zx(0.0), zy(0.0)
{
    size_t seed = static_cast<size_t>(std::time(nullptr));
#ifdef FIXED_RNG_SEED
    seed = 1234567890;
#endif
    seed /= (thread_id + 1);
    initiate_random_number_generator(static_cast<unsigned long>(seed));
}

ClusteringRandomSampler::ClusteringRandomSampler(int seed)
    : Q{}, indx(0), cc(0.0), c(0.0), zc(0.0), zx(0.0), zy(0.0)
{
    initiate_random_number_generator(static_cast<unsigned long>(seed));
}

void ClusteringRandomSampler::initiate_random_number_generator(unsigned long x)
{
    cc = 1.0 / 9007199254740992.0; // 2^-53
    indx = static_cast<int>(kQLen);
    for (size_t i = 0; i < kQLen; i++) Q[i] = 0.0;

    c = 0.0;
    zc = 0.0;
    zx = 5212886298506819.0 / 9007199254740992.0;
    zy = 2020898595989513.0 / 9007199254740992.0;

    if (x == 0) x = 123456789UL;
    unsigned long y = 362436069UL;

    for (size_t i = 0; i < kQLen; i++)
    {
        double s = 0.0;
        double t = 1.0;
        for (size_t j = 0; j < 52; j++)
        {
            t = 0.5 * t;
            x = 69069UL * x + 123UL;
            y ^= (y << 13);
            y ^= (y >> 17);
            y ^= (y << 5);
            if (((x + y) >> 23) & 1UL) s += t;
        }
        Q[i] = s;
    }
}

double ClusteringRandomSampler::generate_uniform_random_number()
{
    double t = zx - zy - zc;
    zx = zy;
    if (t < 0.0)
    {
        zy = t + 1.0;
        zc = cc;
    }
    else
    {
        zy = t;
        zc = 0.0;
    }

    if (indx < static_cast<int>(kQLen))
    {
        t = Q[indx++];
    }
    else
    {
        for (int i = 0; i < static_cast<int>(kQLen); i++)
        {
            const int j = (i < 30) ? (i + 1190) : (i - 30);
            t = Q[j] - Q[i] + c;
            if (t > 0.0)
            {
                t = t - cc;
                c = cc;
            }
            else
            {
                t = t - cc + 1.0;
                c = 0.0;
            }
            Q[i] = t;
        }
        indx = 1;
        t = Q[0];
    }

    return (t < zy) ? (1.0 + (t - zy)) : (t - zy);
}

double ClusteringRandomSampler::generate_normal_random_number(double mean, double variance)
{
    double u1 = generate_uniform_random_number();
    if (u1 <= 0.0) u1 = std::numeric_limits<double>::min();
    const double u2 = generate_uniform_random_number();
    const double r = std::sqrt(-2.0 * std::log(u1)) * variance;
    const double theta = 2.0 * voroclust_const::pi * u2;
    return mean + r * std::cos(theta);
}

int ClusteringRandomSampler::sample_uniformly_from_unit_box(size_t num_dim, double* dart)
{
    for (size_t idim = 0; idim < num_dim; idim++)
    {
        dart[idim] = generate_uniform_random_number();
    }
    return 0;
}

int ClusteringRandomSampler::sample_uniformly_from_box(size_t num_dim, const double* xmin, const double* xmax, double* dart)
{
    for (size_t idim = 0; idim < num_dim; idim++)
    {
        const double u = generate_uniform_random_number();
        dart[idim] = xmin[idim] + u * (xmax[idim] - xmin[idim]);
    }
    return 0;
}

int ClusteringRandomSampler::sample_uniformly_from_unit_sphere(double* dart, size_t num_dim)
{
    if (num_dim == 0) return 0;
    size_t idim = 0;
    while (idim < num_dim)
    {
        double u1 = generate_uniform_random_number();
        if (u1 <= 0.0) u1 = std::numeric_limits<double>::min();
        const double u2 = generate_uniform_random_number();
        const double r = std::sqrt(-2.0 * std::log(u1));
        const double theta = 2.0 * voroclust_const::pi * u2;
        dart[idim++] = r * std::cos(theta);
        if (idim == num_dim) break;
        dart[idim++] = r * std::sin(theta);
    }

    double norm = 0.0;
    for (size_t d = 0; d < num_dim; d++) norm += dart[d] * dart[d];
    norm = 1.0 / std::sqrt(norm);
    for (size_t d = 0; d < num_dim; d++) dart[d] *= norm;
    return 0;
}

int ClusteringRandomSampler::sample_uniformly_from_unit_variance_gaussian(double* dart, size_t num_dim)
{
    size_t idim = 0;
    while (idim < num_dim)
    {
        double u1 = generate_uniform_random_number();
        if (u1 <= 0.0) u1 = std::numeric_limits<double>::min();
        const double u2 = generate_uniform_random_number();
        const double r = std::sqrt(-2.0 * std::log(u1));
        const double theta = 2.0 * voroclust_const::pi * u2;
        dart[idim++] = r * std::cos(theta);
        if (idim == num_dim) break;
        dart[idim++] = r * std::sin(theta);
    }
    return 0;
}

int ClusteringRandomSampler::sample_uniformly_from_unit_ball(double* dart, size_t num_dim)
{
    if (num_dim == 0) return 0;
    sample_uniformly_from_unit_sphere(dart, num_dim);
    const double vol = generate_uniform_random_number();
    const double r = std::pow(vol, 1.0 / static_cast<double>(num_dim));
    for (size_t idim = 0; idim < num_dim; idim++) dart[idim] *= r;
    return 0;
}

int ClusteringRandomSampler::sample_uniformly_from_simplex(double* dart, size_t num_dim, size_t num_corners, double** x)
{
    if (num_corners == 0) return 0;
    std::vector<double> u(num_corners + 1);
    u[0] = 0.0;
    for (size_t ic = 1; ic < num_corners; ic++) u[ic] = generate_uniform_random_number();
    u[num_corners] = 1.0;

    std::sort(u.begin(), u.end());

    for (size_t idim = 0; idim < num_dim; idim++) dart[idim] = 0.0;
    for (size_t ic = 0; ic < num_corners; ic++)
    {
        const double w = u[ic + 1] - u[ic];
        for (size_t idim = 0; idim < num_dim; idim++) dart[idim] += w * x[ic][idim];
    }
    return 0;
}

int ClusteringRandomSampler::sample_uniformly_from_simplex(double* dart, size_t num_dim, size_t num_corners, const double* x)
{
    if (num_corners == 0) return 0;
    std::vector<double> u(num_corners + 1);
    u[0] = 0.0;
    for (size_t ic = 1; ic < num_corners; ic++) u[ic] = generate_uniform_random_number();
    u[num_corners] = 1.0;

    std::sort(u.begin(), u.end());

    for (size_t idim = 0; idim < num_dim; idim++) dart[idim] = 0.0;
    for (size_t ic = 0; ic < num_corners; ic++)
    {
        const double w = u[ic + 1] - u[ic];
        for (size_t idim = 0; idim < num_dim; idim++) dart[idim] += w * x[ic * num_dim + idim];
    }
    return 0;
}

size_t ClusteringRandomSampler::sample_uniformly_from_discrete_cdf(size_t num_cells, const double* cdf)
{
    if (num_cells == 0) return 0;

    if (cdf[num_cells - 1] == 0.0)
    {
        size_t icell = static_cast<size_t>(static_cast<double>(num_cells) * generate_uniform_random_number());
        if (icell >= num_cells) icell = num_cells - 1;
        return icell;
    }

    const double u = generate_uniform_random_number() * cdf[num_cells - 1];
    size_t ist = 0;
    size_t iend = num_cells - 1;

    while (ist <= iend)
    {
        const size_t imid = ist + (iend - ist) / 2;
        const double ulo = (imid > 0) ? cdf[imid - 1] : 0.0;
        const double uhi = cdf[imid];

        if (ulo <= u && u <= uhi)
        {
            return imid;
        }
        if (u < ulo)
        {
            if (imid == 0) return 0;
            iend = imid - 1;
        }
        else
        {
            ist = imid + 1;
        }
    }
    return num_cells - 1;
}
