///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  Sphere.h                                                      Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_SPHERE_H_
#define _VOROCLUST_SPHERE_H_

#include <cstddef>

struct Sphere {
    size_t data_index = 0;
    size_t sphere_index = 0;
    size_t count = 0;
    size_t* indices = nullptr;
};

#endif // _VOROCLUST_SPHERE_H_
