#ifndef _VOROCLUST_CONFIG_H_
#define _VOROCLUST_CONFIG_H_

#if defined(_OPENMP) && !defined(USE_OPEN_MP)
    #define USE_OPEN_MP
#endif

#endif // _VOROCLUST_CONFIG_H_
