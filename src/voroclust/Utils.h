///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  Utils.h                                                       Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_UTILS_H_
#define _VOROCLUST_UTILS_H_

#include "ClusteringCommon.h"
#include "Sphere.h"

namespace utils {

    template <class T>
    size_t resize_array(T*& input_array, size_t data_dimensions, size_t capacity, size_t new_capacity)
    {
        T* tmp = new T[new_capacity * data_dimensions]();
        if (input_array != nullptr && capacity > 0)
        {
            const size_t copy_count = (capacity < new_capacity ? capacity : new_capacity) * data_dimensions;
            std::copy(input_array, input_array + copy_count, tmp);
            delete[] input_array;
        }
        input_array = tmp;
        return new_capacity;
    }

    bool load_csv(const std::string& filename, size_t& data_size, size_t& data_dimensions, double*& data);
    bool load_binary(const std::string& filename, size_t* data_size, size_t* data_dimensions, double*& data);
    void write_binary_from_csv(const std::string& input_filename, const std::string& output_filename);
    void write_data_to_binary(const std::string& output_file, size_t data_size, size_t data_dimensions, const double* data);
    void write_data_to_csv(const std::string& output_file, size_t data_size, size_t data_dimensions, const double* data);

    void write_spheres_to_bin(const Sphere* spheres, size_t num_spheres, const std::string& output_file);
    void load_spheres(const std::string& input_file, Sphere*& spheres, size_t& num_spheres);

} // namespace utils

#endif // _VOROCLUST_UTILS_H_
