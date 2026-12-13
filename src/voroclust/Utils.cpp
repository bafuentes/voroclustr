///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  Utils.cpp                                                     Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "Utils.h"

bool utils::load_csv(const std::string& filename, size_t& data_size, size_t& data_dimensions, double*& data)
{
    data = nullptr;
    data_size = 0;
    data_dimensions = 0;

    std::ifstream file_stream(filename, std::ios::in);
    if (!file_stream.is_open())
    {
        throw std::runtime_error("Could not open CSV input file: " + filename);
    }

    std::string line;
    std::string datum;
    size_t data_capacity = 100;

    try
    {
        while (std::getline(file_stream, line))
        {
            if (line.empty()) continue;

            if (data_size == 0)
            {
                std::vector<double> first_data_point;
                std::stringstream line_stream(line);
                while (std::getline(line_stream, datum, ','))
                {
                    first_data_point.push_back(std::stod(datum));
                }
                data_dimensions = first_data_point.size();
                if (data_dimensions == 0)
                {
                    throw std::runtime_error("CSV input file has 0 columns: " + filename);
                }
                data = new double[data_capacity * data_dimensions];
                std::copy(first_data_point.begin(), first_data_point.end(), data);
                data_size = 1;
                continue;
            }

            if (data_size == data_capacity)
            {
                data_capacity = resize_array<double>(data, data_dimensions, data_capacity, 2 * data_capacity);
            }

            std::stringstream line_stream(line);
            size_t datum_count = 0;
            while (std::getline(line_stream, datum, ','))
            {
                if (datum_count < data_dimensions)
                {
                    data[data_size * data_dimensions + datum_count] = std::stod(datum);
                }
                datum_count++;
            }
            data_size++;
        }
    }
    catch (...)
    {
        delete[] data;
        data = nullptr;
        data_size = 0;
        data_dimensions = 0;
        throw;
    }

    return data_size > 0;
}

bool utils::load_binary(const std::string& filename, size_t* data_size, size_t* data_dimensions, double*& data)
{
    data = nullptr;
    *data_size = 0;
    *data_dimensions = 0;

    std::ifstream input_stream(filename, std::ios::in | std::ios::binary);
    if (!input_stream.is_open())
    {
        throw std::runtime_error("Could not open binary input file: " + filename);
    }

    input_stream.read(reinterpret_cast<char*>(data_size), sizeof(size_t));
    input_stream.read(reinterpret_cast<char*>(data_dimensions), sizeof(size_t));
    if (!input_stream.good())
    {
        throw std::runtime_error("Failed reading binary header from: " + filename);
    }

    const size_t total = (*data_size) * (*data_dimensions);
    data = new double[total];
    input_stream.read(reinterpret_cast<char*>(data), static_cast<std::streamsize>(total * sizeof(double)));
    if (!input_stream.good())
    {
        delete[] data;
        data = nullptr;
        *data_size = 0;
        *data_dimensions = 0;
        throw std::runtime_error("Failed reading binary payload from: " + filename);
    }

    return true;
}

void utils::write_data_to_binary(const std::string& output_file, size_t data_size, size_t data_dimensions, const double* data)
{
    std::ofstream output_stream(output_file, std::ios::out | std::ios::binary | std::ios::trunc);
    if (!output_stream.is_open())
    {
        throw std::runtime_error("Could not open binary output file: " + output_file);
    }

    output_stream.write(reinterpret_cast<const char*>(&data_size), sizeof(size_t));
    output_stream.write(reinterpret_cast<const char*>(&data_dimensions), sizeof(size_t));
    output_stream.write(reinterpret_cast<const char*>(data),
                        static_cast<std::streamsize>(data_size * data_dimensions * sizeof(double)));
}

void utils::write_data_to_csv(const std::string& output_file, size_t data_size, size_t data_dimensions, const double* data)
{
    std::ofstream output_stream(output_file, std::ios::out | std::ios::trunc);
    if (!output_stream.is_open())
    {
        throw std::runtime_error("Could not open CSV output file: " + output_file);
    }

    for (size_t i = 0; i < data_size; i++)
    {
        for (size_t j = 0; j < data_dimensions; j++)
        {
            output_stream << data[i * data_dimensions + j];
            if (j + 1 < data_dimensions)
            {
                output_stream << ",";
            }
        }
        output_stream << "\n";
    }
}

void utils::write_binary_from_csv(const std::string& input_filename, const std::string& output_filename)
{
    size_t data_size = 0;
    size_t data_dimensions = 0;
    double* data = nullptr;
    const bool data_loaded = load_csv(input_filename, data_size, data_dimensions, data);
    if (!data_loaded)
    {
        delete[] data;
        throw std::runtime_error("Failed to load CSV file for binary conversion: " + input_filename);
    }
    try
    {
        write_data_to_binary(output_filename, data_size, data_dimensions, data);
    }
    catch (...)
    {
        delete[] data;
        throw;
    }
    delete[] data;
}

void utils::write_spheres_to_bin(const Sphere* spheres, size_t num_spheres, const std::string& output_file)
{
    std::ofstream output_stream(output_file, std::ios::out | std::ios::binary | std::ios::trunc);
    if (!output_stream.is_open())
    {
        throw std::runtime_error("Could not open sphere binary output file: " + output_file);
    }

    output_stream.write(reinterpret_cast<const char*>(&num_spheres), sizeof(size_t));
    for (size_t i = 0; i < num_spheres; i++)
    {
        output_stream.write(reinterpret_cast<const char*>(&(spheres[i].sphere_index)), sizeof(size_t));
        output_stream.write(reinterpret_cast<const char*>(&(spheres[i].data_index)), sizeof(size_t));
        output_stream.write(reinterpret_cast<const char*>(&(spheres[i].count)), sizeof(size_t));
        if (spheres[i].count > 0 && spheres[i].indices != nullptr)
        {
            output_stream.write(reinterpret_cast<const char*>(spheres[i].indices),
                                static_cast<std::streamsize>(spheres[i].count * sizeof(size_t)));
        }
    }
}

void utils::load_spheres(const std::string& input_file, Sphere*& spheres, size_t& num_spheres)
{
    spheres = nullptr;
    num_spheres = 0;

    std::ifstream input_stream(input_file, std::ios::in | std::ios::binary);
    if (!input_stream.is_open())
    {
        throw std::runtime_error("Could not open spheres binary file: " + input_file);
    }

    input_stream.read(reinterpret_cast<char*>(&num_spheres), sizeof(size_t));
    if (!input_stream.good())
    {
        num_spheres = 0;
        throw std::runtime_error("Failed reading sphere count from: " + input_file);
    }

    spheres = new Sphere[num_spheres]();
    size_t loaded = 0;
    try
    {
        for (size_t i = 0; i < num_spheres; i++)
        {
            input_stream.read(reinterpret_cast<char*>(&(spheres[i].sphere_index)), sizeof(size_t));
            input_stream.read(reinterpret_cast<char*>(&(spheres[i].data_index)), sizeof(size_t));
            input_stream.read(reinterpret_cast<char*>(&(spheres[i].count)), sizeof(size_t));
            if (!input_stream.good())
            {
                throw std::runtime_error("Truncated sphere header in: " + input_file);
            }

            if (spheres[i].count > 0)
            {
                spheres[i].indices = new size_t[spheres[i].count];
                input_stream.read(reinterpret_cast<char*>(spheres[i].indices),
                                  static_cast<std::streamsize>(spheres[i].count * sizeof(size_t)));
                if (!input_stream.good())
                {
                    delete[] spheres[i].indices;
                    spheres[i].indices = nullptr;
                    throw std::runtime_error("Truncated sphere indices in: " + input_file);
                }
            }
            loaded = i + 1;
        }
    }
    catch (...)
    {
        for (size_t j = 0; j < loaded; j++)
        {
            delete[] spheres[j].indices;
        }
        delete[] spheres;
        spheres = nullptr;
        num_spheres = 0;
        throw;
    }
}
