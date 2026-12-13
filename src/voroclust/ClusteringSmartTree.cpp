///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ClusteringSmartTree.cpp                                       Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "ClusteringSmartTree.h"

ClusteringSmartTree::ClusteringSmartTree()
{
    init_memory();
}

ClusteringSmartTree::ClusteringSmartTree(size_t num_dim)
{
    init_memory();
    reset_tree(num_dim);
}

ClusteringSmartTree::~ClusteringSmartTree()
{
    clear_memory();
}

bool ClusteringSmartTree::init_from_binary(const std::string& filename)
{
    std::ifstream input_stream(filename, std::ios::in | std::ios::binary);
    if (!input_stream.is_open())
    {
        voroclust_rt::warn("Could not open ClusteringSmartTree file: " + filename);
        return false;
    }

    clear_memory();

    input_stream.read(reinterpret_cast<char*>(&_num_points), sizeof(size_t));
    input_stream.read(reinterpret_cast<char*>(&_num_dim), sizeof(size_t));
    input_stream.read(reinterpret_cast<char*>(&_num_features), sizeof(size_t));
    if (!input_stream.good())
    {
        clear_memory();
        return false;
    }

    _points_cap = _num_points;
    if (_num_points > 0)
    {
        _points = new double[_num_features * _num_points];
        _tree_left = new size_t[_num_points];
        _tree_right = new size_t[_num_points];
        _point_old_index = new size_t[_num_points];
        _point_new_index = new size_t[_num_points];
    }

    input_stream.read(reinterpret_cast<char*>(&_tree_origin), sizeof(size_t));
    input_stream.read(reinterpret_cast<char*>(&_tree_height), sizeof(size_t));

    if (_num_points > 0)
    {
        input_stream.read(reinterpret_cast<char*>(_points),
                          static_cast<std::streamsize>(_num_features * _num_points * sizeof(double)));
        input_stream.read(reinterpret_cast<char*>(_tree_left),
                          static_cast<std::streamsize>(_num_points * sizeof(size_t)));
        input_stream.read(reinterpret_cast<char*>(_tree_right),
                          static_cast<std::streamsize>(_num_points * sizeof(size_t)));
        input_stream.read(reinterpret_cast<char*>(_point_old_index),
                          static_cast<std::streamsize>(_num_points * sizeof(size_t)));
        input_stream.read(reinterpret_cast<char*>(_point_new_index),
                          static_cast<std::streamsize>(_num_points * sizeof(size_t)));
    }

    if (!input_stream.good())
    {
        clear_memory();
        return false;
    }

    return true;
}

void ClusteringSmartTree::write_tree_to_binary(const std::string& filename) const
{
    std::ofstream output_stream(filename, std::ios::out | std::ios::binary | std::ios::trunc);
    if (!output_stream.is_open())
    {
        throw std::runtime_error("Could not open ClusteringSmartTree output file: " + filename);
    }

    output_stream.write(reinterpret_cast<const char*>(&_num_points), sizeof(size_t));
    output_stream.write(reinterpret_cast<const char*>(&_num_dim), sizeof(size_t));
    output_stream.write(reinterpret_cast<const char*>(&_num_features), sizeof(size_t));
    output_stream.write(reinterpret_cast<const char*>(&_tree_origin), sizeof(size_t));
    output_stream.write(reinterpret_cast<const char*>(&_tree_height), sizeof(size_t));

    if (_num_points > 0)
    {
        output_stream.write(reinterpret_cast<const char*>(_points),
                            static_cast<std::streamsize>(_num_features * _num_points * sizeof(double)));
        output_stream.write(reinterpret_cast<const char*>(_tree_left),
                            static_cast<std::streamsize>(_num_points * sizeof(size_t)));
        output_stream.write(reinterpret_cast<const char*>(_tree_right),
                            static_cast<std::streamsize>(_num_points * sizeof(size_t)));
        output_stream.write(reinterpret_cast<const char*>(_point_old_index),
                            static_cast<std::streamsize>(_num_points * sizeof(size_t)));
        output_stream.write(reinterpret_cast<const char*>(_point_new_index),
                            static_cast<std::streamsize>(_num_points * sizeof(size_t)));
    }
}

int ClusteringSmartTree::init_memory()
{
    _points_cap = 0;
    _num_points = 0;
    _num_dim = 0;
    _num_features = 0;
    _tree_origin = SIZE_MAX;
    _tree_height = 0;
    _points = nullptr;
    _tree_left = nullptr;
    _tree_right = nullptr;
    _point_old_index = nullptr;
    _point_new_index = nullptr;
    return 0;
}

int ClusteringSmartTree::clear_memory()
{
    delete[] _points;
    delete[] _tree_left;
    delete[] _tree_right;
    delete[] _point_old_index;
    delete[] _point_new_index;
    init_memory();
    return 0;
}

int ClusteringSmartTree::reset_tree(size_t num_dim)
{
    clear_memory();

    _num_dim = num_dim;
    _num_features = num_dim;

    _points_cap = 100;
    _points = new double[_points_cap * _num_features];
    _tree_left = new size_t[_points_cap];
    _tree_right = new size_t[_points_cap];
    _point_new_index = new size_t[_points_cap];
    _point_old_index = new size_t[_points_cap];
    return 0;
}

int ClusteringSmartTree::save_tree_csv(const std::string& file_name) const
{
    std::ofstream file(file_name.c_str(), std::ios::out | std::ios::trunc);
    if (!file.is_open())
    {
        throw std::runtime_error("Could not open tree CSV output file: " + file_name);
    }

    const size_t num_dim = _num_dim;
    if (num_dim == 0) return 0;

    file << "x1 coord";
    for (size_t idim = 1; idim < num_dim; idim++) file << ",x" << (idim + 1) << "coord";
    file << "\n";

    for (size_t i = 0; i < _num_points; i++)
    {
        const size_t index = _point_new_index[i];
        file << std::setprecision(16) << _points[index * num_dim];
        for (size_t idim = 1; idim < num_dim; idim++)
        {
            file << "," << _points[index * num_dim + idim];
        }
        file << "\n";
    }
    return 0;
}

int ClusteringSmartTree::get_tree_point(size_t point_index, double* point) const
{
    if (point_index >= _num_points)
    {
        throw std::out_of_range("ClusteringSmartTree::get_tree_point index out of range.");
    }
    const size_t point_new_index = _point_new_index[point_index];
    for (size_t ifeature = 0; ifeature < _num_features; ifeature++)
    {
        point[ifeature] = _points[point_new_index * _num_features + ifeature];
    }
    return 0;
}

int ClusteringSmartTree::set_points(size_t num_points, size_t num_dim, const double* points)
{
    if (_points_cap > 0)
    {
        clear_memory();
    }

    _num_dim = num_dim;
    _num_features = num_dim;

    if (num_points == 0)
    {
        return 0;
    }

    _points_cap = num_points;
    _num_points = num_points;
    _points = new double[_points_cap * _num_features];
    _tree_left = new size_t[_points_cap];
    _tree_right = new size_t[_points_cap];
    _point_new_index = new size_t[_points_cap];
    _point_old_index = new size_t[_points_cap];

    std::copy(points, points + (num_points * _num_features), _points);

    for (size_t iseed = 0; iseed < _num_points; iseed++)
    {
        _tree_left[iseed] = iseed;
        _tree_right[iseed] = iseed;
        _point_old_index[iseed] = iseed;
        _point_new_index[iseed] = iseed;
    }

    build_balanced_kd_tree();
    return 0;
}

int ClusteringSmartTree::add_point(const double* pnt, double balance_factor)
{
    if (_num_features == 0)
    {
        throw std::runtime_error("ClusteringSmartTree: number of features is zero.");
    }

    if (_num_points == _points_cap)
    {
        _points_cap = (_points_cap == 0) ? 100 : (_points_cap * 2);
        double* tmp_points = new double[_points_cap * _num_features];
        size_t* tmp_tree_left = new size_t[_points_cap];
        size_t* tmp_tree_right = new size_t[_points_cap];
        size_t* tmp_point_new_index = new size_t[_points_cap];
        size_t* tmp_point_old_index = new size_t[_points_cap];

        if (_num_points > 0)
        {
            std::copy(_points, _points + (_num_points * _num_features), tmp_points);
            std::copy(_tree_left, _tree_left + _num_points, tmp_tree_left);
            std::copy(_tree_right, _tree_right + _num_points, tmp_tree_right);
            std::copy(_point_new_index, _point_new_index + _num_points, tmp_point_new_index);
            std::copy(_point_old_index, _point_old_index + _num_points, tmp_point_old_index);
        }

        delete[] _points; _points = tmp_points;
        delete[] _tree_left; _tree_left = tmp_tree_left;
        delete[] _tree_right; _tree_right = tmp_tree_right;
        delete[] _point_new_index; _point_new_index = tmp_point_new_index;
        delete[] _point_old_index; _point_old_index = tmp_point_old_index;
    }

    std::copy(pnt, pnt + _num_features, _points + (_num_points * _num_features));

    _tree_left[_num_points] = _num_points;
    _tree_right[_num_points] = _num_points;
    _point_new_index[_num_points] = _num_points;
    _point_old_index[_num_points] = _num_points;

    _num_points++;

    kd_tree_add_point(_num_points - 1);

    if (balance_factor > 0.0 &&
        static_cast<double>(_tree_height) > balance_factor * std::ceil(std::log2(static_cast<double>(_num_points) + 1.0)))
    {
        build_balanced_kd_tree();
    }

    return 0;
}

int ClusteringSmartTree::add_points(size_t num_points, const double* pnts, double balance_factor)
{
    if (_num_features == 0)
    {
        throw std::runtime_error("ClusteringSmartTree: number of features is zero.");
    }
    if (num_points == 0)
    {
        return 0;
    }

    if (_num_points + num_points >= _points_cap)
    {
        if (_points_cap == 0) _points_cap = 100;
        while (_num_points + num_points >= _points_cap) _points_cap *= 2;

        double* tmp_points = new double[_points_cap * _num_features];
        size_t* tmp_tree_left = new size_t[_points_cap];
        size_t* tmp_tree_right = new size_t[_points_cap];
        size_t* tmp_point_new_index = new size_t[_points_cap];
        size_t* tmp_point_old_index = new size_t[_points_cap];

        if (_num_points > 0)
        {
            std::copy(_points, _points + (_num_points * _num_features), tmp_points);
            std::copy(_tree_left, _tree_left + _num_points, tmp_tree_left);
            std::copy(_tree_right, _tree_right + _num_points, tmp_tree_right);
            std::copy(_point_new_index, _point_new_index + _num_points, tmp_point_new_index);
            std::copy(_point_old_index, _point_old_index + _num_points, tmp_point_old_index);
        }

        delete[] _points; _points = tmp_points;
        delete[] _tree_left; _tree_left = tmp_tree_left;
        delete[] _tree_right; _tree_right = tmp_tree_right;
        delete[] _point_new_index; _point_new_index = tmp_point_new_index;
        delete[] _point_old_index; _point_old_index = tmp_point_old_index;
    }

    std::copy(pnts, pnts + (num_points * _num_features), _points + (_num_points * _num_features));

    for (size_t ipnt = 0; ipnt < num_points; ipnt++)
    {
        const size_t idx = _num_points + ipnt;
        _tree_left[idx] = idx;
        _tree_right[idx] = idx;
        _point_new_index[idx] = idx;
        _point_old_index[idx] = idx;
    }

    _num_points += num_points;
    for (size_t ipnt = 0; ipnt < num_points; ipnt++)
    {
        kd_tree_add_point(_num_points - num_points + ipnt);
    }

    if (balance_factor > 0.0 &&
        static_cast<double>(_tree_height) > balance_factor * std::ceil(std::log2(static_cast<double>(_num_points) + 1.0)))
    {
        build_balanced_kd_tree();
    }
    return 0;
}

int ClusteringSmartTree::build_balanced_kd_tree()
{
    if (_num_points == 0)
    {
        _tree_origin = SIZE_MAX;
        _tree_height = 0;
        return 0;
    }

    restore_original_order();

    std::vector<size_t> tree_nodes_sorted(_num_points);
    for (size_t i = 0; i < _num_points; i++) tree_nodes_sorted[i] = i;

    for (size_t iseed = 0; iseed < _num_points; iseed++)
    {
        _tree_left[iseed] = iseed;
        _tree_right[iseed] = iseed;
    }
    _tree_origin = SIZE_MAX;
    _tree_height = 0;

    const size_t target_pos = _num_points / 2;
    kd_tree_balance_quicksort(target_pos, 0, _num_points - 1, 0, tree_nodes_sorted.data());

    re_enumerate_points_for_better_memory_access();
    return 0;
}

int ClusteringSmartTree::get_closest_tree_point(const double* x, size_t& closest_tree_point, double& closest_distance) const
{
    closest_tree_point = SIZE_MAX;
    closest_distance = DBL_MAX;
    if (_num_points == 0 || _tree_origin == SIZE_MAX) return 1;

    double closest_distance_sq = DBL_MAX;
    size_t num_nodes_visited = 0;
    kd_tree_get_closest_seed(x, 0, _tree_origin, closest_tree_point, closest_distance_sq, num_nodes_visited);
    closest_distance = std::sqrt(closest_distance_sq);
    return 0;
}

int ClusteringSmartTree::get_tree_points_in_sphere(const double* x, double r, size_t& num_points_in_sphere, size_t*& points_in_sphere) const
{
    num_points_in_sphere = 0;
    points_in_sphere = nullptr;
    if (_num_points == 0 || _tree_origin == SIZE_MAX) return 0;

    size_t capacity = 16;
    points_in_sphere = new size_t[capacity];
    kd_tree_get_seeds_in_sphere(x, r, r * r, 0, _tree_origin, num_points_in_sphere, points_in_sphere, capacity);
    if (num_points_in_sphere == 0)
    {
        delete[] points_in_sphere;
        points_in_sphere = nullptr;
    }
    return 0;
}

int ClusteringSmartTree::kd_tree_balance_quicksort(size_t target_pos, size_t left, size_t right, size_t active_dim, size_t* tree_nodes_sorted)
{
    kd_tree_quicksort_adjust_target_position(target_pos, left, right, active_dim, tree_nodes_sorted);
    kd_tree_add_point(tree_nodes_sorted[target_pos]);

    active_dim++;
    if (active_dim == _num_dim) active_dim = 0;

    if (target_pos + 1 < right)
    {
        kd_tree_balance_quicksort((target_pos + 1 + right) / 2, target_pos + 1, right, active_dim, tree_nodes_sorted);
    }
    else if (right > target_pos)
    {
        kd_tree_add_point(tree_nodes_sorted[right]);
    }

    if (target_pos > left + 1)
    {
        kd_tree_balance_quicksort((left + target_pos - 1) / 2, left, target_pos - 1, active_dim, tree_nodes_sorted);
    }
    else if (left < target_pos)
    {
        kd_tree_add_point(tree_nodes_sorted[left]);
    }
    return 0;
}

int ClusteringSmartTree::kd_tree_quicksort_adjust_target_position(size_t target_pos, size_t left, size_t right, size_t active_dim, size_t* tree_nodes_sorted)
{
    size_t i = left;
    size_t j = right;

    const size_t pivot_seed = tree_nodes_sorted[left + (right - left) / 2];
    const double pivot = _points[pivot_seed * _num_features + active_dim];

    while (i <= j)
    {
        while (_points[tree_nodes_sorted[i] * _num_features + active_dim] < pivot) i++;
        while (_points[tree_nodes_sorted[j] * _num_features + active_dim] > pivot) j--;

        if (i <= j)
        {
            std::swap(tree_nodes_sorted[i], tree_nodes_sorted[j]);
            i++;
            if (j > 0) j--;
        }
    }

    if (i < right && i <= target_pos && right >= target_pos)
    {
        kd_tree_quicksort_adjust_target_position(target_pos, i, right, active_dim, tree_nodes_sorted);
    }
    if (j > 0 && left < j && left <= target_pos && j >= target_pos)
    {
        kd_tree_quicksort_adjust_target_position(target_pos, left, j, active_dim, tree_nodes_sorted);
    }
    return 0;
}

int ClusteringSmartTree::kd_tree_add_point(size_t seed_index)
{
    if (_tree_origin == SIZE_MAX)
    {
        _tree_origin = seed_index;
        _tree_height = 1;
        return 0;
    }

    size_t parent_index = _tree_origin;
    size_t d_index = 0;
    size_t branch_height = 1;

    while (true)
    {
        if (_points[seed_index * _num_features + d_index] > _points[parent_index * _num_features + d_index])
        {
            if (_tree_right[parent_index] == parent_index)
            {
                _tree_right[parent_index] = seed_index;
                branch_height++;
                break;
            }
            parent_index = _tree_right[parent_index];
            branch_height++;
        }
        else
        {
            if (_tree_left[parent_index] == parent_index)
            {
                _tree_left[parent_index] = seed_index;
                branch_height++;
                break;
            }
            parent_index = _tree_left[parent_index];
            branch_height++;
        }

        d_index++;
        if (d_index == _num_dim) d_index = 0;
    }

    if (branch_height > _tree_height) _tree_height = branch_height;
    return 0;
}

int ClusteringSmartTree::re_enumerate_points_for_better_memory_access()
{
    if (_num_points == 0) return 0;

    double* points_sorted = new double[_points_cap * _num_features];
    size_t num_traversed = 0;
    kd_tree_get_nodes_order(_tree_origin, num_traversed, _point_old_index);

    for (size_t i = 0; i < _num_points; i++)
    {
        const size_t current_point = _point_old_index[i];
        _point_new_index[current_point] = i;
    }

    size_t* tree_right_sorted = new size_t[_points_cap];
    size_t* tree_left_sorted = new size_t[_points_cap];
    for (size_t i = 0; i < _num_points; i++)
    {
        const size_t current_point = _point_old_index[i];
        std::copy(_points + (current_point * _num_features),
                  _points + ((current_point + 1) * _num_features),
                  points_sorted + (i * _num_features));
        tree_right_sorted[i] = _point_new_index[_tree_right[current_point]];
        tree_left_sorted[i] = _point_new_index[_tree_left[current_point]];
    }

    _tree_origin = _point_new_index[_tree_origin];
    delete[] _tree_right; _tree_right = tree_right_sorted;
    delete[] _tree_left; _tree_left = tree_left_sorted;
    delete[] _points; _points = points_sorted;
    return 0;
}

int ClusteringSmartTree::restore_original_order()
{
    if (_num_points == 0) return 0;

    double* old_points = new double[_points_cap * _num_features];
    for (size_t ipnt = 0; ipnt < _num_points; ipnt++)
    {
        const size_t old_index = _point_old_index[ipnt];
        std::copy(_points + (ipnt * _num_features),
                  _points + ((ipnt + 1) * _num_features),
                  old_points + (old_index * _num_features));
    }
    for (size_t ipnt = 0; ipnt < _num_points; ipnt++)
    {
        _point_old_index[ipnt] = ipnt;
        _point_new_index[ipnt] = ipnt;
    }
    delete[] _points;
    _points = old_points;
    return 0;
}

int ClusteringSmartTree::kd_tree_get_nodes_order(size_t node_index, size_t& num_traversed, size_t* ordered_indices) const
{
    ordered_indices[num_traversed++] = node_index;
    if (_tree_right[node_index] != node_index)
    {
        kd_tree_get_nodes_order(_tree_right[node_index], num_traversed, ordered_indices);
    }
    if (_tree_left[node_index] != node_index)
    {
        kd_tree_get_nodes_order(_tree_left[node_index], num_traversed, ordered_indices);
    }
    return 0;
}

void ClusteringSmartTree::kd_tree_get_closest_seed(
    const double* x, size_t d_index, size_t node_index,
    size_t& closest_seed, double& closest_distance_sq,
    size_t& num_nodes_visited) const
{
    if (d_index == _num_dim) d_index = 0;

    const double* node_pt = &_points[node_index * _num_features];
    const double dst_sq = distance_squared(x, node_pt);

    num_nodes_visited++;
    if (dst_sq < closest_distance_sq)
    {
        closest_seed = _point_old_index[node_index];
        closest_distance_sq = dst_sq;
    }

    const double diff = x[d_index] - node_pt[d_index];
    const size_t next_dim = (d_index + 1 == _num_dim) ? 0 : (d_index + 1);
    const size_t right_child = _tree_right[node_index];
    const size_t left_child = _tree_left[node_index];

    if (diff > 0.0)
    {
        if (right_child != node_index)
        {
            kd_tree_get_closest_seed(x, next_dim, right_child, closest_seed, closest_distance_sq, num_nodes_visited);
        }
        if (left_child != node_index && (diff * diff) < closest_distance_sq)
        {
            kd_tree_get_closest_seed(x, next_dim, left_child, closest_seed, closest_distance_sq, num_nodes_visited);
        }
    }
    else
    {
        if (left_child != node_index)
        {
            kd_tree_get_closest_seed(x, next_dim, left_child, closest_seed, closest_distance_sq, num_nodes_visited);
        }
        if (right_child != node_index && (diff * diff) < closest_distance_sq)
        {
            kd_tree_get_closest_seed(x, next_dim, right_child, closest_seed, closest_distance_sq, num_nodes_visited);
        }
    }
}

void ClusteringSmartTree::kd_tree_get_seeds_in_sphere(
    const double* x, double r, double r2, size_t d_index, size_t node_index,
    size_t& num_points_in_sphere, size_t*& points_in_sphere, size_t& capacity) const
{
    if (d_index == _num_dim) d_index = 0;

    const double* node_pt = &_points[node_index * _num_features];
    const double dst_sq = distance_squared(node_pt, x);

    if (dst_sq < r2)
    {
        points_in_sphere[num_points_in_sphere++] = _point_old_index[node_index];

        if (num_points_in_sphere == capacity)
        {
            capacity *= 2;
            size_t* new_points = new size_t[capacity];
            std::copy(points_in_sphere, points_in_sphere + num_points_in_sphere, new_points);
            delete[] points_in_sphere;
            points_in_sphere = new_points;
        }
    }

    const double neighbor_min = x[d_index] - r;
    const double neighbor_max = x[d_index] + r;
    const size_t next_dim = (d_index + 1 == _num_dim) ? 0 : (d_index + 1);

    if (_tree_right[node_index] != node_index && neighbor_max > node_pt[d_index])
    {
        kd_tree_get_seeds_in_sphere(x, r, r2, next_dim, _tree_right[node_index], num_points_in_sphere, points_in_sphere, capacity);
    }

    if (_tree_left[node_index] != node_index && neighbor_min < node_pt[d_index])
    {
        kd_tree_get_seeds_in_sphere(x, r, r2, next_dim, _tree_left[node_index], num_points_in_sphere, points_in_sphere, capacity);
    }
}

double ClusteringSmartTree::distance_squared(const double* point1, const double* point2) const
{
    double distance2 = 0.0;
    for (size_t j = 0; j < _num_dim; j++)
    {
        const double dx = point1[j] - point2[j];
        distance2 += dx * dx;
    }
    return distance2;
}
