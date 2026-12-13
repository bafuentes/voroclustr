///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  ClusteringSmartTree.h                                         Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_SMART_TREE_H_
#define _VOROCLUST_SMART_TREE_H_

#include "ClusteringCommon.h"

class ClusteringSmartTree
{
public:
    ClusteringSmartTree();
    explicit ClusteringSmartTree(size_t num_dim);
    ~ClusteringSmartTree();

    ClusteringSmartTree(const ClusteringSmartTree&) = delete;
    ClusteringSmartTree& operator=(const ClusteringSmartTree&) = delete;

    enum point_cloud_type { surface, curve, corners, no_narrow_region };

    int clear_memory();
    int reset_tree(size_t num_dim);
    int save_tree_csv(const std::string& file_name) const;

    size_t get_num_tree_points() const { return _num_points; }
    size_t get_num_features() const { return _num_features; }
    size_t get_num_dimensions() const { return _num_dim; }
    size_t get_tree_height() const { return _tree_height; }

    int get_tree_point(size_t point_index, double* point) const;
    int set_points(size_t num_points, size_t num_dim, const double* points);
    int add_point(const double* pnt, double balance_factor = 1.5);
    int add_points(size_t num_points, const double* pnts, double balance_factor = 1.5);
    int build_balanced_kd_tree();

    int get_closest_tree_point(const double* x, size_t& closest_tree_point, double& closest_distance) const;
    int get_tree_points_in_sphere(const double* x, double r, size_t& num_points_in_sphere, size_t*& points_in_sphere) const;

    void write_tree_to_binary(const std::string& filename) const;
    bool init_from_binary(const std::string& filename);

private:
    int init_memory();

    int kd_tree_balance_quicksort(size_t target_pos, size_t left, size_t right, size_t active_dim, size_t* tree_nodes_sorted);
    int kd_tree_quicksort_adjust_target_position(size_t target_pos, size_t left, size_t right, size_t active_dim, size_t* tree_nodes_sorted);
    int kd_tree_add_point(size_t seed_index);

    int re_enumerate_points_for_better_memory_access();
    int restore_original_order();
    int kd_tree_get_nodes_order(size_t node_index, size_t& num_traversed, size_t* ordered_indices) const;

    void kd_tree_get_closest_seed(const double* x, size_t d_index, size_t node_index,
                                  size_t& closest_seed, double& closest_distance_sq,
                                  size_t& num_nodes_visited) const;

    void kd_tree_get_seeds_in_sphere(const double* x, double r, double r2, size_t d_index, size_t node_index,
                                     size_t& num_points_in_sphere, size_t*& points_in_sphere, size_t& capacity) const;

    double distance_squared(const double* point1, const double* point2) const;

private:
    size_t _num_points;
    size_t _points_cap;
    size_t _num_dim;
    size_t _num_features;

    double* _points;

    size_t _tree_origin;
    size_t _tree_height;
    size_t* _tree_right;
    size_t* _tree_left;

    size_t* _point_old_index;
    size_t* _point_new_index;
};

#endif // _VOROCLUST_SMART_TREE_H_
