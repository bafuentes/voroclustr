///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  SphereGraph.h                                                 Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_SPHERE_GRAPH_H_
#define _VOROCLUST_SPHERE_GRAPH_H_

#include "ClusteringCommon.h"
#include "Sphere.h"
#include "Utils.h"

class SphereGraph
{
public:
    SphereGraph();
    explicit SphereGraph(size_t initial_size);
    ~SphereGraph();

    SphereGraph(const SphereGraph&) = delete;
    SphereGraph& operator=(const SphereGraph&) = delete;

    void clear();
    void initialize(size_t initial_size);
    void initialize(const SphereGraph* input);

    void add_node(size_t node, size_t node_capacity);
    void connect_graph_nodes(size_t inode, size_t jnode);
    void connect_graph_nodes_directional(size_t inode, size_t jnode);
    bool is_connected(size_t inode, size_t jnode) const;

    void cluster_propagation(const Sphere* spheres, double detail_ceiling, double descent_limit);

    size_t get_capacity() const { return _graph_capacity; }
    size_t get_num_clusters() const { return _num_clusters; }
    const std::vector<size_t>& get_cluster_points() const { return _cluster_points; }
    const std::vector<uint8_t>& get_active_clusters() const { return _active_clusters; }

    void set_active_clusters(size_t max_clusters);
    void set_active_clusters(double noise_threshold);
    bool is_cluster_active(size_t cluster_id) const;

    std::vector<size_t> get_nodes_metadata_vec(size_t metadata_index) const;

    static constexpr size_t metadata_size = 5;
    enum metadata { CAPACITY, NUM_NEIGHBORS, VISITED, ENABLED, CLUSTER_ID };

    bool is_initialized;
    size_t** graph;
    size_t num_nodes;

private:
    static void copy_node(const size_t* input, size_t* output);
    void reset_for_propagation();

    size_t _graph_capacity;
    size_t _num_clusters;
    std::vector<size_t> _cluster_points;
    std::vector<uint8_t> _active_clusters;
};

#endif // _VOROCLUST_SPHERE_GRAPH_H_
