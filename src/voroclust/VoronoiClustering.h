///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  VoronoiClustering.h                                           Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#ifndef _VOROCLUST_H_
#define _VOROCLUST_H_

#include "ClusteringRandomSampler.h"
#include "ClusteringSmartTree.h"
#include "ClusteringTimer.h"
#include "Configuration.h"
#include "Sphere.h"
#include "SphereGraph.h"
#include "ThreadPool.h"
#include "Utils.h"

class VoronoiClustering
{
public:
    enum class TreeMode { Auto = -1, Disabled = 0, Enabled = 1 };

    VoronoiClustering(const std::string& input_filename,
                      double radius,
                      double detail_ceiling,
                      double descent_limit,
                      int num_threads,
                      const std::string& tree_input_filename = "",
                      TreeMode tree_mode = TreeMode::Auto,
                      bool verbose = false);

    VoronoiClustering(double* data,
                      size_t data_size,
                      size_t data_dimensions,
                      double radius,
                      double detail_ceiling,
                      double descent_limit,
                      int* data_labels,
                      int num_threads,
                      const std::string& tree_input_filename = "",
                      TreeMode tree_mode = TreeMode::Auto,
                      bool verbose = false);

    ~VoronoiClustering();

    VoronoiClustering(const VoronoiClustering&) = delete;
    VoronoiClustering& operator=(const VoronoiClustering&) = delete;

    // Full end-to-end clustering execution (Stages 1-5)
    void execute(int fixed_seed = -1);

    // Modular Stages 1-3 (sphere cover + interior counts + sphere graph)
    void build_sphere_cover(int fixed_seed = -1);

    // Modular Stage 4-5 re-propagation on an existing sphere graph
    void repropagate(double detail_ceiling, double descent_limit);

    // Post-processing / Voronoi labeling (mutually exclusive modes)
    void label_by_max_clusters(size_t max_clusters);
    void label_noise(double noise_threshold);

    // Out-of-sample / out-of-core Voronoi nearest-sphere classification
    void predict_chunk(const double* query_data,
                       size_t n_points,
                       int* out_labels,
                       double* out_distances = nullptr,
                       double max_dist = -1.0,
                       int num_threads = 0) const;

    // Read-only accessors
    const Sphere* get_spheres() const { return _spheres; }
    size_t get_num_spheres() const { return _num_spheres; }
    const SphereGraph& get_sphere_graph() const { return _sphere_graph; }
    std::vector<size_t> get_graph_metadata(size_t metadata_index) const { return _sphere_graph.get_nodes_metadata_vec(metadata_index); }
    size_t get_data_size() const { return _data_size; }
    size_t get_data_dimensions() const { return _data_dimensions; }
    const Configuration& get_config() const { return _cfg; }
    bool is_voronoi_ready() const { return _voronoi_ready; }
    const std::vector<size_t>& get_voronoi_sphere_indices() const { return _voronoi_sphere_indices; }
    const std::vector<int>& get_voronoi_labels() const { return _voronoi_labels; }

    // Binary persistence helpers
    void write_spheres_to_bin(const std::string& output_file) const;
    void load_spheres(const std::string& input_file);
    void write_data_tree_to_bin(const std::string& output_file) const;
    void write_labels(const std::string& output_folder, bool include_data = false) const;

private:
    void resolve_thread_count();
    void resolve_tree_mode(TreeMode tree_mode);
    void init_data_tree(const std::string& tree_input_filename);
    void log_msg(const std::string& msg) const;

    void generate_sphere_cover(const size_t* active_pool, size_t active_pool_size);
    void generate_sphere_cover_parallel(const size_t* active_pool, size_t start_index);

    static void is_valid_sphere(const double* data,
                                const size_t* batch_indices,
                                size_t num_points,
                                const Sphere* spheres,
                                size_t num_spheres,
                                double radius2,
                                size_t data_dimensions,
                                uint8_t* results);

    size_t make_batch(const size_t* active_pool, size_t start_index, size_t* batch_indices, size_t max_batch_size) const;
    void add_batch_to_spheres(const size_t* batch_indices, uint8_t* batch_validity, size_t batch_size);

    double distance_squared(const double* point1, const double* point2) const;
    void reset_spheres();
    void label_remaining(bool active_clusters_only);

    Configuration _cfg;
    std::string _input_filename;

    double* _data;
    size_t _data_size;
    size_t _data_dimensions;
    ClusteringSmartTree _data_tree;
    int* _data_labels;

    Sphere* _spheres;
    size_t _num_spheres;
    size_t _spheres_capacity;

    SphereGraph _sphere_graph;
    double* _sphere_coordinates;
    bool _external_allocation;

    // Cached Voronoi predictor over currently active/enabled sphere centers
    ClusteringSmartTree _voronoi_tree;
    std::vector<size_t> _voronoi_sphere_indices;
    std::vector<int> _voronoi_labels;
    bool _voronoi_ready;
};

#endif // _VOROCLUST_H_
