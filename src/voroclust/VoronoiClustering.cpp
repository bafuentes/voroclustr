///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  VoronoiClustering.cpp                                         Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "VoronoiClustering.h"

namespace {
bool has_suffix(const std::string& str, const std::string& suffix)
{
    return str.size() >= suffix.size() &&
           str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0;
}
} // namespace

void VoronoiClustering::resolve_thread_count()
{
#if defined(USE_OPEN_MP)
    if (_cfg.num_threads < 1)
    {
        _cfg.num_threads = omp_get_num_procs();
    }
#else
    if (_cfg.num_threads < 1)
    {
        _cfg.num_threads = 1;
    }
#endif
}

void VoronoiClustering::resolve_tree_mode(TreeMode tree_mode)
{
    if (tree_mode == TreeMode::Disabled)
    {
        _cfg.use_data_tree = false;
    }
    else if (tree_mode == TreeMode::Enabled)
    {
        _cfg.use_data_tree = true;
    }
    else
    {
        _cfg.use_data_tree = (_data_dimensions <= 100);
    }
}

void VoronoiClustering::log_msg(const std::string& msg) const
{
    if (_cfg.verbose)
    {
        voroclust_rt::log(msg);
    }
}

void VoronoiClustering::init_data_tree(const std::string& tree_input_filename)
{
    if (!_cfg.use_data_tree || _data_size == 0)
    {
        return;
    }

    ClusteringTimer timer;
    if (!tree_input_filename.empty())
    {
        const bool success = _data_tree.init_from_binary(tree_input_filename);
        if (success)
        {
            std::ostringstream oss;
            oss << "k-d tree loaded from file in " << timer.report_timing() << " s";
            log_msg(oss.str());
            return;
        }
    }

    _data_tree.set_points(_data_size, _data_dimensions, _data);
    std::ostringstream oss;
    oss << "k-d tree constructed in " << timer.report_timing() << " s";
    log_msg(oss.str());
}

VoronoiClustering::VoronoiClustering(
    const std::string& input_filename,
    double radius,
    double detail_ceiling,
    double descent_limit,
    int num_threads,
    const std::string& tree_input_filename,
    TreeMode tree_mode,
    bool verbose)
    : _cfg{radius, radius * radius, detail_ceiling, descent_limit, 0, 0.0, true, num_threads, verbose},
      _input_filename(input_filename),
      _data(nullptr),
      _data_size(0),
      _data_dimensions(0),
      _data_tree(),
      _data_labels(nullptr),
      _spheres(nullptr),
      _num_spheres(0),
      _spheres_capacity(0),
      _sphere_graph(),
      _sphere_coordinates(nullptr),
      _external_allocation(false),
      _voronoi_tree(),
      _voronoi_sphere_indices(),
      _voronoi_labels(),
      _voronoi_ready(false)
{
    if (radius <= 0.0) throw std::invalid_argument("radius must be strictly positive.");
    if (detail_ceiling < 0.0 || descent_limit < 0.0)
    {
        throw std::invalid_argument("detail_ceiling and descent_limit must be non-negative.");
    }

    resolve_thread_count();
    ClusteringTimer timer;

    if (has_suffix(input_filename, ".csv"))
    {
        utils::load_csv(_input_filename, _data_size, _data_dimensions, _data);
    }
    else if (has_suffix(input_filename, ".bin"))
    {
        utils::load_binary(_input_filename, &_data_size, &_data_dimensions, _data);
    }
    else
    {
        throw std::invalid_argument("Input file must have .csv or .bin extension: " + input_filename);
    }

    {
        std::ostringstream oss;
        oss << "Data loaded (" << _data_size << " x " << _data_dimensions << ") in "
            << timer.report_timing() << " s";
        log_msg(oss.str());
    }

    resolve_tree_mode(tree_mode);
    init_data_tree(tree_input_filename);

    _data_labels = new int[_data_size]();
}

VoronoiClustering::VoronoiClustering(
    double* data,
    size_t data_size,
    size_t data_dimensions,
    double radius,
    double detail_ceiling,
    double descent_limit,
    int* data_labels,
    int num_threads,
    const std::string& tree_input_filename,
    TreeMode tree_mode,
    bool verbose)
    : _cfg{radius, radius * radius, detail_ceiling, descent_limit, 0, 0.0, true, num_threads, verbose},
      _input_filename(""),
      _data(data),
      _data_size(data_size),
      _data_dimensions(data_dimensions),
      _data_tree(),
      _data_labels(data_labels),
      _spheres(nullptr),
      _num_spheres(0),
      _spheres_capacity(0),
      _sphere_graph(),
      _sphere_coordinates(nullptr),
      _external_allocation(true),
      _voronoi_tree(),
      _voronoi_sphere_indices(),
      _voronoi_labels(),
      _voronoi_ready(false)
{
    if (radius <= 0.0) throw std::invalid_argument("radius must be strictly positive.");
    if (detail_ceiling < 0.0 || descent_limit < 0.0)
    {
        throw std::invalid_argument("detail_ceiling and descent_limit must be non-negative.");
    }
    if (data_size > 0 && (data == nullptr || data_labels == nullptr || data_dimensions == 0))
    {
        throw std::invalid_argument("Invalid external data or label buffer.");
    }

    resolve_thread_count();
    resolve_tree_mode(tree_mode);
    init_data_tree(tree_input_filename);
}

VoronoiClustering::~VoronoiClustering()
{
    if (!_external_allocation)
    {
        delete[] _data;
        delete[] _data_labels;
    }
    reset_spheres();
}

void VoronoiClustering::reset_spheres()
{
    if (_spheres != nullptr)
    {
        for (size_t i = 0; i < _num_spheres; i++)
        {
            delete[] _spheres[i].indices;
        }
        delete[] _spheres;
        _spheres = nullptr;
    }
    delete[] _sphere_coordinates;
    _sphere_coordinates = nullptr;
    _num_spheres = 0;
    _spheres_capacity = 0;
}

void VoronoiClustering::build_sphere_cover(int fixed_seed)
{
    if (_data_size == 0)
    {
        throw std::runtime_error("VoronoiClustering: cannot build sphere cover on empty dataset.");
    }

    ClusteringTimer timer;

    if (_num_spheres == 0)
    {
        std::vector<size_t> active_pool(_data_size);
        for (size_t i = 0; i < _data_size; i++)
        {
            active_pool[i] = i;
        }

        unsigned long seed = static_cast<unsigned long>(std::time(nullptr));
        if (fixed_seed > 0)
        {
            seed = static_cast<unsigned long>(fixed_seed);
        }

        ClusteringRandomSampler rsampler(static_cast<int>(seed));

        for (size_t i = 0; i < _data_size; i++)
        {
            size_t j = static_cast<size_t>(rsampler.generate_uniform_random_number() * static_cast<double>(_data_size));
            if (j >= _data_size) j = _data_size - 1;
            std::swap(active_pool[i], active_pool[j]);
        }

        voroclust_rt::check_interrupt();

        reset_spheres();
        _spheres_capacity = 128;
        _spheres = new Sphere[_spheres_capacity]();
        if (!_cfg.use_data_tree)
        {
            _sphere_coordinates = new double[_spheres_capacity * _data_dimensions];
        }

        size_t initial_run_size = (100 < _data_size) ? 100 : _data_size;
        if (_cfg.num_threads < 2)
        {
            initial_run_size = _data_size;
        }

        generate_sphere_cover(active_pool.data(), initial_run_size);
        if (initial_run_size < _data_size)
        {
            generate_sphere_cover_parallel(active_pool.data(), initial_run_size);
        }

        {
            std::ostringstream oss;
            oss << _num_spheres << " spheres selected in " << timer.report_timing() << " s";
            log_msg(oss.str());
        }
        timer.reset_timer();
        voroclust_rt::check_interrupt();

        if (_cfg.use_data_tree)
        {
#if defined(USE_OPEN_MP)
#pragma omp parallel for num_threads(_cfg.num_threads) schedule(dynamic, 16)
#endif
            for (std::ptrdiff_t i = 0; i < static_cast<std::ptrdiff_t>(_num_spheres); i++)
            {
                const size_t si = static_cast<size_t>(i);
                _data_tree.get_tree_points_in_sphere(
                    &_data[_spheres[si].data_index * _data_dimensions],
                    _cfg.radius,
                    _spheres[si].count,
                    _spheres[si].indices);
            }
        }
        else
        {
            // Lock-free sphere-parallel interior counting (eliminates critical-section contention)
#if defined(USE_OPEN_MP)
#pragma omp parallel for num_threads(_cfg.num_threads) schedule(dynamic, 16)
#endif
            for (std::ptrdiff_t j = 0; j < static_cast<std::ptrdiff_t>(_num_spheres); j++)
            {
                const size_t sj = static_cast<size_t>(j);
                const double* center = &_sphere_coordinates[sj * _data_dimensions];
                std::vector<size_t> local_indices;
                local_indices.reserve(64);

                for (size_t i = 0; i < _data_size; i++)
                {
                    if (distance_squared(&_data[i * _data_dimensions], center) < _cfg.radius2)
                    {
                        local_indices.push_back(i);
                    }
                }

                _spheres[sj].count = local_indices.size();
                if (!local_indices.empty())
                {
                    _spheres[sj].indices = new size_t[local_indices.size()];
                    std::copy(local_indices.begin(), local_indices.end(), _spheres[sj].indices);
                }
                else
                {
                    _spheres[sj].indices = nullptr;
                }
            }
        }

        {
            std::ostringstream oss;
            oss << "Interior points counted in " << timer.report_timing() << " s";
            log_msg(oss.str());
        }
        timer.reset_timer();
        voroclust_rt::check_interrupt();

        std::stable_sort(_spheres, _spheres + _num_spheres,
            [](const Sphere& s1, const Sphere& s2) {
                return s1.count > s2.count;
            });
    }
    else
    {
        std::ostringstream oss;
        oss << _num_spheres << " preloaded spheres detected; skipping sphere cover selection.";
        log_msg(oss.str());
    }

    // Build sphere connectivity graph (edges for center distance < 2 * radius)
    _sphere_graph.initialize(_num_spheres);
    for (size_t i = 0; i < _num_spheres; i++)
    {
        _sphere_graph.add_node(i, 10);
    }

    std::vector<std::vector<size_t>> upper_adj(_num_spheres);
    const double four_r2 = 4.0 * _cfg.radius2;

#if defined(USE_OPEN_MP)
#pragma omp parallel for num_threads(_cfg.num_threads) schedule(dynamic, 16)
#endif
    for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(_num_spheres); ii++)
    {
        const size_t i = static_cast<size_t>(ii);
        const double* ci = &_data[_spheres[i].data_index * _data_dimensions];
        for (size_t j = i + 1; j < _num_spheres; j++)
        {
            const double* cj = &_data[_spheres[j].data_index * _data_dimensions];
            if (distance_squared(ci, cj) < four_r2)
            {
                upper_adj[i].push_back(j);
            }
        }
    }

    voroclust_rt::check_interrupt();

    for (size_t i = 0; i < _num_spheres; i++)
    {
        for (size_t j : upper_adj[i])
        {
            _sphere_graph.connect_graph_nodes(i, j);
        }
    }

    {
        std::ostringstream oss;
        oss << "Sphere graph built in " << timer.report_timing() << " s";
        log_msg(oss.str());
    }
}

void VoronoiClustering::repropagate(double detail_ceiling, double descent_limit)
{
    if (!_sphere_graph.is_initialized || _num_spheres == 0)
    {
        throw std::runtime_error("Sphere cover and graph must be constructed before repropagate().");
    }
    if (detail_ceiling < 0.0 || descent_limit < 0.0)
    {
        throw std::invalid_argument("detail_ceiling and descent_limit must be non-negative.");
    }

    _cfg.detail_ceiling = detail_ceiling;
    _cfg.descent_limit = descent_limit;

    ClusteringTimer timer;
    _sphere_graph.cluster_propagation(_spheres, _cfg.detail_ceiling, _cfg.descent_limit);

    {
        std::ostringstream oss;
        oss << "Cluster propagation (" << _sphere_graph.get_num_clusters()
            << " clusters) completed in " << timer.report_timing() << " s";
        log_msg(oss.str());
    }

    label_by_max_clusters(0);
}

void VoronoiClustering::execute(int fixed_seed)
{
    ClusteringTimer total_time;
    build_sphere_cover(fixed_seed);
    repropagate(_cfg.detail_ceiling, _cfg.descent_limit);

    std::ostringstream oss;
    oss << "Total execution time: " << total_time.report_timing() << " s";
    log_msg(oss.str());
}

void VoronoiClustering::generate_sphere_cover(const size_t* active_pool, size_t active_pool_size)
{
    for (size_t i = 0; i < active_pool_size; i++)
    {
        if ((i & 4095U) == 0) voroclust_rt::check_interrupt();

        const size_t data_index = active_pool[i];
        bool inside_sphere = false;

        for (size_t j = 0; j < _num_spheres; j++)
        {
            const double dist2 = distance_squared(
                &_data[_spheres[j].data_index * _data_dimensions],
                &_data[data_index * _data_dimensions]);
            if (dist2 < _cfg.radius2)
            {
                inside_sphere = true;
                break;
            }
        }

        if (!inside_sphere)
        {
            if (_num_spheres == _spheres_capacity)
            {
                const size_t initial_capacity = _spheres_capacity;
                _spheres_capacity = utils::resize_array<Sphere>(_spheres, 1, initial_capacity, 2 * initial_capacity);
                if (!_cfg.use_data_tree)
                {
                    utils::resize_array<double>(_sphere_coordinates, _data_dimensions, initial_capacity, 2 * initial_capacity);
                }
            }

            if (!_cfg.use_data_tree)
            {
                std::copy(_data + data_index * _data_dimensions,
                          _data + (data_index + 1) * _data_dimensions,
                          _sphere_coordinates + _num_spheres * _data_dimensions);
            }

            _spheres[_num_spheres].data_index = data_index;
            _spheres[_num_spheres].sphere_index = _num_spheres;
            _spheres[_num_spheres].count = 0;
            _spheres[_num_spheres].indices = nullptr;
            _num_spheres++;
        }
    }
}

void VoronoiClustering::generate_sphere_cover_parallel(const size_t* active_pool, size_t start_index)
{
    const size_t num_worker_threads = static_cast<size_t>(_cfg.num_threads - 1);
    const size_t points_per_thread = 100;
    const size_t max_batch = num_worker_threads * points_per_thread;

    std::vector<uint8_t> batch_validity(max_batch, 0);
    std::vector<size_t> batch_indices(max_batch, 0);
    std::vector<size_t> prev_batch_indices(max_batch, 0);
    std::vector<size_t> temp_batch_indices(max_batch, 0);

    size_t batch_size = make_batch(active_pool, start_index, batch_indices.data(), max_batch);

    ThreadPool pool(num_worker_threads);
    pool.start();

    while (batch_size > 0)
    {
        std::copy(batch_indices.begin(), batch_indices.begin() + static_cast<std::ptrdiff_t>(batch_size),
                  temp_batch_indices.begin());

        for (size_t i = 0; i < batch_size; i += points_per_thread)
        {
            const size_t npoints = (i + points_per_thread > batch_size) ? (batch_size - i) : points_per_thread;
            const size_t* slice_indices = temp_batch_indices.data() + i;
            uint8_t* slice_validity = batch_validity.data() + i;
            const Sphere* spheres_ptr = _spheres;
            const size_t num_spheres_snap = _num_spheres;

            pool.queue_job([this, slice_indices, npoints, spheres_ptr, num_spheres_snap, slice_validity]() {
                VoronoiClustering::is_valid_sphere(
                    _data, slice_indices, npoints, spheres_ptr, num_spheres_snap,
                    _cfg.radius2, _data_dimensions, slice_validity);
            });
        }

        // Overlap preparation of next batch while workers evaluate current batch
        std::copy(batch_indices.begin(), batch_indices.begin() + static_cast<std::ptrdiff_t>(batch_size),
                  prev_batch_indices.begin());
        const size_t prev_batch_size = batch_size;
        start_index += prev_batch_size;
        batch_size = make_batch(active_pool, start_index, batch_indices.data(), max_batch);

        pool.wait_idle();
        voroclust_rt::check_interrupt();

        add_batch_to_spheres(prev_batch_indices.data(), batch_validity.data(), prev_batch_size);
    }

    pool.stop();
}

size_t VoronoiClustering::make_batch(const size_t* active_pool, size_t start_index, size_t* batch_indices, size_t max_batch_size) const
{
    size_t batch_size = 0;
    for (size_t i = start_index; i < _data_size && batch_size < max_batch_size; i++)
    {
        batch_indices[batch_size++] = active_pool[i];
    }
    return batch_size;
}

void VoronoiClustering::is_valid_sphere(
    const double* data,
    const size_t* batch_indices,
    size_t num_points,
    const Sphere* spheres,
    size_t num_spheres,
    double radius2,
    size_t data_dimensions,
    uint8_t* results)
{
    for (size_t i = 0; i < num_points; i++)
    {
        results[i] = 1;
        const double* pi = data + (batch_indices[i] * data_dimensions);
        for (size_t j = 0; j < num_spheres; j++)
        {
            const double* pj = data + (spheres[j].data_index * data_dimensions);
            double distance2 = 0.0;
            for (size_t k = 0; k < data_dimensions; k++)
            {
                const double dx = pi[k] - pj[k];
                distance2 += dx * dx;
            }
            if (distance2 < radius2)
            {
                results[i] = 0;
                break;
            }
        }
    }
}

void VoronoiClustering::add_batch_to_spheres(const size_t* batch_indices, uint8_t* batch_validity, size_t batch_size)
{
    for (size_t i = 0; i < batch_size; i++)
    {
        if (!batch_validity[i]) continue;

        const double* pi = _data + (batch_indices[i] * _data_dimensions);
        for (size_t j = 0; j < i; j++)
        {
            if (!batch_validity[j]) continue;

            const double* pj = _data + (batch_indices[j] * _data_dimensions);
            if (distance_squared(pi, pj) < _cfg.radius2)
            {
                batch_validity[i] = 0;
                break;
            }
        }

        if (batch_validity[i])
        {
            if (_num_spheres == _spheres_capacity)
            {
                const size_t initial_capacity = _spheres_capacity;
                _spheres_capacity = utils::resize_array<Sphere>(_spheres, 1, initial_capacity, 2 * initial_capacity);
                if (!_cfg.use_data_tree)
                {
                    utils::resize_array<double>(_sphere_coordinates, _data_dimensions, initial_capacity, 2 * initial_capacity);
                }
            }

            if (!_cfg.use_data_tree)
            {
                std::copy(pi, pi + _data_dimensions, _sphere_coordinates + (_num_spheres * _data_dimensions));
            }

            _spheres[_num_spheres].data_index = batch_indices[i];
            _spheres[_num_spheres].sphere_index = _num_spheres;
            _spheres[_num_spheres].count = 0;
            _spheres[_num_spheres].indices = nullptr;
            _num_spheres++;
        }
    }
}

double VoronoiClustering::distance_squared(const double* point1, const double* point2) const
{
    double distance2 = 0.0;
#if defined(USE_OPEN_MP) && (_OPENMP >= 201307)
#pragma omp simd reduction(+:distance2)
#endif
    for (size_t j = 0; j < _data_dimensions; j++)
    {
        const double dx = point1[j] - point2[j];
        distance2 += dx * dx;
    }
    return distance2;
}

void VoronoiClustering::label_by_max_clusters(size_t max_clusters)
{
    _sphere_graph.set_active_clusters(max_clusters);
    std::fill(_data_labels, _data_labels + _data_size, -2);

    // Deterministic, race-free interior assignment
    for (size_t i = 0; i < _num_spheres; i++)
    {
        if (!_sphere_graph.graph[i][SphereGraph::ENABLED]) continue;
        const size_t cid = _sphere_graph.graph[i][SphereGraph::CLUSTER_ID];
        if (!_sphere_graph.is_cluster_active(cid)) continue;

        const int label = static_cast<int>(cid);
        const size_t cnt = _spheres[i].count;
        const size_t* idx = _spheres[i].indices;
        for (size_t j = 0; j < cnt; j++)
        {
            _data_labels[idx[j]] = label;
        }
    }

    label_remaining(true);
}

void VoronoiClustering::label_noise(double noise_threshold)
{
    _sphere_graph.set_active_clusters(noise_threshold);
    std::fill(_data_labels, _data_labels + _data_size, -2);

    for (size_t i = 0; i < _num_spheres; i++)
    {
        if (!_sphere_graph.graph[i][SphereGraph::ENABLED]) continue;

        const size_t cid = _sphere_graph.graph[i][SphereGraph::CLUSTER_ID];
        const int label = _sphere_graph.is_cluster_active(cid) ? static_cast<int>(cid) : -1;
        const size_t cnt = _spheres[i].count;
        const size_t* idx = _spheres[i].indices;
        for (size_t j = 0; j < cnt; j++)
        {
            _data_labels[idx[j]] = label;
        }
    }

    label_remaining(false);
}

void VoronoiClustering::label_remaining(bool active_clusters_only)
{
    _voronoi_tree.reset_tree(_data_dimensions);
    _voronoi_sphere_indices.clear();
    _voronoi_labels.clear();
    _voronoi_ready = false;

    for (size_t i = 0; i < _num_spheres; i++)
    {
        const bool enabled = (_sphere_graph.graph[i][SphereGraph::ENABLED] != 0);
        const size_t cid = _sphere_graph.graph[i][SphereGraph::CLUSTER_ID];
        const bool active = _sphere_graph.is_cluster_active(cid);

        if (enabled && (!active_clusters_only || active))
        {
            _voronoi_tree.add_point(&_data[_spheres[i].data_index * _data_dimensions], -1.0);
            _voronoi_sphere_indices.push_back(i);
            _voronoi_labels.push_back(active ? static_cast<int>(cid) : -1);
        }
    }

    if (_voronoi_labels.empty())
    {
        for (size_t i = 0; i < _data_size; i++)
        {
            if (_data_labels[i] == -2)
            {
                _data_labels[i] = -1;
            }
        }
        return;
    }

    _voronoi_tree.build_balanced_kd_tree();
    _voronoi_ready = true;

#if defined(USE_OPEN_MP)
#pragma omp parallel for num_threads(_cfg.num_threads) schedule(static)
#endif
    for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(_data_size); ii++)
    {
        const size_t i = static_cast<size_t>(ii);
        if (_data_labels[i] != -2)
        {
            continue;
        }

        size_t closest_tree_point = SIZE_MAX;
        double closest_distance = DBL_MAX;
        _voronoi_tree.get_closest_tree_point(&_data[i * _data_dimensions], closest_tree_point, closest_distance);

        if (closest_tree_point < _voronoi_labels.size())
        {
            _data_labels[i] = _voronoi_labels[closest_tree_point];
        }
        else
        {
            _data_labels[i] = -1;
        }
    }
}

void VoronoiClustering::predict_chunk(
    const double* query_data,
    size_t n_points,
    int* out_labels,
    double* out_distances,
    double max_dist,
    int num_threads) const
{
    if (n_points == 0) return;

    if (!_voronoi_ready || _voronoi_labels.empty())
    {
        std::fill(out_labels, out_labels + n_points, -1);
        if (out_distances != nullptr)
        {
            std::fill(out_distances, out_distances + n_points, std::numeric_limits<double>::infinity());
        }
        return;
    }

    const int threads = (num_threads > 0) ? num_threads : _cfg.num_threads;

#if defined(USE_OPEN_MP)
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
    for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(n_points); ii++)
    {
        const size_t i = static_cast<size_t>(ii);
        size_t closest_tree_point = SIZE_MAX;
        double closest_distance = DBL_MAX;

        _voronoi_tree.get_closest_tree_point(
            query_data + (i * _data_dimensions),
            closest_tree_point,
            closest_distance);

        if (out_distances != nullptr)
        {
            out_distances[i] = closest_distance;
        }

        if (closest_tree_point < _voronoi_labels.size() &&
            (max_dist < 0.0 || closest_distance <= max_dist))
        {
            out_labels[i] = _voronoi_labels[closest_tree_point];
        }
        else
        {
            out_labels[i] = -1;
        }
    }
}

void VoronoiClustering::write_spheres_to_bin(const std::string& output_file) const
{
    if (_num_spheres == 0)
    {
        throw std::runtime_error("Cannot write spheres to binary before building sphere cover.");
    }
    utils::write_spheres_to_bin(_spheres, _num_spheres, output_file);
}

void VoronoiClustering::load_spheres(const std::string& input_file)
{
    if (_num_spheres != 0)
    {
        throw std::runtime_error("Cannot load spheres into an already-initialized VoronoiClustering instance.");
    }
    utils::load_spheres(input_file, _spheres, _num_spheres);
    _spheres_capacity = _num_spheres;
}

void VoronoiClustering::write_data_tree_to_bin(const std::string& filename) const
{
    if (!_cfg.use_data_tree || _data_size == 0)
    {
        throw std::runtime_error("Cannot write data k-d tree: tree is not initialized.");
    }
    _data_tree.write_tree_to_binary(filename);
}

void VoronoiClustering::write_labels(const std::string& output_folder, bool /*include_data*/) const
{
    const std::string output_filename =
        output_folder + "data_labels_" + std::to_string(_cfg.radius) + "_" +
        std::to_string(_cfg.detail_ceiling) + "_" + std::to_string(_cfg.descent_limit) + ".csv";

    std::ofstream output_stream(output_filename, std::ios::out | std::ios::trunc);
    if (!output_stream.is_open())
    {
        throw std::runtime_error("Could not open labels output file: " + output_filename);
    }

    for (size_t i = 0; i < _data_size; i++)
    {
        output_stream << _data_labels[i] << "\n";
    }
}
