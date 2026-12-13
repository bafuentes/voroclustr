///////////////////////////////////////////////////////////////////////////////////////////////
//                                   BSD 2-Clause License                                    //
///////////////////////////////////////////////////////////////////////////////////////////////
//                             Copyright (c) 2025, Sandia National Laboratories              //
//  SphereGraph.cpp                                               Hardened for voroclustr    //
///////////////////////////////////////////////////////////////////////////////////////////////
#include "SphereGraph.h"

SphereGraph::SphereGraph()
    : is_initialized(false),
      graph(nullptr),
      num_nodes(0),
      _graph_capacity(0),
      _num_clusters(0),
      _cluster_points(),
      _active_clusters()
{}

SphereGraph::SphereGraph(size_t initial_size)
    : is_initialized(false),
      graph(nullptr),
      num_nodes(0),
      _graph_capacity(0),
      _num_clusters(0),
      _cluster_points(),
      _active_clusters()
{
    initialize(initial_size);
}

SphereGraph::~SphereGraph()
{
    clear();
}

void SphereGraph::clear()
{
    if (graph != nullptr)
    {
        for (size_t i = 0; i < _graph_capacity; i++)
        {
            delete[] graph[i];
        }
        delete[] graph;
        graph = nullptr;
    }
    is_initialized = false;
    num_nodes = 0;
    _graph_capacity = 0;
    _num_clusters = 0;
    _cluster_points.clear();
    _active_clusters.clear();
}

void SphereGraph::initialize(size_t initial_size)
{
    if (is_initialized)
    {
        clear();
    }

    _graph_capacity = initial_size;
    num_nodes = 0;
    if (_graph_capacity > 0)
    {
        graph = new size_t*[_graph_capacity];
        for (size_t i = 0; i < _graph_capacity; i++)
        {
            graph[i] = nullptr;
        }
    }
    else
    {
        graph = nullptr;
    }

    is_initialized = true;
}

void SphereGraph::initialize(const SphereGraph* input)
{
    if (input == nullptr)
    {
        clear();
        return;
    }
    initialize(input->get_capacity());
    for (size_t i = 0; i < input->num_nodes; i++)
    {
        if (input->graph[i] != nullptr)
        {
            add_node(i, input->graph[i][CAPACITY]);
            copy_node(input->graph[i], graph[i]);
        }
    }
}

void SphereGraph::copy_node(const size_t* input, size_t* output)
{
    output[CAPACITY] = input[CAPACITY];
    output[NUM_NEIGHBORS] = input[NUM_NEIGHBORS];
    output[VISITED] = input[VISITED];
    output[ENABLED] = input[ENABLED];
    output[CLUSTER_ID] = input[CLUSTER_ID];

    for (size_t i = 0; i < input[NUM_NEIGHBORS]; i++)
    {
        output[metadata_size + i] = input[metadata_size + i];
    }
}

void SphereGraph::add_node(size_t new_node, size_t node_capacity)
{
    if (!is_initialized)
    {
        initialize(new_node + 16);
    }

    if (new_node >= _graph_capacity)
    {
        size_t cap = (_graph_capacity == 0) ? 16 : _graph_capacity;
        while (new_node >= cap) cap *= 2;

        size_t** tmp = new size_t*[cap];
        for (size_t i = 0; i < _graph_capacity; i++)
        {
            tmp[i] = graph[i];
        }
        for (size_t i = _graph_capacity; i < cap; i++)
        {
            tmp[i] = nullptr;
        }

        delete[] graph;
        graph = tmp;
        _graph_capacity = cap;
    }

    if (graph[new_node] != nullptr)
    {
        voroclust_rt::warn("SphereGraph::add_node: node already exists.");
        return;
    }

    if (node_capacity == 0) node_capacity = 4;

    graph[new_node] = new size_t[metadata_size + node_capacity];
    graph[new_node][CAPACITY] = node_capacity;
    graph[new_node][NUM_NEIGHBORS] = 0;
    graph[new_node][VISITED] = 0;
    graph[new_node][ENABLED] = 1;
    graph[new_node][CLUSTER_ID] = SIZE_MAX;

    for (size_t i = 0; i < node_capacity; i++)
    {
        graph[new_node][metadata_size + i] = SIZE_MAX;
    }

    num_nodes++;
}

void SphereGraph::connect_graph_nodes(size_t inode, size_t jnode)
{
    connect_graph_nodes_directional(inode, jnode);
    connect_graph_nodes_directional(jnode, inode);
}

void SphereGraph::connect_graph_nodes_directional(size_t inode, size_t jnode)
{
    if (inode >= _graph_capacity || graph[inode] == nullptr)
    {
        voroclust_rt::warn("SphereGraph::connect_graph_nodes_directional: node does not exist.");
        return;
    }

    size_t num_neighbors = graph[inode][NUM_NEIGHBORS];
    for (size_t i = 0; i < num_neighbors; i++)
    {
        if (graph[inode][metadata_size + i] == jnode)
        {
            return;
        }
    }

    graph[inode][metadata_size + num_neighbors] = jnode;
    num_neighbors++;
    graph[inode][NUM_NEIGHBORS] = num_neighbors;

    if (num_neighbors == graph[inode][CAPACITY])
    {
        const size_t old_cap = graph[inode][CAPACITY];
        const size_t new_cap = 2 * old_cap;
        size_t* tmp = new size_t[metadata_size + new_cap];
        copy_node(graph[inode], tmp);
        tmp[CAPACITY] = new_cap;
        for (size_t i = old_cap; i < new_cap; i++)
        {
            tmp[metadata_size + i] = SIZE_MAX;
        }

        delete[] graph[inode];
        graph[inode] = tmp;
    }
}

bool SphereGraph::is_connected(size_t inode, size_t jnode) const
{
    if (inode >= _graph_capacity || graph[inode] == nullptr)
    {
        return false;
    }

    for (size_t i = 0; i < graph[inode][NUM_NEIGHBORS]; i++)
    {
        if (graph[inode][metadata_size + i] == jnode)
        {
            return true;
        }
    }
    return false;
}

void SphereGraph::reset_for_propagation()
{
    for (size_t i = 0; i < num_nodes; i++)
    {
        if (graph[i] != nullptr)
        {
            graph[i][VISITED] = 0;
            graph[i][ENABLED] = 1;
            graph[i][CLUSTER_ID] = SIZE_MAX;
        }
    }
}

void SphereGraph::cluster_propagation(const Sphere* spheres, double detail_ceiling, double descent_limit)
{
    reset_for_propagation();
    _num_clusters = 0;
    _cluster_points.clear();
    _active_clusters.clear();

    if (num_nodes == 0)
    {
        return;
    }

    std::vector<size_t> node_front;
    node_front.reserve(128);

    for (size_t start_node = 0; start_node < num_nodes; start_node++)
    {
        if (graph[start_node][VISITED])
        {
            continue;
        }

        node_front.clear();
        node_front.push_back(start_node);
        const size_t max_count = spheres[start_node].count;
        graph[start_node][VISITED] = 1;

        size_t num_cluster_points = 0;
        size_t num_cluster_nodes = 0;

        while (!node_front.empty())
        {
            size_t index_max = 0;
            size_t num_max = spheres[node_front[0]].count;
            for (size_t j = 1; j < node_front.size(); j++)
            {
                const size_t node = node_front[j];
                if (spheres[node].count > num_max)
                {
                    num_max = spheres[node].count;
                    index_max = j;
                }
            }

            std::swap(node_front[index_max], node_front.back());
            const size_t current_node = node_front.back();
            node_front.pop_back();

            graph[current_node][CLUSTER_ID] = _num_clusters;

            bool disable_node = false;
            if (static_cast<double>(spheres[current_node].count) < descent_limit * static_cast<double>(max_count))
            {
                disable_node = true;
            }
            else
            {
                const size_t deg = graph[current_node][NUM_NEIGHBORS];
                for (size_t k = 0; k < deg; k++)
                {
                    const size_t neighbor = graph[current_node][metadata_size + k];

                    if (graph[neighbor][VISITED] &&
                        graph[neighbor][CLUSTER_ID] != SIZE_MAX &&
                        graph[neighbor][CLUSTER_ID] != _num_clusters &&
                        graph[neighbor][ENABLED])
                    {
                        voroclust_rt::warn("SphereGraph: two clusters connected directly without a border sphere.");
                    }

                    if (graph[neighbor][VISITED])
                    {
                        continue;
                    }

                    if (static_cast<double>(spheres[current_node].count) < detail_ceiling * static_cast<double>(max_count) &&
                        static_cast<double>(spheres[neighbor].count) > 1.01 * static_cast<double>(spheres[current_node].count))
                    {
                        disable_node = true;
                        break;
                    }
                }
            }

            if (disable_node)
            {
                graph[current_node][ENABLED] = 0;
            }
            else
            {
                graph[current_node][ENABLED] = 1;
                num_cluster_nodes++;
                num_cluster_points += spheres[current_node].count;

                const size_t deg = graph[current_node][NUM_NEIGHBORS];
                for (size_t k = 0; k < deg; k++)
                {
                    const size_t neighbor = graph[current_node][metadata_size + k];
                    if (graph[neighbor][VISITED])
                    {
                        continue;
                    }
                    graph[neighbor][VISITED] = 1;
                    node_front.push_back(neighbor);
                }
            }
        }

        if (num_cluster_nodes > 0)
        {
            _cluster_points.push_back(num_cluster_points);
            _num_clusters++;
        }
    }

    _active_clusters.assign(_num_clusters, static_cast<uint8_t>(1));
}

void SphereGraph::set_active_clusters(size_t max_clusters)
{
    _active_clusters.assign(_num_clusters, static_cast<uint8_t>(1));

    if (max_clusters == 0 || max_clusters >= _num_clusters)
    {
        return;
    }

    std::vector<size_t> sorted_clusters(_num_clusters);
    for (size_t i = 0; i < _num_clusters; i++)
    {
        sorted_clusters[i] = i;
    }

    std::stable_sort(sorted_clusters.begin(), sorted_clusters.end(),
        [this](size_t index1, size_t index2) {
            return _cluster_points[index1] > _cluster_points[index2];
        });

    for (size_t i = max_clusters; i < _num_clusters; i++)
    {
        _active_clusters[sorted_clusters[i]] = 0;
    }
}

void SphereGraph::set_active_clusters(double noise_threshold)
{
    if (noise_threshold < 0.0)
    {
        voroclust_rt::warn("Negative noise_threshold is invalid; clamping to 0.");
        noise_threshold = 0.0;
    }

    _active_clusters.assign(_num_clusters, static_cast<uint8_t>(1));

    if (_num_clusters == 0 || noise_threshold == 0.0)
    {
        return;
    }

    std::vector<std::pair<size_t, size_t>> sorted_clusters(_num_clusters);
    size_t total_points = 0;
    for (size_t i = 0; i < _num_clusters; i++)
    {
        sorted_clusters[i] = {i, _cluster_points[i]};
        total_points += _cluster_points[i];
    }

    std::stable_sort(sorted_clusters.begin(), sorted_clusters.end(),
        [](const std::pair<size_t, size_t>& c1, const std::pair<size_t, size_t>& c2) {
            return c1.second < c2.second;
        });

    const size_t cutoff = static_cast<size_t>(noise_threshold * static_cast<double>(total_points));
    size_t sum = 0;
    for (size_t i = 0; i < _num_clusters; i++)
    {
        if ((sum + sorted_clusters[i].second) < cutoff)
        {
            _active_clusters[sorted_clusters[i].first] = 0;
            sum += sorted_clusters[i].second;
        }
        else
        {
            break;
        }
    }
}

bool SphereGraph::is_cluster_active(size_t cluster_id) const
{
    if (cluster_id >= _active_clusters.size())
    {
        return false;
    }
    return _active_clusters[cluster_id] != 0;
}

std::vector<size_t> SphereGraph::get_nodes_metadata_vec(size_t metadata_index) const
{
    if (metadata_index >= metadata_size)
    {
        throw std::out_of_range("SphereGraph::get_nodes_metadata_vec: invalid metadata index.");
    }

    std::vector<size_t> out(num_nodes);
    for (size_t i = 0; i < num_nodes; i++)
    {
        out[i] = graph[i][metadata_index];
    }
    return out;
}
