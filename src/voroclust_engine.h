#ifndef _VOROCLUSTR_ENGINE_H_
#define _VOROCLUSTR_ENGINE_H_

// Include VoroClust before Rcpp to avoid any R macro collisions
#include "VoronoiClustering.h"
#include <Rcpp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace voroclustr_engine {

// Extract finite rows from a column-major R NumericMatrix into a contiguous
// row-major std::vector<double>, applying optional (x - center) / scale.
inline size_t extract_valid_row_major(
    const Rcpp::NumericMatrix& X,
    const Rcpp::NumericVector& center,
    const Rcpp::NumericVector& scale,
    std::vector<double>& out_data,
    std::vector<size_t>& valid_rows)
{
    const size_t nrow = static_cast<size_t>(X.nrow());
    const size_t ncol = static_cast<size_t>(X.ncol());
    const bool do_scale = (center.size() > 0);

    if (do_scale && (static_cast<size_t>(center.size()) != ncol ||
                     static_cast<size_t>(scale.size()) != ncol))
    {
        Rcpp::stop("Scaling vectors 'center' and 'scale' must match ncol(x).");
    }

    std::vector<uint8_t> row_ok(nrow, static_cast<uint8_t>(1));
    const double* x_ptr = X.begin();

    // Sequential column-major scan for cache-friendly finiteness check
    for (size_t d = 0; d < ncol; d++)
    {
        const double* col_ptr = x_ptr + (d * nrow);
        for (size_t i = 0; i < nrow; i++)
        {
            if (!R_finite(col_ptr[i]))
            {
                row_ok[i] = 0;
            }
        }
    }

    size_t n_valid = 0;
    for (size_t i = 0; i < nrow; i++)
    {
        n_valid += row_ok[i];
    }

    valid_rows.clear();
    valid_rows.reserve(n_valid);
    for (size_t i = 0; i < nrow; i++)
    {
        if (row_ok[i])
        {
            valid_rows.push_back(i);
        }
    }

    out_data.assign(n_valid * ncol, 0.0);
    if (n_valid == 0 || ncol == 0)
    {
        return n_valid;
    }

    if (do_scale)
    {
        const double* c_ptr = center.begin();
        const double* s_ptr = scale.begin();
        for (size_t d = 0; d < ncol; d++)
        {
            const double* col_ptr = x_ptr + (d * nrow);
            const double cd = c_ptr[d];
            const double inv_sd = 1.0 / s_ptr[d];
            for (size_t v = 0; v < n_valid; v++)
            {
                out_data[v * ncol + d] = (col_ptr[valid_rows[v]] - cd) * inv_sd;
            }
        }
    }
    else
    {
        for (size_t d = 0; d < ncol; d++)
        {
            const double* col_ptr = x_ptr + (d * nrow);
            for (size_t v = 0; v < n_valid; v++)
            {
                out_data[v * ncol + d] = col_ptr[valid_rows[v]];
            }
        }
    }

    return n_valid;
}

inline VoronoiClustering::TreeMode parse_tree_mode(int mode)
{
    if (mode < 0) return VoronoiClustering::TreeMode::Auto;
    if (mode == 0) return VoronoiClustering::TreeMode::Disabled;
    return VoronoiClustering::TreeMode::Enabled;
}

// Lightweight, immutable Voronoi k-d tree predictor (session-isolated & RDS-rebuildable)
class VoronoiPredictor
{
public:
    VoronoiPredictor(const Rcpp::NumericMatrix& centers,
                     const Rcpp::IntegerVector& labels,
                     int noise_label)
        : tree_(),
          labels_(static_cast<size_t>(labels.size())),
          n_dim_(static_cast<size_t>(centers.ncol())),
          noise_label_(noise_label),
          ready_(false)
    {
        const size_t n_centers = static_cast<size_t>(centers.nrow());
        if (n_centers != static_cast<size_t>(labels.size()))
        {
            Rcpp::stop("VoronoiPredictor: nrow(centers) must match length(labels).");
        }

        for (size_t i = 0; i < n_centers; i++)
        {
            labels_[i] = labels[static_cast<R_xlen_t>(i)];
        }

        if (n_centers > 0 && n_dim_ > 0)
        {
            std::vector<double> row_major(n_centers * n_dim_);
            const double* c_ptr = centers.begin();
            for (size_t d = 0; d < n_dim_; d++)
            {
                const double* col_ptr = c_ptr + (d * n_centers);
                for (size_t i = 0; i < n_centers; i++)
                {
                    row_major[i * n_dim_ + d] = col_ptr[i];
                }
            }
            tree_.set_points(n_centers, n_dim_, row_major.data());
            ready_ = true;
        }
    }

    size_t n_dim() const { return n_dim_; }
    size_t n_spheres() const { return labels_.size(); }
    int noise_label() const { return noise_label_; }

    Rcpp::List predict_matrix(const Rcpp::NumericMatrix& X,
                              const Rcpp::NumericVector& center,
                              const Rcpp::NumericVector& scale,
                              double max_dist,
                              bool return_distance,
                              int num_threads) const
    {
        const size_t nrow = static_cast<size_t>(X.nrow());
        const size_t ncol = static_cast<size_t>(X.ncol());

        if (ncol != n_dim_)
        {
            Rcpp::stop("newdata must have %d columns to match fitted model (got %d).",
                       static_cast<int>(n_dim_), static_cast<int>(ncol));
        }

        Rcpp::IntegerVector out_labels(static_cast<R_xlen_t>(nrow), NA_INTEGER);
        Rcpp::NumericVector out_dist;
        if (return_distance)
        {
            out_dist = Rcpp::NumericVector(static_cast<R_xlen_t>(nrow), NA_REAL);
        }

        if (nrow == 0)
        {
            return return_distance
                ? Rcpp::List::create(Rcpp::Named("labels") = out_labels, Rcpp::Named("distance") = out_dist)
                : Rcpp::List::create(Rcpp::Named("labels") = out_labels);
        }

        std::vector<double> query_data;
        std::vector<size_t> valid_rows;
        const size_t n_valid = extract_valid_row_major(X, center, scale, query_data, valid_rows);

        if (n_valid == 0)
        {
            return return_distance
                ? Rcpp::List::create(Rcpp::Named("labels") = out_labels, Rcpp::Named("distance") = out_dist)
                : Rcpp::List::create(Rcpp::Named("labels") = out_labels);
        }

        std::vector<int> valid_labels(n_valid, noise_label_);
        std::vector<double> valid_dist;
        if (return_distance)
        {
            valid_dist.assign(n_valid, R_PosInf);
        }

        if (ready_ && !labels_.empty())
        {
            int threads = num_threads;
#if defined(USE_OPEN_MP)
            if (threads < 1) threads = omp_get_num_procs();
#else
            threads = 1;
#endif
            const double* q_ptr = query_data.data();

#if defined(USE_OPEN_MP)
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
            for (std::ptrdiff_t ii = 0; ii < static_cast<std::ptrdiff_t>(n_valid); ii++)
            {
                const size_t i = static_cast<size_t>(ii);
                size_t closest_idx = SIZE_MAX;
                double closest_d = DBL_MAX;
                tree_.get_closest_tree_point(q_ptr + (i * n_dim_), closest_idx, closest_d);

                if (return_distance)
                {
                    valid_dist[i] = closest_d;
                }

                if (closest_idx < labels_.size() && (max_dist < 0.0 || closest_d <= max_dist))
                {
                    valid_labels[i] = labels_[closest_idx];
                }
                else
                {
                    valid_labels[i] = noise_label_;
                }
            }
        }

        int* lab_ptr = out_labels.begin();
        for (size_t v = 0; v < n_valid; v++)
        {
            lab_ptr[valid_rows[v]] = valid_labels[v];
        }

        if (return_distance)
        {
            double* dist_ptr = out_dist.begin();
            for (size_t v = 0; v < n_valid; v++)
            {
                dist_ptr[valid_rows[v]] = valid_dist[v];
            }
            return Rcpp::List::create(
                Rcpp::Named("labels") = out_labels,
                Rcpp::Named("distance") = out_dist
            );
        }

        return Rcpp::List::create(Rcpp::Named("labels") = out_labels);
    }

private:
    ClusteringSmartTree tree_;
    std::vector<int> labels_;
    size_t n_dim_;
    int noise_label_;
    bool ready_;
};

// Stateful RAII wrapper owning row-major data, label buffer, and VoronoiClustering
class VoroClustEngine
{
public:
    VoroClustEngine(const Rcpp::NumericMatrix& X,
                    const Rcpp::NumericVector& center,
                    const Rcpp::NumericVector& scale,
                    double radius,
                    int seed,
                    int num_threads,
                    int tree_mode,
                    const std::string& tree_input_file,
                    const std::string& spheres_input_file,
                    bool verbose)
        : data_(),
          labels_(),
          valid_rows_(),
          n_orig_(static_cast<size_t>(X.nrow())),
          n_valid_(0),
          n_dim_(static_cast<size_t>(X.ncol())),
          vc_(nullptr),
          raw_to_out_(),
          noise_label_(0),
          zero_based_(false),
          n_active_clusters_(0),
          propagation_version_(0)
    {
        if (n_orig_ == 0 || n_dim_ == 0)
        {
            Rcpp::stop("Input matrix must have at least 1 row and 1 column.");
        }

        n_valid_ = extract_valid_row_major(X, center, scale, data_, valid_rows_);
        if (n_valid_ == 0)
        {
            Rcpp::stop("Input contains no complete finite observations (all rows contain NA/NaN/Inf).");
        }

        labels_.assign(n_valid_, -2);

        vc_ = std::make_unique<VoronoiClustering>(
            data_.data(),
            n_valid_,
            n_dim_,
            radius,
            0.85,
            0.15,
            labels_.data(),
            num_threads,
            tree_input_file,
            parse_tree_mode(tree_mode),
            verbose
        );

        if (!spheres_input_file.empty())
        {
            vc_->load_spheres(spheres_input_file);
        }

        vc_->build_sphere_cover(seed);
    }

    size_t n_orig() const { return n_orig_; }
    size_t n_valid() const { return n_valid_; }
    size_t n_dim() const { return n_dim_; }
    size_t n_spheres() const { return vc_ ? vc_->get_num_spheres() : 0; }
    size_t propagation_version() const { return propagation_version_; }

    void repropagate(double detail_ceiling, double descent_limit)
    {
        vc_->repropagate(detail_ceiling, descent_limit);
        propagation_version_++;
    }

    // post_mode: 0 = all clusters, 1 = max_clusters, 2 = noise_threshold
    void apply_labeling(int post_mode, size_t max_clusters, double noise_threshold, bool zero_based)
    {
        if (propagation_version_ == 0)
        {
            Rcpp::stop("Must run cluster propagation before applying post-processing labels.");
        }

        if (post_mode == 1)
        {
            vc_->label_by_max_clusters(max_clusters);
        }
        else if (post_mode == 2)
        {
            vc_->label_noise(noise_threshold);
        }
        else
        {
            vc_->label_by_max_clusters(0);
        }

        compute_label_map(zero_based);
    }

    Rcpp::List extract_results() const
    {
        Rcpp::IntegerVector out_labels(static_cast<R_xlen_t>(n_orig_), NA_INTEGER);
        int* out_ptr = out_labels.begin();

        size_t n_noise = 0;
        for (size_t v = 0; v < n_valid_; v++)
        {
            const int mapped = remap_raw_label(labels_[v]);
            out_ptr[valid_rows_[v]] = mapped;
            if (mapped == noise_label_)
            {
                n_noise++;
            }
        }

        // Sphere metadata data.frame
        const size_t n_sph = vc_->get_num_spheres();
        const Sphere* spheres = vc_->get_spheres();
        const SphereGraph& sg = vc_->get_sphere_graph();

        Rcpp::IntegerVector sph_id(static_cast<R_xlen_t>(n_sph));
        Rcpp::NumericVector sph_data_idx(static_cast<R_xlen_t>(n_sph));
        Rcpp::NumericVector sph_count(static_cast<R_xlen_t>(n_sph));
        Rcpp::LogicalVector sph_enabled(static_cast<R_xlen_t>(n_sph));
        Rcpp::LogicalVector sph_active(static_cast<R_xlen_t>(n_sph));
        Rcpp::IntegerVector sph_cluster(static_cast<R_xlen_t>(n_sph));

        for (size_t i = 0; i < n_sph; i++)
        {
            const R_xlen_t ri = static_cast<R_xlen_t>(i);
            sph_id[ri] = static_cast<int>(i + 1);
            sph_data_idx[ri] = static_cast<double>(valid_rows_[spheres[i].data_index] + 1);
            sph_count[ri] = static_cast<double>(spheres[i].count);
            sph_enabled[ri] = (sg.graph[i][SphereGraph::ENABLED] != 0);

            const size_t raw_cid = sg.graph[i][SphereGraph::CLUSTER_ID];
            if (raw_cid == SIZE_MAX)
            {
                sph_active[ri] = false;
                sph_cluster[ri] = NA_INTEGER;
            }
            else
            {
                sph_active[ri] = sg.is_cluster_active(raw_cid);
                sph_cluster[ri] = remap_raw_label(static_cast<int>(raw_cid));
            }
        }

        Rcpp::DataFrame spheres_df = Rcpp::DataFrame::create(
            Rcpp::Named("sphere_id") = sph_id,
            Rcpp::Named("data_index") = sph_data_idx,
            Rcpp::Named("count") = sph_count,
            Rcpp::Named("enabled") = sph_enabled,
            Rcpp::Named("active") = sph_active,
            Rcpp::Named("cluster_id") = sph_cluster
        );

        // Snapshot Voronoi predictor state (enabled spheres in scaled feature space)
        const std::vector<size_t>& v_idx = vc_->get_voronoi_sphere_indices();
        const std::vector<int>& v_raw_labels = vc_->get_voronoi_labels();
        const size_t n_v = v_idx.size();

        Rcpp::NumericMatrix v_centers(static_cast<int>(n_v), static_cast<int>(n_dim_));
        Rcpp::IntegerVector v_labels(static_cast<R_xlen_t>(n_v));
        double* vc_ptr = v_centers.begin();

        for (size_t k = 0; k < n_v; k++)
        {
            const size_t data_row = spheres[v_idx[k]].data_index;
            v_labels[static_cast<R_xlen_t>(k)] = remap_raw_label(v_raw_labels[k]);
            for (size_t d = 0; d < n_dim_; d++)
            {
                vc_ptr[d * n_v + k] = data_[data_row * n_dim_ + d];
            }
        }

        Rcpp::XPtr<VoronoiPredictor> predictor_xptr(
            new VoronoiPredictor(v_centers, v_labels, noise_label_), true);

        return Rcpp::List::create(
            Rcpp::Named("labels") = out_labels,
            Rcpp::Named("n_clusters") = static_cast<int>(n_active_clusters_),
            Rcpp::Named("n_raw_clusters") = static_cast<int>(sg.get_num_clusters()),
            Rcpp::Named("n_noise") = static_cast<double>(n_noise),
            Rcpp::Named("n_na") = static_cast<double>(n_orig_ - n_valid_),
            Rcpp::Named("noise_label") = noise_label_,
            Rcpp::Named("zero_based") = zero_based_,
            Rcpp::Named("propagation_version") = static_cast<double>(propagation_version_),
            Rcpp::Named("spheres") = spheres_df,
            Rcpp::Named("voronoi") = Rcpp::List::create(
                Rcpp::Named("centers") = v_centers,
                Rcpp::Named("labels") = v_labels
            ),
            Rcpp::Named("predictor_xptr") = predictor_xptr
        );
    }

    void write_spheres_bin(const std::string& path) const
    {
        vc_->write_spheres_to_bin(path);
    }

    void write_tree_bin(const std::string& path) const
    {
        vc_->write_data_tree_to_bin(path);
    }

private:
    void compute_label_map(bool zero_based)
    {
        zero_based_ = zero_based;
        noise_label_ = zero_based ? -1 : 0;

        const SphereGraph& sg = vc_->get_sphere_graph();
        const size_t n_raw = sg.get_num_clusters();
        const std::vector<size_t>& pts = sg.get_cluster_points();

        raw_to_out_.assign(n_raw, noise_label_);

        if (zero_based)
        {
            n_active_clusters_ = 0;
            for (size_t c = 0; c < n_raw; c++)
            {
                if (sg.is_cluster_active(c))
                {
                    raw_to_out_[c] = static_cast<int>(c);
                    n_active_clusters_++;
                }
            }
        }
        else
        {
            std::vector<size_t> active_ids;
            active_ids.reserve(n_raw);
            for (size_t c = 0; c < n_raw; c++)
            {
                if (sg.is_cluster_active(c))
                {
                    active_ids.push_back(c);
                }
            }

            std::stable_sort(active_ids.begin(), active_ids.end(),
                [&pts](size_t a, size_t b) {
                    return pts[a] > pts[b];
                });

            n_active_clusters_ = active_ids.size();
            for (size_t k = 0; k < active_ids.size(); k++)
            {
                raw_to_out_[active_ids[k]] = static_cast<int>(k + 1);
            }
        }
    }

    int remap_raw_label(int raw) const
    {
        if (raw < 0) return noise_label_;
        const size_t idx = static_cast<size_t>(raw);
        if (idx < raw_to_out_.size()) return raw_to_out_[idx];
        return noise_label_;
    }

    std::vector<double> data_;
    std::vector<int> labels_;
    std::vector<size_t> valid_rows_;
    size_t n_orig_;
    size_t n_valid_;
    size_t n_dim_;
    std::unique_ptr<VoronoiClustering> vc_;

    std::vector<int> raw_to_out_;
    int noise_label_;
    bool zero_based_;
    size_t n_active_clusters_;
    size_t propagation_version_;
};

} // namespace voroclustr_engine

#endif // _VOROCLUSTR_ENGINE_H_
