#include "voroclust_engine.h"

namespace voroclust_rt {

void log(const std::string& msg)
{
    Rcpp::Rcout << "[voroclustr] " << msg << "\n";
}

void warn(const std::string& msg)
{
    Rcpp::warning(msg);
}

void check_interrupt()
{
    Rcpp::checkUserInterrupt();
}

} // namespace voroclust_rt

using voroclustr_engine::VoroClustEngine;
using voroclustr_engine::VoronoiPredictor;

//' Inspect voroclustr C++ Build Configuration
//'
//' Returns compile-time feature flags for the compiled VoroClust C++ backend.
//'
//' @return A named list with logical `openmp` and integer `max_threads`.
//' @export
// [[Rcpp::export]]
Rcpp::List voroclust_build_info()
{
#if defined(USE_OPEN_MP)
    const bool has_omp = true;
    const int max_threads = omp_get_num_procs();
#else
    const bool has_omp = false;
    const int max_threads = 1;
#endif
    return Rcpp::List::create(
        Rcpp::Named("openmp") = has_omp,
        Rcpp::Named("max_threads") = max_threads
    );
}

// [[Rcpp::export]]
Rcpp::List voroclust_build_cover_cpp(
    const Rcpp::NumericMatrix& x,
    const Rcpp::NumericVector& center,
    const Rcpp::NumericVector& scale,
    double radius,
    int seed,
    int num_threads,
    int tree_mode,
    const std::string& tree_input_file,
    const std::string& spheres_input_file,
    bool verbose)
{
    Rcpp::XPtr<VoroClustEngine> engine(
        new VoroClustEngine(
            x, center, scale, radius, seed, num_threads,
            tree_mode, tree_input_file, spheres_input_file, verbose),
        true);

    return Rcpp::List::create(
        Rcpp::Named("xptr") = engine,
        Rcpp::Named("n_obs") = static_cast<double>(engine->n_orig()),
        Rcpp::Named("n_valid") = static_cast<double>(engine->n_valid()),
        Rcpp::Named("n_dim") = static_cast<int>(engine->n_dim()),
        Rcpp::Named("n_spheres") = static_cast<double>(engine->n_spheres())
    );
}

// [[Rcpp::export]]
Rcpp::List voroclust_propagate_cpp(
    SEXP cover_xptr,
    double detail_ceiling,
    double descent_limit,
    int post_mode,
    int max_clusters,
    double noise_threshold,
    bool zero_based)
{
    Rcpp::XPtr<VoroClustEngine> engine(cover_xptr);
    if (!engine)
    {
        Rcpp::stop("External pointer to VoroClust cover is invalid or null (re-run voroclust_cover()).");
    }

    engine->repropagate(detail_ceiling, descent_limit);
    engine->apply_labeling(
        post_mode,
        max_clusters > 0 ? static_cast<size_t>(max_clusters) : 0,
        noise_threshold,
        zero_based);

    return engine->extract_results();
}

// [[Rcpp::export]]
Rcpp::List voroclust_relabel_cpp(
    SEXP cover_xptr,
    double expected_version,
    double detail_ceiling,
    double descent_limit,
    int post_mode,
    int max_clusters,
    double noise_threshold,
    bool zero_based)
{
    Rcpp::XPtr<VoroClustEngine> engine(cover_xptr);
    if (!engine)
    {
        Rcpp::stop("External pointer to VoroClust cover is invalid or null.");
    }

    // If the shared cover was re-propagated with different parameters since this model was created,
    // transparently restore this model's propagation state before relabeling.
    if (engine->propagation_version() != static_cast<size_t>(expected_version))
    {
        engine->repropagate(detail_ceiling, descent_limit);
    }

    engine->apply_labeling(
        post_mode,
        max_clusters > 0 ? static_cast<size_t>(max_clusters) : 0,
        noise_threshold,
        zero_based);

    return engine->extract_results();
}

// [[Rcpp::export]]
SEXP voroclust_create_predictor_cpp(
    const Rcpp::NumericMatrix& centers,
    const Rcpp::IntegerVector& labels,
    int noise_label)
{
    return Rcpp::XPtr<VoronoiPredictor>(
        new VoronoiPredictor(centers, labels, noise_label), true);
}

// [[Rcpp::export]]
bool voroclust_xptr_is_null_cpp(SEXP xptr)
{
    if (TYPEOF(xptr) != EXTPTRSXP) return true;
    return R_ExternalPtrAddr(xptr) == nullptr;
}

// [[Rcpp::export]]
Rcpp::List voroclust_predict_matrix_cpp(
    SEXP predictor_xptr,
    const Rcpp::NumericMatrix& newdata,
    const Rcpp::NumericVector& center,
    const Rcpp::NumericVector& scale,
    double max_dist,
    bool return_distance,
    int num_threads)
{
    Rcpp::XPtr<VoronoiPredictor> predictor(predictor_xptr);
    if (!predictor)
    {
        Rcpp::stop("External pointer to Voronoi predictor is invalid or null.");
    }

    return predictor->predict_matrix(
        newdata, center, scale, max_dist, return_distance, num_threads);
}

// [[Rcpp::export]]
void voroclust_write_spheres_bin_cpp(SEXP cover_xptr, const std::string& path)
{
    Rcpp::XPtr<VoroClustEngine> engine(cover_xptr);
    if (!engine)
    {
        Rcpp::stop("External pointer to VoroClust cover is invalid or null.");
    }
    engine->write_spheres_bin(path);
}

// [[Rcpp::export]]
void voroclust_write_tree_bin_cpp(SEXP cover_xptr, const std::string& path)
{
    Rcpp::XPtr<VoroClustEngine> engine(cover_xptr);
    if (!engine)
    {
        Rcpp::stop("External pointer to VoroClust cover is invalid or null.");
    }
    engine->write_tree_bin(path);
}
