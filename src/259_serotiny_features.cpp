// 259 | Serotiny establishment base probabilities directly from LANDIS-R CSR.
// Mirrors bs52_large_state_features52(..., regular_recruitment=FALSE)
// for the ONLY result consumed by post-fire serotiny: $base_probability.
// All dynamic parameter lookups and probability arithmetic are performed
// by the original R helpers, once per ecoregion/shade class.
// No RNG, no cohort mutation, no C++ persistence outside this call.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix basefire_serotiny_baseprob_csr_259(
    Rcpp::List csr,
    Rcpp::IntegerVector state_eco,
    Rcpp::IntegerVector eco_keys,
    Rcpp::List shade_thresholds,
    Rcpp::NumericVector max_biomass_by_eco,
    Rcpp::List class_probability_by_eco) {
#include <landisR/259_serotiny_features_body.inc>
}
