// 256: fused per-site post-fire serotiny cohort reconstruction in C++.
// Mirrors LANDIS-II's access-by-site cohort update pattern without copying
// the entire forest into a list of per-cell R data.frames.
// No RNG calls, all probability calculations and RNG remain in the original R.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

struct Cohort256 {
  int sp;
  double age;
  double bio;
};
struct Record256 {
  int cell;
  int sp;
  double arrival;
  double probability;
  double biomass;
};

// [[Rcpp::export(rng = false)]]
Rcpp::List basefire_serotiny_build_256(
    Rcpp::List csr, Rcpp::IntegerVector cell_state,
    Rcpp::IntegerVector active_ids, Rcpp::IntegerVector active_eco,
    Rcpp::IntegerMatrix recruited_pairs, Rcpp::IntegerVector active_sero,
    Rcpp::CharacterVector species_names, Rcpp::NumericMatrix arrival,
    Rcpp::NumericMatrix probability, Rcpp::IntegerVector eco_keys,
    Rcpp::NumericMatrix anpp_by_eco, Rcpp::NumericVector ecomax_by_eco,
    int timestep) {
#include <landisR/256_serotiny_site_kernel_body.inc>
}
