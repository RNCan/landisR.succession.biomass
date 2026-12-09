// 252: detect mature pre-fire serotinous sources in compact CSR state.
// Strictly deterministic: no R RNG use and no change to simulator objects.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <vector>
using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
Rcpp::List basefire_prefire_csr_252(
    Rcpp::List state_store,
    Rcpp::IntegerVector cell_state,
    Rcpp::IntegerVector active_positions,
    Rcpp::IntegerVector cell_ids,
    Rcpp::IntegerVector serotiny_species_1based,
    Rcpp::NumericVector maturity,
    int species_id_base) {
#include <landisR/252_serotiny_csr_body.inc>
}
