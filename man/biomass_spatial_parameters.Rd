\name{biomass_spatial_parameters}
\alias{biomass_spatial_parameters}
\alias{biomass_set_spatial_parameters}
\alias{biomass_clear_spatial_parameters}
\title{Cell-specific dynamic parameters for Biomass Succession}
\description{Set, inspect or remove persistent cell-by-species overrides of the existing Biomass Succession annual dynamic parameters. Geographic ecoregions are not reassigned.}
\usage{
biomass_set_spatial_parameters(x, parameters = NULL, species = NULL,
  sep = NULL, max_anpp = NULL, max_biomass = NULL,
  mode = c("replace", "multiply"))

biomass_spatial_parameters(x)

biomass_clear_spatial_parameters(x, cells = NULL, species = NULL,
  parameters = NULL)
}
\arguments{
\item{x}{A Biomass Succession simulation or coupled run at a completed boundary.}
\item{parameters}{For setting, a data frame with unique cell_id and species pairs and one or more of sep, max_anpp and max_biomass. For clearing, optional character names of the parameters to remove.}
\item{species}{For matrix inputs, one known species. For clearing, optional vector of species to remove.}
\item{sep, max_anpp, max_biomass}{Optional numeric matrices with the full landscape dimensions, R column-major cell IDs, and NA on inactive cells. Supply either matrices or a table.}
\item{mode}{Replace the baseline value, or multiply the annual ecoregional baseline.}
\item{cells}{Optional active cell identifiers to clear. NULL selects all.}
}
\details{
Values are applied at future succession steps and relevant immediate post-fire regeneration. In the table interface only supplied parameter columns are edited. NA removes an override for that supplied key; in multiplication mode a factor of one also removes it. Unsupplied keys are unchanged. Repeated calls replace, rather than compound, the prior override. The change is persistent until removed. Multiplication follows subsequent annual changes in the baseline ecoregional tables; replacement remains constant. SEP replacements must be in [0,1]; SEP multipliers are nonnegative and effective probabilities are capped at one. Growth parameters and multipliers must be finite and nonnegative. At least one species must have positive effective max_biomass in each cell; the effective values are validated at evaluation. The units of max_anpp and max_biomass are the existing Biomass Succession units (g/m2/year and g/m2). The existing biological equations, dispersal algorithm, disturbance order and RNG are retained. A local max_biomass change can also affect shading and the initial biomass of recruits through the existing model. This is not a direct edit of existing cohort biomass.

Only temporary succession parameter classes are constructed, using geographic ecoregion and exact override signatures. States may be split in the private CSR representation, then mapped back to the geographic classes. Geographic labels and perturbation parameter tables remain unchanged. Many unique parameter combinations can increase computation and memory. The sparse directives are retained in the coupled run and its ordinary landis_save bundle. No support for PnET or landscape-only simulations is implied.

}
\value{Setting or clearing returns an updated simulation or coupled run; inspection returns a sparse data frame with cell_id, species, parameter, value and mode.}
\examples{
\dontrun{
run <- biomass_set_spatial_parameters(
  run, parameters = data.frame(cell_id = c(10L, 11L),
    species = "ABIE.BAL", max_anpp = c(0.8, 1.2)),
  mode = "multiply")
run <- landisR::landis_sim(run, steps = 1L)
biomass_spatial_parameters(run)
run <- biomass_clear_spatial_parameters(run, cells = 10L)
}
}
