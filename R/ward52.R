# Ward source references: Library-Succession 8c8617d (2019), 008c84f (2022).
# See reference/*.cs. Analytical probabilities reproduce marginal event laws,
# not LANDIS random-number streams. Input matrices use [row, column].
bs52_ward_neighborhood <- function(cell_length, max_seed_distance) landisR::landis_ward_neighborhood(cell_length, max_seed_distance)
bs52_ward2019_support_limit <- function(maximum, cell_length) landisR::landis_ward2019_support_limit(maximum, cell_length)
bs52_ward_kernel <- function(distance, effective, maximum, cell_length) landisR::landis_ward_kernel(distance, effective, maximum, cell_length)
bs52_ward_probability <- function(mature, active, targets, effective, maximum,
                                  cell_length, neighborhood,
                                  variant = c("ward2019", "ward2022")) landisR::landis_ward_probability(mature, active, targets, effective, maximum, cell_length, neighborhood, match.arg(variant))

# One synchronous sexual-reproduction step for a small/medium R landscape.
# cohorts is a list of length length(ecoregion), in R column-major cell order.
# No growth or disturbance is performed here. Freeze source maturity for this step.
bs52_ward_recruit_landscape <- function(cohorts, ecoregion, config, year,
                                        variant = "ward2019", mode = c("ward", "local"),
                                        stochastic = TRUE) {
  mode <- match.arg(mode)
  if (!is.matrix(ecoregion) || length(cohorts) != length(ecoregion) || anyNA(ecoregion))
    stop("Need ecoregion matrix and one cohort table per cell")
  active <- ecoregion > 0
  ids <- which(active); targets <- arrayInd(ids, dim(ecoregion))
  species <- config$species$species
  if (!length(ids)) return(list(cohorts = cohorts, establishment = data.frame()))
  probabilities <- matrix(0, length(ids), length(species), dimnames = list(NULL,species))
  neighborhood <- bs52_ward_neighborhood(config$cell_length,
                                         max(config$species$max_seed_distance))
  for (j in seq_along(species)) {
    sp <- config$species[j, ]
    mature <- matrix(FALSE, nrow(ecoregion), ncol(ecoregion))
    mature[ids] <- vapply(ids, function(id) {
      x <- cohorts[[id]]
      any(x$species == sp$species & x$age >= sp$maturity & x$biomass > 0)
    }, logical(1))
    probabilities[,j] <- if (mode == "local") as.numeric(mature[ids]) else
      bs52_ward_probability(mature, active, targets, sp$effective_seed_distance,
        sp$max_seed_distance, config$cell_length, neighborhood, variant)
  }
  params_by_eco <- lapply(unique(ecoregion[ids]), function(e)
    bs52_dynamic_at(config, year, e))
  names(params_by_eco) <- as.character(unique(ecoregion[ids]))
  records <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    id <- ids[k]; eco <- ecoregion[id]
    result <- bs52_establish(cohorts[[id]], params_by_eco[[as.character(eco)]],
      config, eco, config$timestep, stochastic, probabilities[k, ])
    cohorts[[id]] <- result$cohorts
    records[[k]] <- transform(result$establishment, cell_id = id,
                              row = targets[k,1], col = targets[k,2], year = year)
  }
  list(cohorts = cohorts, establishment = do.call(rbind, records))
}
