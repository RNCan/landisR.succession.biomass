# Apply the scientific timestep to the shared forest. The core advances the clock.
biomass_step <- function(simulation,end_year) {
  if(!NROW(simulation$biomass_spatial_parameters))
    return(.biomass_step_original(simulation,end_year))
  old <- simulation$ctx
  ans <- .biomass_step_original(.bs52_spatial_prepare(simulation),end_year)
  .bs52_spatial_restore(ans,old)
}
.biomass_step_original <- function(simulation, end_year) {
  timestep <- as.integer(simulation$project$canonical$timestep)
  deferred <- landisR::landis_deferred_regeneration(simulation)
  if (deferred && is.null(simulation$ctx$ward_v7_groups))
    simulation$ctx$ward_v7_groups <- bs52_ward531_groups(simulation$ctx$config, native_order = TRUE)

  if (!is.null(simulation$recruitment_policy)) {
    policy <- landisR::landis_recruitment_policy(simulation,end_year)
    simulation <- landisR::landis_recruitment_prepare(simulation,end_year,policy)
    simulation$establishment$arch34_policy <- policy
  }

  pending <- simulation$pending_regeneration
  if(deferred && NROW(simulation$pending_serotiny_sources)) {
    traits <- landisR::landis_normalize_serotiny_traits(simulation$ctx$config$species)
    arrivals <- landisR::landis_serotiny_arrival(simulation,simulation$pending_serotiny_sources,traits,simulation$ward_variant)
    if(NROW(arrivals)) {
      if(NROW(pending)) pending$probability <- 1
      q <- data.frame(cell_id=as.integer(arrivals$cell_id),species=match(arrivals$species,traits$species),serotiny=TRUE,probability=arrivals$probability)
      pending <- if(NROW(pending)) rbind(pending,q) else q
    }
  }
  checkpoint <-
    .biomass_core$services$checkpoint(
      simulation$year,
      simulation$states,
      simulation$state_eco,
      simulation$cell_state,
      simulation$rng_state,
      simulation$session_signature
    )

  result <-
    bs52_run_large_landscape52(
      ctx =
        simulation$ctx,
      duration =
        end_year,
      seed =
        simulation$seed,
      engine =
        "Rcpp",
      dispersal =
        simulation$dispersal,
      ward_variant =
        simulation$ward_variant,
      output_years =
        sort(
          unique(
            c(
              0L,
              end_year
            )
          )
        ),
      checkpoint_every =
        timestep,
      output_directory =
        NULL,
      run_signature =
        simulation$session_signature,
      resume_checkpoint =
        checkpoint,
      collect_snapshots =
        TRUE,
      rng_chunk_cells =
        simulation$rng_chunk_cells,
      snapshot_compression =
        "gzip1",
      checkpoint_compression =
        "gzip1",
      establishment = simulation$establishment,
      landis_rng = simulation$landis_rng,
      deferred = deferred,
      pending_regeneration = pending
    )

  if (!is.null(simulation$recruitment_policy)) {
    simulation$establishment$arch34_policy <- NULL
    if (!length(simulation$establishment$excluded_cells) && !NROW(simulation$establishment$planting)) simulation$establishment <- NULL
  }
  if (deferred) {
    simulation$pending_regeneration <- NULL
    simulation$pending_serotiny_sources <- NULL
  }
  if (!is.null(simulation$establishment$planting)) {
    simulation$establishment$planting <- NULL
    if (!length(simulation$establishment$excluded_cells))
      simulation$establishment <- NULL
  }
  simulation$states <-
    result$states

  simulation$state_eco <-
    as.integer(
      result$state_eco
    )

  simulation$cell_state <-
    as.integer(
      result$cell_state
    )

  simulation$rng_state <-
    result$final_rng_state
  simulation$landis_rng <- result$landis_rng

  if (nrow(
        result$profile
      )) {

    simulation$profile <-
      if (!nrow(
            simulation$profile
          )) {
        result$profile
      } else {
        rbind(
          simulation$profile,
          result$profile
        )
      }
  }

  simulation
}
