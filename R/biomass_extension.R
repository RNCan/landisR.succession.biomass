# A uniform constructor; keep the historically qualified built-in engine.
biomass_succession_build <- function(project, ...) {
  if(!inherits(project,"landisR_landscape_project")) stop("Supply a shared landscape project.")
  c <- project$canonical
  fields <- c("cell_id","row","col","ecoregion_map_code","ecoregion","active","community")
  if(!all(fields %in% names(c$landscape$cells))) stop("Biomass requires ecoregion codes and initial community codes.")
  args <- list(landscape=c$landscape$cells[fields],species=c$species,duration=c$duration,
               cell_length=c$cell_length,timestep=c$timestep,name=project$name)
  if(!is.null(c$ecoregions)) args$ecoregions <- c$ecoregions
  more <- list(...)
  if(length(intersect(names(args),names(more)))) stop("Shared landscape fields must not be supplied twice.")
  do.call(landisR::landis_build,c(args,more))
}
biomass_succession_extension <- function(succession=NULL, ...) {
  force(succession); opts <- list(...)
  init <- function(project,seed,...) {
    supplied <- list(...)
    if(length(intersect(names(opts),names(supplied)))) stop("Duplicate initialization options.")
    args <- c(opts,supplied)
    if(is.null(succession)) {
      if(inherits(project,"landisR_landscape_project")) stop("Supply Biomass Succession configuration.")
      return(do.call(landisR::landis_initialize,c(list(project=project,seed=seed),args)))
    }
    if(inherits(succession,"landisR_biomass_succession"))
      return(do.call(landisR::landis_initialize,c(list(project=project,seed=seed,succession=succession),args)))
    if(!inherits(succession,"landisR_project")||inherits(succession,"landisR_landscape_project")) stop("Invalid Biomass configuration.")
    a <- project$canonical; b <- succession$canonical
    for(k in c("duration","timestep","cell_length")) if(!isTRUE(all.equal(a[[k]],b[[k]],tolerance=0))) stop("Biomass project mismatch: ",k)
    fields <- c("cell_id","row","col","active","ecoregion","ecoregion_map_code","community")
    if(!isTRUE(all.equal(a$landscape$cells[fields],b$landscape$cells[fields],tolerance=0))||
       !all(names(a$species)%in%names(b$species)) || !isTRUE(all.equal(a$species,b$species[names(a$species)],tolerance=0,check.attributes=FALSE))) stop("Biomass landscape/catalogue mismatch.")
    do.call(landisR::landis_initialize,c(list(project=succession,seed=seed),args))
  }
  # No extra biological step, history entry or RNG draw. The Core invokes the
  # established engine exactly once after the disturbance phase.
  e <- landisR::landis_extension(type="succession",initialize=function(simulation) NULL,
    step=function(simulation,state,year) list(simulation=simulation,state=state))
  attr(e,"landis_builtin_succession") <- TRUE
  e <- landisR::landis_succession_receiver(e,"biomass52",c("csr.legacy","fire.regeneration.hooks","growth"))
  # Avoid retaining the full configuration in the two step closures.
  environment(e$initialize) <- environment(e$step) <- asNamespace("landisR.succession.biomass")
  landisR::landis_extension_lifecycle(e,initialize_project=init,inspect=.biomass_extension_state,
    update=.biomass_extension_update)
}
.biomass_extension_state <- function(run,id) biomass_succession_state(run)
biomass_succession_state <- function(x) {
  if(inherits(x,"landisR_coupled_run")) x <- x$simulation
  if(!identical(x$growth_engine$id,"biomass52")) stop("Expected a Biomass simulation.")
  list(year=x$year,csr=landisR::landis_csr(x),rng=x$landis_rng,establishment=x$establishment)
}
.biomass_extension_update <- function(run,id,update) landisR::landis_apply(run,update)
