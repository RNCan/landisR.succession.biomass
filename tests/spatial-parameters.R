library(landisR)
library(landisR.succession.biomass)
# Historical synthetic fixture from ARCH07F/test_parameter_updates_top.R, with BDA trace enabled.
options(OutDec=".",landisR.progress=FALSE)
sp <- data.frame(species="PINU.BAN",longevity=120L,maturity=15L,shade_tolerance=1L,fire_tolerance=3L,
  effective_seed_distance=100,max_seed_distance=250,vegetative_probability=0,min_sprout_age=0L,max_sprout_age=0L,post_fire_regeneration="serotiny")
grid <- expand.grid(row=1:5,col=1:5);grid$cell_id <- seq_len(nrow(grid));grid$ecoregion_map_code<-1L;grid$ecoregion<-"eco1";grid$active<-TRUE;grid$community<-1L
project <- landis_build(landscape=grid[c("cell_id","row","col","ecoregion_map_code","ecoregion","active","community")],species=sp,
  species_parameters=data.frame(species=sp$species,leaf_longevity=3,woody_decay=0.05,mortality_shape=15,growth_shape=0.5,leaf_lignin=0.2),
  ecoregions=data.frame(map_code=1L,ecoregion="eco1",active=TRUE,description="test"),ecoregion_parameters=data.frame(ecoregion="eco1",aet=600),
  dynamic=data.frame(year=0L,ecoregion="eco1",species=sp$species,sep=1,max_anpp=100,max_biomass=5000),
  initial_cohorts=data.frame(map_code=1L,species=sp$species,age=40L,biomass=1000),
  shade=data.frame(shade=1:5,eco1=c(0,0.2,0.4,0.6,0.8)),light=data.frame(shade_tolerance=1:5,shade_0=1,shade_1=1,shade_2=1,shade_3=1,shade_4=1,shade_5=1),
  fire_reductions=data.frame(severity=1:5,wood_reduction=0,litter_reduction=0.5),duration=30L,cell_length=100,timestep=10L,
  seeding_algorithm="WardSeedDispersal",spinup_cohorts=FALSE,spinup_mortality_fraction=0,initial_mode="explicit_biomass",community_codes=1L,name="ARCH02_Biomass")
sim <- landis_initialize(project,seed=4357L,recruitment_rng="landis_v7",regeneration_mode="landis_v7")
# Non-serotinous species, so the recruitment gate is exercised without fire.
ca <- project$canonical
ca$species$post_fire_regeneration <- "none"
if("serotiny_type"%in%names(ca$species))ca$species$serotiny_type<-"none"
if("serotiny_dispersal"%in%names(ca$species))ca$species$serotiny_dispersal<-"none"
# Annual baseline changes within a timestep: multiplication must follow them.
z <- ca$dynamic;z$year <- 15L;z$max_anpp <- 120
ca$dynamic <- rbind(ca$dynamic,z)
project2 <- landis_apply(sim,landis_update(canonical=ca))$project
s0 <- landis_initialize(project2,seed=4357L,recruitment_rng="landis_v7",regeneration_mode="landis_v7")
s0 <- landis_step(s0,1L,progress=FALSE)
ids <- c(1L,2L,6L)
species <- sp$species
expect_error <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
forest <- function(s) {
  x <- landis_state(s,"cohorts")
  x <- x[order(x$cell_id,x$species,x$age,x$biomass),c("cell_id","species","age","biomass"),drop=FALSE]
  rownames(x)<-NULL;x
}
# No-op updates do not alter any biological state or RNG.
baseline <- landis_step(s0,1L,progress=FALSE)
neutral <- biomass_set_spatial_parameters(s0,species=species,max_anpp=matrix(1,5,5),mode="multiply")
stopifnot(!nrow(biomass_spatial_parameters(neutral)))
neutral <- landis_step(neutral,1L,progress=FALSE)
stopifnot(identical(landis_csr(baseline),landis_csr(neutral)),identical(baseline$landis_rng,neutral$landis_rng))
# Spatial branch; simulate a hand-built two-ecoregion reference with the old
# dynamic-table interface, independently of the new group/splitting logic.
mat <- matrix(NA_real_,5,5);mat[ids]<-0.5
s <- biomass_set_spatial_parameters(s0,species=species,max_anpp=mat,mode="multiply")
s <- biomass_set_spatial_parameters(s,parameters=data.frame(cell_id=ids,species=species,sep=0,max_biomass=3000))
stopifnot(identical(forest(s),forest(s0)),identical(s$landis_rng,s0$landis_rng),nrow(biomass_spatial_parameters(s))==9L)
# Explicit validation of effective annual values before growth.
prep <- getFromNamespace(".bs52_spatial_prepare","landisR.succession.biomass")(s)
dyn <- getFromNamespace("bs52_dynamic_at","landisR.succession.biomass")
k <- prep$ctx$active_eco[match(ids[1L],prep$ctx$ids)]
stopifnot(dyn(prep$ctx$config,11L,k)$max_anpp==50,dyn(prep$ctx$config,15L,k)$max_anpp==60,
          dyn(prep$ctx$config,15L,k)$sep==0,dyn(prep$ctx$config,15L,k)$max_biomass==3000)
# Independent fake-ecoregion reference, permitted by the existing Core API.
c <- s0$project$canonical
c$landscape$cells$ecoregion[ids] <- "eco2"
c$landscape$cells$ecoregion_map_code[ids] <- 2L
e <- c$ecoregions[1L,,drop=FALSE];e$map_code<-2L;e$ecoregion<-"eco2";c$ecoregions<-rbind(c$ecoregions,e)
e <- c$ecoregion_parameters[1L,,drop=FALSE];e$ecoregion<-"eco2";c$ecoregion_parameters<-rbind(c$ecoregion_parameters,e)
c$shade$eco2 <- c$shade$eco1
d <- c$dynamic;d$ecoregion<-"eco2";d$sep<-0;d$max_anpp<-d$max_anpp*0.5;d$max_biomass<-3000
c$dynamic <- rbind(c$dynamic,d)
ref <- landis_apply(s0,landis_update(canonical=c))
ref <- landis_step(ref,1L,progress=FALSE)
out <- landis_step(s,1L,progress=FALSE)
stopifnot(identical(forest(out),forest(ref)),identical(out$landis_rng,ref$landis_rng),
          identical(out$project,s0$project),identical(out$ctx$active_eco,s0$ctx$active_eco),
          identical(out$state_eco[out$cell_state],as.integer(out$ctx$active_eco)),
          is.null(out$ctx$config$arch09_spatial))
stopifnot(!identical(forest(out),forest(baseline)))
# Clear and validation. Invalid inputs never alter the source object.
r <- biomass_clear_spatial_parameters(out,cells=ids[1L],parameters="sep")
stopifnot(nrow(biomass_spatial_parameters(r))==8L)
r <- biomass_clear_spatial_parameters(r);stopifnot(!nrow(biomass_spatial_parameters(r)))
expect_error(biomass_set_spatial_parameters(s0,data.frame(cell_id=100L,species=species,sep=.2)))
expect_error(biomass_set_spatial_parameters(s0,data.frame(cell_id=1L,species=species,sep=1.2)))
expect_error(biomass_set_spatial_parameters(s0,data.frame(cell_id=c(1L,1L),species=species,max_anpp=100)))
expect_error(biomass_set_spatial_parameters(s0,species=species,max_anpp=matrix(1,4,5)))
expect_error(biomass_set_spatial_parameters(s0,data.frame(cell_id=1L,species=species,max_biomass=-1)))
# Immediate post-fire serotiny: known mature local sources in both cells;
# SEP=0 excludes only one, while the other recruits deterministically.
f0 <- landis_initialize(project,seed=4357L)
f0 <- biomass_set_spatial_parameters(f0,data.frame(cell_id=1L,species=species,sep=0))
f1 <- landis_fire(f0,cells=c(1L,2L),update=landis_update(clear_cells=c(1L,2L)),
                  severity=5,stochastic=FALSE)
fco <- landis_state(f1,"cohorts")
stopifnot(!any(fco$cell_id==1L),any(fco$cell_id==2L&fco$age==1L),
          identical(f1$ctx$active_eco,f0$ctx$active_eco))
# Rectangular masked matrix: cell numbering is column-major, never raster row-major.
ca <- project$canonical
g <- expand.grid(row=1:3,col=1:4);g$cell_id<-seq_len(nrow(g))
g$ecoregion_map_code<-1L;g$ecoregion<-"eco1";g$active<-TRUE;g$community<-1L
g$active[5L]<-FALSE;g$ecoregion_map_code[5L]<-0L;g$ecoregion[5L]<-"inactive";g$community[5L]<-0L
ca$landscape$cells<-g[c("cell_id","row","col","ecoregion_map_code","ecoregion","active","community")]
e<-ca$ecoregions[1L,,drop=FALSE];e$ecoregion<-"inactive";e$map_code<-0L;e$active<-FALSE
ca$ecoregions<-rbind(ca$ecoregions,e)
p2 <- getFromNamespace("landisR_project","landisR")(ca,source_type="test")
masked<-landis_initialize(p2,seed=4357L)
m<-matrix(NA_real_,3,4);m[2,3]<-.25
masked<-biomass_set_spatial_parameters(masked,species=species,max_anpp=m,mode="multiply")
stopifnot(identical(biomass_spatial_parameters(masked)$cell_id,8L))
m[5L]<-0.5
expect_error(biomass_set_spatial_parameters(masked,species=species,max_anpp=m,mode="multiply"))
cat("PASS_ARCH09C_SPATIAL_REFERENCE\n")
