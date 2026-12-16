# ARCH09C: spatial overrides are sparse, pointer-free and private to succession.
# Their scope is future annual growth and recruitment until explicitly cleared.
.bs52_spatial_fields <- c("sep","max_anpp","max_biomass")
.bs52_spatial_empty <- function() data.frame(cell_id=integer(),species=character(),
  parameter=character(),value=double(),mode=character(),stringsAsFactors=FALSE)
.bs52_spatial_sim <- function(x) {
  sim <- if(inherits(x,"landisR_coupled_run")) x$simulation else x
  if(!inherits(sim,"landisR_simulation") || !identical(sim$growth_engine$id,"biomass52") ||
     inherits(sim$project,"landisR_landscape_project")) stop("Expected a running Biomass Succession simulation.")
  sim
}
.bs52_spatial_return <- function(x,sim) {
  if(inherits(x,"landisR_coupled_run")) {x$simulation <- sim; x} else sim
}
.bs52_spatial_key <- function(r) if(nrow(r)) paste(r$cell_id,r$species,r$parameter,sep="\r") else character()

biomass_spatial_parameters <- function(x) {
  r <- .bs52_spatial_sim(x)$biomass_spatial_parameters
  if(is.null(r)) .bs52_spatial_empty() else r
}

biomass_set_spatial_parameters <- function(x, parameters=NULL, species=NULL,
    sep=NULL, max_anpp=NULL, max_biomass=NULL, mode=c("replace","multiply")) {
  mode <- match.arg(mode); sim <- .bs52_spatial_sim(x)
  if(sim$year >= sim$project$canonical$duration) stop("Cannot edit a finished simulation.")
  ids <- sim$ctx$ids; spp <- as.character(sim$ctx$config$species$species)
  mats <- list(sep=sep,max_anpp=max_anpp,max_biomass=max_biomass)
  mats <- mats[!vapply(mats,is.null,logical(1))]
  if(!is.null(parameters)) {
    if(length(mats)||!is.null(species)) stop("Use a table OR matrices.")
    if(!is.data.frame(parameters)||anyDuplicated(names(parameters))||
       !all(c("cell_id","species")%in%names(parameters))||
       !all(names(parameters)%in%c("cell_id","species",.bs52_spatial_fields)))
      stop("Expected cell_id, species and one or more spatial parameter columns.")
    p <- parameters
  } else {
    if(!length(mats)||length(species)!=1L||is.na(species)||!species%in%spp)
      stop("Supply one known species and at least one parameter matrix.")
    p <- data.frame(cell_id=ids,species=rep(as.character(species),length(ids)))
    for(k in names(mats)) {
      m <- mats[[k]]
      if(!is.matrix(m)||!is.numeric(m)||!identical(dim(m),as.integer(c(sim$ctx$nrow,sim$ctx$ncol))))
        stop("Parameter matrix must match the complete landscape: ",k)
      if(any(!is.na(m[-ids]))) stop("Inactive cells must be NA: ",k)
      p[[k]] <- as.numeric(m[ids])
    }
  }
  fields <- intersect(.bs52_spatial_fields,names(p))
  if(!length(fields)||!is.numeric(p$cell_id)||anyNA(p$cell_id)||
     any(!is.finite(p$cell_id)|p$cell_id!=trunc(p$cell_id))||
     !all(p$cell_id%in%ids)||anyNA(p$species)||!all(p$species%in%spp)||
     anyDuplicated(p[c("cell_id","species")])) stop("Invalid/duplicate active cell and species keys.")
  if(!nrow(p)) return(x)
  r <- do.call(rbind,lapply(fields,function(k) {
    v <- p[[k]]
    if(!is.numeric(v)||any(is.nan(v))||any(!is.na(v)&(!is.finite(v)|v<0))||
       (mode=="replace" && k=="sep" && any(v>1,na.rm=TRUE))) stop("Invalid spatial parameter: ",k)
    data.frame(cell_id=as.integer(p$cell_id),species=as.character(p$species),
      parameter=rep(k,nrow(p)),value=as.numeric(v),mode=rep(mode,nrow(p)),stringsAsFactors=FALSE)
  }))
  old <- biomass_spatial_parameters(sim)
  old <- old[!.bs52_spatial_key(old)%in%.bs52_spatial_key(r),,drop=FALSE]
  # NA and a factor of one remove an existing override for the supplied key.
  r <- r[!is.na(r$value)&!(r$mode=="multiply"&r$value==1),,drop=FALSE]
  ans <- rbind(old,r)
  ans <- ans[order(ans$cell_id,match(ans$species,spp),match(ans$parameter,.bs52_spatial_fields)),,drop=FALSE]
  rownames(ans) <- NULL
  sim$biomass_spatial_parameters <- if(nrow(ans)) ans else NULL
  .bs52_spatial_return(x,sim)
}

biomass_clear_spatial_parameters <- function(x,cells=NULL,species=NULL,parameters=NULL) {
  sim <- .bs52_spatial_sim(x); r <- biomass_spatial_parameters(sim)
  if(!is.null(cells)&&(!is.numeric(cells)||anyNA(cells)||!all(cells%in%sim$ctx$ids))) stop("Unknown active cell.")
  if(!is.null(species)&&!all(species%in%sim$ctx$config$species$species)) stop("Unknown species.")
  if(!is.null(parameters)&&!all(parameters%in%.bs52_spatial_fields)) stop("Unknown parameter.")
  remove <- (is.null(cells)|r$cell_id%in%cells)&
    (is.null(species)|r$species%in%species)&(is.null(parameters)|r$parameter%in%parameters)
  r <- r[!remove,,drop=FALSE];rownames(r)<-NULL
  sim$biomass_spatial_parameters <- if(nrow(r)) r else NULL
  .bs52_spatial_return(x,sim)
}

# Resolve once per active group and year. Use exact signatures, never bin or
# round the scientific inputs. Geographic labels and the original tables are
# untouched; virtual ids live only in the private succession/serotiny call.
.bs52_spatial_prepare <- function(sim) {
  r <- sim$biomass_spatial_parameters
  if(!NROW(r)) return(sim)
  ctx <- sim$ctx
  pos <- match(r$cell_id,ctx$ids)
  sp <- match(r$species,ctx$config$species$species)
  par <- match(r$parameter,.bs52_spatial_fields)
  if(anyNA(pos)||anyNA(sp)||anyNA(par)) stop("Spatial override no longer matches the project.")
  ord <- order(pos,sp,par,method="radix")
  r <- r[ord,,drop=FALSE]; pos <- pos[ord];sp <- sp[ord];par <- par[ord]
  runs <- split(seq_along(pos),factor(pos,levels=unique(pos)))
  affected <- pos[vapply(runs,function(i)i[1L],integer(1))]
  eco <- as.integer(ctx$active_eco)
  parent <- seq_len(max(eco))
  # %a is hexadecimal floating point: identical signature means exact same values.
  sig <- paste(eco[affected],vapply(runs,function(i)
    paste(paste(sp[i],par[i],r$mode[i],sprintf("%a",r$value[i]),sep=":"),collapse=";"),""),sep="|")
  first <- !duplicated(sig)
  group <- match(sig,sig[first])
  groups <- unname(lapply(runs[first],function(i)r[i,c("species","parameter","value","mode"),drop=FALSE]))
  nbase <- length(parent)
  if(as.double(nbase)+length(groups)>.Machine$integer.max) stop("Too many spatial parameter classes.")
  parent <- c(parent,eco[affected[first]])
  eco[affected] <- as.integer(nbase+group)
  # Split only by (existing CSR state, new parameter group). Direct gather
  # of cohort arrays preserves order/biomass exactly and never invokes spinup.
  key <- paste(sim$cell_state,eco,sep=":")
  take <- !duplicated(key)
  old <- sim$cell_state[take]
  store <- sim$states
  if(!identical(as.integer(old),seq_len(length(store$offset)-1L))) {
    count <- diff(store$offset)[old]
    total <- sum(as.double(count))
    if(total>.Machine$integer.max) stop("Spatial state split exceeds CSR capacity.")
    ix <- if(total) sequence(count,from=store$offset[old]+1L) else integer()
    store$offset <- as.integer(c(0,cumsum(as.double(count))))
    for(k in c("species_id","age","biomass")) store[[k]] <- store[[k]][ix]
  }
  sim$states <- store
  sim$state_eco <- eco[take]
  sim$cell_state <- as.integer(match(key,key[take]))
  ctx$active_eco <- eco;ctx$eco[ctx$ids] <- eco
  ctx$state_eco <- sim$state_eco;ctx$cell_state <- sim$cell_state;ctx$states <- store
  ctx$config$arch09_spatial <- list(parent=parent,nbase=nbase,groups=groups,
                                    cache=new.env(parent=emptyenv()))
  sim$ctx <- ctx
  sim
}

.bs52_spatial_restore <- function(sim,original_ctx) {
  p <- sim$ctx$config$arch09_spatial
  if(is.null(p)) return(sim)
  sim$state_eco <- as.integer(p$parent[sim$state_eco])
  if(anyNA(sim$state_eco)||
     !identical(sim$state_eco[sim$cell_state],as.integer(original_ctx$active_eco)))
    stop("Spatial growth state remapping invariant failed.")
  # Keep a lazily constructed Ward geometry cache; don't persist virtual codes.
  original_ctx$ward_v7_groups <- sim$ctx$ward_v7_groups
  original_ctx$states <- sim$states
  original_ctx$state_eco <- sim$state_eco
  original_ctx$cell_state <- sim$cell_state
  sim$ctx <- original_ctx
  sim
}

.bs52_spatial_dynamic <- function(config,year,eco) {
  x <- config$arch09_spatial
  base <- x$parent[eco]
  if(length(base)!=1L||is.na(base)) stop("Unknown virtual parameter class.")
  cache <- x$cache
  key <- paste(year,base,sep=":")
  if(!exists(key,cache,inherits=FALSE))
    assign(key,.bs52_dynamic_base_at(config,year,base),cache)
  p <- get(key,cache,inherits=FALSE)
  if(eco>x$nbase) {
    r <- x$groups[[eco-x$nbase]]
    for(k in unique(r$parameter)) {
      z <- r[r$parameter==k,,drop=FALSE]; j <- match(z$species,p$species)
      v <- ifelse(z$mode=="multiply",p[[k]][j]*z$value,z$value)
      if(any(!is.finite(v)|v<0)) stop("Nonfinite/negative effective spatial parameter.")
      if(k=="sep") v <- pmin(1,v)
      p[[k]][j] <- v
    }
  }
  if(max(p$max_biomass)<=0) stop("At least one species must have positive effective max_biomass in each cell.")
  p
}

.bs52_shade_thresholds <- function(config,eco) {
  if(!is.null(config$arch09_spatial)) eco <- config$arch09_spatial$parent[as.integer(eco)]
  config$shade[[as.character(eco)]][order(config$shade$shade)]
}
