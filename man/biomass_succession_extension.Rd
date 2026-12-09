\name{biomass_succession_extension}
\alias{biomass_succession_extension}\alias{biomass_succession_build}\alias{biomass_succession_state}
\title{Biomass Succession lifecycle}
\description{Prepare Biomass Succession for the common extension list without changing the historical biological engine.}
\usage{
biomass_succession_build(project, ...)
biomass_succession_extension(succession = NULL, ...)
biomass_succession_state(x)
}
\arguments{
\item{project}{Shared landscape with ecoregion and initial community codes.}
\item{succession}{Imported Biomass configuration or complete Biomass project. NULL if the supplied project or simulation is already configured.}
\item{...}{For build, the additional tables and settings of \code{landisR::landis_build}. For extension, historical initialization options.}
\item{x}{Biomass simulation or coupled run.}
}
\details{When passing a project to landis_sim, initialization occurs before disturbances are prepared. An already initialized Biomass simulation retains its existing settings. The Core advances the historical engine once per step.}
\value{A complete Biomass project, an extension, or a list with year, CSR, RNG and establishment directives.}
