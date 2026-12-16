# 0.1.0.9014

- Add sparse cell/species spatial overrides for SEP, maxANPP and maxAGB in the R boundary adapter; no change to C++ growth kernels.

# landisR.succession.biomass 0.1.0.9013

- ARCH07A2: shared native services and/or boundary coupling updates; see qualification report.

# 0.1.0.9012

- ARCH07A: share ordered Ward traversal / regeneration eligibility; keep model-specific arithmetic, gates and RNG order.

# landisR.succession.biomass 0.1.0.9010

- ARCH0304 candidate: Shared Ward helpers and recruitment policies; explicit strict and kernel serotiny in deferred mode.

# landisR.succession.biomass 0.1.0.9009

- Declare receiver capabilities in the existing version-2 backend. No growth, reproduction, RNG or native kernel changes.

# landisR.succession.biomass 0.1.0.9008

- Read the LANDIS-II Biomass Succession configuration independently of the landscape.

# landisR.succession.biomass 0.1.0.9005

- Report growth, regeneration and output writing in the console progress bar
  for `landisR::landis_run()`.

# landisR.succession.biomass 0.1.0.9004

- Index explicit initial cohorts by MapCode and reuse their ordered groups.
- Provide a versioned binary canonical cache with input checksums.

# landisR.succession.biomass 0.1.0.9002

- Keep new age-one cohorts with their existing species group in the CSR store.
  When a disturbance leaves tied-age cohorts of different species, this preserves
  the species encounter order used by LANDIS-II during biomass competition.
