# Fitted models

This folder is empty in this release. The fitted model objects will be released
together with the data. The coefficient tables in `output/` describe every
fitted model.

When a notebook is rendered it writes its fitted model objects here, under
`models/<feature>/`:

- `<species>_core.rds`: the selected core model (`glmmTMB` or `gamlssMX` fit).
- `<species>_core_bundle.rds`: the same fit packaged with its formulas, family,
  scale factors and age grid, so it can be used for prediction without
  re-sourcing the helpers (see `save_model_bundle()` in `R/functions.R`).
- Variants where the notebook fits them: `_sex`, `_by_apnr`, `_infant_ns2`,
  `_infant_ns3`, `_infant_gamlss_df5`, and the leave-one-subject-out
  cross-validation results `*_loo_cv_data.rds`.
