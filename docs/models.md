# The fitted models

[← AGENTS.md](../AGENTS.md)

Each feature notebook saves its models in `models/<feature>/` *(data)*. The file to use is
the **bundle**, `<species>_core_bundle.rds`: the fitted model packaged with what is needed to
predict from it, written by `save_model_bundle()` in `R/functions.R`. The action-potential
waveform features (amplitude, half-width, threshold, upstroke and downstroke) are modelled
over the action-potential number, in `<species>_core_by_apnr_bundle.rds`; the paper reports
the first action potential. The early-spike proportion's bundle is
`<species>_core_glm_bundle.rds`. `models/README.md` lists the other variants.

## What a bundle holds

| Field | Contents |
|---|---|
| `engine` | `"glmmTMB"`, or `"gamlssMX"` for the two-component mixtures of the firing properties |
| `model` | the fitted model |
| `dat` | the cells it was fitted on, with the scaled covariates |
| `response_name`, `mean_formula`, `disp_formula`, `family` | the response column and the model's formulas and family |
| `age_sf`, `soma_sf` | the scale factors: age in the model is `age / age_sf`, soma depth `depth / soma_sf` |
| `back_transform`, `shift` | from the fitted scale to the original units: `exp(fitted) + shift` for `"exp"`, `fitted + shift` for `"identity"` (the shift is 0 except for the sag ratio) |
| `age_grid` | the age grid of the species used for the trajectories |
| `species`, `feature`, `var_scale_factor`, `repo_commit`, `r_version`, `created_at_utc` | provenance |

## A trajectory at chosen ages

The population trajectory at the median soma depth, as the notebooks' Trajectories section
computes it, for a single-value feature fitted with glmmTMB. In R 4.5.2 with the packages of
`renv.lock`, from the repository root:

```r
library(glmmTMB); library(splines)
b <- readRDS("models/input_resistance/human_core_bundle.rds")
emm <- sjPlot::get_model_data(
  b$model, type = "emm",
  terms = c("age_scaled [all]",
            paste0("soma_depth_scaled [", median(b$dat$soma_depth_scaled), "]")))
tr <- data.frame(age = emm$x * b$age_sf,              # years
                 fit = exp(emm$predicted),            # back_transform "exp", shift 0
                 lo  = exp(emm$conf.low), hi = exp(emm$conf.high))
tr[which.min(abs(tr$age - 20)), ]   # 19.9 years: 59.3 MOhm (95% CI 52.6 to 66.9)
```

For a feature with `back_transform = "identity"`, use the predictions as they are, plus the
shift. For the firing-property mixtures and the action-potential waveform features, the
notebook of the feature shows how its trajectories are computed.

These are the fitted mean trajectories. The variability around them, the maturation peaks
and the confidence bands of the paper's figures come from the bootstrap (see
[recipes.md](recipes.md)).
