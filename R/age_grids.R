# Age grids for trajectory predictions, in scaled age (Age / 10), and a resolver by name.
# Used by save_model_bundle() (R/functions.R).

age_grid_human <- seq(0.09, 5.5, length.out = 100)
age_grid_mouse <- seq(0.086, 8.6, length.out = 100)

# Human grid extended down to the youngest infant (scaled age ~0.008).
age_grid_human_infant <- seq(0.008, 5.5, length.out = 100)

# Returns the grid named by `spec`: "human", "mouse" or "human_infant" (bundle$age_grid_spec).
resolve_age_grid <- function(spec) {
  switch(spec,
    human        = age_grid_human,
    mouse        = age_grid_mouse,
    human_infant = age_grid_human_infant,
    stop("resolve_age_grid: no canonical age grid for spec '", spec, "'"))
}
