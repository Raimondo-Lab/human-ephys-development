# Bootstrap harness of the SHERPA generator: synthetic populations matched to the recorded cells.
# Needs (loaded by the caller): the generator internals (.stage1_sample, .assign_component,
# .stage2_sample). Sourced by stability_setup.R.

# Synthetic features (the 21 clustering columns) for a scaffold, drawn with the internal stage
# functions of SHERPA's generate_population().
gen_matched <- function(scaffold, bundles, gen_data, key2col) {
  s1   <- .stage1_sample(scaffold, bundles, gen_data)
  comp <- .assign_component(scaffold, s1$normal_scores, bundles, gen_data,
                            condition_on_passive = TRUE)
  # the Stage-1 latents drive the cross-stage copula
  s2  <- .stage2_sample(scaffold, comp, bundles, gen_data,
                        stage1_Z = s1$normal_scores)
  syn <- cbind(as.data.frame(s1$values_orig), as.data.frame(s2))
  colnames(syn) <- key2col[colnames(syn)]
  syn
}
