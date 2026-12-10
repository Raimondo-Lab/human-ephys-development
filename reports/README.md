# Rendered reports

Each report is the rendered form of a notebook under `features/` or `clustering/`: one
self-contained HTML file with the code, the output and the figures. Download a file and
open it in a browser. Features are listed under the names used in the manuscript;
[`FEATURE_NAMES.md`](../FEATURE_NAMES.md) gives the matching code names.

## Subthreshold properties

| Feature | Human | Mouse |
|---|---|---|
| Input resistance | [report](human/human_analysis_input_resistance.html) | [report](mouse/mouse_analysis_input_resistance.html) |
| Membrane time constant | [report](human/human_analysis_tau.html) | [report](mouse/mouse_analysis_tau.html) |
| Sag ratio | [report](human/human_analysis_sag_ratio.html) | [report](mouse/mouse_analysis_sag_ratio.html) |
| Resting Vm | [report](human/human_analysis_basevm.html) | [report](mouse/mouse_analysis_basevm.html) |

## Excitability

| Feature | Human | Mouse |
|---|---|---|
| Rheobase | [report](human/human_analysis_rheobase.html) | [report](mouse/mouse_analysis_rheobase.html) |
| Chronaxie | [report](human/human_analysis_chronaxie.html) | [report](mouse/mouse_analysis_chronaxie.html) |

## Action potential waveform

| Feature | Human | Mouse |
|---|---|---|
| Threshold | [report](human/human_analysis_threshold_by_apnr.html) | [report](mouse/mouse_analysis_threshold_by_apnr.html) |
| Amplitude | [report](human/human_analysis_amplitude_by_apnr.html) | [report](mouse/mouse_analysis_amplitude_by_apnr.html) |
| Half-width | [report](human/human_analysis_halfwidth_by_apnr.html) | [report](mouse/mouse_analysis_halfwidth_by_apnr.html) |
| Upstroke | [report](human/human_analysis_maxdvdt_by_apnr.html) | [report](mouse/mouse_analysis_maxdvdt_by_apnr.html) |
| Downstroke | [report](human/human_analysis_mindvdt_by_apnr.html) | [report](mouse/mouse_analysis_mindvdt_by_apnr.html) |

## Action potential stability

| Feature | Human | Mouse |
|---|---|---|
| AP stability index | [report](human/human_analysis_ap_stability.html) | [report](mouse/mouse_analysis_ap_stability.html) |
| Threshold ratio | [report](human/human_analysis_thresh_ratio.html) | [report](mouse/mouse_analysis_thresh_ratio.html) |
| Amplitude ratio | [report](human/human_analysis_amp_ratio.html) | [report](mouse/mouse_analysis_amp_ratio.html) |
| Half-width ratio | [report](human/human_analysis_halfwidth_ratio.html) | [report](mouse/mouse_analysis_halfwidth_ratio.html) |
| Upstroke ratio | [report](human/human_analysis_maxdvdt_ratio.html) | [report](mouse/mouse_analysis_maxdvdt_ratio.html) |
| Downstroke ratio | [report](human/human_analysis_mindvdt_ratio.html) | [report](mouse/mouse_analysis_mindvdt_ratio.html) |

## Firing properties

| Feature | Human | Mouse |
|---|---|---|
| Burst index | [report](human/human_analysis_isi_ratio.html) | [report](mouse/mouse_analysis_isi_ratio.html) |
| Local variation | [report](human/human_analysis_local_variation.html) | [report](mouse/mouse_analysis_local_variation.html) |
| Max firing frequency | [report](human/human_analysis_max_freq.html) | [report](mouse/mouse_analysis_max_freq.html) |
| Max ISI ratio | [report](human/human_analysis_max_ratio.html) | [report](mouse/mouse_analysis_max_ratio.html) |
| Early spike proportion | [report](human/human_analysis_early_spike_proportion.html) | [report](mouse/mouse_analysis_early_spike_proportion.html) |

## Clustering, Patch-seq and stage comparisons (human)

| Analysis | Notebook | Report |
|---|---|---|
| Clustering and staging | `clustering/human_cluster_master.qmd` | [report](human/cluster_master.html) |
| Patch-seq projection | `clustering/patchseq/human_patchseq_master.qmd` | [report](human/human_patchseq_master.html) |
| Soma depth and age by e-state | `features/depth_age/human_analysis_depth_age.qmd` | [report](human/human_analysis_depth_age.html) |
| Input-output curves by age category and e-state | `features/io_curves/human_analysis_io_curves.qmd` | [report](human/human_analysis_io_curves.html) |
| Resonance by e-state | `features/resonance/human_analysis_resonance.qmd` | [report](human/human_analysis_resonance.html) |

