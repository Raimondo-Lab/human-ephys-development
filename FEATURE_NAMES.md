# Feature names

The manuscript and the code name some features differently. The code keeps the
working names the analysis was built with; the manuscript uses the names below.
The code name is the folder under `features/` and the stem of the notebook, report
and table file names. The data columns are the column names in the input files
(see `data/README.md`).

| Domain | Name in the manuscript | Code name | Data column, human | Data column, mouse |
|---|---|---|---|---|
| **Subthreshold properties** | Input resistance | `input_resistance` | `Ri` | `Ri` |
|  | Membrane time constant | `tau` | `Tau` | `Tau` |
|  | Sag ratio | `sag_ratio` | `SagRatio` | `SagRatio` |
|  | Resting Vm | `basevm` | `BaseVm` | `BaseVm` |
| **Excitability** | Rheobase | `rheobase` | `Rheobase` | `Rheobase` |
|  | Chronaxie | `chronaxie` | `Chronaxie` | `Chronaxie` |
| **Action potential waveform** | Threshold | `threshold` | `ThreshNN` | `ThreshNN` |
|  | Amplitude | `amplitude` | `AmplitudeNN` | `AmplitudeNN` |
|  | Half-width | `halfwidth` | `HalfwidthNN` | `HalfwidthNN` |
|  | Upstroke | `maxdvdt` | `MaxDvdtNN` | `MaxDvdtNN` |
|  | Downstroke | `mindvdt` | `MinDvdtNN` | `MinDvdtNN` |
| **Action potential stability** | AP stability index | `ap_stability` | `APstabilityPCA` | `APstabilityPCA` |
|  | Threshold ratio | `thresh_ratio` | `threshRatio` | `threshRatio` |
|  | Amplitude ratio | `amp_ratio` | `ampRatio` | `ampRatio` |
|  | Half-width ratio | `halfwidth_ratio` | `halfwidthRatio` | `halfwidthRatio` |
|  | Upstroke ratio | `maxdvdt_ratio` | `maxdvdtRatio` | `maxdvdtRatio` |
|  | Downstroke ratio | `mindvdt_ratio` | `mindvdtRatio` | `mindvdtRatio` |
| **Firing properties** | Burst index | `isi_ratio` | `IsiRatio` | `ISIratio` |
|  | Local variation | `local_variation` | `LocalVariation` | `LocalVariation` |
|  | Max firing frequency | `max_freq` | `MaxFreq` | `MaxFreq` |
|  | Max ISI ratio | `max_ratio` | `MaxRatio` | `MaxISIratio` |
|  | Early spike proportion | `early_spike_proportion` | `EarlySpikeProportion` | `EarlySpikeProp` |

For the five action potential waveform features the notebooks, reports and tables
carry the suffix `_by_apnr` (for example `amplitude_by_apnr`), because they model the
property by action potential number. `NN` in their data columns is the two-digit
action potential number (`Amplitude01`, `Amplitude10`).
