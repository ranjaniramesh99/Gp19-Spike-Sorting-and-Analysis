> **Updated version:** Read UPGRADE_GUIDE.md first. The text below documents the original implementation; its old test results and path instructions do not apply to this revision.

# Spike sorting and analysis pipeline (580.484 project, steps 1–8)

One script, `run_full_pipeline.m`, runs the entire project on both datasets:

1. Filter and detect spikes (step 1).
2. Merge detections across sites (step 2).
3. Cluster (step 3).
4. Assess unit quality and compare with a second sorter (step 4).
5. Rasters, PSTHs and tuning (steps 6–7).
6. Cross-correlograms (step 8).
7. Compare the two datasets.

Each dataset is loaded and filtered **once**, and every later step uses the same filtered data.

Testing: in GNU Octave 8.4 the whole pipeline was run on two synthetic recordings written in the real Open Ephys file formats, with planted neurons whose answers are known, and all 29 checks pass. A separate test of steps 4–8 passes 35 of 35. I haven't run it in MATLAB, so run the test there first. It needs MATLAB R2016b or newer, the Signal Processing Toolbox, the Statistics and Machine Learning Toolbox, and `load_open_ephys_data.m`.

## How to run

1. **Put all these files in one folder** and set that folder as MATLAB's current folder.
2. **Open `test_full_pipeline_synthetic.m`**, set `toolsDir` to the folder containing `load_open_ephys_data.m`, and run it. It takes a few minutes and uses no real data: it writes two fake recordings to your temp folder and runs everything on them. Every line should say PASS. If anything errors, send me the red text.
3. **Open `run_full_pipeline.m`** and fill in the SETTINGS block:
   - `toolsDir`
   - each dataset's folder, channel map, `stimulus.m` and `all_channels.events`
   - your final sorting settings: `P.band`, `P.kThr`, `P.detector`, `P.exampleChannel`
4. **Run it.** Each dataset takes several minutes, mostly loading 62 channels. `DATASETS_TO_RUN = 1` runs one dataset at a time; the other is then loaded from its saved results for the comparison.
5. **Redoing only steps 4–8 later** (for example with different single-unit criteria) doesn't need a re-sort: run `run_analysis.m`, which reads the saved `dsN_sorting_results.mat`.

Every setting is listed and explained in `sort_defaults.m` (sorting) and `ana_defaults.m` (analysis). Override them in `run_full_pipeline.m`, not in those files.

## Output (`pipeline_output/`)

| File | Content |
|---|---|
| `pipeline_log.txt` | Everything printed: the numbers to quote in the report |
| `dsN/steps1-3/step1_spectrum.png` | Raw vs filtered vs filtered + median reference |
| `dsN/steps1-3/step1_detection.png` | Raw and filtered trace, threshold, detections |
| `dsN/steps1-3/step1_cmr.png` | What the common median reference removed (σ before/after) |
| `dsN/steps1-3/step1_noise_map.png` | Noise σ of every site, labelled with CH numbers |
| `dsN/steps1-3/step2_merge_example.png` | One spike on nearby channels: kept vs merged detections |
| `dsN/steps1-3/step2_spread_vs_snr.png` | Detections per spike vs spike size |
| `dsN/steps1-3/step3_pca_site.png` | PCA and position clusters of the busiest site |
| `dsN/steps1-3/step3_unit_footprints.png`, `step3_isi.png` | Every unit's footprint and ISI histogram |
| `dsN/step4_quality_summary.png`, `step4_sorter_agreement.png` | Quality of all units; agreement with the second sorter |
| `dsN/units/unitNN_quality.png` | Per-unit evidence card (step 4) |
| `dsN/units/unitNN_responses.png` | Raster, PSTH, tuning, response area, phase locking (steps 6–7) |
| `dsN/step7_summary_single_units.png`, `_all_units.png` | Tuning sorted by BF, BF vs depth, distributions |
| `dsN/step8_ccg_grid.png`, `_shift.png`, `_summary.png` | Cross-correlograms, shift predictor, connections |
| `dsN/dsN_quality.csv`, `_responses.csv`, `_pairs.csv` | All numbers as tables |
| `dsN/dsN_sorting_results.mat` | Sorted units, settings and events (input for `run_analysis.m`) |
| `dsN_pipeline_results.mat`, `dataset_comparison.png` | Everything computed; the two datasets side by side |

## Methods (for the report)

### Steps 1–3: sorting

**Filtering.**
- Each connected site is loaded in channel-map order and band-pass filtered (Butterworth, order 3, applied forward and backward so it adds no phase shift).
- The median across sites is then subtracted at each sample (common median reference). This removes signals shared by the whole probe; a single neuron's spike reaches only nearby sites.
- Noise σ = median(|x|)/0.6745 (Quiroga et al., 2004).
- The median is a nonlinear operation, so it adds a small broadband floor to the spectrum, visible far outside the band. It is orders of magnitude below the in-band power.

**Detection.**
- A detection is a threshold crossing at −kσ (amplitude detector) or a crossing of the nonlinear energy operator. The spike time is the trough within 0.5 ms after the crossing, followed by a 0.5 ms dead time.
- The log reports detections per second per site, next to the number of crossings Gaussian noise alone would produce at each threshold (Rice's formula, using the measured spectrum). That comparison is a quantitative justification for your threshold choice.

**Merging across sites.** A detection is kept only if it is the largest of all detections within 0.5 ms and 50 µm. The log reports detections per spike, overall and by spike size.

**Clustering**, separately for each home site:
- Features:
  - waveforms on the site and its 9 nearest sites, reduced to 6 principal components;
  - the spike's amplitude-weighted position on the probe, scaled to the spread of PC1.
- A Gaussian mixture with 1–5 components; BIC chooses the number.
- A component more than 2.5× broader than the site's largest one is labelled unsorted (overlapping spikes and noise).
- Pairs of clusters with no dip between them, when projected onto the axis that best separates them, are merged back together (valley/peak > 0.75). This is the split-error check.

**Merging clusters into units.** Clusters are merged when all of these hold:
- their full-probe templates peak within 40 µm of each other;
- the templates correlate above 0.92;
- their sizes differ by less than a factor of 1/0.7;
- pooling them adds no refractory violations.

Groups are joined only if every cluster in one matches every cluster in the other. This "complete linkage" prevents chains, where 1 resembles 2 and 2 resembles 3, so 1 and 3 end up together.

### Step 4: is a cluster a single unit?

- **SNR**: template trough / noise σ on the peak site.
- **Waveform consistency**: the coefficient of variation of single-spike amplitudes, and the median correlation of single spikes with the template.
- **Spatial footprint**: Spearman ρ between distance from the peak site and template amplitude, on sites within 60 µm. Farther sites sit at noise level after the median reference and would only scramble the ranking. Also reported: the amplitude-weighted spatial spread.
- **Refractory violations**: the % of inter-spike intervals under 1.5 ms. This is converted to an estimated contamination with Hill et al. (2011): r = 2(τr − τc)N²f(1 − f)/T, where τc = 0.5 ms.
- **Isolation distance and L-ratio** (Schmitzer-Torbert et al., 2005), on 8 principal components of waveforms on the peak site and its 5 nearest neighbours. "Other spikes" are all detected events within 50 µm that aren't in the unit, including unsorted ones.
- **Nearest-unit d′**: separation from the most similar neighbouring unit along the Fisher discriminant axis.
- **Amplitude cutoff**: the estimated fraction of spikes lost below threshold, assuming an amplitude distribution symmetric about its peak (Siegle et al., 2021).
- **Presence ratio**: the fraction of 30-s bins in which the unit fires.

**Labels.**
- **Single**: SNR ≥ 4, contamination ≤ 0.10, isolation distance ≥ 20, amplitude cutoff ≤ 0.10, presence ≥ 0.9, and footprint ρ ≤ −0.5.
- **Noise**: SNR < 2.5, or the footprint doesn't fall off with distance.
- **Multi**: everything else.

The reasons for each label are on every unit card and in the CSV.

**Second sorter**, to compare against: NEO detection on each channel, single-channel PCA, and k-means with k chosen by silhouette score. Duplicates are removed across channels (a cluster sharing more than 50% of its spikes with a larger one within 50 µm). Agreement = matched / (n₁ + n₂ − matched).

### Steps 6–7: responses

- **Trial alignment**: the k-th TTL rising edge is matched to the k-th trial in time order, and the intervals between trials are checked on both clocks. If the counts differ, the best offset is used.
- **Sound level** = calibration at 1 kHz − attenuation. Calibration exists only at 1 kHz, which is a limitation worth stating.
- **Spontaneous rate**: 100 ms before each tone.
- **Latency**: the first time the PSTH near BF exceeds the spontaneous mean + 3 SD for 3 ms.
- **Response window**: [latency, latency + tone duration].
- **Tuning curve**: mean ± SEM driven rate per frequency.
- **BF**: the peak of the 3-point-smoothed tuning curve at the loudest level.
- **Responsive**: BF and its neighbours above spontaneous, paired t-test, p < 0.05/nFreq.
- **Tuned**: one-way ANOVA across frequencies.
- **BW50**: the contiguous range around BF where the response is at least 50% of its peak.
- **Threshold and CF**: only if several levels were presented. The threshold is the quietest level with a significant response; the CF is the best frequency at that level. With one level, both are reported as missing.
- **Phase locking**: vector strength with a Rayleigh test (2nVS² > 13.8, p < 0.001), using spikes from 10 ms after onset to tone offset and at least 10 spikes. It isn't tested above 5 kHz, where timing is too coarse. Cortex rarely phase-locks to kHz tones, so a null result is expected.

### Step 8: cross-correlograms

- All single-unit pairs, 0.5-ms bins, ±50 ms.
- The expected CCG is the observed CCG convolved with a partially hollow Gaussian (σ 10 ms, 60% hollow). Each bin within ±5 ms is tested with a Poisson test (Stark & Abeles, 2009), Bonferroni-corrected.
  - A peak at 1–4 ms means a putative excitatory connection.
  - A peak within ±1 ms means synchrony.
  - A trough at 1–4 ms means a putative inhibitory connection.
- For nearby units, bins within ±0.5 ms are excluded, because the sorter's merge window empties them.
- **Beyond-stimulus correlation**: the CCG within trials minus the shift predictor (the other unit's spikes taken from another repetition of the same tone).
- **Noise correlation r_sc**: the correlation of trial spike counts after removing each stimulus' mean, Bonferroni-corrected across pairs.

## Changes from `spike_sort_steps123.m`

The sorting algorithm and settings are the same. Four things differ:
- **Merging clusters into units uses complete linkage**, which prevents chain merges.
- **Templates are deterministic**: they use evenly spaced spikes instead of a random sample, so reruns give identical results.
- **The figures are saved as PNG files** and work in MATLAB and Octave.
- **One function is replaced.** `ksdensity` (used in the split check) is swapped for an equivalent with the same default bandwidth.

## References

- Chung JE et al. (2017). A fully automated approach to spike sorting. Neuron 95:1381–1394.
- Goldberg JM, Brown PB (1969). Response of binaural neurons of dog superior olivary complex to dichotic tonal stimuli. J Neurophysiol 32:613–636.
- Hill DN, Mehta SB, Kleinfeld D (2011). Quality metrics to accompany spike sorting of extracellular signals. J Neurosci 31:8699–8705.
- Perkel DH, Gerstein GL, Moore GP (1967). Neuronal spike trains and stochastic point processes II. Biophys J 7:419–440.
- Quiroga RQ, Nadasdy Z, Ben-Shaul Y (2004). Unsupervised spike detection and sorting with wavelets and superparamagnetic clustering. Neural Comput 16:1661–1687.
- Rousseeuw PJ (1987). Silhouettes. J Comput Appl Math 20:53–65.
- Schmitzer-Torbert N et al. (2005). Quantitative measures of cluster quality for use in extracellular recordings. Neuroscience 131:1–11.
- Siegle JH et al. (2021). Survey of spiking in the mouse visual system reveals functional hierarchy. Nature 592:86–92.
- Stark E, Abeles M (2009). Unbiased estimation of precise temporal correlations between spike trains. J Neurosci Methods 179:90–100.

## Files

| File | What it does |
|---|---|
| `run_full_pipeline.m` | **The entire process: edit the settings and run this** |
| `test_full_pipeline_synthetic.m` | Self-test of the entire process on fake Open Ephys files |
| `run_analysis.m`, `test_analysis_synthetic.m` | Redo or test only steps 4–8 |
| `sort_defaults.m`, `ana_defaults.m` | All settings, with explanations |
| `pipeline_dataset.m` | Runs steps 1–8 on one dataset |
| `load_and_filter.m`, `sort_spikes.m`, `sort_detect.m`, `sort_merge_events.m`, `sort_cluster_sites.m`, `sort_split_merge.m`, `sort_merge_units.m`, `plot_sorting_figures.m` | Steps 1–3 |
| `analyze_dataset.m`, `unit_quality.m`, `second_sorter_kmeans.m`, `compare_sortings.m`, `plot_unit_card.m`, `plot_quality_summary.m` | Step 4 |
| `make_trial_table.m`, `load_stimulus.m`, `stimulus_responses.m`, `plot_unit_responses.m`, `plot_response_summary.m` | Steps 6–7 |
| `unit_crosscorr.m`, `plot_crosscorr.m` | Step 8 |
| `compare_datasets.m`, `export_tables.m` | Comparison and CSV tables |
| `make_synthetic_experiment.m`, `make_fake_openephys.m`, `check.m` | Used only by the tests |
| Others | Small helpers |
