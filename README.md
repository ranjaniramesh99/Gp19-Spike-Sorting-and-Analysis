# Group 19 - Spike Sorting and Analysis

One script, `run_full_pipeline.m`, runs the entire project on both datasets:

1. Filter and detect spikes (step 1).
2. Merge detections across sites (step 2).
3. Cluster (step 3).
4. Assess unit quality and compare with a second sorter (step 4).
5. Rasters, PSTHs and tuning (steps 6–7).
6. Cross-correlograms (step 8).
7. Compare the two datasets.

Each dataset is loaded and filtered **once**, and every later step uses the same filtered data.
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
