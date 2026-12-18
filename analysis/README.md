# Letter–color reading training: analysis code

Analysis code for the letter–color reading-training study (MRI and behavioral cohorts).
Two manuscripts are produced from one shared codebase:

- **Paper 1 (fMRI):** how the learned letter–color representation emerges, and how it relates to the color experience (qualia). MRI cohort only; behavior is used as a learning check.
- **Paper 2 (memory–consistency):** whether learning letter–color associations links color consistency to iconic memory, as in synesthetes. Both cohorts pooled; the Stroop task is a sanity check that the associations were learned.

Python 3.9. FSL must be installed and on the path (it is called from the command line). fMRIPrep output must already exist.

---

## Cohorts and sessions

| Cohort | Preferred group | Yoked group | Sessions | Tasks |
|---|---|---|---|---|
| MRI | sub-1xx | sub-2xx | ses-mri01, ses-mri02 (+ behavioral logfiles) | fMRI (localizers, RSA), consistency, iconic memory, choose pairs, questionnaire |
| Behavioral | sub-3xx | sub-4xx | ses-01, ses-02 | consistency, iconic memory, choose pairs, Stroop, questionnaire |

- The questionnaire (color experience) is only collected after training.
- Stroop exists only in the behavioral cohort. In streams without Stroop data, the Stroop functions are skipped with a message.
- Participant list: `bids/participants_combined.csv` (columns include `participant_id`, `group`, `mri_cohort`). Open it in a text editor, not Excel, so leading zeros and string types are kept.
- Word counts: `bids/phenotype/wordcounts.csv`.

---

## Files

| File | Contents |
|---|---|
| `letter_color_housekeeping.py` | Renaming and moving raw files (run once). |
| `letter_color_first_level.py` | Per-participant fMRI: concatenating runs, timing files, first-level FEATs, second-level FEATs (sessions per participant) for the RSA 2×2 and the localizers. |
| `fsf_tools.py` | `write_higher_level_fsf()`: writes FSL higher-level `.fsf` files. Used by the first-level script (level 2) and the fMRI group script (level 3). |
| `letter_color_common.py` | Shared by all analyses: paths, analysis streams (`STREAMS`), participant selection, session folders, logfiles, trained letter–color pairs, `get_mri_sample()`. |
| `letter_color_fmri_group.py` | fMRI group level (`fmri_group_class`): head motion summary, level-3 FEATs (2×2), group localizer ROIs, voxel extraction for the RSA/decoding analyses. |
| `letter_color_behavior.py` | Behavioral analyses (`behavior_class`): questionnaire, choose pairs, iconic memory, consistency, trained-color matching, Stroop, correlations, median splits. |
| `run_first_level.py` | Runs housekeeping, the head motion summary and the per-participant fMRI analyses. |
| `run_paper1_fmri.py` | Runs the fMRI group level and the behavioral analyses of the fMRI sample. |
| `run_paper2_memory.py` | Runs the behavioral analyses per analysis stream. |

Each run script has ON/OFF switches at the top (`run_housekeeping`, `run_head_motion`, `run_first_level`, `run_fmri_group`, `run_behavior`). Individual functions are switched on or off by commenting lines in or out.

---

## Output folders

All under `derivatives/`:

```
derivatives/
├── fmriprep/                       preprocessed data (input)
├── first_level/                    per-participant FEATs (level 1 and level 2)
└── higher_level/
    ├── fmri/                       paper 1, fMRI group level
    │   ├── task-motion/            head_motion_runs.csv, head_motion_subjects.csv
    │   ├── task-rsa_2x2/           level-3 .gfeat folders
    │   ├── task-letters_symbols-letters.gfeat   group localizer (letters)
    │   ├── task-colors.gfeat                    group localizer (colors)
    │   ├── machine_learning/       extracted voxels for decoding
    │   └── extract_voxels_rsa_letters_*.csv
    └── behavior/
        └── stream-<name>/          one folder per analysis stream
            ├── included_participants.csv
            ├── task-questionnaires/
            ├── task-choose_pairs/
            ├── task-iconic_memory/
            ├── task-consistency/
            ├── task-stroop/
            └── figures/
```

Job scripts for the cluster are written to `<analysis_dir>/jobs/`.

---

## Analysis streams (behavior)

The behavioral analyses run with the same code on different participant selections. Streams are defined in `STREAMS` in `letter_color_common.py`:

| Stream | Selection | Used for |
|---|---|---|
| `all` | everyone (both cohorts) | paper 2, main analysis |
| `mri` | MRI cohort only | paper 2, cohort check |
| `behav` | behavioral cohort only | paper 2, cohort check |
| `words50k` | excludes participants who read < 50,000 words | robustness check |
| `words75k` | excludes participants who read < 75,000 words | robustness check |
| `fmri` | MRI cohort minus sub-127 and head-motion exclusions | paper 1 (same participants as the fMRI analyses) |

Filters can be combined (e.g., `{'min_words': 50000, 'cohort': '0'}`); add a new entry to `STREAMS` to make a new stream.

Rules:

- With a word-count threshold, only the low readers themselves are excluded; their yoked partners stay in.
- Participants without a word count are kept (`no word count (kept)`).
- Each stream writes `included_participants.csv` with the reason for every exclusion (`read fewer than X words`, `other cohort`, `not in fMRI sample`).
- The `fmri` stream needs `higher_level/fmri/task-motion/head_motion_subjects.csv` (`run_head_motion` in `run_first_level.py`).
- FDR corrections (e.g., in `correlate_variables()`) are applied within each stream.

Usage:

```python
behavior = letter_color_behavior.behavior_class(subjects=participants, ..., stream='mri')
```

---

## Order of running

### 1. First level (`run_first_level.py`)

1. Housekeeping (once): `run_housekeeping = True`.
2. Head motion: `run_head_motion = True` (calls `fmri_group.head_motion_summary()` once for all participants). Run this **before** the first-level RSA and localizer steps: `get_rsa_runs()`, `motion_excluded()`, the localizer functions, `get_mri_sample()` and the `fmri` stream all read `higher_level/fmri/task-motion/`.
3. First level: `run_first_level = True`. This writes the `.fsf` files and job scripts (`jobs/job_first_level_sub-xxx.sh`); submit the jobs on the cluster.
4. Second level per participant (sessions): `rsa_2x2_second_level_fsf()` and `loc_second_level_fsf()`. Participants excluded for head motion, or missing `stats/cope1.nii.gz` in either session, are skipped.

### 2. Paper 1 (`run_paper1_fmri.py`)

Requires the head motion output from `run_first_level.py`.

1. Group localizer FEATs, output to `higher_level/fmri/` named `task-letters_symbols-letters.gfeat` and `task-colors.gfeat`.
2. `define_group_level_rois()`: group-level ROIs from the localizer thresholded z-maps (run once).
3. `rsa_2x2_level3_fsf()`: level-3 group effects, with and without the word-count covariate.
4. Voxel extraction: `extract_voxels_rsa_letters()`, `extract_whole_brain_rsa_letters()`, `add_letter_conditions_whole_brain_rsa_letters()`.
5. Behavior of the fMRI sample (`run_behavior = True`, stream `fmri`): questionnaire, choose pairs and the learning check (consistency, trained-color matching).

### 3. Paper 2 (`run_paper2_memory.py`)

Set `behavioral_streams` (default `['all', 'mri', 'behav']`). For each stream, the script runs:

1. `behav_missing_files()`; `word_counts_exclusion()` (stream `all` only).
2. Questionnaire: `dataframe_qualia()`, `plot_qualia()`, `inspect_new_negative_items()`, `vividness_reading()`.
3. Choose pairs: `dataframe_choose_pairs()`, `similarity_yoked_choose_pairs()`, `plot_choose_pairs()`, `yoked_preference_distance()`.
4. Iconic memory and consistency (CIELUV), including `consistency_trained_match()`.
5. `correlation_consistency_iconic_memory()` and its stats (incl. Steiger tests: pre vs. post, trained vs. untrained).
6. Stroop (skipped if no Stroop data in the stream).
7. Individual differences: `correlate_variables()`, `split_by_qualia()`.

Within a stream, functions depend on earlier outputs (e.g., `correlate_variables()` needs the questionnaire, consistency, iconic memory, Stroop and trained-match files), so keep this order.

---

## Key analysis choices

- **Color space:** RGB is converted to CIELUV (`skimage.color.rgb2luv`); consistency is the mean CIELUV distance between repeated choices.
- **Trained-color match:** a choice counts as a match if the closest of the 13 training colors is the color that letter was trained with. No maximum distance; chance = 1/13 (7.7%).
- **Reading, vividness and PA as predictors:** rank-based regressions `rank(post) ~ rank(pre) + rank(predictor) + group`, FDR (Benjamini–Hochberg) across tasks × predictors.
- **Median splits:** low = at or below the median of vividness or PA score; data for JASP mixed ANOVAs (half × group × session) in `qualia_split_data.csv`.
- **Yoked preference distance:** mixed models (statsmodels `mixedlm`, participant as random effect).
- **fMRI exclusions:** sub-127 (fixed) and participants with `exclude_subject == True` in `head_motion_subjects.csv`.

---

## Notes

- Output files are `.csv`; first-level timing/event files stay `.tsv`.
- Several functions write data for JASP (`*_anova.csv`, `qualia_split_data.csv`); the ANOVAs themselves are run in JASP.
- Slurm memory errors: `sbash --time=08:00:00 --mem=64G`.
- Before publication: deface T1s and fieldmaps.
