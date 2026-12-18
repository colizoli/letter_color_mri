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
- Stroop exists only in the behavioral cohort. In selections without Stroop data, the Stroop functions are skipped with a message.
- Participant list: `bids/participants_combined.csv` (columns include `participant_id`, `group`, `mri_cohort`). Open it in a text editor, not Excel, so leading zeros and string types are kept.
- Word counts: `bids/phenotype/wordcounts.csv`.

---

## Files

| File | Contents |
|---|---|
| `letter_color_housekeeping.py` | Renaming and moving raw files (run once). |
| `letter_color_first_level.py` | Per-participant fMRI: concatenating runs, timing files, first-level FEATs, second-level FEATs (sessions per participant) for the RSA 2×2 and the localizers. |
| `fsf_tools.py` | `write_higher_level_fsf()`: writes FSL higher-level `.fsf` files. Used by the first-level script (level 2) and the fMRI group script (level 3). |
| `letter_color_common.py` | Shared by both group-level modules: streams and participant selections (`STREAMS`), `select_subjects()`, output paths and `get_mri_sample()` (the final fMRI sample). |
| `letter_color_fmri_group.py` | fMRI group level (`fmri_group_class`): head motion summary, level-3 FEATs (2×2), group localizer ROIs, voxel extraction for the RSA/decoding analyses. |
| `letter_color_behavior.py` | Behavioral analyses (`behavior_class`): logfiles and trained letter–color pairs; questionnaire, choose pairs, iconic memory, consistency, trained-color matching, Stroop, correlations, median splits. |
| `run_first_level.py` | Runs housekeeping, the head motion summary and the per-participant fMRI analyses. |
| `run_paper1_fmri.py` | Runs the fMRI group level and the behavioral analyses of the fMRI sample (stream `fmri`), once per participant selection. |
| `run_paper2_memory.py` | Runs the behavioral analyses for paper 2 (stream `memory`), once per participant selection. |

Each run script has ON/OFF switches at the top (`run_housekeeping`, `run_head_motion`, `run_first_level`, `run_fmri_group`, `run_behavior`). Individual functions are switched on or off by commenting lines in or out.

---

## Streams and output folders

Outputs are organized by paper: one **stream** per paper, and within each stream one **selection** of participants per subfolder. Streams and selections are defined in `STREAMS` in `letter_color_common.py`.

| Stream | Selection | Participants | Used for |
|---|---|---|---|
| `fmri` (paper 1) | `all` | fMRI sample: MRI cohort minus sub-127 and head-motion exclusions | main analysis |
| | `words_50k` | fMRI sample, excluding participants who read < 50,000 words | reading check |
| | `words_75k` | fMRI sample, excluding participants who read < 75,000 words | reading check |
| `memory` (paper 2) | `all` | everyone (both cohorts) | main analysis |
| | `cohort_mri` | MRI cohort only (no Stroop) | cohort check |
| | `cohort_behav` | behavioral cohort only | cohort check |
| | `words_50k` | excluding participants who read < 50,000 words | reading check |
| | `words_75k` | excluding participants who read < 75,000 words | reading check |

In paper 1, every selection stays within the fMRI sample, so the behavioral data of paper 1 only include participants who passed head motion.

```
derivatives/
├── fmriprep/                       preprocessed data (input)
├── first_level/                    per-participant FEATs (level 1 and level 2)
└── higher_level/
    ├── fmri/                       PAPER 1
    │   ├── task-motion/            shared: head_motion_runs.csv, head_motion_subjects.csv (defines the fMRI sample)
    │   ├── task-letters_symbols-letters.gfeat   shared: group localizer (letters, full fMRI sample)
    │   ├── task-colors.gfeat                    shared: group localizer (colors, full fMRI sample)
    │   ├── machine_learning/       shared: per-participant voxel data
    │   ├── all/                    main analysis
    │   │   ├── included_participants.csv
    │   │   ├── task-rsa_2x2/       level-3 .gfeat folders
    │   │   ├── extract_voxels_rsa_letters_*.csv
    │   │   ├── task-questionnaires/    behavior of this selection
    │   │   ├── task-choose_pairs/
    │   │   ├── task-iconic_memory/
    │   │   ├── task-consistency/
    │   │   └── figures/
    │   ├── words_50k/              same layout as all/
    │   └── words_75k/
    └── memory/                     PAPER 2
        ├── all/                    main analysis
        │   ├── included_participants.csv
        │   ├── task-questionnaires/
        │   ├── task-choose_pairs/
        │   ├── task-iconic_memory/
        │   ├── task-consistency/
        │   ├── task-stroop/
        │   └── figures/
        ├── cohort_mri/             same layout as all/
        ├── cohort_behav/
        ├── words_50k/
        └── words_75k/
```

The group localizer FEATs and ROIs are defined once on the full fMRI sample and used by all selections, so the ROIs are independent of the selection.

Job scripts for the cluster are written to `<analysis_dir>/jobs/` (level 3: `job_rsa_2x2_level3_<selection>.sh`).

Rules:

- With a word-count threshold, only the low readers themselves are excluded; their yoked partners stay in.
- Participants without a word count are kept (`no word count (kept)`).
- Each stream writes `included_participants.csv` with the reason for every exclusion (`read fewer than X words`, `other cohort`, `not in fMRI sample`).
- All `fmri` selections need `higher_level/fmri/task-motion/head_motion_subjects.csv` (`run_head_motion` in `run_first_level.py`).
- The `fmri` selections and `memory/cohort_mri/` have no `task-stroop/` folder (MRI cohort only); the Stroop functions are skipped there.
- FDR corrections (e.g., in `correlate_variables()`) are applied within each selection.
- Selection keys can be combined to make a new selection, e.g. `'cohort_mri_words_50k': {'cohort': '1', 'min_words': 50000}` in `STREAMS['memory']`.

Usage:

```python
# paper 1
fmri_group = letter_color_fmri_group.fmri_group_class(subjects=participants, analysis_dir=analysis_dir, bids_dir=bids_dir, deriv_dir=deriv_dir, mask_dir=mask_dir, selection='words_50k')
behavior = letter_color_behavior.behavior_class(subjects=participants, bids_dir=bids_dir, deriv_dir=deriv_dir, stream='fmri', selection='words_50k')
# paper 2
behavior = letter_color_behavior.behavior_class(subjects=participants, bids_dir=bids_dir, deriv_dir=deriv_dir, stream='memory', selection='cohort_mri')
```

---
---

## Order of running

### 1. First level (`run_first_level.py`)

1. Housekeeping (once): `run_housekeeping = True`.
2. Head motion: `run_head_motion = True` (calls `fmri_group.head_motion_summary()` once for all participants). Run this **before** the first-level RSA and localizer steps: `get_rsa_runs()`, `motion_excluded()`, the localizer functions, `get_mri_sample()` and the `fmri` stream all read `higher_level/fmri/task-motion/`.
3. First level: `run_first_level = True`. This writes the `.fsf` files and job scripts (`jobs/job_first_level_sub-xxx.sh`); submit the jobs on the cluster.
4. Second level per participant (sessions): `rsa_2x2_second_level_fsf()` and `loc_second_level_fsf()`. Participants excluded for head motion, or missing `stats/cope1.nii.gz` in either session, are skipped.

### 2. Paper 1 (`run_paper1_fmri.py`)

Requires the head motion output from `run_first_level.py`. Set `selections` (default `['all', 'words_50k', 'words_75k']`).

Shared by all selections (`run_fmri_shared`, run once on the full fMRI sample):

1. Group localizer FEATs, output to `higher_level/fmri/` named `task-letters_symbols-letters.gfeat` and `task-colors.gfeat`.
2. `define_group_level_rois()`: group-level ROIs from the localizer thresholded z-maps.
3. Per-participant voxel data: `extract_whole_brain_rsa_letters()`, `add_letter_conditions_whole_brain_rsa_letters()`.

Per selection (`run_fmri_group`, `run_behavior`):

4. `rsa_2x2_level3_fsf()`: level-3 group effects, with and without the word-count covariate (word count demeaned within the selection).
5. `extract_voxels_rsa_letters()`: ROI data of the selection.
6. Behavior of the selection: questionnaire, choose pairs and the learning check (consistency, trained-color matching).

### 3. Paper 2 (`run_paper2_memory.py`)

Set `selections` (default: all five). For each selection, the script runs:

1. `behav_missing_files()`; `word_counts_exclusion()` (selection `all` only).
2. Questionnaire: `dataframe_qualia()`, `plot_qualia()`, `inspect_new_negative_items()`, `vividness_reading()`.
3. Choose pairs: `dataframe_choose_pairs()`, `similarity_yoked_choose_pairs()`, `plot_choose_pairs()`, `yoked_preference_distance()`.
4. Iconic memory and consistency (CIELUV), including `consistency_trained_match()`.
5. `correlation_consistency_iconic_memory()` and its stats (incl. Steiger tests: pre vs. post, trained vs. untrained).
6. Stroop (skipped if no Stroop data in the stream).
7. Individual differences: `correlate_variables()`, `split_by_qualia()`.

Within a selection, functions depend on earlier outputs (e.g., `correlate_variables()` needs the questionnaire, consistency, iconic memory, Stroop and trained-match files), so keep this order.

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
