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

The code is split into an **imaging** side (everything that reads or writes images, calls FSL/SPM or writes cluster jobs) and an **analysis** side (everything that works on tables). The extracted tables (ROI z-stats, voxel values) are the boundary: the imaging side writes them, the analysis side reads them.

| File | Side | Contents |
|---|---|---|
| `letter_color_common.py` | shared | Streams and participant selections (`STREAMS`), `select_subjects()`, output paths, `get_mri_sample()`, and the shared fMRI rules: `fmri_excluded_subjects()` (fixed + head-motion exclusions) and `usable_localizer_sessions()`. |
| `fsf_tools.py` | imaging | `write_higher_level_fsf()`: writes FSL higher-level `.fsf` files (level 2, group localizers, level 3). |
| `letter_color_rsa.py` | analysis | RSA in the ROIs: same-letter black–color similarity (main test) and 4×4 condition-pair similarity, training × session tests, JASP tables, individual differences (word count, PA, vividness), figures (`higher_level/fmri/<selection>/task-rsa_demeaned_top<N>/`). |
| `add_letters_baseline_contrast.py` | imaging (run once) | Adds contrast 3 `Letter+Symbol>baseline` to the letters localizer level-1 and level-2 templates (needed for the SPL ROI). Keeps the originals as `*_2contrasts.fsf`. |
| `letter_color_housekeeping.py` | imaging | Renaming, moving and deleting files. |
| `letter_color_imaging_subject.py` | imaging | Per participant (`imaging_subject_class`, formerly `letter_color_first_level.py`): preparation of the fMRIPrep output, level-1 and level-2 FEATs (RSA task, localizers), per-participant ROIs and ROI z-stats, DCM preparation. |
| `letter_color_imaging_group.py` | imaging | Across participants (`imaging_group_class`, formerly `letter_color_fmri_group.py`): head motion, group localizer FEATs and ROIs, level-3 FEATs (2×2), voxel extraction for RSA/decoding. |
| `letter_color_behavior.py` | analysis | Behavioral analyses (`behavior_class`): questionnaire, choose pairs, iconic memory, consistency, trained-color matching, Stroop, correlations, median splits. |
| `run_imaging.py` | imaging | All imaging steps, numbered in the order they are run (replaces `run_first_level.py` and the fMRI part of `run_paper1_fmri.py`). |
| `run_paper1_analysis.py` | analysis | Paper 1: behavior of the fMRI sample (stream `fmri`), per selection; later the ROI and decoding read-outs (replaces the behavioral part of `run_paper1_fmri.py`). |
| `run_paper2_memory.py` | analysis | Paper 2: behavioral analyses (stream `memory`), per selection. |

Each run script has ON/OFF switches at the top (in `run_imaging.py` one per step, all off by default). Individual functions are switched on or off by commenting lines in or out.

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
- All `fmri` selections need `higher_level/fmri/task-motion/head_motion_subjects.csv` (`run_imaging.py`, step 2).
- The `fmri` selections and `memory/cohort_mri/` have no `task-stroop/` folder (MRI cohort only); the Stroop functions are skipped there.
- FDR corrections (e.g., in `correlate_variables()`) are applied within each selection.
- Selection keys can be combined to make a new selection, e.g. `'cohort_mri_words_50k': {'cohort': '1', 'min_words': 50000}` in `STREAMS['memory']`.

Usage:

```python
# paper 1
imaging_grp = letter_color_imaging_group.imaging_group_class(subjects=participants, analysis_dir=analysis_dir, bids_dir=bids_dir, deriv_dir=deriv_dir, mask_dir=mask_dir, selection='words_50k')
behavior = letter_color_behavior.behavior_class(subjects=participants, bids_dir=bids_dir, deriv_dir=deriv_dir, stream='fmri', selection='words_50k')
# paper 2
behavior = letter_color_behavior.behavior_class(subjects=participants, bids_dir=bids_dir, deriv_dir=deriv_dir, stream='memory', selection='cohort_mri')
```

---
---

## Order of running

### 1. Imaging and paper 1 (`run_imaging.py`, `run_paper1_analysis.py`)

Steps of `run_imaging.py` in order; FEAT jobs are written to `analysis/jobs/` and submitted by hand. Each participant's job file is rewritten once per run of the script, and every per-participant step then appends to it.

| Step | Script | What | Level |
|---|---|---|---|
| 1 | `run_imaging.py` | Housekeeping | per participant |
| 2 | `run_imaging.py` | `head_motion_summary()`: defines the fMRI sample and usable runs/sessions | group |
| 3 | `run_imaging.py` | RSA task level 1: preparation, letter FSF (unsmoothed) and 2×2 FSF (5 mm); submit jobs; reg workaround | per participant |
| 4 | `run_imaging.py` | Localizers level 1 (5 mm); submit jobs; reg workaround | per participant |
| 5 | `run_imaging.py` | Level 2, fixed effects over sessions: RSA 2×2 and localizers; submit jobs | per participant |
| 6 | `run_imaging.py` | `loc_group_level_fsf()` (submit `job_loc_group_level.sh`), then `define_group_level_rois()` | group, full fMRI sample |
| 7 | `run_imaging.py` | Per-participant ROIs for RSA and DCM (LSA, V4, SPL, AG, each left and right; top N = 100, 75, 50 voxels in a 16 mm sphere around the group peak, or the published coordinate for SPL/AG): once `make_atlas_masks()` (all anatomical masks from Harvard-Oxford), then `make_topN_rois()`, `count_roi_voxels()`, `roi_zstat_summary()`; after the loop `roi_quality_summary()` (group: `roi_quality_summary_top<N>.csv`, `roi_quality_pairs_top<N>.csv`, `roi_inclusion_top<N>.csv`) | per participant, then group |
| 8a | `run_paper1_analysis.py` | `dataframe_qualia()` for the selection (PA and vividness scores for level 3) | per selection |
| 8 | `run_imaging.py` | `rsa_2x2_level3_fsf()`: groups, word count, PA score, vividness (submit `job_rsa_2x2_level3_<selection>.sh`) | group, per selection |
| 9 | `run_imaging.py` | Extraction: whole brain per participant (`machine_learning/`), ROI voxels per selection | group |
| 10 | `run_imaging.py` | DCM preparation for SPM | per participant |
| – | `run_paper1_analysis.py` | Behavior of the fMRI sample; later ROI and decoding read-outs on the tables from steps 7 and 9 | per selection |

Notes:
- Steps 3–5 and 7 skip participants excluded from the fMRI analyses where relevant; the rule is `fmri_excluded_subjects()` in `letter_color_common.py`, the same as for the group level (`get_mri_sample()`).
- Step 6: the group localizers use the full fMRI sample, with level 2 as input when both localizer sessions are usable and the single usable session's level 1 otherwise (`higher_level/fmri/task-{task}_group_level_inputs.csv`). An existing `.gfeat` is not overwritten.
- Step 8 is the only step on the imaging side that needs output from the analysis side (step 8a).

### 2. Paper 2 (`run_paper2_memory.py`)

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
