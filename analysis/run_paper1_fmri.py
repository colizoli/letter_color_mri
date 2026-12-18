#!/usr/bin/env python
# encoding: utf-8

"""
run_paper1_fmri.py
Created by O.Colizoli
Last update: 18-12-2026
Python version 3.9

Paper 1 (fMRI): how the learned letter-color representation emerges, and its relation to the color experience.
Stream 'fmri' = the fMRI sample (MRI cohort minus sub-127 and head-motion exclusions), with participant selections
(STREAMS['fmri'] in letter_color_common.py): all, words_50k, words_75k.
Shared by all selections (derivatives/higher_level/fmri/): group localizer ROIs, per-participant voxel data.
Per selection (derivatives/higher_level/fmri/<selection>/): level-3 FEATs, extracted ROI data, behavior.
Per-participant fMRI analyses: run_first_level.py.
"""

# -----------------------
# Import functionality
# ----------------------- 
import os
import pandas as pd
from IPython import embed as shell # for Oly's debugging only
# custom analysis scripts
import letter_color_fmri_group
import letter_color_behavior

# -----------------------
# Paths
# ----------------------- 
##########################
# home_dir = os.path.dirname(os.getcwd()) # one level up from analysis folder
home_dir = '/project/3018051.01/ruggero/'
##########################
analysis_dir    = os.path.join(home_dir, 'analysis')        # scripts + configuration files for BIDS
# source_dir      = os.path.join(home_dir, 'raw')             # DICOMS DCCN project storage folder 'raw', directly imported from scanner (don't change!)
bids_dir        = os.path.join(home_dir, 'bids')        # NIFTI versions of DICOM files for processing
deriv_dir       = os.path.join(home_dir, 'derivatives')      # Processed data, fmriprep
mask_dir        = os.path.join(deriv_dir, 'masks')           # brain masks

# -----------------------
# Participants
# -----------------------
participants    = pd.read_csv(os.path.join(bids_dir, 'participants_combined.csv'), dtype=str) # open in textmate, not excel!
# participants    = pd.read_csv(os.path.join(bids_dir, 'participants_process.csv'), dtype=str) # open in textmate, not excel!

# -----------------------
# Levels (switch ON/OFF)
# -----------------------
run_fmri_shared     = True    # steps that do not depend on the selection (run once)
run_fmri_group      = True    # fMRI group level, per selection
run_behavior        = True    # behavior of the fMRI sample, per selection

# Participant selections within the fMRI sample (STREAMS['fmri'] in letter_color_common.py),
# outputs in derivatives/higher_level/fmri/<selection>/:
#   'all'       = main analysis: the full fMRI sample
#   'words_50k' = fMRI sample, participants who read at least 50,000 words (yoked partners kept)
#   'words_75k' = fMRI sample, participants who read at least 75,000 words (yoked partners kept)
# All selections need fmri/task-motion/ (run_head_motion in run_first_level.py).
selections = ['all', 'words_50k', 'words_75k']

# -----------------------
# fMRI, shared by all selections
# -----------------------
if run_fmri_shared:
    fmri_group = letter_color_fmri_group.fmri_group_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            selection       = 'all', # full fMRI sample
            )
    # head_motion_summary() is run in run_first_level.py (run_head_motion); output in fmri/task-motion/

    # Localizer ROIs: group localizer FEATs on the full fMRI sample, in fmri/ (task-letters_symbols-letters.gfeat, task-colors.gfeat)
    # fmri_group.define_group_level_rois()                # group-level ROIs (in mask_dir), run once

    # Per-participant voxel data for machine learning (fmri/machine_learning/)
    # fmri_group.extract_whole_brain_rsa_letters()        # extract all voxels for the RSA task in flattened format
    # fmri_group.add_letter_conditions_whole_brain_rsa_letters()    # add conditions for letters, group, training

for selection in selections:
    # -----------------------
    # fMRI group level, per selection
    # -----------------------
    if run_fmri_group:
        fmri_group = letter_color_fmri_group.fmri_group_class(
                subjects        = participants,
                analysis_dir    = analysis_dir,
                bids_dir        = bids_dir,
                deriv_dir       = deriv_dir,
                mask_dir        = mask_dir,
                selection       = selection, # writes fmri/<selection>/included_participants.csv
                )
        # (2nd level per participant is in the first-level script: first_level.rsa_2x2_second_level_fsf())
        # fmri_group.rsa_2x2_level3_fsf()                 # group level effects with and without word count covariate; jobs/job_rsa_2x2_level3_<selection>.sh
        # fmri_group.extract_voxels_rsa_letters()         # ROI data (V4) of this selection

    # -----------------------
    # Behavior of the fMRI sample, per selection
    # -----------------------
    if run_behavior:
        behavior = letter_color_behavior.behavior_class(
                subjects        = participants,
                bids_dir        = bids_dir,
                deriv_dir       = deriv_dir,
                stream          = 'fmri',    # paper 1: only participants in the fMRI sample
                selection       = selection, # writes fmri/<selection>/included_participants.csv
                )

        behavior.demographics()                        # age and sex per cohort and group (demographics.csv)
        behavior.behav_missing_files()                    # overview of which behavioral logfiles were found per participant

        # -----------------------
        # Qualia reports
        # -----------------------
        behavior.dataframe_qualia()                       # PA and vividness scores
        behavior.plot_qualia()                            # histograms and means of the PA and vividness scores
        behavior.inspect_new_negative_items()             # reliability and item correlations, incl. exploratory items
        behavior.vividness_reading()                      # does reading amount predict vividness

        # -----------------------
        # Letter-color pair preferences
        # -----------------------
        behavior.dataframe_choose_pairs()                 # preferred and yoked choices in a single dataframe
        behavior.similarity_yoked_choose_pairs()          # similarity of yoked participants' choices to their partners'
        behavior.plot_choose_pairs()                      # pie charts for frequency of color choices

        # -----------------------
        # Learning check: consistency and trained-color matching
        # -----------------------
        behavior.dataframe_subjects_cieluv()              # RGB to CIELUV, all letters
        behavior.dataframe_subjects_consistency()         # consistency score per letter
        behavior.dataframe_anova_consistency()            # JASP input
        behavior.plot_anova_consistency()                 # plot ANOVA 2x2 (collapsed over groups)
        behavior.consistency_trained_match()              # do the choices for trained letters match the trained colors (pre and post)?
