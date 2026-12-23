#!/usr/bin/env python
# encoding: utf-8

"""
run_paper1_analysis.py (replaces the behavioral part of run_paper1_fmri.py)
Created by O.Colizoli
Last update: 23-12-2026
Python version 3.9

Paper 1 (fMRI): how the learned letter-color representation emerges, and its relation to the color experience.
Analysis side: works on tables only (behavior, and later the read-outs of the ROI and decoding data).
Stream 'fmri' = the fMRI sample (MRI cohort minus sub-127 and head-motion exclusions), with participant selections
(STREAMS['fmri'] in letter_color_common.py): all, words_50k, words_75k.
Outputs in derivatives/higher_level/fmri/<selection>/.
Imaging (FSL, FEAT jobs, extraction of voxel values): run_imaging.py.

Dependency on the imaging side: all selections need fmri/task-motion/ (run_imaging.py, step 2).
The other way round: run_imaging.py step 8 (level 3) needs behavior.dataframe_qualia() from here.
"""

# -----------------------
# Import functionality
# -----------------------
import os
import pandas as pd
from IPython import embed as shell # for Oly's debugging only
# custom analysis scripts
import letter_color_behavior
import letter_color_rsa

# -----------------------
# Paths
# -----------------------
##########################
# home_dir = os.path.dirname(os.getcwd()) # one level up from analysis folder
home_dir = '/project/3018051.01/ruggero/'
##########################
bids_dir        = os.path.join(home_dir, 'bids')        # NIFTI versions of DICOM files for processing
deriv_dir       = os.path.join(home_dir, 'derivatives')      # Processed data, fmriprep

# -----------------------
# Participants
# -----------------------
participants    = pd.read_csv(os.path.join(bids_dir, 'participants_combined.csv'), dtype=str) # open in textmate, not excel!
'''
Participant selections within the fMRI sample (STREAMS['fmri'] in letter_color_common.py),
outputs in derivatives/higher_level/fmri/<selection>/:
'all'       = main analysis: the full fMRI sample
'words_50k' = fMRI sample, participants who read at least 50,000 words (yoked partners kept)
'words_75k' = fMRI sample, participants who read at least 75,000 words (yoked partners kept)
'''
selections = ['all',]

for selection in selections:
    # -----------------------
    # Behavior of the fMRI sample
    # -----------------------
    behavior = letter_color_behavior.behavior_class(
            subjects        = participants,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            stream          = 'fmri',    # paper 1: only participants in the fMRI sample
            selection       = selection, # writes fmri/<selection>/included_participants.csv
            )

    # behavior.demographics()                           # age and sex per cohort and group (demographics.csv)
    # behavior.behav_missing_files()                    # overview of which behavioral logfiles were found per participant

    # -----------------------
    # Qualia reports
    # -----------------------
    # behavior.dataframe_qualia()                       # PA and vividness scores (also needed for run_imaging.py step 8)
    # behavior.plot_qualia()                            # histograms and means of the PA and vividness scores
    # behavior.inspect_new_negative_items()             # reliability and item correlations, incl. exploratory items
    # behavior.vividness_reading()                      # does reading amount predict vividness

    # -----------------------
    # Letter-color pair preferences
    # -----------------------
    # behavior.dataframe_choose_pairs()                 # preferred and yoked choices in a single dataframe
    # behavior.similarity_yoked_choose_pairs()          # similarity of yoked participants' choices to their partners'
    # behavior.plot_choose_pairs()                      # pie charts for frequency of color choices

    # -----------------------
    # Learning check: consistency and trained-color matching
    # -----------------------
    # behavior.dataframe_subjects_cieluv()              # RGB to CIELUV, all letters
    # behavior.dataframe_subjects_consistency()         # consistency score per letter
    # behavior.dataframe_anova_consistency()            # JASP input
    # behavior.plot_anova_consistency()                 # plot ANOVA 2x2 (collapsed over groups)
    # behavior.consistency_trained_match()              # do the choices for trained letters match the trained colors (pre and post)?

    # -----------------------
    # RSA in the ROIs (input: run_imaging.py step 7 roi_inclusion_top<N>.csv and step 9 extract_roi_patterns())
    # -----------------------
    for N in [100, 75, 50]:                           # ROI size: 100 = main analysis; 75 and 50 = robustness
        rsa = letter_color_rsa.rsa_class(
                subjects        = participants,
                bids_dir        = bids_dir,
                deriv_dir       = deriv_dir,
                selection       = selection,
                rois            = ('V4_R', 'V4_L', 'LSA_L', 'LSA_R', 'SPL_L', 'SPL_R', 'AG_R', 'AG_L'), # V4_R = hypotheses; others = separate tests
                N               = N,
                demean          = True,     # remove the pattern shared by all 52 conditions per session (task-rsa_demeaned_top<N>/); False = raw (task-rsa_top<N>/)
                )
        rsa.rsa_similarity()                          # same-letter and condition-pair similarity per participant x session
        rsa.rsa_tests()                               # training x session tests per ROI and measure; JASP tables
        rsa.plot_rsa()                                # 4x4 matrices (pre, post, change) and same-letter similarity per ROI
        rsa.rsa_individual_differences()              # training effect (change, post) vs. word count, PA score, vividness (needs behavior.dataframe_qualia())
        rsa.plot_individual_differences()             # scatter plots per ROI (same-letter similarity), statistics in each panel


