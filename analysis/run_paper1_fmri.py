#!/usr/bin/env python
# encoding: utf-8

"""
run_paper1_fmri.py
Created by O.Colizoli
Last update: 18-12-2026
Python version 3.9

Paper 1 (fMRI): how the learned letter-color representation emerges, and its relation to the color experience.
fMRI group-level analyses (outputs in derivatives/higher_level/fmri/) and the behavioral analyses of the fMRI sample
(stream 'fmri' = MRI cohort minus sub-127 and head-motion exclusions; outputs in derivatives/higher_level/behavior/stream-fmri/).
Per-participant fMRI analyses: run_first_level.py.
"""

# -----------------------
# Import functionality
# ----------------------- 
import os, subprocess, sys
import pandas as pd
import numpy as np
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
template_dir    = os.path.join(analysis_dir, 'templates')    # fsl templates

# -----------------------
# Parameters
# -----------------------               
TR = 1.5 # seconds

# -----------------------
# Participants
# -----------------------
participants    = pd.read_csv(os.path.join(bids_dir, 'participants_combined.csv'), dtype=str) # open in textmate, not excel!
# participants    = pd.read_csv(os.path.join(bids_dir, 'participants_process.csv'), dtype=str) # open in textmate, not excel!

# -----------------------
# Levels (switch ON/OFF)
# -----------------------
run_fmri_group      = True    # fMRI group level
run_behavior        = True    # behavior of the fMRI sample (stream 'fmri'; needs fmri/task-motion/ from run_first_level.py)

# -----------------------
# fMRI group level
# -----------------------
if run_fmri_group:
    fmri_group = letter_color_fmri_group.fmri_group_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            )

    # -----------------------
    # Exclusion criteria
    # -----------------------
    # head_motion_summary() is run in run_first_level.py (run_head_motion); output in fmri/task-motion/
    
    # -----------------------
    # 2x2 analysis conditions
    # -----------------------
    # (2nd level per participant is in the first-level script: first_level.rsa_2x2_second_level_fsf())
    # fmri_group.rsa_2x2_level3_fsf()                     # group level effects with and without word count covariate
    
    # -----------------------
    # fMRI (NEEDS UPDATING)
    # -----------------------
    
    # -----------------------
    # Localizer ROIs (group level)
    # -----------------------
    # fmri_group.define_group_level_rois()                # after the group localizer FEATs: group-level ROIs, run once
    
    # fmri_group.localizers_randomise_input('letters')    # concatenates all subjects' cope1 in 4th dimension (localizers)
    # fmri_group.localizers_randomise_input('colors')     # concatenates all subjects' cope1 in 4th dimension (localizers)
    
    # fmri_group.rsa_letters_ev_conditions()      # outputs a DF with the letter and color conditions (general)
    # fmri_group.rsa_letters_conditions()         # concatenates all subjects events files for letter-color conditions
    # fmri_group.rsa_letters_combine_events()     # concatenates all subjects events files trial-wise
    
    ### machine learning                
    # fmri_group.extract_voxels_rsa_letters()     # v4 ROI
    
    # fmri_group.extract_whole_brain_rsa_letters()  # extract all voxels for the RSA task in flattened format
    # fmri_group.add_letter_conditions_whole_brain_rsa_letters()    # add conditions for letters, group, training

# -----------------------
# Behavior of the fMRI sample (stream 'fmri')
# -----------------------
if run_behavior:
    behavior = letter_color_behavior.behavior_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            stream          = 'fmri', # MRI cohort minus fMRI exclusions; writes included_participants.csv
            )

    # behavior.behav_missing_files()                    # overview of which behavioral logfiles were found per participant

    # Color experience (questionnaire)
    # behavior.dataframe_qualia()                       # PA and vividness scores
    # behavior.plot_qualia()                            # histograms and means of the PA and vividness scores
    # behavior.inspect_new_negative_items()             # reliability and item correlations, incl. exploratory items
    # behavior.vividness_reading()                      # does reading amount predict vividness

    # Letter-color pair preferences
    # behavior.dataframe_choose_pairs()                 # preferred and yoked choices in a single dataframe
    # behavior.similarity_yoked_choose_pairs()          # similarity of yoked participants' choices to their partners'
    # behavior.plot_choose_pairs()                      # pie charts for frequency of color choices

    # Learning check: consistency and trained-color matching (no Stroop in the MRI cohort)
    # behavior.dataframe_subjects_cieluv()              # RGB to CIELUV, all letters
    # behavior.dataframe_subjects_consistency()         # consistency score per letter
    # behavior.dataframe_anova_consistency()            # JASP input
    # behavior.plot_anova_consistency()                 # plot ANOVA 2x2 (collapsed over groups)
    # behavior.consistency_trained_match()              # do the choices for trained letters match the trained colors (pre and post)?
