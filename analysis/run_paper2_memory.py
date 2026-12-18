#!/usr/bin/env python
# encoding: utf-8

"""
run_paper2_memory.py
Created by O.Colizoli
Last update: 18-12-2026
Python version 3.9

Paper 2: does learning letter-color associations link color consistency to iconic memory (as in synesthetes)?
Behavioral analyses of both cohorts, per analysis stream (STREAMS in letter_color_common.py).
Outputs in derivatives/higher_level/behavior/stream-<name>/.
"""

# -----------------------
# Import functionality
# ----------------------- 
import os, subprocess, sys
import pandas as pd
import numpy as np
from IPython import embed as shell # for Oly's debugging only
# custom analysis scripts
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
# Behavioral analyses, per stream
# -----------------------
# Behavioral analysis streams (defined in STREAMS in letter_color_higher_level.py):
#   'all'      = full sample, outputs in derivatives/higher_level/behavior/stream-all/
#   'words50k' = participants who read at least 50,000 words (yoked partners kept),
#                outputs in derivatives/higher_level/behavior/stream-words50k/
#   'words75k' = participants who read at least 75,000 words (yoked partners kept),
#                outputs in derivatives/higher_level/behavior/stream-words75k/
#   'mri'      = MRI cohort only (sub-1xx/2xx), outputs in derivatives/higher_level/behavior/stream-mri/
#                (no Stroop task in this cohort: Stroop steps are skipped)
#   'behav'    = behavioral cohort only (sub-3xx/4xx), outputs in derivatives/higher_level/behavior/stream-behav/
#   'fmri'     = fMRI sample (paper 1; needs fmri/task-motion), outputs in derivatives/higher_level/behavior/stream-fmri/
# Filters can be combined in STREAMS, e.g. 'mri_words50k': {'min_words': 50000, 'cohort': '1'}
behavioral_streams = ['all', 'mri', 'behav']  # e.g. ['all', 'mri', 'behav', 'words50k', 'words75k']

for stream in behavioral_streams:
    behavior = letter_color_behavior.behavior_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            stream          = stream, # selects participants + output folder; writes included_participants.csv
            )
    
    behavior.behav_missing_files()                    # overview of which behavioral logfiles were found per participant
    if stream == 'all':
        behavior.word_counts_exclusion()              # word counts per group and reading thresholds (all participants)
    
    # -----------------------
    # Qualia reports
    # -----------------------    
    behavior.dataframe_qualia()                       # calculates the PA and vividness scores from the questionnaire
    behavior.plot_qualia()                            # plots histograms and means of the PA and vividness scores
    behavior.inspect_new_negative_items()             # reliability and item correlations, incl. exploratory items
    behavior.vividness_reading()                      # does reading amount predict vividness (regressions + correlations)
    
    # -----------------------
    # Letter-color pair preferences
    # -----------------------
    behavior.dataframe_choose_pairs()                 # all group1 and group2's choices in a single dataframe
    behavior.similarity_yoked_choose_pairs()          # compute how similar the groups' choices were
    behavior.plot_choose_pairs()                      # pie charts for frequency of color choices
    
    # -----------------------
    # Iconic memory
    # -----------------------
    behavior.dataframe_subjects_iconic_memory()       # generates the dataframe for iconic memory higher level analysis
    behavior.dataframe_anova_iconic_memory()          # generates the dataframe for the ANOVA in JASP
    behavior.plot_anova_iconic_memory()               # plot ANOVA 2x2 (collapsed over groups)
    
    # -----------------------
    # Letter-color consistency
    # -----------------------
    behavior.dataframe_subjects_cieluv()              # converts from hexcodes to cieluv all subjects letters
    behavior.dataframe_subjects_consistency()         # generates the dataframe for the consistency score all subjects all letters
    behavior.dataframe_anova_consistency()            # generates the dataframe for the ANOVA in JASP
    behavior.plot_anova_consistency()                 # plot ANOVA 2x2 (collapsed over groups)
    behavior.consistency_trained_match()              # do the choices for trained letters match the trained colors (pre and post)?
    behavior.yoked_preference_distance()              # exploratory: yoked, does distance between own preference and trained color predict learning?
    
    # -----------------------
    # Stroop effect (cohort behavior)
    # -----------------------
    behavior.dataframe_subjects_stroop()              # all trials of the behavioral cohort in a single dataframe
    behavior.dataframe_anova_stroop()                 # generates the dataframe for the ANOVA in JASP
    behavior.plot_anova_stroop()                      # plot ANOVA 2x2 (collapsed over groups)
    
    # -----------------------
    # Correlations between variables
    # -----------------------
    behavior.correlation_consistency_iconic_memory()  # test correlation in the letter conditions between consistency scores and iconic memory performance
    behavior.correlate_variables()                    # relationship between color experience and cognitive measures
    behavior.split_by_qualia()                        # exploratory: median split on vividness / PA score, compare cognitive measures
