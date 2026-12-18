#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_housekeeping.py
Created by O.Colizoli
Last update: 17-12-2026
Python version 3.9

The following packages need to be installed because they are called from the command line, not imported:

fsl

Notes:
Slurm memory error OK with: sbash --time=08:00:00 —mem=64G

"""

# TO DO:
# deface images T1s and fieldmaps before publication


# -----------------------
# Import functionality
# ----------------------- 
import os, subprocess, sys
import pandas as pd
import numpy as np
from IPython import embed as shell # for Oly's debugging only
# custom analysis scripts
import letter_color_housekeeping
import letter_color_first_level
import letter_color_higher_level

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
# Levels (switch ON/OFF)
# ----------------------- 
run_housekeeping    = False   # change file names, move files, etc.
run_first_level     = False    # concatenate runs, timing files, 1st level GLMs
run_higher_level    = True   # group-level analyses and statistics

# -----------------------
# Participants
# -----------------------
participants    = pd.read_csv(os.path.join(bids_dir, 'participants_combined.csv'), dtype=str) # open in textmate, not excel!
# participants    = pd.read_csv(os.path.join(bids_dir, 'participants_process.csv'), dtype=str) # open in textmate, not excel!

# ---------------------------
# Run housekeeping class fMRI
# ---------------------------
if run_housekeeping:
    subjects  = participants[participants['mri_cohort'] == '1']['participant_id']
    for s,subject in enumerate(subjects): # go in order of mri        
        # initialize class
        housekeeping = letter_color_housekeeping.housekeeping_class(
            subject         = subject, # experiment subject number
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            )            
        # housekeeping.rename_behav_logfiles() # rename behavioral logfile names
        # housekeeping.delete_rsa_files()      # delete task-rsa files
        # housekeeping.delete_rsa_directory()  # delete task-rsa folders
        # housekeeping.delete_loc_files()      # delete task-letters and/or task-colors files
        # housekeeping.delete_loc_directory()  # delete directory (gfeat or feat)
        # housekeeping.delete_rois()           # delete old rois out of subj_masks directories
        # housekeeping.delete_niftis()         # delete nifti files out of task directories
        # housekeeping.delete_dcm_directory()  # delete DCM input files

        # shell()
          
# --------------------------
# Run first-level class fMRI
# --------------------------   
if run_first_level:
    subjects  = participants[participants['mri_cohort'] == '1']['participant_id']
    for s,subject in enumerate(subjects):
        # sessions are looped depending on task
        first_level = letter_color_first_level.first_level_class(
            subject         = subject,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            )
        # first_level.rsa_combine_brain_masks()             # make a union of brain masks from RSA runs for all tasks (they are not the same for each run)
        # first_level.rsa_combine_epi()                     # concatenate the 4 runs per session of EPI data to perform a single GLM (RSA task).
        # first_level.rsa_mask_epi()                        # apply brain mask to RSA task
        # first_level.rsa_combine_events()                  # concantenate the events files of all runs and output in first_level directory and add unique identifiers for each color
        # first_level.rsa_nuisance_regressors()             # volume-based physiological components, motion parameters, cosine (low-fres), and run means
        # first_level.rsa_timing_files_oddballs()           # create timing files for oddball stimuli
        # first_level.rsa_timing_files_letters()            # each letter in it's color and black: trained/untrained vs. color/black
        # first_level.rsa_timing_files_2x2()                # simple 2x2 design: trained/untrained vs. color/black
        # first_level.rsa_letters_fsf()                     # generates the first level FSF for the RSA design
        ### RUN FIRST LEVEL FEATS (AS JOBS) ###
        # first_level.rsa_2x2_fsf()                         # generates the first level FSF for the 2x2 design
        ### RUN FIRST LEVEL FEATS (AS JOBS ~14 hours per subject) ###
        # first_level.rsa_fsl_reg_workaround()              # create a "fake" reg folder with identity matrix and standard image = mean_func
        # first_level.rsa_2x2_second_level_fsf()            # 2nd level per participant: fixed effects over sessions (2x2); skips motion-excluded participants
        ### RUN SECOND LEVEL FEATS (AS JOBS) ###
        
        ### DO I STILL NEED THIS ONE??
        # first_level.rsa_dcm_split_nifti()                 # for spm, split the four-run concatenated nifti into single volume images and unzip
        
        ### FIRST LEVEL FOR LOCALIZERS (separate sessions then average in 2nd level)
        # first_level.loc_match_bold()                      # match loc1 and loc2 in nifti file to letters and colors in events files
        # first_level.loc_mask_epi()                        # apply brain mask to localizers
        # first_level.loc_nuisance_regressors()             # volume-based physiological components, motion parameters, cosine (low-fres), and run means
        # first_level.loc_timing_files()                    # timing files for localizers GLM
        # first_level.loc_fsf()                             # generates the first level FSF for the localizers
        ### RUN FIRST LEVEL FEATS (AS JOBS) ###
        # first_level.loc_fsl_reg_workaround()              # create a "fake" reg folder with identity matrix and standard image = mean_func
        first_level.loc_second_level_fsf()                # 2nd level per participant: fixed effects over sessions (localizers)
        ### RUN SECOND LEVEL FEATS (AS JOBS) ###
        
        ### After group-level FEAT has been run on both localizers (define_group_level_rois() is in the higher-level script) ###
        # first_level.transform_atlas_masks_to_mni_bold()   # reorients the Harvard Oxford masks to match the BOLD data in RAS
        # first_level.make_topN_rois()                      # grab the top N voxels within each anatomical mask per localizer
        # first_level.count_roi_voxels()                    # counts voxels for each ROI and overlap, outputs in single dataframe in derivatives/first_level
        # first_level.roi_zstat_summary()
        
        # shell() # stop here or repeats ALL subjects!
        
# -----------------------
# Run higher-level class
# -----------------------
# Behavioral analysis streams (defined in STREAMS in letter_color_higher_level.py):
#   'all'      = full sample, outputs in derivatives/higher_level/stream-all/
#   'words50k' = participants who read at least 50,000 words (yoked partners kept),
#                outputs in derivatives/higher_level/stream-words50k/
#   'words75k' = participants who read at least 75,000 words (yoked partners kept),
#                outputs in derivatives/higher_level/stream-words75k/
#   'mri'      = MRI cohort only (sub-1xx/2xx), outputs in derivatives/higher_level/stream-mri/
#                (no Stroop task in this cohort: Stroop steps are skipped)
#   'behav'    = behavioral cohort only (sub-3xx/4xx), outputs in derivatives/higher_level/stream-behav/
# Filters can be combined in STREAMS, e.g. 'mri_words50k': {'min_words': 50000, 'cohort': '1'}
behavioral_streams = ['all', 'words50k', 'words75k', 'mri', 'behav']  # e.g. ['all', 'words50k', 'words75k', 'mri', 'behav'] to run all

if run_higher_level:
    # fMRI and exclusion criteria: always the full participant list (stream=None: no behavioral stream folders)
    higher_level = letter_color_higher_level.higher_level_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            stream          = None,
            )
    
    # -----------------------
    # Exclusion criteria
    # -----------------------
    # higher_level.word_counts_exclusion()                  # plot and define exclusion criteria based on word counts
    # higher_level.head_motion_summary()                    # summarize head motion per run from the fMRIPrep confounds files and flag runs.
    
    # -----------------------
    # 2x2 analysis conditions
    # -----------------------
    # (2nd level per participant is in the first-level script: first_level.rsa_2x2_second_level_fsf())
    # higher_level.rsa_2x2_level3_fsf()                     # group level effects with and without word count covariate
    
    # -----------------------
    # fMRI (NEEDS UPDATING)
    # -----------------------
    
    # -----------------------
    # Localizer ROIs (group level)
    # -----------------------
    # higher_level.define_group_level_rois()                # after the group localizer FEATs: group-level ROIs, run once
    
    # higher_level.localizers_randomise_input('letters')    # concatenates all subjects' cope1 in 4th dimension (localizers)
    # higher_level.localizers_randomise_input('colors')     # concatenates all subjects' cope1 in 4th dimension (localizers)
    
    # higher_level.rsa_letters_ev_conditions()      # outputs a DF with the letter and color conditions (general)
    # higher_level.rsa_letters_conditions()         # concatenates all subjects events files for letter-color conditions
    # higher_level.rsa_letters_combine_events()     # concatenates all subjects events files trial-wise
    
    ### machine learning                
    # higher_level.extract_voxels_rsa_letters()     # v4 ROI
    
    # higher_level.extract_whole_brain_rsa_letters()  # extract all voxels for the RSA task in flattened format
    # higher_level.add_letter_conditions_whole_brain_rsa_letters()    # add conditions for letters, group, training
    
    # -----------------------
    # Behavioral analyses, per stream
    # -----------------------
    for stream in behavioral_streams:
        behavior = letter_color_higher_level.higher_level_class(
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
