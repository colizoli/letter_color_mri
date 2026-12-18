#!/usr/bin/env python
# encoding: utf-8

"""
run_first_level.py
Created by O.Colizoli
Last update: 18-12-2026
Python version 3.9

Preprocessing housekeeping and per-participant fMRI analyses (first and second level), MRI cohort only.
Group-level fMRI analyses: run_paper1_fmri.py. Behavioral analyses: run_paper1_fmri.py / run_paper2_memory.py.

The following packages need to be installed because they are called from the command line, not imported:
fsl

Notes:
Slurm memory error OK with: sbash --time=08:00:00 —mem=64G
Run head motion (run_head_motion) before the RSA and localizer steps; output in
derivatives/higher_level/fmri/task-motion/.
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
import letter_color_fmri_group # only for head_motion_summary()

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
run_housekeeping    = False   # change file names, move files, etc.
run_head_motion     = False   # head motion summary from fMRIPrep confounds (needed before the RSA and localizer steps)
run_first_level     = False   # concatenate runs, timing files, 1st and 2nd level GLMs per participant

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
# -----------------------
# Head motion (all MRI participants at once)
# -----------------------
# Writes derivatives/higher_level/fmri/task-motion/head_motion_runs.csv and head_motion_subjects.csv.
# Read by get_rsa_runs(), motion_excluded(), the localizer functions, get_mri_sample() and the 'fmri' stream.
# Rerun whenever the motion criteria or fMRIPrep output change.
if run_head_motion:
    fmri_group = letter_color_fmri_group.fmri_group_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            )
    fmri_group.head_motion_summary()                  # summarize head motion per run and flag runs/participants for exclusion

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
