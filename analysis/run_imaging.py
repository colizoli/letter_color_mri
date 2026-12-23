#!/usr/bin/env python
# encoding: utf-8

"""
run_imaging.py (replaces run_first_level.py and the fMRI part of run_paper1_fmri.py)
Created by O.Colizoli
Last update: 23-12-2026
Python version 3.9

Imaging: everything that reads or writes images, calls FSL/SPM or writes cluster jobs (MRI cohort only).
Steps are numbered in the order they are run; each step has its own switch (all off by default).
Steps marked (per participant) loop over the MRI cohort; steps marked (group) run once (or once per selection).
The output tables of the extraction steps are the input of the analysis side (run_paper1_analysis.py).

Dependency on the analysis side: step 8 (level 3) needs the PA and vividness scores of the fMRI sample,
i.e. behavior.dataframe_qualia() for that selection in run_paper1_analysis.py.

The following packages need to be installed because they are called from the command line, not imported:
fsl
ANTS

Notes:
Slurm memory error OK with: sbash --time=08:00:00 —mem=64G
Feat jobs are written to analysis/jobs/ and submitted by hand:
    per participant: job_first_level_sub-xxx.sh (rewritten once per run of this script, then appended to)
    group:           job_loc_group_level.sh, job_rsa_2x2_level3_<selection>.sh
"""

# TO DO:
# deface images T1s and fieldmaps before publication

# -----------------------
# Import functionality
# -----------------------
import os
import pandas as pd
from IPython import embed as shell # for Oly's debugging only
# custom analysis scripts
import letter_color_housekeeping
import letter_color_imaging_subject
import letter_color_imaging_group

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
mri_subjects    = participants[participants['mri_cohort'] == '1']['participant_id']

# -----------------------
# Steps (switch ON/OFF), in the order they are run
# -----------------------
step1_housekeeping      = False   # (per participant) change file names, move files, delete old output
step2_head_motion       = False   # (group) head motion summary from fMRIPrep confounds; defines the fMRI sample
step3_rsa_first_level   = False   # (per participant) RSA task: concatenate runs, events, nuisance, timing files, level-1 FSFs
step4_loc_first_level   = False   # (per participant) localizers: match, mask, nuisance, timing files, level-1 FSFs
step5_second_level      = False   # (per participant) level 2 (fixed effects over sessions): RSA 2x2 and localizers
step6_group_localizers  = False   # (group) group localizer FEATs and group-level ROIs (full fMRI sample)
step7_subject_rois      = True   # (per participant) LSA, V4, SPL (top 100 voxels) and AG (coordinate) ROIs, voxel counts, ROI z-stats, quality summary
step8_level3            = False   # (group, per selection) level-3 2x2: groups, word count, PA score, vividness
step9_extraction        = True   # (group) voxel values for RSA/decoding: ROI patterns (fmri/rsa/), whole brain per participant
step10_dcm              = False   # (per participant) DCM preparation for SPM

# Participant selections within the fMRI sample (STREAMS['fmri'] in letter_color_common.py), steps 8 and 9:
#   'all'       = main analysis: the full fMRI sample
#   'words_50k' = fMRI sample, participants who read at least 50,000 words (yoked partners kept)
#   'words_75k' = fMRI sample, participants who read at least 75,000 words (yoked partners kept)
selections = ['all',]

# ROI sizes (number of voxels per ROI), steps 7 and 9: 100 = main analysis; 50 and 75 = robustness
roi_sizes = [100, 75, 50]

# -----------------------
# Helpers
# -----------------------
subject_objects = {}
def imaging_subject(subject):
    """One imaging_subject_class object per participant per run of this script, so the participant's
    job file is rewritten only once and every step appends its feat commands to it."""
    if subject not in subject_objects:
        subject_objects[subject] = letter_color_imaging_subject.imaging_subject_class(
            subject         = subject,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            template_dir    = template_dir,
            TR              = TR, # repetition time in seconds
            )
    return subject_objects[subject]

def imaging_group(selection='all'):
    return letter_color_imaging_group.imaging_group_class(
            subjects        = participants,
            analysis_dir    = analysis_dir,
            bids_dir        = bids_dir,
            deriv_dir       = deriv_dir,
            mask_dir        = mask_dir,
            selection       = selection, # 'all' = full fMRI sample; writes fmri/<selection>/included_participants.csv
            )

# -----------------------
# 1. Housekeeping (per participant)
# -----------------------
if step1_housekeeping:
    for subject in mri_subjects: # go in order of mri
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

# -----------------------
# 2. Head motion (group, all MRI participants)
# -----------------------
# Writes derivatives/higher_level/fmri/task-motion/head_motion_runs.csv and head_motion_subjects.csv.
# Read by the RSA and localizer steps, the exclusion rule (fmri_excluded_subjects()) and the 'fmri' stream.
# Rerun whenever the motion criteria or fMRIPrep output change.
if step2_head_motion:
    imaging_group('all').head_motion_summary()        # summarize head motion per run and flag runs/participants for exclusion

# -----------------------
# 3. RSA task, level 1 (per participant)
# -----------------------
if step3_rsa_first_level:
    for subject in mri_subjects:
        imaging = imaging_subject(subject)
        # imaging.rsa_combine_brain_masks()             # make a union of brain masks from RSA runs for all tasks (they are not the same for each run)
        # imaging.rsa_combine_epi()                     # concatenate the 4 runs per session of EPI data to perform a single GLM (RSA task).
        # imaging.rsa_mask_epi()                        # apply brain mask to RSA task
        # imaging.rsa_combine_events()                  # concantenate the events files of all runs and output in first_level directory and add unique identifiers for each color
        # imaging.rsa_nuisance_regressors()             # volume-based physiological components, motion parameters, cosine (low-fres), and run means
        # imaging.rsa_timing_files_oddballs()           # create timing files for oddball stimuli
        # imaging.rsa_timing_files_letters()            # each letter in it's color and black: trained/untrained vs. color/black
        # imaging.rsa_timing_files_2x2()                # simple 2x2 design: trained/untrained vs. color/black
        # imaging.rsa_letters_fsf()                     # level-1 FSF for the letter design (unsmoothed; RSA, decoding)
        # imaging.rsa_2x2_fsf()                         # level-1 FSF for the 2x2 design (5 mm)
        ### RUN FIRST LEVEL FEATS (AS JOBS ~14 hours per subject) ###
        # imaging.rsa_fsl_reg_workaround()              # create a "fake" reg folder with identity matrix and standard image = mean_func

# -----------------------
# 4. Localizers, level 1 (per participant)
# -----------------------
if step4_loc_first_level:
    for subject in mri_subjects:
        imaging = imaging_subject(subject)
        # imaging.loc_match_bold()                      # match loc1 and loc2 in nifti file to letters and colors in events files
        # imaging.loc_mask_epi()                        # apply brain mask to localizers
        # imaging.loc_nuisance_regressors()             # volume-based physiological components, motion parameters, cosine (low-fres), and run means
        # imaging.loc_timing_files()                    # timing files for localizers GLM
        # imaging.loc_fsf()                             # generates the first level FSF for the localizers (tasks=('letters',) for letters only)
        ### RUN FIRST LEVEL FEATS (AS JOBS) ###
        # imaging.loc_fsl_reg_workaround()              # create a "fake" reg folder with identity matrix and standard image = mean_func

# -----------------------
# 5. Level 2: fixed effects over sessions (per participant)
# -----------------------
# Both skip participants excluded from the fMRI analyses (motion_excluded()).
if step5_second_level:
    for subject in mri_subjects:
        imaging = imaging_subject(subject)
        # imaging.rsa_2x2_second_level_fsf()            # RSA 2x2: ses-mri01, ses-mri02, mean, post>pre (10 copes)
        # imaging.loc_second_level_fsf()                # localizers: subject mean (only if both sessions usable; tasks=('letters',) for letters only)
        ### RUN SECOND LEVEL FEATS (AS JOBS) ###

# -----------------------
# 6. Group localizers and group-level ROIs (group, full fMRI sample)
# -----------------------
if step6_group_localizers:
    imaging_grp = imaging_group('all')
    # imaging_grp.loc_group_level_fsf()                 # group localizer FEATs (skips a .gfeat that exists); jobs/job_loc_group_level.sh
    ### RUN GROUP LOCALIZER FEATS (AS JOBS) ###
    # imaging_grp.define_group_level_rois()             # NOT USED: ROIs are now individual (step 7); group peaks come from the cluster tables

# -----------------------
# 7. Per-participant ROIs (per participant, after step 6)
# -----------------------
'''
# ROIs for RSA and DCM (same voxels; van Leeuwen et al., 2011): top 100 voxels of the individual z within
# a 16 mm sphere around the group peak AND the anatomical mask AND the brain mask (ROI_DEFS in letter_color_imaging_subject.py):
#   LSA = symbols > letters (letters localizer, cope2) in HO_LOCinf-OFG_L (left HO inferior lateral occipital + occipital fusiform)
#   V4  = colors > black (colors localizer, cope1) in HO_OFG_R (right HO occipital fusiform)
#   SPL = letters + symbols > baseline (letters localizer, cope3) in HO_SPL_L, sphere around (-24, -58, 46) (van Leeuwen et al.)
#   AG  = coordinate only (exploratory): 100 voxels nearest (50, -54, 50) in HO_AG_R (Colizoli et al., 2017), no functional selection
# Each ROI in both hemispheres (LSA_L/R, V4_L/R, SPL_L/R, AG_L/R): group peak of that hemisphere, or the x-mirrored coordinate.
# Each ROI size in roi_sizes (top N voxels); outputs carry top<N> in their names.
# LSA, V4 and SPL come from the localizer runs: independent of the RSA task.
# Inclusion (van Leeuwen et al., 2011): at least 1 voxel with z > 1.64 (p < .05) and the full 100 voxels; 'include' column.
# Group peaks are read from the group localizer cluster tables (step 6).
# All functions skip participants excluded from the fMRI analyses (motion_excluded()).
'''
if step7_subject_rois:
    # once, for an included participant: make all anatomical masks (ATLAS_MASKS) from Harvard-Oxford and put them on the fMRIPrep grid
    imaging_subject(mri_subjects.iloc[0]).make_atlas_masks()
    for N in roi_sizes:
        for subject in mri_subjects:
            imaging = imaging_subject(subject)
            imaging.make_topN_rois(N=N)               # LSA, V4, SPL: top N voxels within sphere AND anatomical mask AND brain; AG: nearest N
            imaging.count_roi_voxels(N=N)             # voxels per ROI, overlap and peak distance per ROI pair (first_level/all_subjects_voxel_counts.csv)
            imaging.roi_zstat_summary(N=N)            # z-values, individual peak vs group peak, edge contacts, include (first_level/all_subjects_roi_zstats.csv)
        # after the loop: summary for the methods (fMRI sample) and inclusion per participant x ROI
        imaging_group('all').roi_quality_summary(N=N) # first_level/roi_quality_summary_top<N>.csv, roi_quality_pairs_top<N>.csv, roi_inclusion_top<N>.csv

# -----------------------
# 8. Level 3, 2x2 (group, per selection; after step 5)
# -----------------------
# Needs higher_level/fmri/<selection>/task-questionnaires/participants_qualia.csv
# (behavior.dataframe_qualia() in run_paper1_analysis.py for the same selection).
if step8_level3:
    for selection in selections:
        imaging_grp = imaging_group(selection)
        imaging_grp.rsa_2x2_level3_fsf()              # models: groups, word count, PA score, vividness; jobs/job_rsa_2x2_level3_<selection>.sh
        ### RUN LEVEL-3 FEATS (AS JOBS) ###

# -----------------------
# 9. Extraction for RSA and decoding (group; output tables are the input of the analysis side)
# -----------------------
if step9_extraction:
    imaging_grp = imaging_group('all')
    for N in roi_sizes:
        imaging_grp.extract_roi_patterns(N=N)         # RSA: 52 letter z-maps per session in each ROI (both hemispheres) -> fmri/rsa/

# -----------------------
# 10. DCM preparation (per participant)
# -----------------------
if step10_dcm:
    for subject in mri_subjects:
        imaging = imaging_subject(subject)
        # imaging.rsa_dcm_split_nifti()                 # for spm, split the four-run concatenated nifti into single volume images and unzip
