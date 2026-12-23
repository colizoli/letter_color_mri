#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_imaging_subject.py (formerly letter_color_first_level.py)
Created by O.Colizoli
Last update: 19-12-2026
Python version 3.9

Imaging, per participant (MRI cohort): preparation of the fMRIPrep output, first-level and second-level FEATs
(RSA task and localizers), per-participant ROIs and ROI read-outs, DCM preparation.
Group-level imaging: letter_color_imaging_group.py. Run script: run_imaging.py.

The following packages need to be installed because they are called from the command line, but not imported:
fsl
ANTS

"""

# TO DO:

import os, subprocess, sys, glob, re
import shutil as sh
import pandas as pd
import numpy as np
import json
from datetime import datetime
import nibabel as nib
import ants
from nilearn.image import resample_to_img
        
from IPython import embed as shell # for Oly's debugging only
from fsf_tools import write_higher_level_fsf # shared with letter_color_imaging_group.py
from letter_color_common import fmri_excluded_subjects, usable_localizer_sessions # shared exclusion rules

class imaging_subject_class(object):
    def __init__(self, subject, analysis_dir, bids_dir, deriv_dir, mask_dir, template_dir, TR):        
        self.subject        = str(subject)
        self.analysis_dir   = str(analysis_dir)
        self.bids_dir       = str(bids_dir)
        self.deriv_dir      = str(deriv_dir)
        self.mask_dir       = str(mask_dir)
        self.template_dir   = str(template_dir)
        self.TR             = str(TR)
        
        # path to fmriprep output (preprocessed fmri data)
        self.fmriprep_dir = os.path.join(self.deriv_dir, 'fmriprep')
        
        # make directories for first level output (FSL), each task       
        self.first_level_dir = os.path.join(self.deriv_dir, 'first_level')
        
        if not os.path.isdir(self.first_level_dir):
            os.mkdir(self.first_level_dir)
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-colors')):
            os.mkdir(os.path.join(self.first_level_dir, 'task-colors'))
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-letters')):
            os.mkdir(os.path.join(self.first_level_dir, 'task-letters'))
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-rsa')):
            os.mkdir(os.path.join(self.first_level_dir, 'task-rsa'))
        # subject-specific paths
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-colors', self.subject)):
            os.mkdir(os.path.join(self.first_level_dir, 'task-colors', self.subject))
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-letters', self.subject)):
            os.mkdir(os.path.join(self.first_level_dir, 'task-letters', self.subject))
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject)):
            os.mkdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject))
            
        # make subject-specific timing file directory
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-colors', self.subject, '{}_task-colors_timing_files'.format(self.subject))):
            os.mkdir(os.path.join(self.first_level_dir, 'task-colors', self.subject, '{}_task-colors_timing_files'.format(self.subject)))
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-letters', self.subject, '{}_task-letters_timing_files'.format(self.subject))):
            os.mkdir(os.path.join(self.first_level_dir, 'task-letters', self.subject, '{}_task-letters_timing_files'.format(self.subject)))
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_task-rsa_timing_files'.format(self.subject))):
            os.mkdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_task-rsa_timing_files'.format(self.subject)))
        
        # make subject-specific mask file directory in RSA directory
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject))):
            os.mkdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject)))
        
        # make subject-specific SPM directory in RSA directory
        if not os.path.isdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_SPM'.format(self.subject))):
            os.mkdir(os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_SPM'.format(self.subject)))
                   
        # write unix commands to job to run in parallel
        job_dir = os.path.join(self.analysis_dir, 'jobs')
        if not os.path.isdir(job_dir):
            os.mkdir(job_dir)
        
        # write subject-specific job in analysis/jobs for bash scripts (overwrites on each call to class)
        self.first_level_job_path = os.path.join(self.analysis_dir, 'jobs', 'job_first_level_{}.sh'.format(self.subject))
        self.first_level_job = open(self.first_level_job_path, "w")
        self.first_level_job.write("#!/bin/bash\n")
        self.first_level_job.close()
            
    
    def get_rsa_runs(self, session):
         """RSA runs to use for this subject and session (e.g. ['run-1', 'run-3']).

         Notes:
             From higher_level/fmri/task-motion/head_motion_subjects.csv (head_motion_summary()):
             same number of runs in both sessions, lowest mean FD.
         """
         df = pd.read_csv(os.path.join(self.deriv_dir, 'higher_level', 'fmri', 'task-motion', 'head_motion_subjects.csv'))
         runs = str(df.loc[df['subject'] == self.subject, 'rsa_runs_used_{}'.format(session)].iloc[0]).split(',')
         return ['run-{}'.format(r) for r in sorted(runs, key=int)]
         
         
    def rsa_combine_brain_masks(self, task='rsa'):
        """Intersection of the fMRIPrep brain masks of all used runs (both sessions) of the RSA task.

        Notes:
            A voxel is included only if it is inside the brain mask of every used run in both sessions,
            so every voxel in the GLMs and ROIs has data in all runs.
            Runs are selected by get_rsa_runs() (head motion).
        """
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2'
        out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_ses-concat_task-{}_run-concat_{}_desc-brain_mask.nii.gz'.format(self.subject, task, preprocessed_tag))

        brain_masks = []
        for session in ['ses-mri01', 'ses-mri02']:
            for this_run in self.get_rsa_runs(session):
                brain_masks.append(os.path.join(self.fmriprep_dir, self.subject, session, 'func',
                    '{}_{}_task-cmrr2isomb4TR1500RSA_dir-AP_{}_{}_desc-brain_mask.nii.gz'.format(self.subject, session, this_run, preprocessed_tag)))

        cmd = 'fslmaths {} {} -bin {}'.format(brain_masks[0], ' '.join('-mul {}'.format(m) for m in brain_masks[1:]), out_file)
        print(cmd)
        results = subprocess.call(cmd, shell=True, bufsize=0)
        print('success: rsa_combine_brain_masks {} ({} masks)'.format(self.subject, len(brain_masks)))
    
    
    def rsa_combine_epi(self, task='rsa'):
        """Concatenate the used runs per session of EPI data to perform a single GLM (RSA task).

        Notes:
            Runs are selected by get_rsa_runs() (head motion; same number of runs in both sessions).
            The _TRs.tsv only lists the used runs, so rsa_combine_events() and
            rsa_nuisance_regressors() automatically use the same runs and offsets.
        """
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2'

        for session in ['ses-mri01', 'ses-mri02']:
            runs = self.get_rsa_runs(session)
            df_trs = pd.DataFrame()  # number of TRs per used run (for events/nuisance concatenation)
            out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_desc-preproc_bold.nii.gz'.format(self.subject, session, task, preprocessed_tag))

            bold = []
            counter = 0
            for this_run in runs:
                nii_path = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500RSA_dir-AP_{}_{}_desc-preproc_bold.nii.gz'.format(self.subject, session, this_run, preprocessed_tag))
                if counter == 0: # save affine and header data of first run for output
                    n1 = nib.load(nii_path)
                    nii_data = np.asarray(n1.dataobj)
                else:
                    nii_data = np.asarray(nib.load(nii_path).dataobj)
                # all runs
                df_trs[this_run] = [nii_data.shape[-1]]  # 4th dimension
                bold.append(nii_data)
                del nii_data
                counter += 1

            bold = np.concatenate(bold, axis=-1)

            # header from the first used run
            out_data = nib.Nifti1Image(bold, affine=n1.affine, header=n1.header)
            out_data.set_data_dtype(np.float32)
            nib.save(out_data, out_file)

            df_trs.to_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_TRs.tsv'.format(self.subject, session, task)), sep='\t')
            print('{} {}: runs {}, shape {}'.format(self.subject, session, runs, bold.shape))
            del bold, n1, out_data

        print('success: rsa_combine_epi')
    
    
    def rsa_mask_epi(self, task='rsa'):
        """Mask the combined EPI image with the brain mask made from the RSA task per localizer and delete unmasked EPI (memory)
        
        Args:
            task (str): which task. Default 'rsa'
        
        Notes:
            Save the masked EPI in first level directory.
        """
        
        for preprocessed_tag in ['space-MNI152NLin6Asym_res-2']: # 'space-T1w'
        
            for session in ['ses-mri01','ses-mri02']:
                
                # path to masked EPI
                out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_desc-preproc_bold_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))
                # path to EPI (overwrite current file to avoid duplicate data)
                epi = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_desc-preproc_bold.nii.gz'.format(self.subject, session, task, preprocessed_tag))
                
                # path to combined mask from RSA task 
                brain_mask = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_ses-concat_task-rsa_run-concat_{}_desc-brain_mask.nii.gz'.format(self.subject, preprocessed_tag))
                
                # send command to terminal
                cmd = 'fslmaths {} -mas {} {}'.format(epi, brain_mask, out_file)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
                
                ###################
                # Delete unmasked EPI to save memory
                # rm file_path 
                # cmd = 'rm {}'.format(epi)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
        print('success: rsa_mask_epi')
        
    
    def rsa_combine_events(self, task='rsa'):
        """For the RSA task, concantenate the events files of all runs and output in first_level directory.
        
        Args:
            task (str): which task. Default 'rsa'
        """
                
        for session in ['ses-mri01','ses-mri02']:
            
            # open tr count from rsa_combine_epi()
            df_trs = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_TRs.tsv'.format(self.subject, session, task)), sep='\t')
            df_trs = df_trs.loc[:, ~df_trs.columns.str.contains('^Unnamed')]
                        
            rsa_runs = df_trs.columns.values
            nruns = len(df_trs.columns.values)
            
            time2add = [0] # don't add anytime to run 1
            
            # check how long each run was and calculate seconds
            for this_run in rsa_runs:
                ntrs = df_trs[this_run][0]  # number of TRs
                time2add.append(ntrs*float(self.TR)) # time to add in seconds to next run's onsets
                print('Time to add to {}: {}'.format(this_run, ntrs*float(self.TR)))
                
            time2add = np.cumsum(time2add) # cummulative sum per run
            
            # open events files and add times
            all_events = pd.DataFrame()
            for r, this_run in enumerate(rsa_runs):
                for this_file in os.listdir(os.path.join(self.bids_dir, self.subject, session, 'func')):
                    if (task in this_file) and (this_run in this_file) and ('events' in this_file):
                        print(this_file)
                        print(this_run)
                        print(time2add[r])
                        events = pd.read_csv(os.path.join(self.bids_dir, self.subject, session, 'func', this_file), sep='\t')
                        events['onset'] =  events['onset'] + time2add[r]
                        all_events = pd.concat([all_events, events], axis=0)
                print(all_events.shape)
            
            # shell()
            # add unique identifiers for each color
            rgb_codes = [
                ((all_events['r'] == 188) & (all_events['g'] == 188) & (all_events['b'] == 188)).values, # grey (oddballs)
                ((all_events['r'] == 117) & (all_events['g'] == 117) & (all_events['b'] == 117)).values, # grey (oddballs)
                ((all_events['r'] == 128) & (all_events['g'] == 128) & (all_events['b'] == 128)).values, # grey (oddballs)
                ((all_events['r'] == 0) & (all_events['g'] == 0) & (all_events['b'] == 0)).values, # black
                ((all_events['r'] == 0) & (all_events['g'] == 163) & (all_events['b'] == 228)).values, # light_blue
                ((all_events['r'] == 161) & (all_events['g'] == 199) & (all_events['b'] == 70)).values, # lime_green
                ((all_events['r'] == 183) & (all_events['g'] == 61) & (all_events['b'] == 160)).values, # magenta
                ((all_events['r'] == 181) & (all_events['g'] == 44) & (all_events['b'] == 67)).values, # dark_red
                ((all_events['r'] == 16) & (all_events['g'] == 114) & (all_events['b'] == 86)).values, # dark_green
                ((all_events['r'] == 237) & (all_events['g'] == 114) & (all_events['b'] == 162)).values, # pink
                ((all_events['r'] == 58) & (all_events['g'] == 175) & (all_events['b'] == 75)).values, # green
                ((all_events['r'] == 248) & (all_events['g'] == 154) & (all_events['b'] == 28)).values, # light_orange
                ((all_events['r'] == 109) & (all_events['g'] == 57) & (all_events['b'] == 142)).values, # purple
                ((all_events['r'] == 239) & (all_events['g'] == 79) & (all_events['b'] == 41)).values, # orange
                ((all_events['r'] == 49) & (all_events['g'] == 60) & (all_events['b'] == 163)).values, # blue
                ((all_events['r'] == 255) & (all_events['g'] == 211) & (all_events['b'] == 0)).values, # yellow
                ((all_events['r'] == 9) & (all_events['g'] == 181) & (all_events['b'] == 172)).values # teal
            ]
            
            color_names = [
                'grey',
                'grey',
                'grey',
                'black',
                'light_blue',
                'lime_green',
                'magenta',
                'dark_red',
                'dark_green',
                'pink',
                'green',
                'light_orange',
                'purple',
                'orange',
                'blue',
                'yellow',
                'teal'
            ]
            # shell()
            all_events['color_name'] = np.select(rgb_codes, color_names, default='unknown')
                    
            # save concantenated events file
            all_events.to_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_events.tsv'.format(self.subject, session, task)), sep='\t') 

        print('success: rsa_combine_events')
        
        
    def rsa_nuisance_regressors(self, task='rsa'):
        """Combine all TR-based nuisance regressors for all runs into a single file.
        
        Args:
            task (str): which task. Default 'rsa'.
        
        Notes:
            Includes the following nuisance regressors:
            1. first 5 principal components of the anatomical CompCor output of fmriprep
               (white matter and CSF), as separate columns per run (zeros outside that run).
            2. 6 motion parameters from fmriprep, shared across runs.
            3. all cosine regressors from fmriprep for low-frequency drift (128 s high-pass),
               as separate columns per run (zeros outside that run).
            4. one intercept regressor per run (for concatenation).
            
            Column order in the output file: CompCor (run by run), motion, cosines (run by run),
            run intercepts. A file listing the column names is saved alongside.
                    
            confounds file name: derivatives/fmriprep/sub-xxx/ses-mri-xx/func/sub-xxx_ses-mrixx_task-cmrr2isomb4TR1500RSA_dir-AP_run-x_desc-confounds_timeseries.tsv
        """
        compcor_names = ['a_comp_cor_{:02d}'.format(i) for i in range(5)]
        motion_names = ['trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z']
        
        for session in ['ses-mri01', 'ses-mri02']:
            
            # open tr count from rsa_combine_epi()
            df_trs = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_TRs.tsv'.format(self.subject, session, task)), sep='\t')
            df_trs = df_trs.loc[:, ~df_trs.columns.str.contains('^Unnamed')]
            rsa_runs = df_trs.columns.values  # use these runs
            
            run_dfs = []
            compcor_cols, cosine_cols, run_cols = [], [], []
            
            for r in rsa_runs:
                # output of fmriprep per subject, per session, per run
                confounds = pd.read_csv(os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500RSA_dir-AP_{}_desc-confounds_timeseries.tsv'.format(self.subject, session, r)), sep='\t', float_precision='high')
                this_run_regressors = pd.DataFrame(index=range(confounds.shape[0]))
                
                # compcor: separate columns per run
                for c in compcor_names:
                    col = '{}_{}'.format(r, c)
                    this_run_regressors[col] = confounds[c].values
                    compcor_cols.append(col)
                
                # motion: shared columns across runs
                for c in motion_names:
                    this_run_regressors[c] = confounds[c].values
                
                # cosines: all cosines fmriprep made for this run, separate columns per run
                for c in [c for c in confounds.columns if c.startswith('cosine')]:
                    col = '{}_{}'.format(r, c)
                    this_run_regressors[col] = confounds[c].values
                    cosine_cols.append(col)
                
                # run intercept
                this_run_regressors[r] = 1
                run_cols.append(r)
                
                run_dfs.append(this_run_regressors)
            
            # stack runs; columns belonging to other runs become NaN -> 0
            save_regressors = pd.concat(run_dfs, axis=0, ignore_index=True, sort=False).fillna(0)
            save_regressors = save_regressors[compcor_cols + motion_names + cosine_cols + run_cols]
            
            out_base = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_nuisance_regressors'.format(self.subject, session, task))
            # save without headers and without index, tab separated (FEAT format)
            save_regressors.to_csv(out_base + '.txt', sep='\t', float_format='%.16f', header=None, index=False)
            # save column names for bookkeeping
            pd.Series(save_regressors.columns).to_csv(out_base + '_columns.txt', header=False, index=False)
            
            print('{} {}: {} volumes, {} nuisance columns ({} compcor, {} motion, {} cosine, {} run)'.format(
                self.subject, session, save_regressors.shape[0], save_regressors.shape[1],
                len(compcor_cols), len(motion_names), len(cosine_cols), len(run_cols)))
            
        print('success: rsa_nuisance_regressors {}'.format(self.subject))


    def rsa_timing_files_oddballs(self, task='rsa'):
        """Create GLM timing files for RSA - oddball trials.
                
        Args:
            task (str): which task. 
        
        Notes:
        ------
            Event-related design.
            Duration is stimulus duration, which is preferred because stimulus was usually longer than 
            RT and sometimes people missed button presses or technical errors with recording.
        """
        
        timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
        
        for session in ['ses-mri01','ses-mri02']: # load session data with onsets
            events = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_events.tsv'.format(self.subject, session, task)), sep='\t') # save concantenated events file
            
            #######################
            ### odd ball trials ###
            out_file = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'oddballs'))
            # main regressors
            first = np.array(events[(events['oddball']==1)]['onset']) # onset in s
            second = events[(events['oddball']==1)]['duration'] # duration in s
            third = np.array(np.repeat(1, len(first)), dtype=int) # amplitude
            output = np.array(np.vstack((first, np.array(second), third)).T) # 1 x 3
            np.savetxt(out_file, output, delimiter='/t', fmt='%.2f %.2f %i') #3rd column has to be an integer for FSL!
            print(out_file)
            
        print('success: rsa_timing_files_oddballs')    
        

    def rsa_timing_files_letters(self, task='rsa'):
        """Create GLM timing files for RSA - each letter in each color (2 trials per run).
                
        Args:
            task (str): which task. 
        
        Notes:
        ------
            Event-related design.
            Outputs timing file for the oddball trials as well (nuisance EV).
        """

        color_name = [
                # 'grey',
                # 'grey',
                # 'grey',
                'black',
                'light_blue',
                'lime_green',
                'magenta',
                'dark_red',
                'dark_green',
                'pink',
                'green',
                'light_orange',
                'purple',
                'orange',
                'blue',
                'yellow',
                'teal'
            ]
        
        timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
        
        for session in ['ses-mri01','ses-mri02']: # load session data with onsets
            events = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_events.tsv'.format(self.subject, session, task)), sep='\t') # save concantenated events file
        
            # generate 3 column files for each of the conditions
            for l,lcond in enumerate(np.unique(events['letter'])): # letters
                for c,ccond in enumerate(color_name): # 13 trained colors
                    # this letter in this color?
                    this_ev = events[(events['letter']==lcond) & (events['color_name']==ccond)]
                    # check if letter-color condition exists to prevent writing out empty EV timing files
                    if not this_ev.empty: 
                        # all files have to have the same names for subjects
                        out_file = os.path.join(timing_files_dir, '{}_{}_task-{}_{}_{}.txt'.format(self.subject, session, task, lcond, np.array(this_ev['trial_type_color'])[0]))
                        # main regressors
                        first = np.array(this_ev['onset']) # onset in s
                        second = np.array(this_ev['duration']) # onset in s # duration in s
                        third = np.array(np.repeat(1, len(first)),dtype=int) # amplitude
                        output = np.array(np.vstack((first, second, third)).T) # 1 x 3
                        np.savetxt(out_file, output, delimiter='/t', fmt='%.2f %.2f %i') #3rd column has to be an integer for FSL!
                        print(out_file)
        print('success: rsa_timing_files_letters')   
        
    
    def rsa_timing_files_2x2(self, task='rsa'):
        """Create GLM timing files for RSA - simple 2x2 comparison: trained/untrained vs. color/black
                
        Args:
            task (str): which task. 
        
        Notes:
        ------
            Event-related design.
        """
        
        timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
        
        for session in ['ses-mri01','ses-mri02']:
            events = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_events.tsv'.format(self.subject, session, task)), sep='\t') # save concantenated events file
            
            # generate 3 column files for each of the 2x2 conditions
            for l,lcond in enumerate(['trained', 'untrained']): # letter condition
                for c,ccond in enumerate(['black', 'color']): # color condition
        
                    out_file = os.path.join(timing_files_dir, '{}_{}_task-{}_{}_{}.txt'.format(self.subject, session, task, lcond, ccond))
                    # main regressors
                    first = np.array(events[(events['trial_type_letter']==lcond) & (events['trial_type_color']==ccond)]['onset']) # onset in s
                    second = np.array(events[(events['trial_type_letter']==lcond) & (events['trial_type_color']==ccond)]['duration']) # duration in s
                    third = np.array(np.repeat(1, len(first)),dtype=int) # amplitude
                    output = np.array(np.vstack((first, second, third)).T) # 1 x 3
                    np.savetxt(out_file, output, delimiter='/t', fmt='%.2f %.2f %i') #3rd column has to be an integer for FSL!
                    print(out_file)
        print('success: rsa_timing_files_2x2')    
        
    
    def rsa_letters_fsf(self, task='rsa'):
        """Create the FSF files for each subject's first level analysis - RSA design each letter in each color.
                
        Args:
            task (str): which task. 
        
        Notes:
        ------
            Subject native space.
            Event-related design.
            Oddball trials are nuisance EV, physiological and motion regressors are listed in the confound text file.
            Run the actual FSF as batch script or from the command line: feat task-rsa_sub-01_ses-01.fsf
        """
        
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2' # 'space-T1w' #  space-MNI152NLin6Asym_res-2
        template_filename = os.path.join(self.template_dir, 'task-{}_letters_first_level_template.fsf'.format(task))

        markers = [
            '[$OUTPUT_PATH]',
            '[$NR_TRS]',
            '[$NR_VOXELS]',
            '[$INPUT_FILENAME]',
            '[$NUISANCE]',
            '[$EV1_FILENAME]','[$EV2_FILENAME]','[$EV3_FILENAME]','[$EV4_FILENAME]','[$EV5_FILENAME]','[$EV6_FILENAME]','[$EV7_FILENAME]','[$EV8_FILENAME]','[$EV9_FILENAME]', '[$EV10_FILENAME]',
            '[$EV11_FILENAME]','[$EV12_FILENAME]','[$EV13_FILENAME]','[$EV14_FILENAME]','[$EV15_FILENAME]','[$EV16_FILENAME]','[$EV17_FILENAME]','[$EV18_FILENAME]','[$EV19_FILENAME]', '[$EV20_FILENAME]',
            '[$EV21_FILENAME]','[$EV22_FILENAME]','[$EV23_FILENAME]','[$EV24_FILENAME]','[$EV25_FILENAME]','[$EV26_FILENAME]','[$EV27_FILENAME]','[$EV28_FILENAME]','[$EV29_FILENAME]', '[$EV30_FILENAME]',
            '[$EV31_FILENAME]','[$EV32_FILENAME]','[$EV33_FILENAME]','[$EV34_FILENAME]','[$EV35_FILENAME]','[$EV36_FILENAME]','[$EV37_FILENAME]','[$EV38_FILENAME]','[$EV39_FILENAME]', '[$EV40_FILENAME]',
            '[$EV41_FILENAME]','[$EV42_FILENAME]','[$EV43_FILENAME]','[$EV44_FILENAME]','[$EV45_FILENAME]','[$EV46_FILENAME]','[$EV47_FILENAME]','[$EV48_FILENAME]','[$EV49_FILENAME]', '[$EV50_FILENAME]',
            '[$EV51_FILENAME]','[$EV52_FILENAME]',
            '[$EV53_FILENAME]' # oddballs
        ]

        for session in ['ses-mri01','ses-mri02']:
            fsf_filename = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_letters.fsf'.format(self.subject, session, task, preprocessed_tag)) # save fsf
            output_path = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_letters'.format(self.subject, session, task, preprocessed_tag))

            bold = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_desc-preproc_bold_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))
            # calculate size of input data
            nii = nib.load(bold).get_fdata() # only do once
            nr_trs = str(nii.shape[-1])
            nr_voxels = str(nii.size)

            # nuiscance regressors
            nuisance_regressors = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_nuisance_regressors.txt'.format(self.subject, session, task))

            # timing files for each EV
            timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
            # black
            EV1_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'a_black'))
            EV2_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'b_black'))
            EV3_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'c_black'))
            EV4_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'd_black'))
            EV5_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'e_black'))
            EV6_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'f_black'))
            EV7_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'g_black'))
            EV8_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'h_black'))
            EV9_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'i_black'))
            EV10_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'j_black'))
            EV11_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'k_black'))
            EV12_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'l_black'))
            EV13_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'm_black'))
            EV14_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'n_black'))
            EV15_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'o_black'))
            EV16_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'p_black'))
            EV17_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'q_black'))
            EV18_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'r_black'))
            EV19_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 's_black'))
            EV20_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 't_black'))
            EV21_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'u_black'))
            EV22_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'v_black'))
            EV23_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'w_black'))
            EV24_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'x_black'))
            EV25_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'y_black'))
            EV26_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'z_black'))
            # color
            EV27_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'a_color'))
            EV28_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'b_color'))
            EV29_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'c_color'))
            EV30_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'd_color'))
            EV31_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'e_color'))
            EV32_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'f_color'))
            EV33_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'g_color'))
            EV34_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'h_color'))
            EV35_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'i_color'))
            EV36_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'j_color'))
            EV37_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'k_color'))
            EV38_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'l_color'))
            EV39_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'm_color'))
            EV40_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'n_color'))
            EV41_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'o_color'))
            EV42_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'p_color'))
            EV43_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'q_color'))
            EV44_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'r_color'))
            EV45_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 's_color'))
            EV46_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 't_color'))
            EV47_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'u_color'))
            EV48_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'v_color'))
            EV49_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'w_color'))
            EV50_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'x_color'))
            EV51_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'y_color'))
            EV52_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'z_color'))
            # oddballs last
            EV53_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'oddballs'))

            # replacements
            replacements = [ # needs to match order of 'markers'
                output_path,
                nr_trs,
                nr_voxels,
                bold,
                nuisance_regressors,
                EV1_path, EV2_path, EV3_path, EV4_path, EV5_path, EV6_path, EV7_path, EV8_path, EV9_path, EV10_path,
                EV11_path, EV12_path, EV13_path, EV14_path, EV15_path, EV16_path, EV17_path, EV18_path, EV19_path, EV20_path,
                EV21_path, EV22_path, EV23_path, EV24_path, EV25_path, EV26_path, EV27_path, EV28_path, EV29_path, EV30_path,
                EV31_path, EV32_path, EV33_path, EV34_path, EV35_path, EV36_path, EV37_path, EV38_path, EV39_path, EV40_path,
                EV41_path, EV42_path, EV43_path, EV44_path, EV45_path, EV46_path, EV47_path, EV48_path, EV49_path, EV50_path,
                EV51_path, EV52_path,
                EV53_path
            ]

            # open the template file, load the text data
            f = open(template_filename,'r')
            filedata = f.read()
            f.close()

            # search and replace
            for st,this_string in enumerate(markers):
                filedata = filedata.replace(this_string, replacements[st])

            # write output file
            f = open(fsf_filename,'w')
            f.write(filedata)
            f.close()
    
            # open preprocessing job and write command 
            cmd = 'feat {}'.format(fsf_filename)
            self.first_level_job = open(self.first_level_job_path, "a") # append is important, not write
            self.first_level_job.write(cmd)   # feat command
            self.first_level_job.write("\n\n")  # new line
            self.first_level_job.close()
            print('success: rsa_letters_fsf {}'.format(fsf_filename))
    
    
    def rsa_2x2_fsf(self, task='rsa'):
        """Createf the FSF files for each subject's first level analysis - RSA 2x2 trained/untrained vs. black/color
                
        Args:
            task (str): which task. 
        
        Notes:
        ------
            MNI Space
            Event-related design.
            Oddball trials are nuisance EV, physiological and motion regressors are listed in the confound text file.
            Run the actual FSF as batch script or from the command line: feat task-rsa_sub-01_ses-01.fsf
        """
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2'
        
        template_filename = os.path.join(self.template_dir, 'task-rsa_2x2_first_level_template.fsf')
    
        markers = [
            '[$OUTPUT_PATH]', 
            '[$NR_TRS]', 
            '[$INPUT_FILENAME]', 
            '[$NUISANCE]', 
            '[$EV1_FILENAME]',
            '[$EV2_FILENAME]', 
            '[$EV3_FILENAME]', 
            '[$EV4_FILENAME]', 
            '[$EV5_FILENAME]', 
            '[$NR_VOXELS]',
        ]
        
        for session in ['ses-mri01','ses-mri02']:
            
            fsf_filename = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_2x2.fsf'.format(self.subject, session, task, preprocessed_tag)) # save fsf
            output_path = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_2x2'.format(self.subject, session, task, preprocessed_tag)) 
        
            bold = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_desc-preproc_bold_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag)) 
            # calculate size of input data
            nii = nib.load(bold).get_fdata() # only do once 
            nr_trs = str(nii.shape[-1])
            nr_voxels = str(nii.size)
        
            # nuisance regressors
            nuisance_regressors = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_nuisance_regressors.txt'.format(self.subject, session, task))
        
            # timing files for each EV
            timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
            EV1_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'trained_black'))
            EV2_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'trained_color'))
            EV3_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'untrained_black'))
            EV4_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'untrained_color'))
            EV5_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, 'oddballs'))
                
            # replacements
            replacements = [ # needs to match order of 'markers'
                output_path,
                nr_trs,
                bold,
                nuisance_regressors,
                EV1_path,
                EV2_path,
                EV3_path,
                EV4_path,
                EV5_path,
                nr_voxels,
            ]

            # open the template file, load the text data
            f = open(template_filename,'r')
            filedata = f.read()
            f.close()

            # search and replace
            for st,this_string in enumerate(markers):
                filedata = filedata.replace(this_string, replacements[st])

            # write output file
            f = open(fsf_filename,'w')
            f.write(filedata)
            f.close()
    
            # open preprocessing job and write command as new line
            cmd = 'feat {}'.format(fsf_filename)
            self.first_level_job = open(self.first_level_job_path, "a") # append is important, not write
            self.first_level_job.write(cmd)   # feat command
            self.first_level_job.write("\n\n")  # new line
            self.first_level_job.close()
            print('success: rsa_2x2_fsf {}'.format(fsf_filename))
    
    
    def rsa_fsl_reg_workaround(self, task='rsa'):
        """Create a "fake" reg folder with identity matrix as example_func2standard.mat and standard image as the mean_func - RSA task
        
        Notes:
            Without the reg folder, the 2nd level analysis in FSL will not run.
            For more information: https://mumfordbrainstats.tumblr.com/post/166054797696/feat-registration-workaround
        """
        
        for session in ['ses-mri01','ses-mri02']:
        
            for preprocessed_tag in ['space-MNI152NLin6Asym_res-2']: # 'space-T1w_desc-preproc_bold'
                                
                feat_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_2x2.feat'.format(self.subject, session, task, preprocessed_tag)) #
                
                # create the reg directory in feat folder
                reg_dir = os.path.join(feat_dir, 'reg')
                if not os.path.isdir(reg_dir):
                    try:
                        os.mkdir(reg_dir)
                    except: # skip subject missing a session
                        break
            
                identity_mat_source = os.path.join(self.template_dir, 'ident.mat') # identity matrix copied from FSL directory
                identity_mat_dest = os.path.join(reg_dir, 'example_func2standard.mat')
            
                mean_func_source = os.path.join(feat_dir, 'mean_func.nii.gz') # source mean_func
                mean_func_dest = os.path.join(reg_dir, 'standard.nii.gz')    # destination mean_func

                # copy the identity matrix, send command to terminal
                cmd = 'cp {} {} '.format(identity_mat_source, identity_mat_dest)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
            
                # copy the mean_func, send command to terminal
                cmd = 'cp {} {} '.format(mean_func_source, mean_func_dest)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
               
        print('success: rs_fsl_reg_workaround')
        
    
    def motion_excluded(self):
        """True if this participant is excluded from the fMRI group analyses.

        Notes:
            Same rule as the group level: fmri_excluded_subjects() in letter_color_common.py
            (fixed exclusions + exclude_subject in higher_level/fmri/task-motion/head_motion_subjects.csv).
            Participants missing from the head-motion summary are also treated as excluded.
        """
        motion = pd.read_csv(os.path.join(self.deriv_dir, 'higher_level', 'fmri', 'task-motion', 'head_motion_subjects.csv'))
        if self.subject not in motion['subject'].values:
            return True
        return self.subject in fmri_excluded_subjects(self.deriv_dir)


    def rsa_2x2_second_level_fsf(self, task='rsa'):
        """Level 2 (per participant, fixed effects): combine the two sessions of the 2x2 first level.

        Notes:
            Was rsa_2x2_level2_fsf() in the former letter_color_higher_level.py.
            Skips participants excluded from the fMRI analyses (motion_excluded()).
            Inputs: ses-mri01 and ses-mri02 first-level FEAT directories (all 10 copes).
            Contrasts: 1 ses-mri01, 2 ses-mri02, 3 mean, 4 post>pre.
            Output: first_level/task-rsa/sub-xxx/sub-xxx_task-rsa_space-MNI152NLin6Asym_res-2_2x2_sessions.gfeat
                    (copeK.feat = first-level contrast K, each with the 4 contrasts above)
            Requires the reg workaround in the first-level FEAT directories (rsa_fsl_reg_workaround()).
            The feat command is added to this participant's job file (analysis/jobs/job_first_level_sub-xxx.sh).
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no 2x2 second level'.format(self.subject))
            return

        preprocessed_tag = 'space-MNI152NLin6Asym_res-2'
        subj_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject)
        inputs = [os.path.join(subj_dir, '{}_{}_task-{}_{}_2x2.feat'.format(self.subject, ses, task, preprocessed_tag))
                  for ses in ['ses-mri01', 'ses-mri02']]

        # registration workaround must be in place
        missing_reg = [path for path in inputs if not os.path.isdir(os.path.join(path, 'reg'))]
        if missing_reg:
            print('WARNING {}: no reg folder (run rsa_fsl_reg_workaround() first): {}'.format(self.subject, missing_reg))

        fsf_path = os.path.join(subj_dir, '{}_task-{}_{}_2x2_sessions.fsf'.format(self.subject, task, preprocessed_tag))
        output_dir = os.path.join(subj_dir, '{}_task-{}_{}_2x2_sessions'.format(self.subject, task, preprocessed_tag))
        contrasts = [('ses-mri01', [1, 0]), ('ses-mri02', [0, 1]), ('mean', [0.5, 0.5]), ('post>pre', [-1, 1])]

        write_higher_level_fsf(fsf_path, output_dir, inputs,
                               ev_names=['ses-mri01', 'ses-mri02'], ev_values=[[1, 0], [0, 1]],
                               contrasts=contrasts, mixed_yn=3, ncopeinputs=10)

        with open(self.first_level_job_path, 'a') as job:  # append, not write
            job.write('feat {}\n\n'.format(fsf_path))
        print('success: rsa_2x2_second_level_fsf {}'.format(fsf_path))


    def rsa_dcm_split_nifti(self, task='rsa', rm_original=False):
        """Split the concatenated four runs of the RSA task into single images for SPM (DCM analysis) and unzip compressed niftis then delete original EPI (memory).
        
        Args:
            task (str): which task. Default 'rsa'.
        
        Notes:
            See rsa_combine_epi()
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no DCM preparation'.format(self.subject))
            return
        
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2_desc-preproc_bold'
        
        for session in ['ses-mri01','ses-mri02']:            
        
            # input is the concantenated bold of all runs per session (input to first level)
            nii_in = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))
            
            # directory for DCM files using SPM
            spm_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_SPM'.format(self.subject))
            
            # make input_spm/session folders inside SPM directory they don't exist
            path_subj = os.path.join(spm_dir, '{}_input_spm'.format(self.subject))
            if not os.path.isdir(path_subj):
                os.mkdir(path_subj)
            path_subj_sess = os.path.join(path_subj, session)
            if not os.path.isdir(path_subj_sess):
                os.mkdir(path_subj_sess)    
            
            nii_out_base = os.path.join(path_subj_sess, '{}_{}_task-{}_run-concat_'.format(self.subject, session, task))
                  
            # fslsplit input output_base_name -t
            cmd = 'fslsplit {} {} -t'.format(nii_in, nii_out_base)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
            
            # unzip the compressed nifti files for SPM, overwrites original .gz files
            for nii in os.listdir(path_subj_sess):
                file_path = os.path.join(path_subj_sess, nii)
                cmd = 'gzip -d {}'.format(file_path)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
                
            ###################
            # Delete original EPI to save memory
            # rm file_path 
            if rm_original:
                cmd = 'rm {}'.format(nii_in)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)

        print('success: rsa_dcm_split_nifti')
        
        
    def loc_match_bold(self):
        """Match the LOC1 and LOC2 bold acquisition (nifti) files to the letters and colors localizer events. 
        """
        T = 6 # number of trailing timestamp characters in events file names
        
        letters = []
        colors = []
        sessions = ['ses-mri01', 'ses-mri02']
        
        if self.subject == 'sub-228': # no localizer scans in session 2
            sessions = ['ses-mri01']
            
        for session in sessions:
            ###################
            # check acquisition time in JSON files
            ###################
            # JSON paths
            loc1_path = os.path.join(self.bids_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC01_dir-AP_bold.json'.format(self.subject, session))
            loc2_path = os.path.join(self.bids_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC02_dir-AP_bold.json'.format(self.subject, session))
        
            # LOC1 nifti
            with open(loc1_path) as f:
                loc1_json = json.load(f)
                loc1_acq = loc1_json['AcquisitionTime']
                loc1_acq = os.path.splitext(loc1_acq)[0] # drop extension
        
            # LOC2 nifti
            with open(loc2_path) as f:
                loc2_json = json.load(f)
                loc2_acq = loc2_json['AcquisitionTime']
                loc2_acq = os.path.splitext(loc2_acq)[0] # drop extension
            
            # letters events
            for f1 in os.listdir(os.path.join(self.bids_dir, self.subject, session, 'func')):
                if ('task-letters' in f1) and ('events' in f1):
                    fname, extension = os.path.splitext(f1) # split name from extension
                    letters_acq = fname[-T:]
        
            # colors events
            for f2 in os.listdir(os.path.join(self.bids_dir, self.subject, session, 'func')):
                if ('task-colors' in f2) and ('events' in f2):
                    fname, extension = os.path.splitext(f2) # split name from extension
                    colors_acq = fname[-T:]

            ### MATCHING ###
            letters_first = int(letters_acq) < int(colors_acq) # if letters are first, acquisition time is less

            loc1_first = datetime.strptime(loc1_acq, '%H:%M:%S') < datetime.strptime(loc2_acq, '%H:%M:%S') # if loc1 is first, acquisition time is less
        
            if letters_first:
                if loc1_first: # then LOC1 is letters, LOC2 is colors
                    # letters == loc1
                    # colors = loc2
                    letters.append('LOC01')
                    colors.append('LOC02')
                else: # LOC2 happened before LOC1 by accident
                    letters.append('LOC02')
                    colors.append('LOC01')                  
            else: # colors first
                if loc1_first: # then loc1 is colors, LOC2 is letters
                    # colors = loc1
                    # letters  = loc2
                    colors.append('LOC01')
                    letters.append('LOC02')
                else: # LOC2 happened before LOC1 by accident
                    colors.append('LOC02')
                    letters.append('LOC01')
    
            print('{} {} loc1_first={} letters_first={}'.format(self.subject, session, letters_first, loc1_first))       
        
        # save matching in each of the two localizer folders
        # letters localizer
        localizer_df = pd.DataFrame()
        localizer_df['session'] = sessions
        localizer_df['letters'] = letters
        localizer_df.to_csv(os.path.join(self.first_level_dir, 'task-letters', self.subject, '{}_task-letters_localizer_matching.tsv'.format(self.subject)), sep='\t')
        # colors localizer
        localizer_df = pd.DataFrame()
        localizer_df['session'] = sessions
        localizer_df['colors'] = colors
        localizer_df.to_csv(os.path.join(self.first_level_dir, 'task-colors', self.subject, '{}_task-colors_localizer_matching.tsv'.format(self.subject)), sep='\t')
        print('success: loc_match_bold')
        
        
    def loc_mask_epi(self,):
        """Mask the EPI image with the brain mask made from the RSA task per localizer and save in first_level. 
        
        Notes:
            Save the masked EPI in first level directory.
        """
            
        for preprocessed_tag in ['space-MNI152NLin6Asym_res-2']:
        
            for task in ['letters', 'colors']:
                
                localizer_df = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_localizer_matching.tsv'.format(self.subject, task)), sep='\t')
                
                for session in ['ses-mri01','ses-mri02']:
                    # grab correct localizer for current session for current task
                    this_loc = localizer_df[(localizer_df['session']==session)][task]
                    try:
                        this_loc = str(np.array(this_loc)[0])
                    except: # one subject is missing localizers from a session
                        break
                    
                    # path to EPI from localizers
                    epi = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500{}_dir-AP_{}_desc-preproc_bold.nii.gz'.format(self.subject, session, this_loc, preprocessed_tag))
                    
                    # path to masked EPI from localizers
                    out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_desc-preproc_bold_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))
                
                    # path to combined mask from RSA task 
                    brain_mask = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_ses-concat_task-rsa_run-concat_{}_desc-brain_mask.nii.gz'.format(self.subject, preprocessed_tag))
                
                    # send command to terminal
                    cmd = 'fslmaths {} -mas {} {}'.format(epi, brain_mask, out_file)
                    print(cmd)
                    results = subprocess.call(cmd, shell=True, bufsize=0)

        print('success: loc_mask_epi')

    
    def get_usable_localizer_sessions(self, task):
        """Sessions in which the localizer of this task ('letters' or 'colors') passed the motion criteria.
        See usable_localizer_sessions() in letter_color_common.py (shared with the group level).
        Participants excluded from the fMRI analyses (motion_excluded()) have no usable sessions.
        """
        if self.motion_excluded():
            return []
        return usable_localizer_sessions(self.subject, task, self.deriv_dir)


    def loc_nuisance_regressors(self, ):
        """Combine all nuisance regressors into a single file per localizer and session.
        
        Notes:
            Includes the following nuisance regressors:
            1. first 5 principal components of the anatomical CompCor output of fmriprep (white matter and CSF).
            2. 6 motion parameters from fmriprep.
            3. all cosine regressors fmriprep made for this run (low-frequency drift, 128 s high-pass);
               the number depends on run length.
            Only sessions that passed the motion criteria (get_usable_localizer_sessions()).
            A file listing the column names is saved alongside.
                    
            confounds file name: derivatives/fmriprep/sub-xxx/ses-mri-xx/func/sub-xxx_ses-mrixx_task-cmrr2isomb4TR1500LOCXX_dir-AP_desc-confounds_timeseries.tsv
        """
        compcor_names = ['a_comp_cor_{:02d}'.format(i) for i in range(5)]
        motion_names = ['trans_x', 'trans_y', 'trans_z', 'rot_x', 'rot_y', 'rot_z']
        
        for task in ['letters', 'colors']:
            
            # open matching localizer dataframe (LOC01/LOC02 -> letters/colors per session)
            localizer_df = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_localizer_matching.tsv'.format(self.subject, task)), sep='\t')
                        
            for session in self.get_usable_localizer_sessions(task):
                
                # grab correct localizer for current session for current task
                this_loc = str(localizer_df.loc[localizer_df['session'] == session, task].iloc[0])
                    
                # output of fmriprep per subject, per session
                confounds = pd.read_csv(os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500{}_dir-AP_desc-confounds_timeseries.tsv'.format(self.subject, session, this_loc)), sep='\t', float_precision='high')
                
                # compcor, motion, and all cosines in this file
                cosine_names = [c for c in confounds.columns if c.startswith('cosine')]
                save_regressors = confounds[compcor_names + motion_names + cosine_names].fillna(0)
                
                # save without headers and without index, tab separated (FEAT format)
                out_base = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_nuisance_regressors'.format(self.subject, session, task))
                save_regressors.to_csv(out_base + '.txt', sep='\t', float_format='%.16f', header=None, index=False)
                pd.Series(save_regressors.columns).to_csv(out_base + '_columns.txt', header=False, index=False)
                
                print('{} {} {} ({}): {} volumes, {} columns ({} cosines)'.format(
                    self.subject, task, session, this_loc, save_regressors.shape[0], save_regressors.shape[1], len(cosine_names)))
            
        print('success: loc_nuisance_regressors {}'.format(self.subject))


    def loc_timing_files(self, ):
        """Create the timing files to perform a GLM on each localizer run.
        
        Notes:
            GLM timing files for ABAB blocked design (localizers)
            Only sessions in which this localizer passed the motion criteria (get_usable_localizer_sessions(task)).
            Exactly one events file per session is required; otherwise that session is skipped with a warning.
        """
        STIM_DUR = 0.75 # stimulus duration seconds
        
        localizers = ['letters', 'colors']
        # contrast conditions
        letters = ['Letter', 'Symbol']
        colors = ['Color', 'Black']
        conditions = [letters, colors]
        
        for t,task in enumerate(localizers):
            
            # timing files directory
            timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
            
            for session in self.get_usable_localizer_sessions(task): # usable sessions of THIS localizer
                func_dir = os.path.join(self.bids_dir, self.subject, session, 'func')
                events_files = [f for f in os.listdir(func_dir) if ('task-{}loc'.format(task) in f) and ('events' in f)]
                if len(events_files) != 1:
                    print('WARNING {} {} {}: {} events files found, no timing files written'.format(self.subject, task, session, len(events_files)))
                    continue
                print(session, events_files[0])
                events = pd.read_csv(os.path.join(func_dir, events_files[0]), sep='\t')

                # generate 3 column files for each of the conditions of interest
                for cond in conditions[t]: # contrast conditions
                
                    # save timing file per condition
                    out_file = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, cond))
                
                    # main regressors
                    first = np.array(events[events['trial_type']==cond]['onset']) # onset in s
                    second = np.array(events[events['trial_type']==cond]['duration']) # duration in s
                    third = np.array(np.repeat(1, len(first)), dtype=int) # amplitude
                    output = np.array(np.vstack((first, second, third)).T) # 1 x 3
                    np.savetxt(out_file, output, delimiter='/t', fmt='%.2f %.2f %i') #3rd column has to be an integer for FSL!
                    print(out_file)
        print('success: loc_timing_files {}'.format(self.subject))


    def loc_fsf(self, tasks=('letters', 'colors')):
        """Creates the FSF files for each subject's first level analysis - localizers
        
        Args:
            tasks (tuple): localizers to write, e.g. ('letters',) to rerun only the letters localizer.

        Notes:
            Run the actual FSF from the command line: feat task-colors_sub-01_ses-01.fsf
            Letters template has 3 contrasts: Letter>Symbol, Symbol>Letter, Letter+Symbol>baseline
            (add_letters_baseline_contrast.py).
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no localizer first level'.format(self.subject))
            return
        # # contrast conditions
        letters = ['Letter', 'Symbol']
        colors = ['Color', 'Black']
        
        localizers = ['letters', 'colors']
        conditions = [letters, colors]

        for t,task in enumerate(localizers):
            if task not in tasks:
                continue
            
            for session in self.get_usable_localizer_sessions(task): # gets sessions
            
                for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold' ]: #'space-T1w_desc-preproc_bold'
                
                    template_filename = os.path.join(self.template_dir, 'task-{}_first_level_template.fsf'.format(task))
    
                    markers = [
                        '[$OUTPUT_PATH]',
                        '[$NR_TRS]',
                        '[$INPUT_FILENAME]',
                        '[$NUISANCE]',
                        '[$EV1_FILENAME]',
                        '[$EV2_FILENAME]',
                        '[$NR_VOXELS]'
                    ]

                    FSF_filename = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}.fsf'.format(self.subject, session, task, preprocessed_tag)) # save fsf
                    output_path = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}'.format(self.subject, session, task, preprocessed_tag))

                    BOLD = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))

                    # calculate size of input data
                    try:
                        nii = nib.load(BOLD).get_fdata() # only do once
                        nr_trs = str(nii.shape[-1])
                        nr_voxels = str(nii.size)
                    except: # skip subject who is missing localizers in one session
                        break

                    # motion parameters and columns for each session's mean
                    nuisance_regressors = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_nuisance_regressors.txt'.format(self.subject, session, task))

                    # timing files for each EV
                    timing_files_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_timing_files'.format(self.subject, task))
                    EV1_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, conditions[t][0]))
                    EV2_path = os.path.join(timing_files_dir, '{}_{}_task-{}_{}.txt'.format(self.subject, session, task, conditions[t][1]))

                    # replacements
                    replacements = [ # needs to match order of 'markers'
                        output_path,
                        nr_trs,
                        BOLD,
                        nuisance_regressors,
                        EV1_path,
                        EV2_path,
                        nr_voxels,
                    ]

                    # open the template file, load the text data
                    f = open(template_filename,'r')
                    filedata = f.read()
                    f.close()

                    # search and replace
                    for st,this_string in enumerate(markers):
                        filedata = filedata.replace(this_string,replacements[st])

                    # write output file
                    f = open(FSF_filename,'w')
                    f.write(filedata)
                    f.close()
    
                    # open job and write command as new line
                    cmd = 'feat {}'.format(FSF_filename)
                    self.first_level_job = open(self.first_level_job_path, "a") # append is important, not write
                    self.first_level_job.write(cmd)   # feat command
                    self.first_level_job.write("\n\n")  # new line
                    self.first_level_job.close()
                    print('success: loc_fsf {}'.format(FSF_filename))
                
    
    def loc_fsl_reg_workaround(self,):
        """Create a "fake" reg folder with identity matrix as example_func2standard.mat and standard image as the mean_func - localizers
        
        Notes:
            Without the reg folder, the 2nd level analysis in FSL will not run.
            For more information: https://mumfordbrainstats.tumblr.com/post/166054797696/feat-registration-workaround
        """
        localizers = ['letters', 'colors']
        
        for t,task in enumerate(localizers):
            
            for session in self.get_usable_localizer_sessions(task):
            
                for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold', ]: # 'space-T1w_desc-preproc_bold'

                    feat_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}.feat'.format(self.subject, session, task, preprocessed_tag)) #

                    # create the reg directory in feat folder
                    reg_dir = os.path.join(feat_dir, 'reg')
                    if not os.path.isdir(reg_dir):
                        try:
                            os.mkdir(reg_dir)
                        except: # skip subject missing a session
                            break
                
                    identity_mat_source = os.path.join(self.template_dir, 'ident.mat') # identity matrix copied from FSL directory
                    identity_mat_dest = os.path.join(reg_dir, 'example_func2standard.mat')
                
                    mean_func_source = os.path.join(feat_dir, 'mean_func.nii.gz') # source mean_func
                    mean_func_dest = os.path.join(reg_dir, 'standard.nii.gz')    # destination mean_func

                    # copy the identity matrix, send command to terminal
                    cmd = 'cp {} {} '.format(identity_mat_source, identity_mat_dest)
                    print(cmd)
                    results = subprocess.call(cmd, shell=True, bufsize=0)
                
                    # copy the mean_func, send command to terminal
                    cmd = 'cp {} {} '.format(mean_func_source, mean_func_dest)
                    print(cmd)
                    results = subprocess.call(cmd, shell=True, bufsize=0)
                   
        print('success: loc_fsl_reg_workaround')
        
        
    def loc_second_level_fsf(self, tasks=('letters', 'colors')):
        """Create the FSF files for each subject's second level analysis (subject mean) - localizers

        Args:
            tasks (tuple): localizers to write, e.g. ('letters',).
        
        Notes:
            Run the actual FSF from the command line: feat task-colors_sub-01.fsf
            Skipped if the participant is excluded from the fMRI analyses (motion_excluded()),
            if fewer than 2 sessions of this localizer are usable (ROI then comes from the single
            usable session, see get_localizer_zstat()), or if a first-level FEAT has not finished
            (stats/cope1.nii.gz missing).
        """
        localizers = ['letters', 'colors']
        tag = 'space-MNI152NLin6Asym_res-2_desc-preproc_bold'

        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no localizer second level'.format(self.subject))
            return
        
        for t,task in enumerate(localizers):
            if task not in tasks:
                continue
            if len(self.get_usable_localizer_sessions(task)) < 2:
                print('{} {}: fewer than 2 usable sessions, no second level (single-session ROI)'.format(self.subject, task))
                continue

            # both first-level FEATs must have finished
            unfinished = [ses for ses in ['ses-mri01', 'ses-mri02'] if not os.path.isfile(os.path.join(
                self.first_level_dir, 'task-{}'.format(task), self.subject,
                '{}_{}_task-{}_{}.feat'.format(self.subject, ses, task, tag), 'stats', 'cope1.nii.gz'))]
            if unfinished:
                print('WARNING {} {}: first-level FEAT not finished in {}, no second level'.format(self.subject, task, unfinished))
                continue

            for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold', ]: # 'space-T1w_desc-preproc_bold'
            
                template_filename = os.path.join(self.template_dir, 'task-{}_second_level_template.fsf'.format(task))

                markers = [
                    '[$OUTPUT_PATH]', 
                    '[$INPUT_FILENAME1]', 
                    '[$INPUT_FILENAME2]', 
                ]
    
                FSF_filename = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_{}.fsf'.format(self.subject, task, preprocessed_tag)) # save fsf
                output_path = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_{}'.format(self.subject, task, preprocessed_tag)) 
                
                feat1 = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}.feat'.format(self.subject, 'ses-mri01', task, preprocessed_tag)) #
                feat2 = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}.feat'.format(self.subject, 'ses-mri02', task, preprocessed_tag)) #
                
                # replacements
                replacements = [ # needs to match order of 'markers'
                    output_path,
                    feat1,
                    feat2,
                ]

                # open the template file, load the text data
                f = open(template_filename,'r')
                filedata = f.read()
                f.close()

                # search and replace
                for st,this_string in enumerate(markers):
                    filedata = filedata.replace(this_string,replacements[st])

                # write output file
                f = open(FSF_filename,'w')
                f.write(filedata)
                f.close()

                # open job and write command as new line
                cmd = 'feat {}'.format(FSF_filename)
                self.first_level_job = open(self.first_level_job_path, "a") # append is important, not write
                self.first_level_job.write(cmd)   # feat command
                self.first_level_job.write("\n\n")  # new line
                self.first_level_job.close()
                print('success: loc_second_level_fsf {}'.format(FSF_filename))          
        
    
    def transform_atlas_masks_to_mni_bold(self, masks=None, threshold=0):
        """Put anatomical (Harvard-Oxford / FSL) masks on the same grid as the fMRIPrep MNI BOLD data.

        Args:
            masks (list): mask names in mask_dir/anatomical (without .nii.gz).
            threshold (float): voxels > threshold become 1. Use 0 for binary masks;
                for probabilistic maps (0-100) use e.g. 25.

        Notes:
            FSL's MNI152 template IS MNI152NLin6Asym, so no warp is needed. FSL files are stored
            in radiological order (LAS), fMRIPrep's in neurological order (RAS). Resampling in world
            coordinates (nearest neighbor) fixes the storage order and grid without moving the mask.
            The fMRIPrep MNI boldref is used as reference; its grid is identical for all participants,
            so this only needs to run once.
            Output: mask_dir/anatomical/{mask}_MNI152NLin6Asym.nii.gz
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no mask transformation (run it for an included participant)'.format(self.subject))
            return

        if masks is None:
            masks = ['OFG', 'OFG_R', 'OFG_L', 'IPLD', 'IPLD_R', 'VOT_L', 'VOT']

        ref_file = os.path.join(self.first_level_dir, 'task-rsa', self.subject, 
            '{}_ses-concat_task-rsa_run-concat_space-MNI152NLin6Asym_res-2_desc-brain_mask.nii.gz'.format(self.subject))
        ref = nib.load(ref_file)

        def world_centroid(img, data):
            ijk = np.argwhere(data > 0)
            return nib.affines.apply_affine(img.affine, ijk).mean(axis=0)

        for mask in masks:
            in_file = os.path.join(self.mask_dir, 'anatomical', '{}.nii.gz'.format(mask))
            out_file = os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NLin6Asym.nii.gz'.format(mask))

            img = nib.load(in_file)
            in_data = np.asanyarray(img.dataobj)
            if len(np.unique(in_data)) > 2:
                print('  note: {} has {} unique values (probabilistic/label map?); thresholding at > {}'.format(
                    mask, len(np.unique(in_data)), threshold))
            in_bin = (in_data > threshold).astype(np.uint8)

            # resample in world coordinates onto the fMRIPrep grid
            res = resample_to_img(nib.Nifti1Image(in_bin, img.affine), ref, interpolation='nearest')
            out_data = (np.asanyarray(res.dataobj) > 0).astype(np.uint8)

            # save with the reference's affine and sform/qform codes (MNI)
            out = nib.Nifti1Image(out_data, ref.affine)
            out.set_sform(ref.affine, code=int(ref.header['sform_code']))
            out.set_qform(ref.affine, code=int(ref.header['qform_code']))
            nib.save(out, out_file)

            # sanity check: same number of voxels and same location in MNI mm
            c_in, c_out = world_centroid(img, in_bin), world_centroid(out, out_data)
            print('{}: {} -> {} voxels, centroid in ({:.1f}, {:.1f}, {:.1f}) -> out ({:.1f}, {:.1f}, {:.1f}) mm'.format(
                mask, int(in_bin.sum()), int(out_data.sum()), *c_in, *c_out))
            print('Saved: {}'.format(out_file))

        print('success: transform_atlas_masks_to_mni_bold')
        
        
    # -----------------------
    # ROIs for RSA and DCM (shared definition)
    # -----------------------
    # Replicates the ROI procedure of van Leeuwen et al. (2011, J Neurosci; ROIs from van Leeuwen et al., 2010, PLoS ONE),
    # with a fixed number of voxels per participant (needed for RSA/decoding):
    #   search region = sphere of ROI_RADIUS_MM around the group peak  AND  anatomical mask  AND  brain mask
    #   ROI           = the N voxels with the highest positive individual z in the search region
    # The group peak is read from the group localizer cluster table (largest cluster in the ROI's hemisphere).
    #   LSA (letter shape area): symbols > letters, left hemisphere (letters localizer, cope2 / group zstat2)
    #   V4:                      colors > black, right hemisphere (colors localizer, cope1 / group zstat1)
    #   SPL:                     letters + symbols > baseline, left hemisphere (letters localizer, cope3), sphere around the
    #                            fixed coordinate of van Leeuwen et al. (2011) instead of a group peak
    # All three come from the localizer runs, so they are independent of the RSA task (no double dipping).
    # Both hemispheres per ROI (suffix _L/_R). Original (hypothesis) hemispheres: LSA_L, V4_R, SPL_L, AG_R.
    # Group-peak ROIs use the largest group cluster in that hemisphere; fixed-coordinate ROIs use the x-mirrored coordinate.
    ROI_DEFS = {
        'LSA_L': {'task': 'letters', 'contrast': 2, 'contrast_name': 'symbols>letters', 'hemisphere': 'left',
                  'mask': 'HO_LOCinf-OFG_L', 'group_zstat': 2},
        'LSA_R': {'task': 'letters', 'contrast': 2, 'contrast_name': 'symbols>letters', 'hemisphere': 'right',
                  'mask': 'HO_LOCinf-OFG_R', 'group_zstat': 2},
        'V4_L':  {'task': 'colors',  'contrast': 1, 'contrast_name': 'colors>black',    'hemisphere': 'left',
                  'mask': 'HO_OFG_L', 'group_zstat': 1},
        'V4_R':  {'task': 'colors',  'contrast': 1, 'contrast_name': 'colors>black',    'hemisphere': 'right',
                  'mask': 'HO_OFG_R', 'group_zstat': 1},
        'SPL_L': {'task': 'letters', 'contrast': 3, 'contrast_name': 'letters+symbols>baseline', 'hemisphere': 'left',
                  'mask': 'HO_SPL_L', 'peak': (-24, -58, 46)},   # left SPL, van Leeuwen et al. (2010, 2011)
        'SPL_R': {'task': 'letters', 'contrast': 3, 'contrast_name': 'letters+symbols>baseline', 'hemisphere': 'right',
                  'mask': 'HO_SPL_R', 'peak': (24, -58, 46)},    # mirrored
        'AG_R':  {'task': 'letters', 'contrast': 3, 'contrast_name': 'letters+symbols>baseline', 'hemisphere': 'right',
                  'mask': 'HO_AG_R', 'peak': (50, -54, 50),      # right angular gyrus, Colizoli et al. (2017, JoCN): training-related
                  'selection': 'nearest'},                       # coordinate only: N voxels nearest the peak (z reported, not used)
        'AG_L':  {'task': 'letters', 'contrast': 3, 'contrast_name': 'letters+symbols>baseline', 'hemisphere': 'left',
                  'mask': 'HO_AG_L', 'peak': (-50, -54, 50),     # mirrored
                  'selection': 'nearest'},
    }
    # Quality criterion for ROIs selected on z (all except 'nearest'), following van Leeuwen et al. (2011, J Neurosci),
    # who excluded participants without suprathreshold voxels (p < .05 uncorrected) in a region: at least ROI_MIN_SUPRA
    # voxels with z > ROI_SUPRA_Z, plus the full N voxels (equal ROI size). Participants failing it are excluded from
    # analyses with that ROI (column 'include' in all_subjects_roi_zstats.csv).
    ROI_SUPRA_Z = 1.64      # p < .05 one-sided (uncorrected)
    ROI_MIN_SUPRA = 1
    ROI_RADIUS_MM = 16
    ROI_N = 100
    LOC_GROUP_NAMES = {'letters': 'task-letters_symbols-letters', 'colors': 'task-colors'} # as in imaging_group_class
    # Anatomical masks, all made the same way by make_atlas_masks(): Harvard-Oxford cortical max-probability atlas
    # (thr25, 2 mm), label values (= atlas XML index + 1), restricted to one hemisphere.
    #   18 = Superior Parietal Lobule; 21 = Angular Gyrus; 23 = Lateral Occipital Cortex, inferior division; 40 = Occipital Fusiform Gyrus
    HO_ATLAS = '/opt/fsl/6.0.6/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-2mm.nii.gz'
    ATLAS_MASKS = {
        'HO_LOCinf-OFG_L': {'labels': (23, 40), 'hemisphere': 'left'},   # LSA search masks
        'HO_LOCinf-OFG_R': {'labels': (23, 40), 'hemisphere': 'right'},
        'HO_OFG_L':        {'labels': (40,),    'hemisphere': 'left'},   # V4 search masks
        'HO_OFG_R':        {'labels': (40,),    'hemisphere': 'right'},
        'HO_SPL_L':        {'labels': (18,),    'hemisphere': 'left'},   # SPL search masks
        'HO_SPL_R':        {'labels': (18,),    'hemisphere': 'right'},
        'HO_AG_L':         {'labels': (21,),    'hemisphere': 'left'},   # AG (coordinate-only parietal node)
        'HO_AG_R':         {'labels': (21,),    'hemisphere': 'right'},
    }


    def make_atlas_masks(self, masks=None, atlas_file=None):
        """Make the anatomical masks in ATLAS_MASKS from Harvard-Oxford max-probability labels (one hemisphere each),
        and put them on the fMRIPrep MNI BOLD grid.

        Args:
            masks (list): names in ATLAS_MASKS (default: all).
            atlas_file (str): default HO_ATLAS.

        Notes:
            Check a label at a coordinate with: fslmeants -i <HO_ATLAS> -c x y z --usemm
            Output: mask_dir/anatomical/{name}.nii.gz (FSL grid) and {name}_MNI152NLin6Asym.nii.gz (BOLD grid,
            via transform_atlas_masks_to_mni_bold()). Run once, for an included participant.
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, run make_atlas_masks() for an included participant'.format(self.subject))
            return
        masks = list(self.ATLAS_MASKS) if masks is None else masks
        atlas_file = self.HO_ATLAS if atlas_file is None else atlas_file
        img = nib.load(atlas_file)
        lab = np.asanyarray(img.dataobj)
        x = nib.affines.apply_affine(img.affine, np.indices(lab.shape).reshape(3, -1).T)[:, 0].reshape(lab.shape)
        for name in masks:
            d = self.ATLAS_MASKS[name]
            mask = np.isin(lab, d['labels']) & ((x < 0) if d['hemisphere'] == 'left' else (x > 0))
            out_file = os.path.join(self.mask_dir, 'anatomical', '{}.nii.gz'.format(name))
            nib.save(nib.Nifti1Image(mask.astype(np.uint8), img.affine), out_file)
            print('{}: labels {} ({} hemisphere), {} voxels. Saved: {}'.format(name, d['labels'], d['hemisphere'], int(mask.sum()), out_file))
        self.transform_atlas_masks_to_mni_bold(masks=masks)
        print('success: make_atlas_masks')


    def get_localizer_zstat(self, task, contrast=1):
        """Localizer z-map of one contrast: fixed effects (.gfeat copeK.feat) if both sessions usable,
        else the usable session's .feat (zstatK).
        Letters: 1 = letters>symbols, 2 = symbols>letters, 3 = letters+symbols>baseline; colors: 1 = colors>black."""
        tag = 'space-MNI152NLin6Asym_res-2_desc-preproc_bold'
        task_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject)
        sessions = self.get_usable_localizer_sessions(task)
        if len(sessions) == 2:
            return os.path.join(task_dir, '{}_task-{}_{}.gfeat'.format(self.subject, task, tag), 'cope{}.feat'.format(contrast), 'stats', 'zstat1.nii.gz')
        if len(sessions) == 1:
            return os.path.join(task_dir, '{}_{}_task-{}_{}.feat'.format(self.subject, sessions[0], task, tag), 'stats', 'zstat{}.nii.gz'.format(contrast))
        return None   # no usable localizer


    def roi_group_peak(self, roi):
        """Centre (MNI mm) of the ROI's search sphere: the fixed 'peak' in ROI_DEFS if given (SPL), else the
        Z-MAX of the largest cluster in the ROI's hemisphere in
        higher_level/fmri/<group localizer>.gfeat/cope1.feat/cluster_zstat{K}_std.txt."""
        d = self.ROI_DEFS[roi]
        if 'peak' in d:
            return np.array(d['peak'], dtype=float), 'fixed coordinate (ROI_DEFS)'
        table = os.path.join(self.deriv_dir, 'higher_level', 'fmri', '{}.gfeat'.format(self.LOC_GROUP_NAMES[d['task']]),
                             'cope1.feat', 'cluster_zstat{}_std.txt'.format(d['group_zstat']))
        df = pd.read_csv(table, sep='\t')
        df = df[df['Z-MAX X (mm)'] < 0] if d['hemisphere'] == 'left' else df[df['Z-MAX X (mm)'] > 0]
        top = df.sort_values('Voxels', ascending=False).iloc[0]
        return np.array([top['Z-MAX X (mm)'], top['Z-MAX Y (mm)'], top['Z-MAX Z (mm)']], dtype=float), table


    def roi_file(self, roi, N=None):
        N = self.ROI_N if N is None else N
        return os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject),
                            '{}_roi-{}_top{}_space-MNI152NLin6Asym_res-2.nii.gz'.format(self.subject, roi, N))


    def roi_search_region(self, roi, z_shape_img):
        """Boolean search region (sphere around group peak AND anatomical mask AND brain mask) on the BOLD grid."""
        space = 'space-MNI152NLin6Asym_res-2'
        bm = nib.load(os.path.join(self.first_level_dir, 'task-rsa', self.subject,
            '{}_ses-concat_task-rsa_run-concat_{}_desc-brain_mask.nii.gz'.format(self.subject, space)))
        brain = bm.get_fdata() > 0
        anat = nib.load(os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NLin6Asym.nii.gz'.format(self.ROI_DEFS[roi]['mask']))).get_fdata() > 0
        peak, _ = self.roi_group_peak(roi)
        xyz = nib.affines.apply_affine(bm.affine, np.indices(brain.shape).reshape(3, -1).T).reshape(brain.shape + (3,))
        sphere = np.linalg.norm(xyz - peak, axis=-1) <= self.ROI_RADIUS_MM
        return sphere & anat & brain, brain, xyz


    def make_topN_rois(self, N=None):
        """Participant ROIs for RSA and DCM: the N voxels with the highest positive individual z
        within the search region (ROI_RADIUS_MM sphere around the group peak AND anatomical mask AND brain mask).
        ROIs with selection 'nearest' (AG) take the N search-region voxels nearest the peak instead (no functional selection).

        Notes:
            LSA: symbols > letters (letters localizer contrast 2) in HO_LOCinf-OFG_L; V4: colors > black in HO_OFG_R;
            SPL: letters + symbols > baseline (letters localizer contrast 3) in HO_SPL_L.
            See ROI_DEFS above (both hemispheres). Output: first_level/task-rsa/sub-xxx/sub-xxx_masks/sub-xxx_roi-<ROI>_top{N}_space-MNI152NLin6Asym_res-2.nii.gz
            Skips participants excluded from the fMRI analyses (motion_excluded()).
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no ROIs'.format(self.subject))
            return
        N = self.ROI_N if N is None else N
        for roi, d in self.ROI_DEFS.items():
            zstat_file = self.get_localizer_zstat(d['task'], d['contrast'])
            if zstat_file is None:
                print('{} {}: no usable {} localizer, no ROI'.format(self.subject, roi, d['task']))
                continue
            zimg = nib.load(zstat_file)
            z = zimg.get_fdata()
            search, _, xyz = self.roi_search_region(roi, zimg)
            if d.get('selection') == 'nearest':
                # coordinate only: the N search-region voxels nearest the peak (stable order for ties)
                dist = np.where(search, np.linalg.norm(xyz - self.roi_group_peak(roi)[0], axis=-1), np.inf)
                n_sel = min(N, int(search.sum()))
                top_idx = np.argsort(dist, axis=None, kind='stable')[:n_sel]
            else:
                z_search = np.where(search & (z > 0), z, -np.inf)
                n_sel = min(N, int(np.isfinite(z_search).sum()))
                if n_sel == 0:
                    print('{} {}: no positive z in the search region, no ROI'.format(self.subject, roi))
                    continue
                top_idx = np.argsort(z_search, axis=None)[::-1][:n_sel]
            out = np.zeros(z.shape, dtype=np.uint8)
            out.flat[top_idx] = 1
            nib.save(nib.Nifti1Image(out, zimg.affine, zimg.header), self.roi_file(roi, N))
            print('{} {} ({}): {} voxels, min z = {:.2f} ({})'.format(self.subject, roi,
                'nearest to peak' if d.get('selection') == 'nearest' else d['contrast_name'], n_sel, z.flat[top_idx].min(), zstat_file))
        print('success: make_topN_rois {}'.format(self.subject))


    def count_roi_voxels(self, N=None):
        """Voxels per ROI, overlap between each pair of ROIs, and the distance between their individual peaks.

        Notes:
            Saved in derivatives/first_level/all_subjects_voxel_counts.csv (column N = ROI size).
            Re-running replaces this participant's row for this N.
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no voxel counts'.format(self.subject))
            return
        N = self.ROI_N if N is None else N
        row = {'subject': self.subject, 'N': N}
        data, peaks = {}, {}
        for roi, d in self.ROI_DEFS.items():
            f = self.roi_file(roi, N)
            if not os.path.exists(f):
                row['voxels_{}'.format(roi)] = np.nan
                continue
            img = nib.load(f)
            data[roi] = img.get_fdata() > 0
            row['voxels_{}'.format(roi)] = int(data[roi].sum())
            z = nib.load(self.get_localizer_zstat(d['task'], d['contrast'])).get_fdata()
            peaks[roi] = nib.affines.apply_affine(img.affine, np.unravel_index(np.argmax(np.where(data[roi], z, -np.inf)), z.shape))
        names = list(self.ROI_DEFS)
        for i, r1 in enumerate(names):
            for r2 in names[i + 1:]:
                both = r1 in data and r2 in data
                row['overlap_{}_{}'.format(r1, r2)] = int((data[r1] & data[r2]).sum()) if both else np.nan
                row['peak_distance_{}_{}_mm'.format(r1, r2)] = float(np.linalg.norm(peaks[r1] - peaks[r2])) if both else np.nan

        path_df_counts = os.path.join(self.first_level_dir, 'all_subjects_voxel_counts.csv')
        df_counts = pd.read_csv(path_df_counts) if os.path.exists(path_df_counts) else pd.DataFrame()
        if 'subject' in df_counts:
            df_counts = df_counts[~((df_counts['subject'] == self.subject) & (df_counts['N'] == N))]   # replace this participant's rows for this N
        df_counts = pd.concat([df_counts, pd.DataFrame([row])], ignore_index=True)
        df_counts.to_csv(path_df_counts, index=False)
        print('success: count_roi_voxels {}'.format(self.subject))


    def roi_zstat_summary(self, N=None):
        """Summarize the localizer z-values in each ROI, plus location, peak and search-region edge contacts.

        Notes:
            One row per participant x ROI in derivatives/first_level/all_subjects_roi_zstats.csv.
            n_search: voxels in the search region; n_positive_in_search: of those, z > 0.
            n_z_above_1.64 (p < .05 one-sided, the threshold of van Leeuwen et al. 2011), 2.3 and 3.1.
            include / exclude_reason: quality criterion (ROI_MIN_SUPRA voxels z > ROI_SUPRA_Z and N voxels;
                'nearest' ROIs only need N voxels). A participant without an ROI file has no row for that ROI.
            peak_*: individual peak (max z in ROI); peak_dist_to_group_mm: distance to the group peak.
            edge_*: ROI voxels whose neighbour in that direction is in the brain but outside the search region
                    (medial/lateral per hemisphere, towards / away from x = 0).
            Re-running replaces this participant's rows for this N (column N = ROI size).
        """
        if self.motion_excluded():
            print('{}: excluded from fMRI analyses, no ROI z-stat summary'.format(self.subject))
            return
        N = self.ROI_N if N is None else N

        def neighbour(arr, axis, step):
            out = np.zeros_like(arr)
            src, dst = [slice(None)] * 3, [slice(None)] * 3
            if step > 0:
                src[axis], dst[axis] = slice(1, None), slice(None, -1)
            else:
                src[axis], dst[axis] = slice(None, -1), slice(1, None)
            out[tuple(dst)] = arr[tuple(src)]
            return out

        rows = []
        for roi, d in self.ROI_DEFS.items():
            f = self.roi_file(roi, N)
            if not os.path.exists(f):
                continue
            zstat_file = self.get_localizer_zstat(d['task'], d['contrast'])
            zimg = nib.load(zstat_file)
            z = zimg.get_fdata()
            roi_mask = nib.load(f).get_fdata() > 0
            search, brain, xyz = self.roi_search_region(roi, zimg)
            group_peak, _ = self.roi_group_peak(roi)
            zr = z[roi_mask]
            c = xyz[roi_mask].mean(axis=0)
            peak = xyz[np.unravel_index(np.argmax(np.where(roi_mask, z, -np.inf)), z.shape)]

            cut = brain & ~search
            edges = {name: roi_mask & neighbour(cut, axis, step) for name, axis, step in
                     [('right', 0, 1), ('left', 0, -1), ('anterior', 1, 1), ('posterior', 1, -1), ('superior', 2, 1), ('inferior', 2, -1)]}
            x = xyz[..., 0]
            medial = (edges['right'] & (x < 0)) | (edges['left'] & (x > 0))
            lateral = (edges['left'] & (x < 0)) | (edges['right'] & (x > 0))

            rows.append({
                'subject': self.subject, 'roi': roi, 'task': d['task'], 'contrast': d['contrast_name'],
                'anatomical_mask': d['mask'], 'N': N,
                'zstat_source': 'gfeat' if '.gfeat' in zstat_file else 'single_session',
                'n_voxels': int(roi_mask.sum()), 'n_search': int(search.sum()),
                'n_positive_in_search': int((search & (z > 0)).sum()),
                'z_min': zr.min(), 'z_max': zr.max(), 'z_mean': zr.mean(), 'z_median': np.median(zr), 'z_sd': zr.std(),
                'n_z_above_1.64': int((zr > 1.64).sum()), 'n_z_above_2.3': int((zr > 2.3).sum()), 'n_z_above_3.1': int((zr > 3.1).sum()),
                'centroid_x': c[0], 'centroid_y': c[1], 'centroid_z': c[2],
                'peak_x': peak[0], 'peak_y': peak[1], 'peak_z': peak[2],
                'group_peak_x': group_peak[0], 'group_peak_y': group_peak[1], 'group_peak_z': group_peak[2],
                'peak_dist_to_group_mm': float(np.linalg.norm(peak - group_peak)),
                'selection': d.get('selection', 'top_z'),
                'edge_medial': int(medial.sum()), 'edge_lateral': int(lateral.sum()),
                'edge_anterior': int(edges['anterior'].sum()), 'edge_posterior': int(edges['posterior'].sum()),
                'edge_superior': int(edges['superior'].sum()), 'edge_inferior': int(edges['inferior'].sum()),
            })

        # quality criterion (see ROI_MIN_SUPRA): include = full N voxels and enough suprathreshold voxels
        for r in rows:
            if r['selection'] == 'nearest':
                r['include'], r['exclude_reason'] = r['n_voxels'] == N, '' if r['n_voxels'] == N else 'fewer than N voxels'
                continue
            reasons = []
            if r['n_voxels'] < N:
                reasons.append('fewer than N positive voxels')
            if r['n_z_above_1.64'] < self.ROI_MIN_SUPRA:
                reasons.append('no voxels z > {}'.format(self.ROI_SUPRA_Z) if self.ROI_MIN_SUPRA == 1
                               else 'fewer than {} voxels z > {}'.format(self.ROI_MIN_SUPRA, self.ROI_SUPRA_Z))
            r['include'], r['exclude_reason'] = len(reasons) == 0, '; '.join(reasons)

        path_df = os.path.join(self.first_level_dir, 'all_subjects_roi_zstats.csv')
        df = pd.read_csv(path_df) if os.path.exists(path_df) else pd.DataFrame()
        if 'subject' in df:
            df = df[~((df['subject'] == self.subject) & (df['N'] == N))]   # replace this participant's rows for this N
        df = pd.concat([df, pd.DataFrame(rows)], ignore_index=True)
        df.to_csv(path_df, index=False)
        print('success: roi_zstat_summary {}'.format(self.subject))
        
        
    ###########################
    ######## NOT USING ########
    def transform_anatomical_masks(self,):
        """Apply the transformation from MNI space to T1w-BOLD-2mm space via the T1-weighted anatomical image on the anatomical masks (MNI atlas). 

        Notes:
            The output is saved in the first level directory sub-xxx_masks.

            Two-step transformation:
    
            Step 1: MNI152NLin6Asym-2mm to T1w space
            Step 2: T1w to BOLD-2mm space
    
            Uses _MNI152NLin6Asym space anatomical images to be consistent with fmriprep output (run transform_mni_atlas_space.py)
        """       
    
        # for mask in ['letters_VOT_L_topN', 'colors_OFG_R_topN', 'OFG', 'OFG_R', 'OFG_L', 'IPLD_R', 'VOT_L']:
        for mask in ['IPLD_R',]:
    
            ### STEP 1: MNI to T1w ###
            anat_mask = os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NLin6Asym.nii.gz'.format(mask))
            ref_image = os.path.join(self.fmriprep_dir, self.subject, 'anat', '{}_acq-t1mpragesagp2iso10_desc-preproc_T1w.nii.gz'.format(self.subject))
            out_image = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject), '{}_{}_in_T1w.nii.gz'.format(self.subject, mask))
            transform = os.path.join(self.fmriprep_dir, self.subject, 'anat', '{}_acq-t1mpragesagp2iso10_from-MNI152NLin6Asym_to-T1w_mode-image_xfm.h5'.format(self.subject))

            print(f"Step 1: Transforming {mask} from MNI to T1w space")
    
            # Load images
            moving = ants.image_read(anat_mask)
            fixed = ants.image_read(ref_image)
    
            # Apply transform
            result = ants.apply_transforms(
                fixed=fixed,
                moving=moving,
                transformlist=[transform],
                interpolator='nearestNeighbor'
            )
    
            # Save result
            ants.image_write(result, out_image)
            print(f"Saved: {out_image}")
    
            ### STEP 2: T1w to BOLD space ###
            in_image = out_image
            ref_image = os.path.join(self.fmriprep_dir, self.subject, 'ses-mri01', 'func', '{}_ses-mri01_task-cmrr2isomb4TR1500RSA_dir-AP_run-1_space-T1w_boldref.nii.gz'.format(self.subject))
            out_image = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject), '{}_{}_in_bold.nii.gz'.format(self.subject, mask))
            transform = os.path.join(self.fmriprep_dir, self.subject, 'ses-mri01', 'func', '{}_ses-mri01_task-cmrr2isomb4TR1500RSA_dir-AP_run-1_from-boldref_to-T1w_mode-image_desc-coreg_xfm.txt'.format(self.subject))

            print(f"Step 2: Transforming {mask} from T1w to BOLD space")
    
            # Load images
            moving = ants.image_read(in_image)
            fixed = ants.image_read(ref_image)
    
            # Read the transform to check its type
            tx = ants.read_transform(transform)
    
            # Invert the transform
            tx_inv = tx.invert()
    
            # Apply the inverted transform
            result = ants.apply_ants_transform_to_image(
                transform=tx_inv,
                image=moving,
                reference=fixed,
                interpolation='nearestNeighbor'
            )
    
            # Save result
            ants.image_write(result, out_image)
            print(f"Saved: {out_image}")
            
        print('success: transform_anatomical_masks')
                           