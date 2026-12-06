#!/usr/bin/env python
# encoding: utf-8

"""
first_level.py
Created by O.Colizoli
Last update: 12-01-2026
Python version 3.9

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

class first_level_class(object):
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
            
    
    def rsa_combine_brain_masks(self, task='rsa'):
        """Make a union of the brain masks across all runs and sessions of the RSA task. 
        
        Args:
            task (str): which task. Default 'rsa'
        
        Notes:
            Save combined mask in first level directory.
            Note that the brain masks are slighly different per run and per session. 
            Taking the union results in including all voxels in all runs and sessions.
        """
        
        
        for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-brain_mask', ]: # 'space-T1w_desc-brain_mask'
        
            brain_masks = []
        
            for session in ['ses-mri01', 'ses-mri02']:
                
                # path to combined mask 
                out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_ses-concat_task-{}_run-concat_{}.nii.gz'.format(self.subject, task, preprocessed_tag))
                
                # loop runs and save masks
                for r, this_run in enumerate(['run-1', 'run-2', 'run-3', 'run-4']): 
                    for this_file in os.listdir(os.path.join(self.fmriprep_dir, self.subject, session, 'func')):
                        if (this_run in this_file) and (preprocessed_tag in this_file) and ('nii.gz' in this_file):
                            nii_path = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500RSA_dir-AP_{}_{}.nii.gz'.format(self.subject, session, this_run, preprocessed_tag))
                            brain_masks.append(nii_path)

            # send command to terminal
            if len(brain_masks) == 4: # one subject had only 3 runs
                cmd = 'fslmaths {} -add {} -add {} -add {} -add {} -add {} -add {} -add {} -bin {}'.format(brain_masks[0], brain_masks[1], brain_masks[2], brain_masks[3], brain_masks[4], brain_masks[5], brain_masks[6], brain_masks[7],out_file)
            else:
                cmd = 'fslmaths {} -add {} -add {} -add {} -add {} -add {} -bin {}'.format(brain_masks[0], brain_masks[1], brain_masks[2], brain_masks[3], brain_masks[4], brain_masks[5],out_file)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
        print('success: rsa_combine_brain_masks')
    
    
    def rsa_combine_epi(self, task='rsa'):
        """Concatenate the 4 runs per session of EPI data to perform a single GLM (RSA task).
        
        Args:
            task (str): which task. Default 'rsa'
        
        Notes:
            The output is the concantenated bold of all runs (input to first level).
            TO DO: Equalize number of runs per session per participant (in case of missing runs).
        """
                
        for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-brain_mask', ]: # 'space-T1w_desc-brain_mask'
        
            for session in ['ses-mri01','ses-mri02']:
            
                df_trs = pd.DataFrame() # save number of TRs for events file concatenation
            
                # output is the concantenated bold of all runs per session (input to first level)
                out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}.nii.gz'.format(self.subject, session, task, preprocessed_tag))
            
                bold = []
                for r, this_run in enumerate(['run-1', 'run-2', 'run-3', 'run-4']): 
                    for this_file in os.listdir(os.path.join(self.fmriprep_dir, self.subject, session, 'func')):
                        if (this_run in this_file) and (preprocessed_tag in this_file) and ('nii.gz' in this_file):
                            nii_path = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500RSA_dir-AP_{}_{}.nii.gz'.format(self.subject, session, this_run, preprocessed_tag))
                            proxy_img = nib.load(nii_path)
                            nii_data = np.asarray(proxy_img.dataobj) # memory problems
                            # count TRs
                            df_trs[this_run] = [nii_data.shape[-1]] # 4th dimension
                            # append to list
                            bold.append(nii_data)
                            del nii_data, proxy_img
                            if '1' in this_run:
                                save_path = nii_path
                            
                bold = np.concatenate(bold, axis=-1) # concatenate list to one long ndarray
            
                # get nifti header from first run
                n1 = nib.load(save_path)
                out_data = nib.Nifti1Image(bold, affine=n1.affine, header=n1.header) # pass affine and header from last MNI image
                out_data.set_data_dtype(np.float32)
                nib.save(out_data, out_file)
            
                # save trs per session
                df_trs.to_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_TRs.tsv'.format(self.subject, session, task)), sep='\t')
                try:
                    print(self.subject + ' ' + session + ' ' +  bold.shape)
                except:
                    print(self.subject)
                    print(session)
                    print(bold.shape)
                del bold, n1, out_data
                    
        print('success: rsa_combine_epi')
    
    
    def rsa_mask_epi(self, task='rsa'):
        """Mask the combined EPI image with the brain mask made from the RSA task per localizer and delete unmasked EPI (memory)
        
        Args:
            task (str): which task. Default 'rsa'
        
        Notes:
            Save the masked EPI in first level directory.
        """
        
        # make sure same order as preprocessed_tag
        brain_mask_tags = ['space-MNI152NLin6Asym_res-2_desc-brain_mask'] #  'space-T1w_desc-brain_mask'

        for tag, preprocessed_tag in enumerate(['space-MNI152NLin6Asym_res-2_desc-preproc_bold' ]): # 'space-T1w_desc-preproc_bold'
        
            for session in ['ses-mri01','ses-mri02']:
                
                # path to masked EPI from localizers
                out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))
                # path to EPI from localizers
                epi = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}.nii.gz'.format(self.subject, session, task, preprocessed_tag))
                
                # path to combined mask from RSA task 
                brain_mask = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_ses-concat_task-rsa_run-concat_{}.nii.gz'.format(self.subject, brain_mask_tags[tag]))
                
                # send command to terminal
                cmd = 'fslmaths {} -mas {} {}'.format(epi, brain_mask, out_file)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
                
                ###################
                # Delete unmasked EPI to save memory
                # rm file_path 
                cmd = 'rm {}'.format(epi)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
        print('success: rsa_mask_epi')
        
    
    def rsa_combine_events(self, task='rsa'):
        """For the RSA task, concantenate the events files of all runs and output in first_level directory.
        
        Args:
            task (str): which task. Default 'rsa'
        
        Notes:
            To DO Equalize number of runs per session per participant (in case of missing runs).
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
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2_desc-preproc_bold'
        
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
        
            bold = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_run-concat_{}_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag)) 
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
        
            for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold']: # 'space-T1w_desc-preproc_bold'
                                
                feat_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_2x2.feat'.format(self.subject, session, task)) #

                # create the reg directory in feat folder
                reg_dir = os.path.join(feat_dir, 'reg')
                if not os.path.isdir(reg_dir):
                    try:
                        os.mkdir(reg_dir)
                    except: # skip subject missing a session
                        break
            
                identity_mat_source = os.path.join(self.analysis_dir, 'templates', 'ident.mat') # identity matrix copied from FSL directory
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
        
    
    def rsa_dcm_split_nifti(self, task='rsa', rm_original=False):
        """Split the concatenated four runs of the RSA task into single images for SPM (DCM analysis) and unzip compressed niftis then delete original EPI (memory).
        
        Args:
            task (str): which task. Default 'rsa'.
        
        Notes:
            See rsa_combine_epi()
        """
        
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
        
        # make sure same order as preprocessed_tag
        # brain_mask_tags = ['space-MNI152NLin6Asym_res-2_desc-brain_mask', 'space-T1w_desc-brain_mask']
        # for tag, preprocessed_tag in enumerate(['space-MNI152NLin6Asym_res-2_desc-preproc_bold', 'space-T1w_desc-preproc_bold']):
        
        # brain_mask_tags = ['space-T1w_desc-brain_mask']
        # for tag, preprocessed_tag in enumerate([ 'space-T1w_desc-preproc_bold']):
            
        brain_mask_tags = ['space-MNI152NLin6Asym_res-2_desc-brain_mask']
        for tag, preprocessed_tag in enumerate([ 'space-MNI152NLin6Asym_res-2_desc-preproc_bold']):
        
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
                    epi = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500{}_dir-AP_{}.nii.gz'.format(self.subject, session, this_loc, preprocessed_tag))
                    
                    # path to masked EPI from localizers
                    out_file = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}_brain.nii.gz'.format(self.subject, session, task, preprocessed_tag))
                
                    # path to combined mask from RSA task 
                    brain_mask = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_ses-concat_task-rsa_run-concat_{}.nii.gz'.format(self.subject, brain_mask_tags[tag]))
                
                    # send command to terminal
                    cmd = 'fslmaths {} -mas {} {}'.format(epi, brain_mask, out_file)
                    print(cmd)
                    results = subprocess.call(cmd, shell=True, bufsize=0)
        print('success: loc_mask_epi')


    def loc_nuisance_regressors(self, ):
        """Combine all nuisance regressors into a single file (localizers).
        
        Notes:
            Includes the following nuisance regressors:
            1. first 5 principle components of the compcor output of fmriprep (white matter and csf).
            2. 6 motion parameters from fmriprep.
            3. cosine regressors for low-frequency drift.
                    
            confounds file name: derivatives/fmriprep/sub-xxx/ses-mri-xx/func/sub-xxx_ses-mrixx_task-cmrr2isomb4TR1500LOCXX_dir-AP_run-x_desc-confounds_timeseries.tsv
            anatomical compcor column names in confounds file: a_comp_cor_00, a_comp_cor_01, a_comp_cor_02, a_comp_cor_03, a_comp_cor_04
            motion column names in confounds file: trans_x, trans_y, trans_z, rot_x, rot_y, rot_z
        """
        
        for task in ['letters', 'colors']:
            
            # open matching localizer dataframe
            localizer_df = pd.read_csv(os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_task-{}_localizer_matching.tsv'.format(self.subject, task)), sep='\t')
                        
            for session in ['ses-mri01','ses-mri02']:
                
                save_regressors = pd.DataFrame() # output file
                
                # grab correct localizer for current session for current task
                this_loc = localizer_df[(localizer_df['session']==session)][task]
                try:
                    this_loc = str(np.array(this_loc)[0])
                except: # one subject is missing localizers from one session
                    break
                    
                # output of fmriprep per subject, per session, per run
                confounds = pd.read_csv(os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500{}_dir-AP_desc-confounds_timeseries.tsv'.format(self.subject, session, this_loc)), sep='\t', float_precision='high')
                # compcor
                save_regressors['a_comp_cor_00'] = np.array(confounds['a_comp_cor_00'])
                save_regressors['a_comp_cor_01'] = np.array(confounds['a_comp_cor_01'])
                save_regressors['a_comp_cor_02'] = np.array(confounds['a_comp_cor_02'])
                save_regressors['a_comp_cor_03'] = np.array(confounds['a_comp_cor_03'])
                save_regressors['a_comp_cor_04'] = np.array(confounds['a_comp_cor_04'])
                # motion
                save_regressors['trans_x'] = np.array(confounds['trans_x'])
                save_regressors['trans_y'] = np.array(confounds['trans_y'])
                save_regressors['trans_z'] = np.array(confounds['trans_z'])
                save_regressors['rot_x'] = np.array(confounds['rot_x'])
                save_regressors['rot_y'] = np.array(confounds['rot_y'])
                save_regressors['rot_z'] = np.array(confounds['rot_z'])
                # cosine (low-frequency drift)
                save_regressors['cosine00'] = np.array(confounds['cosine00'])
                save_regressors['cosine01'] = np.array(confounds['cosine01'])
                save_regressors['cosine02'] = np.array(confounds['cosine02'])
                save_regressors['cosine03'] = np.array(confounds['cosine03'])
                             
                save_regressors = save_regressors.fillna(0)   
                # save without headers and without index, tab separated
                save_regressors.to_csv(
                    os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_nuisance_regressors.txt'.format(self.subject, session, task)),
                    sep='\t', float_format='%.16f', header=None, index_label=False, index=False)
            
        print('success: loc_nuisance_regressors {}'.format(self.subject))


    def loc_timing_files(self, ):
        """Create the timing files to perform a GLM on each localizer run.
        
        Notes:
            GLM timing files for ABAB blocked design (localizers)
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
            
            for session in ['ses-mri01', 'ses-mri02']:
                for this_file in os.listdir(os.path.join(self.bids_dir, self.subject, session, 'func')):
                    if ('task-{}loc'.format(task) in this_file) and ('events' in this_file):
                        print(this_file)
                        print(session)
                        events = pd.read_csv(os.path.join(self.bids_dir, self.subject, session, 'func', this_file), sep='\t')
                            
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


    def loc_fsf(self,):
        """Creates the FSF files for each subject's first level analysis - localizers
        
        Notes:
            Run the actual FSF from the command line: feat task-colors_sub-01_ses-01.fsf
        """
        # # contrast conditions
        letters = ['Letter', 'Symbol']
        colors = ['Color', 'Black']
        
        localizers = ['letters', 'colors']
        conditions = [letters, colors]

        for t,task in enumerate(localizers):
            
            for session in ['ses-mri01','ses-mri02']:
            
                for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold' ]: #'space-T1w_desc-preproc_bold'
                
                    template_filename = os.path.join(self.analysis_dir, 'templates', 'task-{}_first_level_template.fsf'.format(task))
    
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
            
            for session in ['ses-mri01','ses-mri02']:
            
                for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold', ]: # 'space-T1w_desc-preproc_bold'

                    feat_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject, '{}_{}_task-{}_{}.feat'.format(self.subject, session, task, preprocessed_tag)) #

                    # create the reg directory in feat folder
                    reg_dir = os.path.join(feat_dir, 'reg')
                    if not os.path.isdir(reg_dir):
                        try:
                            os.mkdir(reg_dir)
                        except: # skip subject missing a session
                            break
                
                    identity_mat_source = os.path.join(self.analysis_dir, 'templates', 'ident.mat') # identity matrix copied from FSL directory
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
        
        
    def loc_second_level_fsf(self,):
        """Create the FSF files for each subject's second level analysis (subject mean) - localizers
        
        Notes:
            Run the actual FSF from the command line: feat task-colors_sub-01.fsf
        """
        localizers = ['letters', 'colors']
        
        for t,task in enumerate(localizers):
            
            for preprocessed_tag in ['space-MNI152NLin6Asym_res-2_desc-preproc_bold', ]: # 'space-T1w_desc-preproc_bold'
            
                template_filename = os.path.join(self.analysis_dir, 'templates', 'task-{}_second_level_template.fsf'.format(task))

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
            Output: mask_dir/anatomical/{mask}_MNI152NlLin6Asym.nii.gz
        """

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
        
        
    def define_group_level_rois(self,):
        """Define the group-level ROIs based on the functional localizer higher-level analysis.

        Notes:
            Only need to run once, not for all subjects.
            Delete old ROI images if you want to start over! The output is saved in the mask directory, also saves binary mask.
            Uses _MNI152NlLin6Asym space anatomical images to be consistent with fmriprep output (run transform_mni_atlas_space.py).
            
            First, mask thresholded functional data with pre-defined anatomical regions of interest per localizer.
            >> fslmaths thresh_zstat1.nii.gz -mas OFG_R_MNI152NlLin6Asym.nii.gz colors_OFG_R_MNI152NlLin6Asym.nii.gz
            >> fslmaths thresh_zstat1.nii.gz -mas VOT_L_MNI152NlLin6Asym.nii.gz symbols_VOT_L_MNI152NlLin6Asym.nii.gz
        
            Second, get a contiguous cluster of significant voxels on thresholded zstat image, sorted by size
            >> cluster -i thresh_zstat.nii.gz --oindex=clusters_index > cluster_report.txt
            
            Then, isolate the largest cluster (cluster index = 1 is the biggest)
            >> fslmaths clusters_index -thr 1 -uthr 1 -bin top_cluster_mask
        
            Third, get exactly top N voxels within largest contiguous cluster. Mask the original zstat with that cluster.
            >> fslmaths zstat1 -mas largest_cluster_mask zstat1_masked
            
            Then threshold by intensity to get top N voxels (find the Nth highest value first using fslstats).
            >> fslmaths zstat1_masked -thr $THRESH -bin top_N_voxels_mask
        """
        
        N = 500 # number of voxels
        
        # letter, colors
        masks = ['VOT_L', 'OFG_R'] # make sure in same order as localizer loop
        
        gfeats = ['task-letters_symbols-letters' , 'task-colors'] # gfeat directory names (letters, colors)
        for t,task in enumerate(['letters', 'colors']): # make sure in same order as anatomical mask
            
            output_img = os.path.join(self.mask_dir, 'anatomical', '{}_{}_MNI152NlLin6Asym_zstat.nii.gz'.format(task, masks[t]))
            if not os.path.isfile(output_img):
                
                #### First, mask thresholded functional data with pre-defined anatomical regions of interest per localizer.
                thresh_img = os.path.join(self.deriv_dir, 'higher_level', '{}.gfeat'.format(gfeats[t]), 'cope1.feat', 'thresh_zstat1.nii.gz')
                anat_mask = os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NlLin6Asym.nii.gz'.format(masks[t]))
                cmd = 'fslmaths {} -mas {} {}'.format(thresh_img, anat_mask, output_img)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
            
                #### Second, get a contiguous cluster of significant voxels on thresholded zstat image, sorted by size
                out_index =  os.path.join(self.mask_dir, 'anatomical', '{}_cluster_index.nii.gz'.format(task))
                out_report = os.path.join(self.mask_dir, 'anatomical', '{}_cluster_report.txt'.format(task))
                cmd = 'cluster -i {} -t 3.1 --oindex={} > {}'.format(output_img, out_index, out_report)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
            
                #### Then, isolate the largest cluster (cluster index = 1 is the biggest)
                out_cluster_mask = os.path.join(self.mask_dir, 'anatomical', '{}_top_cluster_mask'.format(task))
                cmd = 'fslmaths {} -thr 1 -uthr 1 -bin {}'.format(out_index, out_cluster_mask)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
            
                #### Third, get exactly top N voxels within largest contiguous cluster. Mask the original zstat with that cluster.
                out_cluster_mask_zstat = os.path.join(self.mask_dir, 'anatomical', '{}_top_cluster_mask_zstat'.format(task))
                cmd = 'fslmaths {} -mas {} {}'.format(thresh_img, out_cluster_mask, out_cluster_mask_zstat)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
            
                #### Then threshold by intensity to get top N voxels
                ########## FINAL MASKS LOCALIZERS ##########
                out_topN_mask = os.path.join(self.mask_dir, 'anatomical', '{}_{}_topN_MNI152NlLin6Asym'.format(task, masks[t]))
                ############################################
                # Get total voxels in Python
                result = subprocess.run(
                    'fslstats {} -V'.format(out_cluster_mask_zstat),
                    shell=True, capture_output=True, text=True
                )
                total_voxels = int(result.stdout.strip().split()[0])

                # Compute percentile in Python
                percentile = (1 - N / total_voxels) * 100

                # Get threshold value at that percentile
                result = subprocess.run(
                    'fslstats {} -P {}'.format(out_cluster_mask_zstat, percentile),
                    shell=True, capture_output=True, text=True
                )
                thresh = float(result.stdout.strip())

                # Apply threshold
                cmd = 'fslmaths {} -thr {} -bin {}'.format(out_cluster_mask_zstat, thresh, out_topN_mask)
                print(cmd)
                subprocess.call(cmd, shell=True, bufsize=0)
            else:
                print("ROIs exist, skipping!! Delete if you want to overwrite them.")
            
        print('success: define_group_level_rois')       
        

    def make_topN_rois(self, N=200):
        """Define participant-specific ROIs: the N voxels with the highest positive z
        from the localizer (fixed effects across sessions), within an anatomical mask.

        Notes:
            letters: Letter > Symbol (cope1) within VOT_L
            colors:  Color > Black (cope1) within OFG, OFG_R, OFG_L
            Search space = anatomical mask AND the BOLD brain mask of both sessions.
            Output: first_level/task-rsa/sub-xxx/sub-xxx_masks/sub-xxx_{task}_{mask}_top{N}_space-MNI152NLin6Asym_res-2.nii.gz
        """
        space = 'space-MNI152NLin6Asym_res-2'
        mask_out_dir = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject))
        os.makedirs(mask_out_dir, exist_ok=True)

        # brain mask: voxels with data in both sessions
        bm = nib.load(os.path.join(self.first_level_dir, 'task-rsa', self.subject,
            '{}_ses-concat_task-rsa_run-concat_{}_desc-brain_mask.nii.gz'.format(self.subject, space)))
        brain = bm.get_fdata() > 0
        affine = bm.affine  # RAS: +i = right (+x), +j = anterior (+y), +k = superior (+z)

        localizers = {
            'letters': ['VOT_L'],
            'colors': ['OFG', 'OFG_R', 'OFG_L'],
        }

        for task, masks in localizers.items():
            task_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject)
            gfeat = os.path.join(task_dir, '{}_task-{}_{}_desc-preproc_bold.gfeat'.format(self.subject, task, space))
            if os.path.exists(gfeat):
                # fixed effects across both sessions
                zstat_file = os.path.join(gfeat, 'cope1.feat', 'stats', 'zstat1.nii.gz')
            else:
                # only one session available: use the session-level FEAT (sub-228)
                feat = glob.glob(os.path.join(task_dir, '{}_ses-mri0*_task-{}_{}_desc-preproc_bold.feat'.format(self.subject, task, space)))[0]
                zstat_file = os.path.join(feat, 'stats', 'zstat1.nii.gz')
            print('{} {} localizer: {}'.format(self.subject, task, zstat_file))
            zstat = nib.load(zstat_file)
            z = zstat.get_fdata()

            for mask in masks:
                anat = nib.load(os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NLin6Asym.nii.gz'.format(mask))).get_fdata()

                # positive z within anatomical mask and brain
                z_search = np.where((anat > 0) & (brain > 0) & (z > 0), z, -np.inf)
                n_sel = min(N, int(np.isfinite(z_search).sum()))
                top_idx = np.argsort(z_search, axis=None)[::-1][:n_sel]

                roi = np.zeros(z.shape, dtype=np.uint8)
                roi.flat[top_idx] = 1

                out_file = os.path.join(mask_out_dir, '{}_{}_{}_top{}_{}.nii.gz'.format(self.subject, task, mask, N, space))
                nib.save(nib.Nifti1Image(roi, zstat.affine, zstat.header), out_file)
                print('{} {}: {} voxels, min z = {:.2f}'.format(task, mask, n_sel, z.flat[top_idx].min()))

        print('success: make_topN_rois {}'.format(self.subject))


    def count_roi_voxels(self, N=200):
        """Count the voxels in each ROI and the overlap between letter and color ROIs.

        Notes:
            Saved in derivatives/first_level/all_subjects_voxel_counts.csv.
            Re-running replaces this participant's row.
        """
        space = 'space-MNI152NLin6Asym_res-2'
        mask_out_dir = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject))
        rois = {
            'letters_VOT_L': '{}_letters_VOT_L_top{}_{}.nii.gz',
            'colors_OFG':    '{}_colors_OFG_top{}_{}.nii.gz',
            'colors_OFG_R':  '{}_colors_OFG_R_top{}_{}.nii.gz',
            'colors_OFG_L':  '{}_colors_OFG_L_top{}_{}.nii.gz',
        }
        data = {name: nib.load(os.path.join(mask_out_dir, f.format(self.subject, N, space))).get_fdata() > 0
                for name, f in rois.items()}
        data['parietal_IPLD_R'] = nib.load(os.path.join(self.mask_dir, 'anatomical', 'IPLD_R_MNI152NLin6Asym.nii.gz')).get_fdata() > 0

        row = {'subject': self.subject}
        row.update({'voxels_{}'.format(name): int(d.sum()) for name, d in data.items()})
        for colors in ['colors_OFG', 'colors_OFG_R', 'colors_OFG_L']:
            row['overlap_letters_VOT_L_{}'.format(colors)] = int((data['letters_VOT_L'] & data[colors]).sum())

        path_df_counts = os.path.join(self.first_level_dir, 'all_subjects_voxel_counts.csv')
        if os.path.exists(path_df_counts):
            df_counts = pd.read_csv(path_df_counts)
            df_counts = df_counts[df_counts['subject'] != self.subject]
        else:
            df_counts = pd.DataFrame()
        df_counts = pd.concat([df_counts, pd.DataFrame([row])], ignore_index=True)
        df_counts.to_csv(path_df_counts, index=False)

        print('success: count_roi_voxels {}'.format(self.subject))
            
            
    def get_localizer_zstat(self, task):
        """Path to the localizer z-map: fixed effects (.gfeat) if available, else the single session (.feat)."""
        space = 'space-MNI152NLin6Asym_res-2'
        task_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), self.subject)
        gfeat = os.path.join(task_dir, '{}_task-{}_{}_desc-preproc_bold.gfeat'.format(self.subject, task, space))
        if os.path.exists(gfeat):
            return os.path.join(gfeat, 'cope1.feat', 'stats', 'zstat1.nii.gz')
        feat = glob.glob(os.path.join(task_dir, '{}_ses-mri0*_task-{}_{}_desc-preproc_bold.feat'.format(self.subject, task, space)))[0]
        return os.path.join(feat, 'stats', 'zstat1.nii.gz')


    def roi_zstat_summary(self, N=200):
        """Summarize the localizer z-values in each top-N ROI, plus ROI location and mask-edge contacts.

        Notes:
            One row per participant x ROI in derivatives/first_level/all_subjects_roi_zstats.csv.
            n_positive_in_search: voxels with z > 0 in anatomical mask AND brain mask (max possible ROI size).
            centroid_*: ROI centre in MNI mm; anat_centroid_*: centre of the anatomical mask.
            edge_*: number of ROI voxels whose neighbour in that direction is outside the anatomical
                    mask but inside the brain (i.e., where the mask cuts through cortex).
                    medial/lateral are defined per hemisphere (towards / away from x = 0).
            Re-running replaces this participant's rows.
        """
        space = 'space-MNI152NLin6Asym_res-2'
        mask_out_dir = os.path.join(self.first_level_dir, 'task-rsa', self.subject, '{}_masks'.format(self.subject))
        localizers = {'letters': ['VOT_L'], 'colors': ['OFG', 'OFG_R', 'OFG_L']}

        bm = nib.load(os.path.join(self.first_level_dir, 'task-rsa', self.subject,
            '{}_ses-concat_task-rsa_run-concat_{}_desc-brain_mask.nii.gz'.format(self.subject, space)))
        brain = bm.get_fdata() > 0
        affine = bm.affine  # RAS: +i = right (+x), +j = anterior (+y), +k = superior (+z)

        def neighbour(arr, axis, step):
            """Value of the neighbouring voxel in direction (axis, step) for every voxel."""
            out = np.zeros_like(arr)
            src = [slice(None)] * 3
            dst = [slice(None)] * 3
            if step > 0:
                src[axis], dst[axis] = slice(1, None), slice(None, -1)
            else:
                src[axis], dst[axis] = slice(None, -1), slice(1, None)
            out[tuple(dst)] = arr[tuple(src)]
            return out

        rows = []
        for task, masks in localizers.items():
            zstat_file = self.get_localizer_zstat(task)
            z = nib.load(zstat_file).get_fdata()
            for mask in masks:
                roi = nib.load(os.path.join(mask_out_dir, '{}_{}_{}_top{}_{}.nii.gz'.format(self.subject, task, mask, N, space))).get_fdata() > 0
                anat = nib.load(os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NLin6Asym.nii.gz'.format(mask))).get_fdata() > 0
                zr = z[roi]

                # location
                roi_xyz = nib.affines.apply_affine(affine, np.argwhere(roi))
                anat_xyz = nib.affines.apply_affine(affine, np.argwhere(anat & brain))
                c, ca = roi_xyz.mean(axis=0), anat_xyz.mean(axis=0)

                # edge contacts: neighbour outside anatomical mask but inside brain
                cut = brain & ~anat
                edges = {}
                for name, axis, step in [('right', 0, 1), ('left', 0, -1), ('anterior', 1, 1),
                                         ('posterior', 1, -1), ('superior', 2, 1), ('inferior', 2, -1)]:
                    edges[name] = roi & neighbour(cut, axis, step)
                # medial/lateral per hemisphere: left hemisphere (x < 0) -> medial = right
                x = nib.affines.apply_affine(affine, np.indices(roi.shape).reshape(3, -1).T)[:, 0].reshape(roi.shape)
                medial = (edges['right'] & (x < 0)) | (edges['left'] & (x > 0))
                lateral = (edges['left'] & (x < 0)) | (edges['right'] & (x > 0))

                rows.append({
                    'subject': self.subject, 'task': task, 'roi': mask,
                    'zstat_source': 'gfeat' if '.gfeat' in zstat_file else 'single_session',
                    'n_voxels': int(roi.sum()),
                    'n_positive_in_search': int((anat & brain & (z > 0)).sum()),
                    'z_min': zr.min(), 'z_max': zr.max(), 'z_mean': zr.mean(),
                    'z_median': np.median(zr), 'z_sd': zr.std(),
                    'n_z_above_2.3': int((zr > 2.3).sum()), 'n_z_above_3.1': int((zr > 3.1).sum()),
                    'centroid_x': c[0], 'centroid_y': c[1], 'centroid_z': c[2],
                    'anat_centroid_x': ca[0], 'anat_centroid_y': ca[1], 'anat_centroid_z': ca[2],
                    'shift_anterior_mm': c[1] - ca[1],
                    'shift_medial_mm': np.abs(ca[0]) - np.abs(c[0]),
                    'edge_medial': int(medial.sum()), 'edge_lateral': int(lateral.sum()),
                    'edge_anterior': int(edges['anterior'].sum()), 'edge_posterior': int(edges['posterior'].sum()),
                    'edge_superior': int(edges['superior'].sum()), 'edge_inferior': int(edges['inferior'].sum()),
                })

        path_df = os.path.join(self.first_level_dir, 'all_subjects_roi_zstats.csv')
        if os.path.exists(path_df):
            df = pd.read_csv(path_df)
            df = df[df['subject'] != self.subject]
        else:
            df = pd.DataFrame()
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
    
            Step 1: MNI152NlLin6Asym-2mm to T1w space
            Step 2: T1w to BOLD-2mm space
    
            Uses _MNI152NlLin6Asym space anatomical images to be consistent with fmriprep output (run transform_mni_atlas_space.py)
        """       
    
        # for mask in ['letters_VOT_L_topN', 'colors_OFG_R_topN', 'OFG', 'OFG_R', 'OFG_L', 'IPLD_R', 'VOT_L']:
        for mask in ['IPLD_R',]:
    
            ### STEP 1: MNI to T1w ###
            anat_mask = os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NlLin6Asym.nii.gz'.format(mask))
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
                           