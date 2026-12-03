#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_housekeeping.py
Created by O.Colizoli, June-2025
Last update: 09-01-2025
Python version 3.9

Change filenames, move files, etc.
"""

import os, subprocess, sys, glob
import shutil as sh
import pandas as pd
import numpy as np
import json
from datetime import datetime
from IPython import embed as shell # for Oly's debugging only

class housekeeping_class(object):
    """
    Define a class for the housekeeping of the MRI data set.
    
    Args:
        subject (str): Subject number main experiment.
        bids_dir (str): Path to the DICOM files for the MRI acquisition.
        
    Attributes:
        subject (str): Subject number main experiment.
        bids_dir (str): Path to the NIFTI files after converstion from DICOM.
    
    Methods:
        __init__(subject, subject, bids_dir)
        rename_behav_logfiles()
    """
    
    
    def __init__(self, subject, bids_dir, deriv_dir):        
        self.subject        = 'sub-'+str(subject)
        self.bids_dir       = str(bids_dir)
        self.deriv_dir       = str(deriv_dir)
        # path to fmriprep output (preprocessed fmri data)
        self.fmriprep_dir = os.path.join(self.deriv_dir, 'fmriprep')
    
    
    def rename_behav_logfiles(self):
        """Rename the behavioural log files to be bids compliant: e.g., sess-2 -> ses-02.
        """
        old_ses = ['sess-1','sess-2']
        
        for s,new_ses in enumerate(['ses-mri01', 'ses-mri02']):
            ###################
            # RENAME 'behav' 'sess-1' to 'ses-01' in sub-xxx/ses-mri01/behav
            ###################
            dir_path = os.path.join(self.bids_dir, self.subject, new_ses, 'behav')
            
            for f in os.listdir(dir_path):
                if old_ses[s] in f:
                    f_new = f.replace(old_ses[s], new_ses)
                    os.rename(os.path.join(dir_path,f),os.path.join(dir_path,f_new)) # old,new
                    print('old={} , new={}'.format(f,f_new))
                                        
        print('success: rename_behav_logfiles')
    
    
    def delete_rsa_files(self):
        """Delete task-rsa files (memory)
        """
        
        for session in ['ses-mri01', 'ses-mri02']:
            ###################
            # derivatives/first_level/task-rsa/sub-xxx/sub-xxx_ses-mri0x_task-rsa_run-concat_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii.gz
            # rm file_path 
            ###################
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_run-concat_space-T1w_desc-preproc_bold_brain.nii.gz'.format(self.subject, session))
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_ses-concat_task-rsa_run-concat_space-T1w_desc-brain_mask.nii.gz'.format(self.subject))
            
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_run-concat_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii.gz'.format(self.subject, session))
            
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.fsf'.format(self.subject, session))
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_2x2.fsf'.format(self.subject, session))
            
            ## filtered_func_data is more than 1 GB each and unused
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'filtered_func_data.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_2x2.feat'.format(self.subject, session), 'filtered_func_data.nii.gz')
            
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'filtered_func_data.nii.gz')
            
            ## copes and pe1 are identical in this design matrix
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope1.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope2.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope3.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope4.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope5.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope6.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope7.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope8.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope9.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope10.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope11.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope12.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope13.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope14.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope15.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope16.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope17.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope18.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope19.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope20.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope21.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope22.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope23.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope24.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope25.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope26.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope27.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope28.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope29.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope30.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope31.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope32.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope33.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope34.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope35.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope36.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope37.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope38.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope39.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope40.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope41.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope42.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope43.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope44.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope45.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope46.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope47.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope48.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope49.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope50.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope51.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject, session), 'stats', 'cope52.nii.gz')
            #
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope1.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope2.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope3.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope4.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope5.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope6.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope7.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope8.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope9.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope10.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope11.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope12.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope13.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope14.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope15.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope16.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope17.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope18.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope19.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope20.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope21.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope22.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope23.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope24.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope25.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope26.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope27.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope28.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope29.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope30.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope31.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope32.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope33.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope34.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope35.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope36.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope37.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope38.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope39.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope40.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope41.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope42.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope43.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope44.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope45.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope46.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope47.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope48.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope49.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope50.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope51.nii.gz')
            # file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_{}_task-rsa_letters.feat'.format(self.subject, session), 'stats', 'cope52.nii.gz')
            
    
            # send command to terminal
            cmd = 'rm {}'.format(file_path)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
                                        
        print('success: delete_rsa_files')
    
    
    def delete_rsa_directory(self):
        """Delete RSA feat or gfeat directories
        """

        folders =[
            # '{}_ses-mri01_task-rsa_2x2.feat'.format(self.subject),
            # '{}_ses-mri02_task-rsa_2x2.feat'.format(self.subject),
            # '{}_ses-mri01_task-rsa_2x2+.feat'.format(self.subject),
            # '{}_ses-mri02_task-rsa_2x2+.feat'.format(self.subject),
            # '{}_ses-mri01_task-rsa_letters.feat'.format(self.subject),
            # '{}_ses-mri02_task-rsa_letters.feat'.format(self.subject),
            # '{}_ses-mri01_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject),
            # '{}_ses-mri02_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(self.subject),
            ]
        
        for f in folders:

            file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, f)
            ###################
            # send command to terminal
            # rm file_path 
            cmd = 'rm -r {}'.format(file_path)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
                                        
        print('success: delete_rsa_directory')
    
    
    def delete_loc_files(self):
        """Delete localizer files (memory)
        """

        # for task in ['task-letters', 'task-colors']:
        for task in ['task-rsa']:
        
            files =[
                # '{}_ses-concat_task-rsa_run-concat_space-MNI152NLin6Asym_res-2_desc-brain_mask'.format(self.subject),
                # '{}_ses-concat_{}_space-MNI152NLin6Asym_res-2_desc-preproc_bold.nii.gz'.format(self.subject, task),
                # '{}_ses-concat_{}_space-T1w_desc-preproc_bold_brain.nii.gz'.format(self.subject, task),
                # '{}_ses-concat_{}_space-T1w_desc-preproc_bold.nii.gz'.format(self.subject, task),
            ]
            
            for f in files:

                file_path = os.path.join(self.deriv_dir, 'first_level', task, self.subject, f)
                ###################
                # send command to terminal
                # rm file_path 
                cmd = 'rm {}'.format(file_path)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
                                        
        print('success: delete_loc_files')
    
    
    def delete_loc_directory(self):
        """Delete localizer feat or gfeat directories
        """

        if self.subject == 'sub-228':
            pass
        else:
            
            for task in ['task-letters', 'task-colors']:
            # for task in [ 'task-colors']:
        
                folders =[
                    # 2nd level
                    # '{}_{}_space-T1w_desc-preproc_bold.gfeat'.format(self.subject, task),
                    # '{}_{}_space-T1w_desc-preproc_bold+.gfeat'.format(self.subject, task),
                    # '{}_{}_space-MNI152NLin6Asym_res-2_desc-preproc_bold.gfeat'.format(self.subject, task),
                    # '{}_{}_space-MNI152NLin6Asym_res-2_desc-preproc_bold+.gfeat'.format(self.subject, task),
                    # first level
                    # '{}_ses-mri02_{}_space-T1w_desc-preproc_bold.feat'.format(self.subject, task),
                    # '{}_ses-mri01_{}_space-T1w_desc-preproc_bold.feat'.format(self.subject, task),
                    # '{}_ses-mri01_{}_space-MNI152NLin6Asym_res-2_desc-preproc_bold.feat'.format(self.subject, task),
                    # '{}_ses-mri02_{}_space-MNI152NLin6Asym_res-2_desc-preproc_bold.feat'.format(self.subject, task)
                ]
            
                for f in folders:

                    file_path = os.path.join(self.deriv_dir, 'first_level', task, self.subject, f)
                    ###################
                    # send command to terminal
                    # rm file_path 
                    cmd = 'rm -r {}'.format(file_path)
                    print(cmd)
                    results = subprocess.call(cmd, shell=True, bufsize=0)
                                        
        print('success: delete_loc_directory')
    
    
    def delete_rois(self):
        """Delete rois in the task-rsa mask directories of each subject
        """

        rois =[
            # '{}_roi-colors_31_mask.nii.gz'.format(self.subject),
            # '{}_roi-colors_31.nii.gz'.format(self.subject),
            # '{}_roi-colors_top200voxels.csv'.format(self.subject),
            # '{}_roi-colors_top200voxels.nii.gz'.format(self.subject),
            # '{}_roi-letters_25_mask.nii.gz'.format(self.subject),
            # '{}_roi-letters_25.nii.gz'.format(self.subject),
            # '{}_roi-letters_31_mask.nii.gz'.format(self.subject),
            # '{}_roi-letters_31.nii.gz'.format(self.subject),
            # '{}_roi-letters_top200voxels.csv'.format(self.subject),
            # '{}_roi-letters_top200voxels.nii.gz'.format(self.subject)
            '{}_colors_OFG_R_in_bold.nii'.format(self.subject),
            '{}_colors_OFG_R_in_T1w.nii.gz'.format(self.subject),
            '{}_IPLD_in_bold.nii'.format(self.subject),
            '{}_IPLD_in_T1w.nii.gz'.format(self.subject),
            '{}_letters_VOT_L_in_bold.nii'.format(self.subject),
            '{}_letters_VOT_L_in_T1w.nii.gz'.format(self.subject)
            
        ]
    
        for r in rois:

            file_path = os.path.join(self.deriv_dir, 'first_level', 'task-rsa', self.subject, '{}_masks'.format(self.subject), r)
            ###################
            # send command to terminal
            # rm file_path 
            cmd = 'rm {}'.format(file_path)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
                                    
        print('success: delete_rois')
    
    
    def delete_higher_niftis(self):
        """Delete nifti files in higher_level subject folders (memory)
        """
        
        for session in ['ses-mri01', 'ses-mri02']:
            ###################
            # rm file_path 
            ###################
            dir_path = os.path.join(self.deriv_dir, self.subject, session, 'func')
            # niftis
            for f in glob.glob(os.path.join(dir_path, "*.nii.gz")):
                
                # send command to terminal
                cmd = 'rm {}'.format(f)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
            
            # json
            for f in glob.glob(os.path.join(dir_path, "*.json")):
                
                # send command to terminal
                cmd = 'rm {}'.format(f)
                print(cmd)
                results = subprocess.call(cmd, shell=True, bufsize=0)
                
            # fmap
            dir_path = os.path.join(self.deriv_dir, self.subject, session, 'fmap')                            
            # send command to terminal
            cmd = 'rm -r {}'.format(dir_path)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
            
            # anat
            dir_path = os.path.join(self.deriv_dir, self.subject, session, 'anat')                            
            # send command to terminal
            cmd = 'rm -r {}'.format(dir_path)
            print(cmd)
            results = subprocess.call(cmd, shell=True, bufsize=0)
                                                    
            print('success: delete_higher_niftis')
            
            
            
    # def loc_rename_bold(self):
    #     """Match the LOC1 and LOC2 bold acquisition (nifti) files to the letters and colors localizer events.
    #         Rename nifti files to include localizer name.
    #     """
    #     T = 6 # number of trailing timestamp characters in events file names
    #
    #     for session in ['ses-mri01', 'ses-mri02']:
    #         for preprocessed_tag in ['space-MNI152NLin6Asym_desc-preproc_bold', 'space-T1w_desc-preproc_bold']:
    #             ###################
    #             # check acquisition time in JSON files
    #             ###################
    #             # JSON paths
    #             loc1_path = os.path.join(self.bids_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC01_dir-AP_bold.json'.format(self.subject, session))
    #             loc2_path = os.path.join(self.bids_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC02_dir-AP_bold.json'.format(self.subject, session))
    #
    #             # LOC1 nifti
    #             with open(loc1_path) as f:
    #                 loc1_json = json.load(f)
    #                 loc1_acq = loc1_json['AcquisitionTime']
    #                 loc1_acq = os.path.splitext(loc1_acq)[0] # drop extension
    #
    #             # LOC2 nifti
    #             with open(loc2_path) as f:
    #                 loc2_json = json.load(f)
    #                 loc2_acq = loc2_json['AcquisitionTime']
    #                 loc2_acq = os.path.splitext(loc2_acq)[0] # drop extension
    #
    #             # letters events
    #             for f1 in os.listdir(os.path.join(self.bids_dir, self.subject, session, 'func')):
    #                 if ('task-letters' in f1) and ('events' in f1):
    #                     fname, extension = os.path.splitext(f1) # split name from extension
    #                     letters_acq = fname[-T:]
    #
    #             # colors events
    #             for f2 in os.listdir(os.path.join(self.bids_dir, self.subject, session, 'func')):
    #                 if ('task-colors' in f2) and ('events' in f2):
    #                     fname, extension = os.path.splitext(f2) # split name from extension
    #                     colors_acq = fname[-T:]
    #
    #             ### MATCHING ###
    #             letters_first = int(letters_acq) < int(colors_acq) # if letters are first, acquisition time is less
    #             loc1_first = datetime.strptime(loc1_acq, '%H:%M:%S') < datetime.strptime(loc2_acq, '%H:%M:%S') # if loc1 is first, acquisition time is less
    #
    #             if letters_first:
    #                 if loc1_first:
    #                     # letters == loc1
    #                     # colors = loc2
    #                     # NIFTI paths
    #                     old = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC01_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     new = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC01letters_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     os.rename(old, new) # old,new
    #                     print('old={} , new={}'.format(old, new))
    #                     old = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC02_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     new = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC02colors_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     os.rename(old, new) # old,new
    #                     print('old={} , new={}'.format(old, new))
    #                 else:
    #                     # colors = loc1
    #                     # letters  = loc2
    #                     old = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC01_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     new = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC01colors_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     os.rename(old, new) # old,new
    #                     print('old={} , new={}'.format(colors_old, colors_new))
    #                     old = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC02_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     new = os.path.join(self.fmriprep_dir, self.subject, session, 'func', '{}_{}_task-cmrr2isomb4TR1500LOC02letters_dir-AP_{}.nii.gz'.format(self.subject, session, preprocessed_tag))
    #                     os.rename(old, new) # old,new
    #                     print('old={} , new={}'.format(old, new))
    #
    #             print('{} {} loc1_first={} letters_first={}'.format(self.subject, session, letters_first, loc1_first))
    #     print('success: loc_rename_bold')
    #
        
            
    # def remove_timestamps_logfiles(self, ):
    #     """Remove the trailing timestamps from the psychopy output: last 16 characters _00200312-125726.
    #
    #     Args:
    #         behav_sess (str): The session string within the behavioral logfile names.
    #     """
    #     T = 16 # length of trailing characters to remove
    #
    #     ###################
    #     # behav folder
    #     ###################
    #     dir_path = os.path.join(self.raw_dir, 'logfiles', self.subject, behav_sess, 'behav')
    #     # loops through functional files
    #     for f in os.listdir(dir_path):
    #         if ('task-iconic' in f) or ('prefs' in f) or ('task-consistency' in f):
    #             Fname, extension = os.path.splitext(f) # split name from extension
    #             F_new = Fname[:-T]+extension # remove T trailing T characters, add extension back
    #             os.rename(os.path.join(dir_path,f),os.path.join(dir_path,f_new)) # old,new
    #             print('old={} , new={}'.format(f,f_new))
    #
    #     ###################
    #     # func folder
    #     ###################
    #     dir_path = os.path.join(self.raw_dir, 'logfiles', self.subject, behav_sess, 'func')
    #     # loops through functional files
    #     for f in os.listdir(dir_path):
    #         fname, extension = os.path.splitext(f) # split name from extension
    #         f_new = fname[:-T]+extension # remove T trailing T characters, add extension back
    #         os.rename(os.path.join(dir_path,f),os.path.join(dir_path,f_new)) # old,new
    #         print('old={} , new={}'.format(f,f_new))
    #
    #     print('success: remove_timestamps_logfiles')
    #
    # def copy_logfiles(self, behav_sess):
    #     """Copy events and log files into the bids_raw directory with the NIFTI files.
    #
    #     Args:
    #         behav_sess (str): The session string within the behavioral logfile names.
    #     """
    #     ###################
    #     # copy colors file
    #     ###################
    #     src = os.path.join(self.raw_dir, 'logfiles', self.subject, '{}_colors.tsv'.format(self.subject))
    #     dst = os.path.join(self.raw_dir, 'nifti', self.subject, '{}_colors.tsv'.format(self.subject))
    #     sh.copyfile(src, dst)
    #     print('colors: src={} , dst={}'.format(src,dst))
    #
    #     ###################
    #     # copy 'behav' folder
    #     ###################
    #     src = os.path.join(self.raw_dir, 'logfiles', self.subject, behav_sess, 'behav')
    #     dst = os.path.join(self.raw_dir, 'nifti', self.subject, self.session, 'behav')
    #     sh.copytree(src, dst)
    #     print('behav: src={} , dst={}'.format(src,dst))
    #
    #     ###################
    #     # copy mri event files into existing 'func' folder
    #     ###################
    #     # loop through functional files
    #     for f in os.listdir(os.path.join(self.raw_dir, 'logfiles', self.subject, behav_sess, 'func')):
    #         src = os.path.join(self.raw_dir, 'logfiles', self.subject, behav_sess, 'func', f)
    #         dst = os.path.join(self.raw_dir, 'nifti', self.subject, self.session, 'func', f)
    #         sh.copy(src, dst)
    #     print('func: src={} , dst={}'.format(src,dst))
    #
    #     print('success: copy_logfiles')

        

