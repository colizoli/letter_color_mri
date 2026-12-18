#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_common.py
Created by O.Colizoli, 2026
Python version 3.9

Shared by letter_color_fmri_group.py (paper 1) and letter_color_behavior.py (papers 1 and 2):
paths, participant selection (analysis streams), session folders, logfiles and trained letter-color pairs.

Output folders (derivatives/higher_level/):
    fmri/                 fMRI group analyses (task-motion, task-rsa_2x2, localizer group FEATs, machine_learning)
    behavior/stream-<name>/   behavioral analyses per analysis stream
"""

import os, subprocess, sys, glob
import shutil as sh
import pandas as pd
import numpy as np
import scipy as sp
from scipy import stats
import nibabel as nib
import itertools
from skimage.color import rgb2luv
import ast
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.formula.api as smf

from IPython import embed as shell # for Oly's debugging only

# Analysis streams for the behavioral analyses: same code, different participant selection.
#   min_words: exclude participants who read fewer words (wordcounts.csv); None = no word-count exclusion.
#   cohort: '1' = MRI cohort only (sub-1xx/2xx), '0' = behavioral cohort only (sub-3xx/4xx); None = both.
#   fmri_sample: True = only the final fMRI sample (MRI cohort minus sub-127 and head-motion exclusions).
#   Only the low readers themselves are excluded; their yoked partners stay in.
# Outputs of each stream go to higher_level/behavior/stream-<name>/.
STREAMS = {
    'all':      {'min_words': None},
    'words50k': {'min_words': 50000},
    'words75k': {'min_words': 75000},
    'mri':      {'min_words': None, 'cohort': '1'},
    'behav':    {'min_words': None, 'cohort': '0'},
    'fmri':     {'min_words': None, 'cohort': '1', 'fmri_sample': True},   # paper 1: same participants as the fMRI analyses
}

matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
sns.set(style='ticks', font='Arial', font_scale=1, rc={
    'axes.linewidth': 1,
    'axes.labelsize': 7,
    'axes.titlesize': 7,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'xtick.major.width': 1,
    'ytick.major.width': 1,
    'text.color': 'Black',
    'axes.labelcolor':'Black',
    'xtick.color':'Black',
    'ytick.color':'Black',} )
sns.plotting_context()


class common_class(object):
    def __init__(self, subjects, analysis_dir, bids_dir, deriv_dir, mask_dir, template_dir, TR):
        self.subjects_all   = subjects     # everyone (fMRI functions, yoked partners)
        self.subjects       = subjects     # participants of the current analysis (behavior: set by the stream)
        self.analysis_dir   = str(analysis_dir)
        self.bids_dir       = str(bids_dir)
        self.deriv_dir      = str(deriv_dir)
        self.mask_dir       = str(mask_dir)
        self.template_dir   = str(template_dir)
        self.TR             = str(TR)

        # path to fmriprep output (preprocessed fmri data) and first level output (FSL)
        self.fmriprep_dir    = os.path.join(self.deriv_dir, 'fmriprep')
        self.first_level_dir = os.path.join(self.deriv_dir, 'first_level')

        # higher level output: fMRI group analyses (paper 1) and behavioral streams (both papers)
        self.higher_level_dir = os.path.join(self.deriv_dir, 'higher_level')
        self.fmri_dir         = os.path.join(self.higher_level_dir, 'fmri')       # task-motion, task-rsa_2x2, localizer group FEATs, machine_learning
        self.behavior_dir     = os.path.join(self.higher_level_dir, 'behavior')   # stream-<name>/
        for d in [self.higher_level_dir, self.fmri_dir, self.behavior_dir, os.path.join(self.analysis_dir, 'jobs')]:
            os.makedirs(d, exist_ok=True)

        # group per subject number (logfiles store subject as a number without 'sub-')
        self.group_map = dict(zip(self.subjects_all['participant_id'].str.replace('sub-', '').astype(int), self.subjects_all['group']))

        self.letters = [
            'a','b','c','d','e','f','g','h','i','j','k','l','m','n','o','p','q','r','s','t','u','v','w','x','y','z',
        ]
        
        # Letter sets, from experiment/general_parameters.py
        self.letter_sets_lower = [
            ['b','c','d','e','g','n','o','p','q','r','w','x','y'], # 0 False 
            ['a','f','h','i','j','k','l','m','s','t','u','v','z']  # 1 True 
        ]
        
        # rsa letters ev list
        self.ev_labels = [
            'a_black', # black
            'b_black',
            'c_black',
            'd_black',
            'e_black',
            'f_black',
            'g_black',
            'h_black',
            'i_black',
            'j_black',
            'k_black',
            'l_black',
            'm_black',
            'n_black',
            'o_black',
            'p_black',
            'q_black',
            'r_black',
            's_black',
            't_black',
            'u_black',
            'v_black',
            'w_black',
            'x_black',
            'y_black',
            'z_black',
            'a_color', # color
            'b_color',
            'c_color',
            'd_color',
            'e_color',
            'f_color',
            'g_color',
            'h_color',
            'i_color',
            'j_color',
            'k_color',
            'l_color',
            'm_color',
            'n_color',
            'o_color',
            'p_color',
            'q_color',
            'r_color',
            's_color',
            't_color',
            'u_color',
            'v_color',
            'w_color',
            'x_color',
            'y_color',
            'z_color', 
        ]

    def select_subjects(self, min_words=None, cohort=None, fmri_sample=False):
        """Participants of this analysis stream (behavioral analyses).

        Notes:
            min_words: exclude participants with fewer words read (phenotype/wordcounts.csv);
                       participants without a word count are kept (flagged in the table).
            cohort: keep only the MRI cohort ('1') or the behavioral cohort ('0'); None = both.
            fmri_sample: keep only the final fMRI sample (get_mri_sample(): MRI cohort minus fixed and head-motion
                         exclusions), so that behavior-brain analyses use exactly the fMRI participants.
            Yoked partners of excluded participants are kept (pairs are always within one cohort).
            Saves: <behav_dir>/included_participants.csv (all participants, word count, included, reason)
        Returns:
            DataFrame of included participants (same columns as the participants table).
        """
        wc = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'wordcounts.csv'), thousands=',')
        wc['words'] = pd.to_numeric(wc['words'].astype(str).str.replace(r'[,\s]', '', regex=True), errors='coerce')
        df = self.subjects_all[['participant_id', 'mri_cohort', 'group']].merge(wc[['participant_id', 'words']], on='participant_id', how='left')
        df['included'] = True
        df['reason'] = ''
        if min_words is not None:
            low = df['words'] < min_words
            df.loc[low, 'included'] = False
            df.loc[low, 'reason'] = 'read fewer than {} words'.format(min_words)
            df.loc[df['words'].isna(), 'reason'] = 'no word count (kept)'
        if fmri_sample:
            in_fmri = df['participant_id'].isin(self.get_mri_sample()['participant_id'])
            df.loc[~in_fmri & df['included'], 'reason'] = 'not in fMRI sample'
            df.loc[~in_fmri, 'included'] = False
        if cohort is not None:
            other = df['mri_cohort'].astype(str) != str(cohort)
            df.loc[other, 'included'] = False
            df.loc[other, 'reason'] = 'other cohort'
        df.to_csv(os.path.join(self.behav_dir, 'included_participants.csv'), index=False)

        included = self.subjects_all[self.subjects_all['participant_id'].isin(df.loc[df['included'], 'participant_id'])]
        excluded = df.loc[~df['included'] & (df['reason'] != 'other cohort') & (df['mri_cohort'].astype(str) == '1' if fmri_sample else True), 'participant_id'].tolist()
        print('Stream {}: N = {} of {} ({}), excluded: {}'.format(
            self.stream, len(included), len(self.subjects_all), included['group'].value_counts().to_dict(), excluded))
        return included.reset_index(drop=True)


    def sessions_for(self, subject):
        '''Session folder names of a participant: ses-mri01/ses-mri02 (MRI cohort) or ses-01/ses-02 (behavioral cohort).

        Notes:
            Decided by which folders exist in bids_dir/sub-xxx, not by mri_cohort, so participants
            excluded from the MRI analyses (e.g. head motion) are still found.

        Args:
            subject (str): participant_id, e.g. 'sub-102'
        '''
        if os.path.isdir(os.path.join(self.bids_dir, subject, 'ses-mri01')):
            return ['ses-mri01', 'ses-mri02']
        return ['ses-01', 'ses-02']


    def colors_file(self, subject):
        '''Path of a preferred participant's chosen letter-color pairs (sub-xxx_colors*.tsv, first session behav folder), or None.'''
        return self.behav_logfile(subject, self.sessions_for(subject)[0], '{}_colors'.format(subject))


    def prefs_file(self, subject):
        '''Path of a yoked participant's preference file (sub-xxx_prefs*.tsv, first session behav folder), or None.'''
        return self.behav_logfile(subject, self.sessions_for(subject)[0], '{}_prefs'.format(subject))


    def trained_colors(self, subject):
        '''Letter-color pairs a participant was trained with, or None if no file is found.

        Notes:
            Preferred group: their own colors file (the pairs they chose), first session behav folder.
            Yoked group: the colors file of their yoked partner (column subject_yoked in the prefs file),
                in the partner's first session behav folder. If the partner's folder has no colors file,
                the yoked participant's own first session behav folder is searched for a colors file named
                with either their own or their partner's subject number.
        '''
        def read_colors(folder_subject, file_subjects):
            # colors file in folder_subject's first session behav folder, named with one of file_subjects
            behav_dir = os.path.join(self.bids_dir, folder_subject, self.sessions_for(folder_subject)[0], 'behav')
            files = sorted(set(sum([glob.glob(os.path.join(behav_dir, '{}_colors*.tsv'.format(f))) for f in file_subjects], [])))
            if len(files) != 1:
                return None
            df = pd.read_csv(files[0], sep='\t')
            return df.loc[:, ~df.columns.str.contains('^Unnamed')]

        if self.group_map[int(subject.replace('sub-', ''))] == 'preferred':
            colors = read_colors(subject, [subject])
            if colors is None:
                print('No colors file found: {}'.format(subject))
            return colors

        # yoked: partner's colors file in the partner's folder, otherwise in the participant's own folder
        prefs = self.prefs_file(subject)
        if prefs is None:
            print('No trained letter-color pairs found: {} (no prefs file)'.format(subject))
            return None
        partner = 'sub-{}'.format(int(pd.read_csv(prefs, sep='\t')['subject_yoked'].iloc[0]))
        colors = read_colors(partner, [partner]) if os.path.isdir(os.path.join(self.bids_dir, partner)) else None
        if colors is None:
            colors = read_colors(subject, [subject, partner])
            if colors is not None:
                print('{}: colors file of partner {} taken from own folder'.format(subject, partner))
        if colors is None:
            print('No trained letter-color pairs found: {} (partner {})'.format(subject, partner))
        return colors


    def fix_subject_number(self, this_df, subject, path):
        '''Set the subject column of a logfile to the number in the folder name (sub-136 -> 136).

        Notes:
            Some logfiles contain a wrong subject number (e.g. 36 instead of 136).
            A warning is printed when the logfile's number differs from the folder name.
        '''
        number = int(subject.replace('sub-', ''))
        in_file = pd.to_numeric(this_df['subject'], errors='coerce').dropna().astype(int).unique()
        if len(in_file) and (len(in_file) > 1 or in_file[0] != number):
            print('WARNING subject number in logfile {} is {}, set to {}'.format(os.path.basename(path), in_file.tolist(), number))
        this_df['subject'] = number
        return this_df


    def behav_logfile(self, subject, session, pattern):
        '''Return the path of the behavioral logfile containing pattern, or None if not exactly one file is found.

        Args:
            subject (str): participant_id, e.g. 'sub-102'
            session (str): 'ses-mri01'/'ses-mri02' (MRI cohort) or 'ses-01'/'ses-02' (behavioral cohort)
            pattern (str): part of the file name, e.g. 'task-iconic_behav'
        '''
        behav_dir = os.path.join(self.bids_dir, subject, session, 'behav')
        files = sorted(glob.glob(os.path.join(behav_dir, '*{}*'.format(pattern))))
        if len(files) != 1:
            print('Error check {} logfiles: {} {} ({} files found)'.format(pattern, subject, session, len(files)))
            return None
        return files[0]


    def get_mri_sample(self, excluded=('sub-127',)):
        """Final MRI sample: MRI cohort minus fixed exclusions and head-motion exclusions.
        Requires fmri/task-motion/head_motion_subjects.csv (fmri_group_class.head_motion_summary()).

        Returns:
            DataFrame with participant_id, group (preferred/yoked) and words (word count).
        """
        df = self.subjects_all[self.subjects_all['mri_cohort'].astype(str) == '1'][['participant_id', 'group']].copy()

        # head-motion exclusions (head_motion_summary())
        motion = pd.read_csv(os.path.join(self.fmri_dir, 'task-motion', 'head_motion_subjects.csv'))
        motion_excluded = motion.loc[motion['exclude_subject'], 'subject'].tolist()
        df = df[~df['participant_id'].isin(list(excluded) + motion_excluded)]

        # word counts (covariate)
        wc = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'wordcounts.csv'), thousands=',')
        wc['words'] = pd.to_numeric(wc['words'].astype(str).str.replace(r'[,\s]', '', regex=True), errors='coerce')
        df = df.merge(wc[['participant_id', 'words']], on='participant_id', how='left')

        df = df.sort_values(['group', 'participant_id']).reset_index(drop=True)
        print('MRI sample: N = {} ({}), excluded: {}'.format(
            len(df), df['group'].value_counts().to_dict(), list(excluded) + motion_excluded))
        return df
