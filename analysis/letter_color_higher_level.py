#!/usr/bin/env python
# encoding: utf-8

"""
higher_level.py
Created by O.Colizoli, 2026
Python version 3.9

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
from fsf_tools import write_higher_level_fsf # shared with letter_color_first_level.py

# Analysis streams for the behavioral analyses: same code, different participant selection.
#   min_words: exclude participants who read fewer words (wordcounts.csv); None = no word-count exclusion.
#   cohort: '1' = MRI cohort only (sub-1xx/2xx), '0' = behavioral cohort only (sub-3xx/4xx); None = both.
#   Only the low readers themselves are excluded; their yoked partners stay in.
# Behavioral outputs of each stream go to higher_level/stream-<name>/ (e.g. stream-all, stream-words50k).
# fMRI outputs (task-motion, task-rsa_2x2, localizer ROIs, machine_learning) stay in higher_level/.
STREAMS = {
    'all':      {'min_words': None},
    'words50k': {'min_words': 50000},
    'words75k': {'min_words': 75000},
    'mri':      {'min_words': None, 'cohort': '1'},
    'behav':    {'min_words': None, 'cohort': '0'},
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

############################################
# PLOT SIZES: (cols,rows)
# a single plot, 1 row, 1 col (2,2)
# 1 row, 2 cols (2*2,2*1)
# 2 rows, 2 cols (2*2,2*2)
# 2 rows, 3 cols (2*3,2*2)
# 1 row, 4 cols (2*4,2*1)
# Nsubjects rows, 2 cols (2*2,Nsubjects*2)


class higher_level_class(object):
    def __init__(self, subjects, analysis_dir, bids_dir, deriv_dir, mask_dir, template_dir, TR, stream='all'):        
        self.subjects_all   = subjects     # everyone (used by the fMRI functions and for yoked partners)
        self.subjects       = subjects     # participants of this analysis stream (behavioral functions), set below
        self.stream         = stream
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
                    
        self.higher_level_dir = os.path.join(self.deriv_dir, 'higher_level')
        if not os.path.isdir(self.higher_level_dir):
            os.mkdir(self.higher_level_dir)
            
        # write unix commands to job to run in parallel
        job_dir = os.path.join(self.analysis_dir, 'jobs')
        if not os.path.isdir(job_dir):
            os.mkdir(job_dir)

        if stream is None:
            # fMRI and exclusion criteria only: full participant list, outputs in higher_level/ (no behavioral stream folders)
            self.behav_dir = self.higher_level_dir
            for sub_dir in ['task-questionnaires', 'figures']:   # word_counts_exclusion() writes here
                os.makedirs(os.path.join(self.behav_dir, sub_dir), exist_ok=True)
            self.figure_dir = os.path.join(self.behav_dir, 'figures')
        else:
            # behavioral output folder of this analysis stream
            if stream not in STREAMS:
                raise ValueError('Unknown stream {}; choose from {} (or None for fMRI only)'.format(stream, list(STREAMS)))
            # separate folders per stream
            self.behav_dir = os.path.join(self.higher_level_dir, 'stream-{}'.format(stream))
            for sub_dir in ['', 'task-questionnaires', 'task-iconic_memory', 'task-consistency', 'task-choose_pairs', 'task-stroop', 'figures']:
                os.makedirs(os.path.join(self.behav_dir, sub_dir), exist_ok=True)
            self.figure_dir = os.path.join(self.behav_dir, 'figures')
            self.subjects = self.select_subjects(**STREAMS[stream])

        # session folders differ per cohort (see sessions_for()); behavioral logfiles are in bids_dir/sub-xxx/ses-xxx/behav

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
    
        
    def select_subjects(self, min_words=None, cohort=None):
        """Participants of this analysis stream (behavioral analyses).

        Notes:
            min_words: exclude participants with fewer words read (phenotype/wordcounts.csv);
                       participants without a word count are kept (flagged in the table).
            cohort: keep only the MRI cohort ('1') or the behavioral cohort ('0'); None = both.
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
        if cohort is not None:
            other = df['mri_cohort'].astype(str) != str(cohort)
            df.loc[other, 'included'] = False
            df.loc[other, 'reason'] = 'other cohort'
        df.to_csv(os.path.join(self.behav_dir, 'included_participants.csv'), index=False)

        included = self.subjects_all[self.subjects_all['participant_id'].isin(df.loc[df['included'], 'participant_id'])]
        excluded = df.loc[~df['included'] & (df['reason'] != 'other cohort'), 'participant_id'].tolist()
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


    def behav_missing_files(self, tasks={'iconic_memory': 'task-iconic_behav', 'stroop': 'stroop', 'consistency': 'task-consistency'}):
        '''Overview of available behavioral logfiles per participant, session and task.

        Notes:
            Number of matching files per participant x session x task (should be 1).
            Saves higher_level/task-questionnaires/behav_logfiles_overview.csv (one row per participant)
            and prints the participants with a missing or duplicate file.
        '''
        rows = []
        for subject, group, cohort in zip(self.subjects['participant_id'], self.subjects['group'], self.subjects['mri_cohort'].astype(str)):
            row = {'participant_id': subject, 'group': group, 'mri_cohort': cohort}
            for task, pattern in tasks.items():
                for k, session in enumerate(self.sessions_for(subject), start=1):
                    files = glob.glob(os.path.join(self.bids_dir, subject, session, 'behav', '*{}*'.format(pattern)))
                    row['{}_session{}'.format(task, k)] = len(files)
            rows.append(row)
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(self.behav_dir, 'task-questionnaires', 'behav_logfiles_overview.csv'), index=False)

        count_cols = [c for c in df.columns if '_session' in c]
        print('Participants with a missing (0) or duplicate (>1) logfile:')
        print(df[(df[count_cols] != 1).any(axis=1)].to_string(index=False))
        print('Complete per task (both sessions):')
        for task in tasks:
            ok = (df[['{}_session1'.format(task), '{}_session2'.format(task)]] == 1).all(axis=1)
            print('  {}: {} of {} ({})'.format(task, ok.sum(), len(df),
                  ', '.join('{} {}'.format(g, n) for g, n in df[ok].groupby('group').size().items())))
        print('success: behav_missing_files')


    def word_counts_exclusion(self, count_col='words', thresholds=(100000, 75000, 50000, 25000)):
        '''Plot word counts per group and mark whether participants meet reading thresholds.

        Notes:
            All four participant series pooled; boxplots per group (preferred vs. yoked).
            Reading amount is used as a covariate for training effects, not for exclusion.
            Adds columns meets_100k, meets_75k, meets_50k, meets_25k (missing word count -> empty).
            Saves figure: figures/word_counts_boxplot.pdf
            Saves table:  higher_level/task-questionnaires/word_counts_thresholds.csv
        '''
        wc = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'wordcounts.csv'), thousands=',')
        wc[count_col] = pd.to_numeric(wc[count_col].astype(str).str.replace(r'[,\s]', '', regex=True), errors='coerce')
        df = self.subjects_all[['participant_id', 'mri_cohort', 'group']].merge(wc, on='participant_id', how='left')

        ########## THRESHOLD COLUMNS ##########
        for t in thresholds:
            col = 'meets_{}k'.format(t // 1000)
            df[col] = (df[count_col] >= t).astype('boolean')
            df.loc[df[count_col].isna(), col] = pd.NA   # unknown if no word count

        ########## BOXPLOT ##########
        groups = ['preferred', 'yoked']
        fig = plt.figure(figsize=(3,3))
        ax = fig.add_subplot(111)
        ax.boxplot([df.loc[df['group'] == g, count_col].dropna() for g in groups], widths=0.5, showfliers=False)

        for i, g in enumerate(groups):
            this = df[(df['group'] == g) & df[count_col].notna()]
            x = i + 1 + np.random.uniform(-0.12, 0.12, len(this))
            ax.scatter(x, this[count_col], s=6, color='black', alpha=0.5, zorder=3)

        for t in thresholds:
            ax.axhline(t, lw=0.5, ls='--', color='red', alpha=0.4)
            ax.text(2.45, t, '{}k'.format(t // 1000), fontsize=5, color='red', va='center')

        ax.set_xticks([1, 2])
        ax.set_xticklabels(['Preferred\nN={}'.format(df.loc[df['group'] == 'preferred', count_col].notna().sum()),
                            'Yoked\nN={}'.format(df.loc[df['group'] == 'yoked', count_col].notna().sum())])
        ax.set_ylabel('Word count')

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'word_counts_boxplot.pdf'))

        ########## SAVE + SUMMARY ##########
        df.to_csv(os.path.join(self.behav_dir, 'task-questionnaires', 'word_counts_thresholds.csv'), index=False)
        meets_cols = ['meets_{}k'.format(t // 1000) for t in thresholds]
        print('Participants NOT meeting each threshold (all / MRI only):')
        for col in meets_cols:
            print('  {}: {} / {}'.format(col, int((df[col] == False).sum()),
                                         int(((df[col] == False) & (df['mri_cohort'].astype(str) == '1')).sum())))
        print('success: word_counts_exclusion')
        
    
    def head_motion_summary(self, fd_mean_max=0.3, fd_spike=0.5, pct_spike_max=20, min_rsa_runs=2):
        '''Summarize head motion per run from the fMRIPrep confounds files, flag runs and participants.

        Args:
            fd_mean_max (float): exclude run if mean FD > this (mm)
            fd_spike (float): FD threshold for a 'spike' volume (mm)
            pct_spike_max (float): exclude run if % spike volumes > this
            min_rsa_runs (int): exclude participant if fewer clean RSA runs than this per session

        Notes:
            Run exclusion: mean FD > fd_mean_max OR % spikes > pct_spike_max (max FD is reported, not used).
            RSA: same number of runs used in both sessions (= min number of clean runs over sessions),
                 choosing the runs with the lowest mean FD -> column use_run.
            Localizers: usable sessions listed per localizer task.
            Saves higher_level/task-motion/head_motion_runs.csv (one row per subject x session x task x run)
                  higher_level/task-motion/head_motion_subjects.csv (one row per subject)
        '''
        subjects = self.subjects_all[self.subjects_all['mri_cohort'] == '1']['participant_id']
        out_dir = os.path.join(self.higher_level_dir, 'task-motion')
        os.makedirs(out_dir, exist_ok=True)

        ########## RUN LEVEL ##########
        rows = []
        for subject in subjects:
            files = sorted(glob.glob(os.path.join(self.fmriprep_dir, subject, 'ses-*', 'func',
                                                  '*_desc-confounds_timeseries.tsv')))
            for f in files:
                name = os.path.basename(f)
                parts = dict(p.split('-', 1) for p in name.split('_') if '-' in p)
                conf = pd.read_csv(f, sep='\t')
                fd = conf['framewise_displacement'].values
                rows.append({
                    'subject': subject,
                    'session': 'ses-' + parts.get('ses', ''),
                    'task': parts.get('task', ''),
                    'run': parts.get('run', '1'),
                    'n_volumes': len(conf),
                    'fd_mean': np.nanmean(fd),
                    'fd_max': np.nanmax(fd),
                    'pct_fd_spike': 100 * np.nanmean(fd[1:] > fd_spike),
                    'n_motion_outliers': int(conf.columns.str.startswith('motion_outlier').sum()),
                    'max_abs_trans_mm': conf[['trans_x', 'trans_y', 'trans_z']].abs().max().max(),
                    'max_abs_rot_deg': np.degrees(conf[['rot_x', 'rot_y', 'rot_z']].abs().max().max()),
                })

        df = pd.DataFrame(rows)
        df['exclude_run'] = (df['fd_mean'] > fd_mean_max) | (df['pct_fd_spike'] > pct_spike_max)
        df['use_run'] = ~df['exclude_run']   # localizers: every clean run is used

        ########## RSA: SAME NUMBER OF RUNS IN BOTH SESSIONS ##########
        is_rsa = df['task'].str.contains('RSA')
        sub_rows = []
        for subject in subjects:
            rsa = df[is_rsa & (df['subject'] == subject)]
            clean = rsa[~rsa['exclude_run']]
            n_clean = clean.groupby('session').size().reindex(['ses-mri01', 'ses-mri02'], fill_value=0)
            n_use = int(n_clean.min())

            # use the n_use cleanest runs per session
            df.loc[rsa.index, 'use_run'] = False
            for session in ['ses-mri01', 'ses-mri02']:
                keep = clean[clean['session'] == session].nsmallest(n_use, 'fd_mean').index
                df.loc[keep, 'use_run'] = True

            row = {
                'subject': subject,
                'rsa_clean_runs_ses-mri01': int(n_clean['ses-mri01']),
                'rsa_clean_runs_ses-mri02': int(n_clean['ses-mri02']),
                'rsa_runs_used_per_session': n_use,
                'rsa_runs_used_ses-mri01': ','.join(sorted(df.loc[is_rsa & (df['subject'] == subject) & df['use_run'] & (df['session'] == 'ses-mri01'), 'run'].astype(str))),
                'rsa_runs_used_ses-mri02': ','.join(sorted(df.loc[is_rsa & (df['subject'] == subject) & df['use_run'] & (df['session'] == 'ses-mri02'), 'run'].astype(str))),
                'rsa_fd_mean_used': df.loc[is_rsa & (df['subject'] == subject) & df['use_run'], 'fd_mean'].mean(),
                'exclude_subject': n_use < min_rsa_runs,
            }

            # localizers: which sessions are usable per localizer task
            for task in sorted(df.loc[df['task'].str.contains('LOC'), 'task'].unique()):
                loc = df[(df['subject'] == subject) & (df['task'] == task) & df['use_run']]
                row['{}_usable_sessions'.format(task)] = ','.join(sorted(loc['session'])) if len(loc) else 'none'
            sub_rows.append(row)

        df_sub = pd.DataFrame(sub_rows)

        ########## SAVE ##########
        df.to_csv(os.path.join(out_dir, 'head_motion_runs.csv'), index=False)
        df_sub.to_csv(os.path.join(out_dir, 'head_motion_subjects.csv'), index=False)

        print('Runs flagged: {} of {}'.format(int(df['exclude_run'].sum()), len(df)))
        print('Participants with fewer RSA runs than 4 per session:')
        print(df_sub[df_sub['rsa_runs_used_per_session'] < 4][['subject', 'rsa_clean_runs_ses-mri01', 'rsa_clean_runs_ses-mri02',
              'rsa_runs_used_per_session', 'rsa_runs_used_ses-mri01', 'rsa_runs_used_ses-mri02', 'exclude_subject']].to_string(index=False))
        print('Participants excluded (< {} RSA runs per session): {}'.format(min_rsa_runs, df_sub.loc[df_sub['exclude_subject'], 'subject'].tolist()))
        loc_cols = [c for c in df_sub.columns if c.endswith('_usable_sessions')]
        print('Localizers not usable in both sessions:')
        print(df_sub[(df_sub[loc_cols] != 'ses-mri01,ses-mri02').any(axis=1)][['subject'] + loc_cols].to_string(index=False))
        print(df.groupby(['task', 'session'])['fd_mean'].describe().round(3))
        print('success: head_motion_summary')
        
    
    ##########################################################################
    # Higher-level FEAT (2x2 whole-brain): level 3 (group).
    # Level 2 (sessions per participant) is in letter_color_first_level.py
    # (first_level_class.rsa_2x2_second_level_fsf()).
    ##########################################################################

    def get_mri_sample(self, excluded=('sub-127',)):
        """Final MRI sample: MRI cohort minus fixed exclusions and head-motion exclusions.

        Returns:
            DataFrame with participant_id, group (preferred/yoked) and words (word count).
        """
        df = self.subjects_all[self.subjects_all['mri_cohort'].astype(str) == '1'][['participant_id', 'group']].copy()

        # head-motion exclusions (head_motion_summary())
        motion = pd.read_csv(os.path.join(self.higher_level_dir, 'task-motion', 'head_motion_subjects.csv'))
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


    def rsa_2x2_level3_fsf(self, task='rsa', n_first_level_copes=10):
        """Level 3 (group, FLAME 1): preferred vs. yoked, with and without word count as covariate.

        Notes:
            One analysis per first-level contrast K; inputs are the participants' level-2 copeK.feat folders.
            Each level-3 .gfeat contains cope1-4.feat = level-2 contrasts (ses-mri01, ses-mri02, mean, post>pre).
            Contrasts: all participants (+/-), preferred>yoked, yoked>preferred (+ word count +/- in covariate model).
            Word count is demeaned over the final sample and expressed in 1000s of words
            (the word-count cope is then the change in effect per 1000 words read).
            Output: higher_level/task-rsa_2x2/task-rsa_2x2_copeK_{model}.gfeat
            Job file: analysis/jobs/job_rsa_2x2_level3.sh (run after level 2 has finished,
                      see first_level_class.rsa_2x2_second_level_fsf())
        """
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2'
        
        sample = self.get_mri_sample()
        
        assert sample['words'].notna().all(), 'missing word counts: {}'.format(
            sample.loc[sample['words'].isna(), 'participant_id'].tolist())
        
        words_dm = ((sample['words'] - sample['words'].mean()) / 1000).round(3).tolist()  # in 1000s of words
        
        pref = (sample['group'] == 'preferred').astype(int).tolist()
        yoked = (sample['group'] == 'yoked').astype(int).tolist()

        out_root = os.path.join(self.higher_level_dir, 'task-{}_2x2'.format(task))
        os.makedirs(out_root, exist_ok=True)
        
        job_path = os.path.join(self.analysis_dir, 'jobs', 'job_rsa_2x2_level3.sh')
        with open(job_path, 'w') as job:
            job.write('#!/bin/bash\n')

        group_contrasts = [('all_pos', [0.5, 0.5]), ('all_neg', [-0.5, -0.5]),
                           ('preferred>yoked', [1, -1]), ('yoked>preferred', [-1, 1])]
        models = {
            'groups': {
                'ev_names': ['preferred', 'yoked'],
                'ev_values': [[p, y] for p, y in zip(pref, yoked)],
                'contrasts': group_contrasts,
            },
            'groups_wordcount': {
                'ev_names': ['preferred', 'yoked', 'wordcount'],
                'ev_values': [[p, y, w] for p, y, w in zip(pref, yoked, words_dm)],
                'contrasts': [(n, v + [0]) for n, v in group_contrasts] + [('wordcount_pos', [0, 0, 1]), ('wordcount_neg', [0, 0, -1])],
            },
        }

        for k in range(1, n_first_level_copes + 1):
            inputs = [os.path.join(self.first_level_dir, 'task-{}'.format(task), subject,
                      '{}_task-{}_{}_2x2_sessions.gfeat'.format(subject, task, preprocessed_tag), 'cope{}.feat'.format(k))
                      for subject in sample['participant_id']]
            for model, m in models.items():
                name = 'task-{}_2x2_cope{}_{}'.format(task, k, model)
                fsf_path = os.path.join(out_root, name + '.fsf')
                write_higher_level_fsf(fsf_path, os.path.join(out_root, name), inputs,
                                            ev_names=m['ev_names'], ev_values=m['ev_values'],
                                            contrasts=m['contrasts'], mixed_yn=2, ncopeinputs=4, poststats=True)
                with open(job_path, 'a') as job:
                    job.write('feat {}\n'.format(fsf_path))
                print(fsf_path)

        # save the design table for the methods/checks
        sample.assign(words_demeaned=words_dm).to_csv(os.path.join(out_root, 'task-{}_2x2_level3_sample.csv'.format(task)), index=False)
        print('success: rsa_2x2_level3_fsf ({} participants, jobs in {})'.format(len(sample), job_path))
            
    # ------------------------------------------------------------------
    # Color Experience Questionnaire (projector-associator)
    # Items are selected by their exact question text (CSV column names
    # without the surrounding square brackets).
    # ------------------------------------------------------------------
    qualia_items = {
        'associator': [
            "I ‘see’ the colors of certain letters in my mind’s eye.",
            "When I look at certain letters, the accompanying colors appear in my mind's eye.",
            "I am aware that certain letters are associated with colors.",
            "I have a strong feeling about which colors belong to certain letters.",
            "I have a mental color experience when I think about certain letters.",
            "The colors of certain letters are located 'inside' my head.",
        ],
        'projector': [
            "When looking at certain letters, the colors have the same shape as the letters themselves.",
            "When I look at certain letters, I see specific colors.",
            "For certain letters, their colors have a clear location in the outside world.",
            "When I look at certain letters, the colors appear somewhere ‘outside’ of my head.",
            "When I look at certain letters, it seems as if the letter’s color really appears on the paper/screen that the letter is printed on.",
            "When looking at certain letters, it seems as if their colors are projected onto them.",
        ],
        'new_negative': [  # exploratory items, not part of the PA score
            "When I look at letters, I do not see any colors.",
            "When I think about letters, I do not have any mental color experience.",
            "I don't have a strong feeling about which colors 'belong' to the letters.",
            "I am not aware that letters are associated with colors.",
            "I don't associate colors with any of the letters.",
            "I do not know what the colors of the letters are.",
        ],
    }
    likert = {'strongly_disagree': 1, 'disagree': 2, 'neutral': 3, 'agree': 4, 'strongly_agree': 5}


    def load_color_experience(self,):
        '''Load the Color Experience Questionnaire with numeric item scores (1-5).

        Notes:
        -----
            Raw responses are in bids/phenotype/color_experience.csv (one row per participant).
            Column names are the question texts in square brackets; the brackets are removed here.
            Likert scale: strongly_disagree=1, disagree=2, neutral=3, agree=4, strongly_agree=5.
        '''
        DF = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'color_experience.csv'))
        DF = DF.loc[:, ~DF.columns.str.contains('^Unnamed')]
        DF.columns = [c.strip().lstrip('[').rstrip(']') for c in DF.columns]

        # every item must be found by its exact text (watch out for curly vs. straight quotes)
        all_items = sum(self.qualia_items.values(), [])
        missing = [item for item in all_items if item not in DF.columns]
        if missing:
            raise ValueError('Items not found in color_experience.csv: {}'.format(missing))

        DF[all_items] = DF[all_items].apply(lambda col: col.map(self.likert))
        return DF[['participant_id'] + all_items]


    def dataframe_qualia(self,):
        '''Calculate the PA score from the Color Experience Questionnaire.

        Notes:
        -----
            Scores are in bids/phenotype/color_experience.csv
            See PAscoring 2026.xls for details
            associator = mean of 6 associator items (1-5)
            projector = mean of 6 projector items (1-5)
            PA score = projector - associator (range -4 to 4; negative = associator-like)
            new_negative = mean of the 6 exploratory negatively-worded items (1-5; high = no color experience)
            vividness = mean of all 18 items, negative items reversed (1-5; high = vivid color experience)
            Participants without responses (sub-127) get NaN.
            Output: higher_level/task-questionnaires/participants_qualia.csv
        '''
        DF = self.load_color_experience()

        scores = pd.DataFrame({'participant_id': DF['participant_id']})
        for scale, items in self.qualia_items.items():
            scores[scale] = DF[items].mean(axis=1, skipna=False)
        scores['PA_score'] = scores['projector'] - scores['associator']
        
        # vividness of the letter-color experience: all 18 items, negative items reversed (1-5)
        vivid = DF[self.qualia_items['associator'] + self.qualia_items['projector']].copy()
        vivid[self.qualia_items['new_negative']] = 6 - DF[self.qualia_items['new_negative']]
        scores['vividness'] = vivid.mean(axis=1, skipna=False)
                
        # group and cohort from participants_combined
        scores = self.subjects[['participant_id', 'mri_cohort', 'group']].merge(scores, on='participant_id', how='left')

        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')
        if not os.path.isdir(out_dir):
            os.makedirs(out_dir)
        scores.to_csv(os.path.join(out_dir, 'participants_qualia.csv'), index=False)
        print('success: dataframe_qualia')


    def plot_qualia(self,):
        '''Plot PA and vividness scores: histograms (all, preferred, yoked) and means with SEM.

        Notes:
        -----
            Same bins within each score. Participants without questionnaire data are dropped.
            Bottom row: means with SEM, Welch t-test preferred vs. yoked in the title.
            Output: figures/histogram_PA_scores.pdf
        '''
        DF = pd.read_csv(os.path.join(self.behav_dir, 'task-questionnaires', 'participants_qualia.csv'))
        DF = DF.dropna(subset=['PA_score'])

        measures = [
            # column, label, bins, x-limits
            ('PA_score', 'PA score', np.linspace(-4, 4, 17), [-4, 4]),
            ('vividness', 'Vividness', np.linspace(1, 5, 17), [1, 5]),
        ]
        samples = [('All', DF), ('Preferred', DF[DF['group'] == 'preferred']), ('Yoked', DF[DF['group'] == 'yoked'])]

        fig = plt.figure(figsize=(9, 9))
        for m, (col, label, bins, xlim) in enumerate(measures):
            ######### HISTOGRAMS #########
            for i, (name, df) in enumerate(samples):
                ax = fig.add_subplot(3, 3, m * 3 + i + 1)
                ax.hist(df[col], bins=bins, color='grey', edgecolor='white')
                if col == 'PA_score':
                    ax.axvline(0, lw=1, alpha=0.3, color='k')
                ax.set_xlabel(label)
                ax.set_ylabel('Frequency')
                ax.set_title('{} N={}'.format(name, len(df)))
                ax.set_xlim(xlim)

            ######### MEANS #########
            ax = fig.add_subplot(3, 3, 7 + m)
            means = [df[col].mean() for name, df in samples]
            sems = [stats.sem(df[col]) for name, df in samples]
            xind = np.arange(len(samples))
            ax.bar(xind, means, yerr=sems, color='green', alpha=0.5)
            ax.axhline(0, lw=1, alpha=0.3, color='k')
            ax.set_xticks(xind)
            ax.set_xticklabels([name for name, df in samples])
            ax.set_ylabel(label)
            if col == 'vividness':
                ax.set_ylim([1, 5])
            t, p = stats.ttest_ind(samples[1][1][col], samples[2][1][col], equal_var=False)
            ax.set_title('preferred vs yoked: t={:.2f}, p={:.3f}'.format(t, p), fontsize=8)

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'histogram_PA_scores.pdf'))
        print('success: plot_qualia')

    def vividness_reading(self, count_col='words'):
        '''Test whether reading amount predicts the vividness of the letter-color experience, and group differences.

        Notes:
        -----
            Questionnaire filled in once, at the end of the experiment (post-training).
            All four participant series pooled; participants without questionnaire or word count are dropped.
            Model 1: vividness ~ words + group + words x group
            Model 2: Model 1 + mri_cohort (MRI vs. behavioral-only)
            words = word count in 1000s, mean-centered; group effect-coded (preferred = +0.5, yoked = -0.5),
            mri_cohort effect-coded (MRI = +0.5, behavioral = -0.5), so main effects are at the average.
            Also: Welch t-test of vividness between groups, Spearman correlations per group.
            Outputs in higher_level/task-questionnaires/:
                vividness_reading_regression.csv (coefficients of both models)
                vividness_reading_correlations.csv
            Figure: figures/vividness_reading.pdf
        '''
        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')
        DF = pd.read_csv(os.path.join(out_dir, 'participants_qualia.csv'), dtype={'mri_cohort': str})
        wc = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'wordcounts.csv'), thousands=',')
        wc[count_col] = pd.to_numeric(wc[count_col].astype(str).str.replace(r'[,\s]', '', regex=True), errors='coerce')
        DF = DF.merge(wc[['participant_id', count_col]], on='participant_id', how='left')
        DF = DF.dropna(subset=['vividness', count_col])

        DF['words_k'] = DF[count_col] / 1000
        DF['words_c'] = DF['words_k'] - DF['words_k'].mean()
        DF['group_c'] = np.where(DF['group'] == 'preferred', 0.5, -0.5)
        DF['cohort_c'] = np.where(DF['mri_cohort'] == '1', 0.5, -0.5)

        ######### REGRESSIONS #########
        models = {
            'model1': 'vividness ~ words_c * group_c',
            'model2': 'vividness ~ words_c * group_c + cohort_c',
        }
        rows = []
        for name, formula in models.items():
            fit = smf.ols(formula, data=DF).fit()
            print(name, formula)
            print(fit.summary().tables[1])
            ci = fit.conf_int()
            for term in fit.params.index:
                rows.append({'model': name, 'term': term, 'b': fit.params[term], 'se': fit.bse[term],
                             't': fit.tvalues[term], 'p': fit.pvalues[term],
                             'ci_low': ci.loc[term, 0], 'ci_high': ci.loc[term, 1],
                             'df_resid': fit.df_resid, 'N': int(fit.nobs), 'R2': fit.rsquared})
        pd.DataFrame(rows).to_csv(os.path.join(out_dir, 'vividness_reading_regression.csv'), index=False)

        ######### GROUP DIFFERENCE AND CORRELATIONS #########
        groups = ['preferred', 'yoked']
        t_group, p_group = stats.ttest_ind(DF.loc[DF['group'] == 'preferred', 'vividness'],
                                           DF.loc[DF['group'] == 'yoked', 'vividness'], equal_var=False)
        print('vividness preferred vs yoked (Welch): t={:.2f}, p={:.3f}'.format(t_group, p_group))
        rows = []
        for g, df in [('all', DF)] + [(g, DF[DF['group'] == g]) for g in groups]:
            rho, p = stats.spearmanr(df['words_k'], df['vividness'])
            rows.append({'sample': g, 'N': len(df), 'rho': rho, 'p': p,
                         'vividness_mean': df['vividness'].mean(), 'vividness_sd': df['vividness'].std(),
                         'words_k_mean': df['words_k'].mean(), 'words_k_sd': df['words_k'].std()})
        corr = pd.DataFrame(rows)
        corr.to_csv(os.path.join(out_dir, 'vividness_reading_correlations.csv'), index=False)
        print(corr.round(3))

        ######### FIGURE #########
        colors = {'preferred': 'tab:green', 'yoked': 'tab:purple'}
        fig = plt.figure(figsize=(8, 3.5))

        # vividness by group
        ax = fig.add_subplot(1, 2, 1)
        ax.boxplot([DF.loc[DF['group'] == g, 'vividness'] for g in groups], widths=0.5, showfliers=False)
        for i, g in enumerate(groups):
            this = DF[DF['group'] == g]
            x = i + 1 + np.random.uniform(-0.12, 0.12, len(this))
            ax.scatter(x, this['vividness'], s=8, color=colors[g], alpha=0.6, zorder=3)
        ax.set_xticks([1, 2])
        ax.set_xticklabels(['{}\nN={}'.format(g.capitalize(), (DF['group'] == g).sum()) for g in groups])
        ax.set_ylabel('Vividness (1-5)')
        ax.set_ylim([1, 5])
        ax.set_title('Welch t={:.2f}, p={:.3f}'.format(t_group, p_group), fontsize=8)

        # vividness vs. word count, regression line per group
        ax = fig.add_subplot(1, 2, 2)
        for g in groups:
            this = DF[DF['group'] == g]
            ax.scatter(this['words_k'], this['vividness'], s=10, color=colors[g], alpha=0.6, label=g)
            b, a = np.polyfit(this['words_k'], this['vividness'], 1)
            x = np.array([this['words_k'].min(), this['words_k'].max()])
            ax.plot(x, a + b * x, color=colors[g], lw=1.5)
        ax.set_xlabel('Words read (x1000)')
        ax.set_ylabel('Vividness (1-5)')
        ax.set_ylim([1, 5])
        rho_all = corr.loc[corr['sample'] == 'all']
        ax.set_title('all: rho={:.2f}, p={:.3f}'.format(rho_all['rho'].iloc[0], rho_all['p'].iloc[0]), fontsize=8)
        ax.legend(frameon=False, fontsize=7)

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'vividness_reading.pdf'))
        print('success: vividness_reading')

    def inspect_new_negative_items(self,):
        '''Exploratory check of the 6 negatively-worded items (not part of the PA score).

        Notes:
        -----
            Internal consistency (Cronbach's alpha) of each scale, and how the negative items relate
            to the associator and projector items. If they measure the absence of color experience,
            they should correlate negatively with both.
            Outputs in higher_level/task-questionnaires/:
                qualia_scale_reliability.csv (alpha per scale)
                qualia_item_correlations.csv (each item vs. scale means)
            Figure: figures/qualia_new_negative_items.pdf
        '''
        DF = self.load_color_experience().dropna()
        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')

        def cronbach_alpha(items):
            k = items.shape[1]
            return k / (k - 1) * (1 - items.var(axis=0, ddof=1).sum() / items.sum(axis=1).var(ddof=1))

        scale_means = pd.DataFrame({scale: DF[items].mean(axis=1) for scale, items in self.qualia_items.items()})

        # reliability per scale
        reliability = pd.DataFrame([
            {'scale': scale, 'n_items': len(items), 'N': len(DF), 'cronbach_alpha': cronbach_alpha(DF[items])}
            for scale, items in self.qualia_items.items()
        ])
        reliability.to_csv(os.path.join(out_dir, 'qualia_scale_reliability.csv'), index=False)

        # each item vs. scale means (Spearman; own scale = corrected item-total, item left out)
        rows = []
        for scale, items in self.qualia_items.items():
            for item in items:
                row = {'scale': scale, 'item': item, 'mean': DF[item].mean(), 'sd': DF[item].std()}
                for other, other_items in self.qualia_items.items():
                    rest = [i for i in other_items if i != item]
                    row['r_{}'.format(other)] = stats.spearmanr(DF[item], DF[rest].mean(axis=1))[0]
                rows.append(row)
        item_corr = pd.DataFrame(rows)
        item_corr.to_csv(os.path.join(out_dir, 'qualia_item_correlations.csv'), index=False)

        ######### FIGURE #########
        fig = plt.figure(figsize=(12, 4))

        # item x item correlation matrix (Spearman), ordered by scale
        ax = fig.add_subplot(1, 3, 1)
        all_items = sum(self.qualia_items.values(), [])
        corr = DF[all_items].corr(method='spearman').values
        im = ax.imshow(corr, cmap='RdBu_r', vmin=-1, vmax=1)
        for b in [5.5, 11.5]:
            ax.axhline(b, color='k', lw=1)
            ax.axvline(b, color='k', lw=1)
        ax.set_xticks([2.5, 8.5, 14.5])
        ax.set_xticklabels(['associator', 'projector', 'negative'])
        ax.set_yticks([2.5, 8.5, 14.5])
        ax.set_yticklabels(['associator', 'projector', 'negative'], rotation=90, va='center')
        ax.set_title('Item correlations (Spearman)')
        fig.colorbar(im, ax=ax, fraction=0.046)

        # negative mean vs. associator and projector means
        for i, scale in enumerate(['associator', 'projector']):
            ax = fig.add_subplot(1, 3, i + 2)
            ax.scatter(scale_means[scale], scale_means['new_negative'], alpha=0.5, color='grey')
            r, p = stats.spearmanr(scale_means[scale], scale_means['new_negative'])
            ax.set_xlabel('{} (mean, 1-5)'.format(scale))
            ax.set_ylabel('new negative (mean, 1-5)')
            ax.set_title('rho={:.2f}, p={:.3g}, N={}'.format(r, p, len(DF)))
            ax.set_xlim([0.8, 5.2])
            ax.set_ylim([0.8, 5.2])

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'qualia_new_negative_items.pdf'))
        print('success: inspect_new_negative_items')

        
    def dataframe_choose_pairs(self,):
        # put the color choices of the preferred and yoked groups together in a single dataframe
        DFOUT = pd.DataFrame()
        for subject, group in zip(self.subjects['participant_id'], self.subjects['group']):
            if group == 'preferred': # preferred group: colors file (pairs they chose)
                this_df_path = self.colors_file(subject)
            else: # yoked group: preference file (pairs they would have chosen)
                this_df_path = self.prefs_file(subject)
            if this_df_path is None:
                continue
            this_df = pd.read_csv(this_df_path, sep='\t')
            this_df = this_df.loc[:, ~this_df.columns.str.contains('^Unnamed')] # remove all unnamed columns
            this_df = self.fix_subject_number(this_df, subject, this_df_path)
            DFOUT = pd.concat([DFOUT,this_df],axis=0) #concant on rows
        
        ########## ADD COLUMN FOR GROUP ##########
        DFOUT['subject'] = DFOUT['subject'].astype(int) # stored as float in the prefs files
        DFOUT['group'] = DFOUT['subject'].map(self.group_map) # preferred / yoked
        
        ########## ADD UNIQUE IDENTIFIERS FOR EACH COLOR ##########
        # copied from first_level.rsa_combine_events()
        rgb_codes = [
            (DFOUT['r'] == 0) & (DFOUT['g'] == 163) & (DFOUT['b'] == 228), # light_blue
            (DFOUT['r'] == 161) & (DFOUT['g'] == 199) & (DFOUT['b'] == 70), # lime_green
            (DFOUT['r'] == 183) & (DFOUT['g'] == 61) & (DFOUT['b'] == 160), # magenta
            (DFOUT['r'] == 181) & (DFOUT['g'] == 44) & (DFOUT['b'] == 67), # dark_red
            (DFOUT['r'] == 16) & (DFOUT['g'] == 114) & (DFOUT['b'] == 86), # dark_green
            (DFOUT['r'] == 237) & (DFOUT['g'] == 114) & (DFOUT['b'] == 162), # pink
            (DFOUT['r'] == 58) & (DFOUT['g'] == 175) & (DFOUT['b'] == 75), # green
            (DFOUT['r'] == 248) & (DFOUT['g'] == 154) & (DFOUT['b'] == 28), # light_orange
            (DFOUT['r'] == 109) & (DFOUT['g'] == 57) & (DFOUT['b'] == 142), # purple
            (DFOUT['r'] == 239) & (DFOUT['g'] == 79) & (DFOUT['b'] == 41), # orange
            (DFOUT['r'] == 49) & (DFOUT['g'] == 60) & (DFOUT['b'] == 163), # blue
            (DFOUT['r'] == 255) & (DFOUT['g'] == 211) & (DFOUT['b'] == 0), # yellow
            (DFOUT['r'] == 9) & (DFOUT['g'] == 181) & (DFOUT['b'] == 172) # teal
        ]
        
        hex_codes = [
            '#00A3E4',
            '#A1C746',
            '#B73DA0',
            '#B52C43',
            '#107256',
            '#ED72A2',
            '#3AAF4B',
            '#F89A1C',
            '#6D398E',
            '#EF4F29',
            '#313CA3',
            '#FFD300',
            '#09B5AC'
        ]
        
        color_names = [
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
        DFOUT['hex_codes'] = np.select(rgb_codes, hex_codes, default='unknown')
        DFOUT['color_name'] = np.select(rgb_codes, color_names, default='unknown')
        
        DFOUT.to_csv(os.path.join(self.behav_dir,'task-choose_pairs','task-choose_pairs_subjects.csv'), index=False)
        print('success: dataframe_choose_pairs')
        
        
    def similarity_yoked_choose_pairs(self, n_perm=5000, seed=1):
        '''How similar are the yoked participants' preferred colors to the colors their partner chose?

        Notes:
        ------
            Input: task-choose_pairs/task-choose_pairs_subjects.csv (dataframe_choose_pairs()).
            Matches = number of letters (out of 13) where the yoked participant's preferred color
            equals the color chosen by their preferred partner (subject_yoked).
            Each participant uses each of the 13 colors once, so random choices give 1 match on average.
            Baselines:
                chance = 1 match
                non-partners = mean matches with all other preferred participants trained on the same letter set
                permutation = partners reassigned at random within letter set (n_perm times)
            Pairs whose partner is missing or has a different letter set are listed and skipped.
            Outputs in higher_level/task-choose_pairs/:
                task-choose_pairs_yoked_similarity.csv (one row per yoked participant)
                task-choose_pairs_yoked_similarity_stats.csv (tests)
            Figure: figures/choose_pairs_yoked_similarity.pdf
        '''
        out_dir = os.path.join(self.behav_dir, 'task-choose_pairs')
        DF = pd.read_csv(os.path.join(out_dir, 'task-choose_pairs_subjects.csv'))

        # participants as rows, letters as columns, color names as values
        pref = DF[DF['group'] == 'preferred'].pivot(index='subject', columns='letter', values='color_name')
        yoked = DF[DF['group'] == 'yoked'].pivot(index='subject', columns='letter', values='color_name')
        partner_of = DF[DF['group'] == 'yoked'].groupby('subject')['subject_yoked'].first().astype(int)

        def letter_set(row):
            return ''.join(sorted(row.dropna().index))

        def n_matches(y, p, letters):
            return int((yoked.loc[y, letters] == pref.loc[p, letters]).sum())

        ########## MATCHES PER YOKED PARTICIPANT ##########
        rows = []
        for y in yoked.index:
            p = partner_of[y]
            row = {'subject': y, 'subject_yoked': p, 'letter_set': letter_set(yoked.loc[y])}
            if p not in pref.index:
                row['status'] = 'partner missing'
            elif letter_set(pref.loc[p]) != row['letter_set']:
                row['status'] = 'letter set differs'
            else:
                letters = list(row['letter_set'])
                others = [o for o in pref.index if o != p and letter_set(pref.loc[o]) == row['letter_set']]
                row['status'] = 'ok'
                row['matches'] = n_matches(y, p, letters)
                row['matches_non_partners'] = np.mean([n_matches(y, o, letters) for o in others])
                row['n_non_partners'] = len(others)
            rows.append(row)
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(out_dir, 'task-choose_pairs_yoked_similarity.csv'), index=False)

        skipped = df[df['status'] != 'ok']
        if len(skipped):
            print('Skipped yoked participants:')
            print(skipped[['subject', 'subject_yoked', 'status']].to_string(index=False))
        ok = df[df['status'] == 'ok'].reset_index(drop=True)

        ########## PERMUTATION: REASSIGN PARTNERS WITHIN LETTER SET ##########
        rng = np.random.default_rng(seed)
        blocks = []  # per letter set: match matrix (yoked x their partners) and observed diagonal
        for s_, sub in ok.groupby('letter_set'):
            letters = list(s_)
            M = np.array([[n_matches(y, p, letters) for p in sub['subject_yoked']] for y in sub['subject']])
            blocks.append(M)
        observed = ok['matches'].mean()
        null = np.empty(n_perm)
        for i in range(n_perm):
            total = 0
            for M in blocks:
                total += M[np.arange(len(M)), rng.permutation(len(M))].sum()
            null[i] = total / len(ok)
        p_perm = (np.sum(null >= observed) + 1) / (n_perm + 1)

        ########## TESTS ##########
        w_chance = stats.wilcoxon(ok['matches'] - 1)
        w_partner = stats.wilcoxon(ok['matches'], ok['matches_non_partners'])
        res = pd.DataFrame([
            {'test': 'partner vs chance (1 match), Wilcoxon', 'N': len(ok), 'mean_matches': observed,
             'baseline': 1.0, 'statistic': w_chance.statistic, 'p': w_chance.pvalue},
            {'test': 'partner vs non-partners same letter set, paired Wilcoxon', 'N': len(ok), 'mean_matches': observed,
             'baseline': ok['matches_non_partners'].mean(), 'statistic': w_partner.statistic, 'p': w_partner.pvalue},
            {'test': 'permutation, partners shuffled within letter set ({} permutations)'.format(n_perm), 'N': len(ok),
             'mean_matches': observed, 'baseline': null.mean(), 'statistic': np.nan, 'p': p_perm},
        ])
        res.to_csv(os.path.join(out_dir, 'task-choose_pairs_yoked_similarity_stats.csv'), index=False)
        print('Matches per pair: mean {:.2f}, SD {:.2f}, N = {}'.format(observed, ok['matches'].std(), len(ok)))
        print(res.round(3).to_string(index=False))

        ########## FIGURE ##########
        fig = plt.figure(figsize=(6, 2.5))
        # distribution of matches per pair
        ax = fig.add_subplot(1, 2, 1)
        counts = ok['matches'].value_counts().reindex(range(0, 14), fill_value=0)
        ax.bar(counts.index, counts.values, color='grey')
        ax.axvline(1, lw=1, ls='--', color='k')
        ax.set_xlim([-0.5, 6.5])
        ax.set_xlabel('Matching letters (of 13)')
        ax.set_ylabel('Yoked pairs')
        ax.set_title('Chance = 1 (dashed)')
        # observed mean vs permutation null
        ax = fig.add_subplot(1, 2, 2)
        ax.hist(null, bins=30, color='grey', alpha=0.6)
        ax.axvline(observed, lw=1.5, color='green')
        ax.set_xlabel('Mean matches')
        ax.set_ylabel('Permutations')
        ax.set_title('Observed (green), p = {:.3f}'.format(p_perm))
        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'choose_pairs_yoked_similarity.pdf'))
        print('success: similarity_yoked_choose_pairs')


    def yoked_preference_distance(self,):
        '''Exploratory: did yoked participants learn a letter's trained color less well when it was far from the color
        they would have chosen themselves?

        Notes:
        ------
            Yoked participants only (preferred participants were trained with their own choices: distance 0).
            Per yoked participant and trained letter:
                preference_distance = CIELUV distance between the participant's own preferred color (prefs file,
                                      task-choose_pairs_subjects.csv) and the trained color (partner's choice)
                distance_trained pre/post = mean distance of the two consistency choices to the trained color
                                      (task-consistency_trained_match_choices.csv)
                consistency pre/post = distance between the two consistency choices (task-consistency_cieluv_letters.csv)
            Models (linear mixed models, random intercept per participant; distances in CIELUV units):
                1. distance_trained_post ~ preference_distance + distance_trained_pre
                2. consistency_post ~ preference_distance + consistency_pre
               A positive preference_distance effect = worse learning / consistency for letters whose trained color
               was further from the participant's own preference. Pre-training values are controlled because
               pre-training choices are closer to the participant's own preference.
            Descriptive: per-participant Spearman rho (preference_distance x distance_trained_post) and Wilcoxon test vs. 0.
            Requires dataframe_choose_pairs(), dataframe_subjects_consistency() and consistency_trained_match().
            Outputs in task-choose_pairs/: yoked_preference_distance_letters.csv, yoked_preference_distance_stats.csv
            Figure: figures/yoked_preference_distance.pdf
        '''
        import statsmodels.formula.api as smf_local
        out_dir = os.path.join(self.behav_dir, 'task-choose_pairs')
        names = ['light_blue', 'lime_green', 'magenta', 'dark_red', 'dark_green', 'pink', 'green',
                 'light_orange', 'purple', 'orange', 'blue', 'yellow', 'teal']
        rgb = np.array([[0, 163, 228], [161, 199, 70], [183, 61, 160], [181, 44, 67], [16, 114, 86], [237, 114, 162], [58, 175, 75],
                        [248, 154, 28], [109, 57, 142], [239, 79, 41], [49, 60, 163], [255, 211, 0], [9, 181, 172]])
        luv = dict(zip(names, rgb2luv((rgb / 255.0).reshape(-1, 1, 3)).reshape(-1, 3)))

        prefs = pd.read_csv(os.path.join(out_dir, 'task-choose_pairs_subjects.csv'))
        prefs = prefs[(prefs['group'] == 'yoked') & prefs['color_name'].isin(names)][['subject', 'letter', 'color_name']]
        prefs = prefs.rename(columns={'color_name': 'preferred_color'})

        ch = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_trained_match_choices.csv'))
        ch = ch[ch['group'] == 'yoked']
        dt = ch.groupby(['subject', 'letter', 'trained_color', 'session'])['distance_trained'].mean().unstack('session')
        dt.columns = ['distance_trained_pre', 'distance_trained_post']
        dt = dt.reset_index()

        cons = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_cieluv_letters.csv'))
        cons = cons.groupby(['subject', 'letter', 'session'])['distance'].mean().unstack('session')
        cons.columns = ['consistency_pre', 'consistency_post']
        cons = cons.reset_index()

        df = dt.merge(prefs, on=['subject', 'letter'], how='inner').merge(cons, on=['subject', 'letter'], how='left')
        df['preference_distance'] = [np.sqrt(((luv[a] - luv[b]) ** 2).sum()) for a, b in zip(df['preferred_color'], df['trained_color'])]
        df['same_color'] = (df['preferred_color'] == df['trained_color']).astype(int)
        df.to_csv(os.path.join(out_dir, 'yoked_preference_distance_letters.csv'), index=False)
        print('Yoked preference distance: {} participants, {} letters ({:.1f}% letters with the same color)'.format(
            df['subject'].nunique(), len(df), 100 * df['same_color'].mean()))

        ########## MIXED MODELS ##########
        rows = []
        for outcome, pre in [('distance_trained_post', 'distance_trained_pre'), ('consistency_post', 'consistency_pre')]:
            d = df.dropna(subset=[outcome, pre, 'preference_distance'])
            fit = smf_local.mixedlm('{} ~ preference_distance + {}'.format(outcome, pre), d, groups=d['subject']).fit(reml=True)
            ci = fit.conf_int().loc['preference_distance']
            rows.append({'test': 'mixed model: {} ~ preference_distance + {}'.format(outcome, pre),
                         'N_participants': d['subject'].nunique(), 'N_letters': len(d),
                         'b': fit.params['preference_distance'], 'ci_low': ci[0], 'ci_high': ci[1],
                         'z': fit.tvalues['preference_distance'], 'p': fit.pvalues['preference_distance'],
                         'b_pre': fit.params[pre], 'p_pre': fit.pvalues[pre]})

        ########## PER-PARTICIPANT SPEARMAN (descriptive) ##########
        rhos = []
        for sub, d in df.dropna(subset=['distance_trained_post']).groupby('subject'):
            if d['preference_distance'].nunique() > 2:
                rhos.append(stats.spearmanr(d['preference_distance'], d['distance_trained_post'])[0])
        rhos = np.array(rhos)
        w = stats.wilcoxon(rhos)
        rows.append({'test': 'per-participant Spearman: preference_distance x distance_trained_post, Wilcoxon vs 0',
                     'N_participants': len(rhos), 'N_letters': np.nan, 'b': np.median(rhos), 'ci_low': np.nan, 'ci_high': np.nan,
                     'z': w.statistic, 'p': w.pvalue, 'b_pre': np.nan, 'p_pre': np.nan})
        res = pd.DataFrame(rows)
        res.to_csv(os.path.join(out_dir, 'yoked_preference_distance_stats.csv'), index=False)
        with pd.option_context('display.width', 200, 'display.max_colwidth', 80):
            print(res.round(4).to_string(index=False))

        ########## FIGURE: binned preference distance ##########
        df['bin'] = pd.qcut(df['preference_distance'].rank(method='first'), 4, labels=['Q1 (closest)', 'Q2', 'Q3', 'Q4 (furthest)'])
        fig, axes = plt.subplots(1, 2, figsize=(6, 2.6))
        for ax, (pre, post, label) in zip(axes, [('distance_trained_pre', 'distance_trained_post', 'Distance to trained color'),
                                                 ('consistency_pre', 'consistency_post', 'Consistency (distance)')]):
            for col, ls, name in [(pre, '--', 'pre'), (post, '-', 'post')]:
                g = df.groupby('bin', observed=True)[col]
                ax.errorbar(np.arange(4), g.mean(), yerr=g.sem(), ls=ls, marker='o', ms=3, color='k', label=name)
            ax.set_xticks(np.arange(4))
            ax.set_xticklabels(['Q1\n(closest)', 'Q2', 'Q3', 'Q4\n(furthest)'], fontsize=6)
            ax.set_xlabel('Own preference vs. trained color (CIELUV)')
            ax.set_ylabel(label)
            ax.legend(frameon=False, fontsize=6)
        sns.despine(offset=5)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'yoked_preference_distance.pdf'))
        print('success: yoked_preference_distance')


    def plot_choose_pairs(self,):
        # pie charts for frequency of letter-color pairs
        # group by letter and preferred vs. yoked
        DF = pd.read_csv(os.path.join(self.behav_dir, 'task-choose_pairs', 'task-choose_pairs_subjects.csv'))
        DF = DF.loc[:, ~DF.columns.str.contains('^Unnamed')] # remove all unnamed columns
        
        G = pd.DataFrame(DF.groupby(['letter','group','hex_codes','color_name'])['subject'].count())
        G.reset_index(inplace=True)

        fig = plt.figure(figsize=(24,12))
        # loop through letters for each group
        counter = 1 # subplots
        ########## preferred ##########
        for letter_set in self.letter_sets_lower:
            G1 = G[G['group']=='preferred']
    
            for L in letter_set:
                ax = fig.add_subplot(5,13,counter)
                G1L = G1[G1['letter']==L]
                if len(G1L) > 0: # letter not chosen by anyone in this group -> empty panel
                    ax.pie(np.array(G1L['subject']),startangle=90, colors=np.array(G1L['hex_codes']))
                else:
                    ax.axis('off')
                ax.set_title('Preferred, {}'.format(L))
                counter += 1
        
        ########## yoked ##########
            G2 = G[G['group']=='yoked']
            for L in letter_set:
                ax = fig.add_subplot(5,13,counter) # shift over and down
                G2L = G2[G2['letter']==L]
                if len(G2L) > 0: # letter not chosen by anyone in this group -> empty panel
                    ax.pie(np.array(G2L['subject']),startangle=90, colors=np.array(G2L['hex_codes']))
                else:
                    ax.axis('off')
                ax.set_title('Yoked, {}'.format(L))
                counter += 1
        # last subplot show all colors
        ax = fig.add_subplot(5,13,counter) 
        all_colors = np.unique(np.array(G['hex_codes']))
        ax.pie(np.repeat(1,len(all_colors)),startangle=90, colors=all_colors)
        ax.set_title('color choices')
        
        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir,'frequency_choose_pairs.pdf'))
        
        print('success: plot_choose_pairs')
        
        
    def dataframe_subjects_iconic_memory(self,):
        '''Concantenate all behavioral logfiles of the iconic memory task.
        
        Notes:
        ------
            Saves as large CSV file in higher_level/iconic_memory directory
            Counts missing, then drops missings trials
            Adds column for group membership
            The trained column is recomputed from the participant's trained letters (colors file; partner's for yoked),
            because it is wrong in logfiles where a wrong subject number was entered.
        ''' 
        
        dfout = pd.DataFrame()
        for subject in self.subjects['participant_id']:
            trained = self.trained_colors(subject) # letter-color pairs this participant was trained with
            if trained is None:
                continue
            for session in self.sessions_for(subject):
                this_df_path = self.behav_logfile(subject, session, 'task-iconic_behav')
                if this_df_path is None:
                    continue
                this_df = pd.read_csv(this_df_path, dtype={'subject':np.int32, 'session':np.int32, 'letter_set':np.int32, 'trained':np.int32, 'trial_number':np.int32,
                'block_trial_number':np.int32,'target_position':np.int32,'correct':np.int32},sep='\t')
                this_df = self.fix_subject_number(this_df, subject, this_df_path)

                ########## TRAINED LETTERS FROM THE PARTICIPANT'S OWN COLORS FILE ##########
                # the logfile's 'trained' column is wrong if a wrong subject number was entered (e.g. sub-119 ses-mri01)
                trained_letters = set(trained['letter'])
                is_trained = this_df['target_letter'].isin(trained_letters).astype(np.int32)
                n_wrong = int((is_trained != this_df['trained']).sum())
                if n_wrong:
                    print('WARNING trained/untrained recoded for {} of {} trials: {}'.format(n_wrong, len(this_df), os.path.basename(this_df_path)))
                this_df['trained'] = is_trained
                
                dfout = pd.concat([dfout,this_df],axis=0) #concant on rows
        dfout = dfout.loc[:, ~dfout.columns.str.contains('^Unnamed')] # remove all unnamed columns
        
        ########## COUNT MISSING TRIALS PER SUBJECT ##########
        missing = dfout.groupby(['subject', 'session']).count().rsub(dfout.groupby(['subject', 'session']).size(), axis=0)['RT']
        missing = pd.DataFrame(missing)
        missing.to_csv(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_missing.csv'))
        
        ########## DROP MISSING TRIALS ##########
        dfout.dropna(subset=['RT'],inplace=True)
    
        ########## ADD COLUMN FOR GROUP ##########
        dfout['group'] = dfout['subject'].astype(int).map(self.group_map) # preferred / yoked

        # resave log file with new columns in higher_level folder
        dfout.to_csv(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_subjects.csv'), index=False)
        print('success: dataframe_subjects_iconic_memory')
      
      
    def dataframe_anova_iconic_memory(self,):
        ''' Create dataframe for JASP input: mixed ANOVA.
        
        Notes:
        ------
            Group (1 vs. 2), session (1 vs. 2), letter condition (trained vs. untrained)
            Columns: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained
        ''' 
        
        dfin = pd.read_csv(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_subjects.csv'))
        
        # groupby
        g = dfin.groupby(['group','session','trained','subject'])['correct'].mean()
        # unstack: subjects as rows, cols = session x letter condition and group membership
        g0 = g.unstack(level=1)
        g1 = g0.unstack(level=1)
        
        # drop first two rows and replace cols with: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained	
        g1.columns = g1.columns.droplevel()
        g1.columns = ['session1_untrained', 'session1_trained',	'session2_untrained', 'session2_trained']
        g1.to_csv(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv'))
        print('success: dataframe_anova_iconic_memory')
    
    
    def plot_anova_iconic_memory(self,):
        ''' Plot the bar graphs for the 2x2 ANOVA (collapse over groups)
        
        Notes:
        ------
            Drop subject 435 - only responded on 1 trial in ses-01.
        
        ''' 
        
        df = pd.read_csv(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv'))
        ### drop subject 435
        df = df[df['subject'] != 435]
        
        df = df[['session1_untrained', 'session1_trained', 'session2_untrained', 'session2_trained']].dropna() * 100 # complete cases, percentage
    
        labels = ['Pre', 'Post']
        untrained_means = [df['session1_untrained'].mean(), df['session2_untrained'].mean()]
        trained_means = [df['session1_trained'].mean(), df['session2_trained'].mean()]
            
        untrained_sems = [stats.sem(df['session1_untrained']), stats.sem(df['session2_untrained'])]
        trained_sems = [stats.sem(df['session1_trained']), stats.sem(df['session2_trained'])]

        x = np.arange(len(labels))  # the label locations 
        width = 0.45  # the width of the bars

        fig = plt.figure(figsize=(2,2))
        ax = fig.add_subplot(111)
                
        rects1 = ax.bar(x - width/2, untrained_means, yerr=untrained_sems, width=width, label='Untrained', color='black', alpha=0.3, edgecolor=None, linewidth=0)
        rects2 = ax.bar(x + width/2, trained_means, yerr=trained_sems, width=width, label='Trained', color='black', alpha=0.6, edgecolor=None, linewidth=0)
        # chance level
        # ax.axhline(0.125, lw=1, alpha=0.3, color = 'k') # Add horizontal line at t=0
        # Add some text for labels, title and custom x-axis tick labels, etc.
        ax.set_ylim([30, 50])
        ax.set_ylabel('Accuracy')
        ax.set_title('Iconic Memory')
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.legend(loc='upper left')
        

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'anova_iconic_memory.pdf'))
        print('success: plot_anova_iconic_memory')
        
        
    def dataframe_subjects_cieluv(self,):
        ''' Concantenate all behavioral logfiles of the consistency task
        
        Notes:
        ------
            RGB values are always read from the rgb column, e.g. '(0, 225, 225)' or '(255.99609375, 128.5, 0.0)'
            (the r, g, b columns are missing in some logfiles). Values are capped at 0-255.
            Letters without a color choice (empty rgb) are dropped.
            Converts RGB to CIELUV space (save as separate data frame in higher_level/consistency directory)
        ''' 
        dfout = pd.DataFrame() 
        for subject in self.subjects['participant_id']:
            for ss, session in enumerate(self.sessions_for(subject)):
                this_df_path = self.behav_logfile(subject, session, 'task-consistency')
                if this_df_path is None:
                    continue

                # comma- or tab-separated: let pandas detect the separator
                this_df = pd.read_csv(this_df_path, sep=None, engine='python')
                this_df = this_df.loc[:, ~this_df.columns.str.contains('^Unnamed')] # remove all unnamed columns
                this_df = self.fix_subject_number(this_df, subject, this_df_path)

                ########## DROP MISSING LETTERS ##########
                this_df.dropna(subset=['rgb'], inplace=True)

                ########## COLOR CONVERSION ##########
                # rgb column '(0, 225, 225)' -> three numbers, range 0-1
                # numbers may have decimals, e.g. '(255.99609375, 128.5, 0.0)'
                rgb = this_df['rgb'].astype(str).str.findall(r'-?\d+(?:\.\d+)?')
                rgb = pd.DataFrame([[float(v) for v in x] if len(x) == 3 else [np.nan] * 3 for x in rgb], index=this_df.index)
                # values slightly above 255 (e.g. 255.996) are capped; clearly out of range is reported
                out_of_range = ((rgb < -0.5) | (rgb > 256)).any(axis=1)
                if out_of_range.any():
                    print('WARNING {} rows with rgb outside 0-255: {}'.format(int(out_of_range.sum()), os.path.basename(this_df_path)))
                rgb = rgb.clip(0, 255)
                unreadable = rgb.isna().any(axis=1)
                if unreadable.any():
                    print('WARNING {} rows with unreadable rgb dropped: {}'.format(int(unreadable.sum()), os.path.basename(this_df_path)))
                    this_df, rgb = this_df[~unreadable], rgb[~unreadable]
                rgb = rgb.values / 255.0   # shape (n, 3)
                luv = rgb2luv(rgb.reshape(-1,1,3)).reshape(-1,3)
                
                this_df['L'] = luv[:,0] # store as separate columns
                this_df['U'] = luv[:,1] # store as separate columns
                this_df['V'] = luv[:,2] # store as separate columns
                this_df['session'] = np.repeat(ss+1, len(this_df))
                
                ########## ADD COLUMN FOR GROUP ##########
                this_df['group'] = this_df['subject'].astype(int).map(self.group_map) # preferred / yoked
                
                dfout = pd.concat([dfout,this_df[['subject','session','group','choice','letter','hex','rgb','L','U','V']]],axis=0) #concant on rows
        dfout.to_csv(os.path.join(self.behav_dir,'task-consistency','task-consistency_cieluv_subjects.csv'), index=False) # save
        print('success: dataframe_subjects_cieluv')
        
        
    def dataframe_subjects_consistency(self,):        
        ''' Calculate Euclidean distance between choice 1 and 2 for each letter, session, subject. 
        
        Notes:
        ------
            Save dataframe higher_level/consistency directory)
            Adds column for group membership
        ''' 

        choices = pd.read_csv(os.path.join(self.behav_dir,'task-consistency','task-consistency_cieluv_subjects.csv'))
        dfout = pd.DataFrame(columns=['subject','session','group','letter','trained','distance']) 
        counter = 0
        for s,subject in enumerate(np.unique(choices['subject'])):         
            
            # load colors file to match letters to training conditions
            this_colors = self.trained_colors('sub-{}'.format(int(subject)))
            if this_colors is None:
                continue
               
            for ss,session in enumerate(np.unique(choices['session'])):
                # select current data
                    this_df1 = choices[(choices['subject']==subject) & (choices['session']==session) & (choices['choice']==1)] # select choice 1
                    this_df2 = choices[(choices['subject']==subject) & (choices['session']==session) & (choices['choice']==2)] # select choice 2

                    # loop through letters, check whether all letters are included
                    for L in list(set(np.array(this_df1['letter'])).intersection(np.array(this_df2['letter']))):
                        
                        ########## DISTANCE ##########
                        this_letter1 = this_df1[(this_df1['letter']==L)]
                        this_letter2 = this_df2[(this_df2['letter']==L)]
                        a = np.array(this_letter1[['L','U','V']])
                        b = np.array(this_letter2[['L','U','V']])
                        EDIST = np.sqrt(np.sum(np.square(a-b)))
                        
                        ########## TRAINED LETTER? ##########
                        trained = len(list(set(L).intersection(np.array(this_colors['letter'])))) > 0
                        
                        ########## ADD ROW TO OUTPUT DATAFRAME ##########
                        dfout.loc[counter] = [
                            subject,            # subject number
                            session,            # session
                            np.unique(this_df1['group'])[0],   # group
                            L,                  # letter 
                            trained,            # trained letter?
                            EDIST,              # Euclidean distance in CIELUV space
                        ]          
                        counter += 1
        dfout.to_csv(os.path.join(self.behav_dir,'task-consistency','task-consistency_cieluv_letters.csv'), index=False)
        print('success: dataframe_subjects_consistency')
    
    
    def dataframe_anova_consistency(self,):
        ''' Create dataframe for JASP input: mixed ANOVA
        
        Notes:
        ------ 
            Group (1 vs. 2), session (1 vs. 2), letter condition (trained vs. untrained)
        ''' 
        
        dfin = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_cieluv_letters.csv'))
        
        # groupby
        g = dfin.groupby(['group', 'session', 'trained', 'subject'])['distance'].mean()
        # unstack: subjects as rows, cols = session x letter condition and group membership
        g0 = g.unstack(level=1)
        g1 = g0.unstack(level=1)
        
        # drop first two rows and replace cols with: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained	
        g1.columns = g1.columns.droplevel()
        g1.columns = ['session1_untrained', 'session1_trained',	'session2_untrained', 'session2_trained']
        
        g1.to_csv(os.path.join(self.behav_dir,'task-consistency', 'task-consistency_anova.csv'))
        print('success: dataframe_anova_consistency')
    
    
    def plot_anova_consistency(self,):
        # plot the bar graphs for the 2x2 ANOVA (collapse over groups)
        
        DF = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_anova.csv'))

        DF = DF[['session1_untrained', 'session1_trained', 'session2_untrained', 'session2_trained']].dropna()
        
        labels = ['Pre', 'Post']
        untrained_means = [DF['session1_untrained'].mean(), DF['session2_untrained'].mean()]
        trained_means = [DF['session1_trained'].mean(), DF['session2_trained'].mean()]
            
        untrained_sems = [stats.sem(DF['session1_untrained']), stats.sem(DF['session2_untrained'])]
        trained_sems = [stats.sem(DF['session1_trained']), stats.sem(DF['session2_trained'])]

        x = np.arange(len(labels))  # the label locations
        width = 0.45  # the width of the bars

        fig = plt.figure(figsize=(2,2))
        ax = fig.add_subplot(111)
        
        rects1 = ax.bar(x - width/2, untrained_means, yerr=untrained_sems, width=width, label='Untrained',color='black',alpha=0.3,edgecolor=None,linewidth=0)
        rects2 = ax.bar(x + width/2, trained_means, yerr=trained_sems, width=width, label='Trained',color='black',alpha=0.6,edgecolor=None,linewidth=0)

        # Add some text for labels, title and custom x-axis tick labels, etc.
        # ax.set_ylim([0.3,0.5])
        ax.set_ylabel('Distance')
        ax.set_title('Consistency')
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.legend(loc='lower left')

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir,'anova_consistency.pdf'))
        print('success: plot_anova_consistency')
        
        
    def consistency_trained_match(self, chance=1/13.):
        '''Do the consistency-task choices for trained letters match the trained colors, before and after training?

        Notes:
        ------
            Input: task-consistency/task-consistency_cieluv_subjects.csv (dataframe_subjects_cieluv()), both choices per letter.
            Trained letter-color pairs from trained_colors() (own colors file; partner's for yoked).
            Only trained letters (13 per participant), each trained with one of the 13 training colors.
            Per choice, in CIELUV:
                distance_trained = distance to the letter's trained color
                distance_other   = mean distance to the other 12 training colors (within-participant baseline)
                match            = the nearest of the 13 training colors is the letter's trained color (chance = 1/13)
            Per participant and session: proportion of matches (both choices of all 13 letters) and mean distances.
            Tests (rank-based): match vs chance per session (Wilcoxon signed-rank), post vs pre (Wilcoxon),
            groups (Mann-Whitney) per session and on the change; distance_trained vs distance_other per session.
            Note: the preferred group chose their own pairs, so above-chance matching before training is expected there.
            Outputs in task-consistency/:
                task-consistency_trained_match_choices.csv (one row per choice)
                task-consistency_trained_match.csv (one row per participant, wide; JASP input)
                task-consistency_trained_match_stats.csv
            Figure: figures/consistency_trained_match.pdf
        '''
        out_dir = os.path.join(self.behav_dir, 'task-consistency')
        choices = pd.read_csv(os.path.join(out_dir, 'task-consistency_cieluv_subjects.csv'))

        # the 13 training colors (same order as in dataframe_choose_pairs())
        palette = pd.DataFrame({
            'color_name': ['light_blue', 'lime_green', 'magenta', 'dark_red', 'dark_green', 'pink', 'green',
                           'light_orange', 'purple', 'orange', 'blue', 'yellow', 'teal'],
            'r': [0, 161, 183, 181, 16, 237, 58, 248, 109, 239, 49, 255, 9],
            'g': [163, 199, 61, 44, 114, 114, 175, 154, 57, 79, 60, 211, 181],
            'b': [228, 70, 160, 67, 86, 162, 75, 28, 142, 41, 163, 0, 172]})
        pal_luv = rgb2luv((palette[['r', 'g', 'b']].values / 255.0).reshape(-1, 1, 3)).reshape(-1, 3)

        rows = []
        for subject in np.unique(choices['subject']):
            trained = self.trained_colors('sub-{}'.format(int(subject)))
            if trained is None:
                continue
            # trained color of each letter -> index in the palette
            idx = {}
            for _, t in trained.iterrows():
                hit = np.where((palette['r'] == round(t['r'])) & (palette['g'] == round(t['g'])) & (palette['b'] == round(t['b'])))[0]
                if len(hit) == 1:
                    idx[t['letter']] = hit[0]
                else:
                    print('WARNING sub-{} letter {}: trained color {} not in the 13 training colors'.format(int(subject), t['letter'], (t['r'], t['g'], t['b'])))
            this = choices[(choices['subject'] == subject) & choices['letter'].isin(idx.keys())]
            for _, c in this.iterrows():
                d = np.sqrt(((pal_luv - c[['L', 'U', 'V']].values.astype(float)) ** 2).sum(axis=1))  # distance to the 13 colors
                k = idx[c['letter']]
                rows.append({'subject': int(subject), 'group': self.group_map[int(subject)], 'session': int(c['session']),
                             'letter': c['letter'], 'choice': int(c['choice']), 'trained_color': palette['color_name'][k],
                             'nearest_color': palette['color_name'][int(np.argmin(d))],
                             'match': int(np.argmin(d) == k),
                             'distance_trained': d[k],
                             'distance_other': np.mean(np.delete(d, k))})
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(out_dir, 'task-consistency_trained_match_choices.csv'), index=False)

        ########## PER PARTICIPANT AND SESSION ##########
        g = df.groupby(['group', 'subject', 'session'])[['match', 'distance_trained', 'distance_other']].mean()
        wide = g.unstack('session')
        wide.columns = ['session{}_{}'.format(ses, m) for m, ses in wide.columns]
        wide = wide.reset_index()
        wide.to_csv(os.path.join(out_dir, 'task-consistency_trained_match.csv'), index=False)

        ########## TESTS (rank-based) ##########
        res = []
        def add(test, sample, n, stat, p, extra=''):
            res.append({'test': test, 'sample': sample, 'N': n, 'statistic': stat, 'p': p, 'note': extra})
        samples = [('all', wide)] + [(grp, wide[wide['group'] == grp]) for grp in ['preferred', 'yoked']]
        for name, w in samples:
            for ses in [1, 2]:
                x = w['session{}_match'.format(ses)].dropna()
                t = stats.wilcoxon(x - chance)
                add('session {}: match vs chance ({:.3f})'.format(ses, chance), name, len(x), t.statistic, t.pvalue,
                    'mean = {:.3f}, median = {:.3f}'.format(x.mean(), x.median()))
                d = w[['session{}_distance_trained'.format(ses), 'session{}_distance_other'.format(ses)]].dropna()
                t = stats.wilcoxon(d.iloc[:, 0], d.iloc[:, 1])
                add('session {}: distance trained vs other colors'.format(ses), name, len(d), t.statistic, t.pvalue,
                    'trained = {:.1f}, other = {:.1f}'.format(d.iloc[:, 0].mean(), d.iloc[:, 1].mean()))
            p = w[['session1_match', 'session2_match']].dropna()
            t = stats.wilcoxon(p['session2_match'], p['session1_match'])
            add('match: post vs pre', name, len(p), t.statistic, t.pvalue,
                'pre = {:.3f}, post = {:.3f}'.format(p['session1_match'].mean(), p['session2_match'].mean()))
        for col, label in [('session1_match', 'session 1'), ('session2_match', 'session 2'), ('change', 'change post - pre')]:
            w = wide.assign(change=wide['session2_match'] - wide['session1_match'])
            a, b = w.loc[w['group'] == 'preferred', col].dropna(), w.loc[w['group'] == 'yoked', col].dropna()
            t = stats.mannwhitneyu(a, b)
            add('match {}: preferred vs yoked (Mann-Whitney)'.format(label), 'groups', len(a) + len(b), t.statistic, t.pvalue,
                'preferred = {:.3f}, yoked = {:.3f}'.format(a.mean(), b.mean()))
        res = pd.DataFrame(res)
        res.to_csv(os.path.join(out_dir, 'task-consistency_trained_match_stats.csv'), index=False)
        with pd.option_context('display.width', 200, 'display.max_colwidth', 60):
            print(res.round(4).to_string(index=False))

        ########## FIGURE ##########
        colors = {'preferred': 'tab:green', 'yoked': 'tab:purple'}
        fig = plt.figure(figsize=(6, 2.5))
        for i, (m, label) in enumerate([('match', 'Choices matching\ntrained color (%)'), ('distance_trained', 'Distance to\ntrained color')]):
            ax = fig.add_subplot(1, 2, i + 1)
            for j, grp in enumerate(['preferred', 'yoked']):
                w = wide[wide['group'] == grp][['session1_' + m, 'session2_' + m]].dropna() * (100 if m == 'match' else 1)
                ax.errorbar(np.array([0, 1]) + (j - 0.5) * 0.08, w.mean(), yerr=w.sem(), color=colors[grp], marker='o',
                            label='{} (N={})'.format(grp, len(w)))
            if m == 'match':
                ax.axhline(100 * chance, ls='--', lw=1, color='k')
            ax.set_xticks([0, 1])
            ax.set_xticklabels(['Pre', 'Post'])
            ax.set_xlim([-0.4, 1.4])
            ax.set_ylabel(label)
        ax.legend(frameon=False, fontsize=6)
        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'consistency_trained_match.pdf'))
        print('success: consistency_trained_match')


    def correlation_consistency_iconic_memory(self,):
        ''' Test the correlation in the letter conditions between consistency scores and iconic memory performance 
        
        Notes:
        ------
            Only participants with both sessions (trained and untrained) in both tasks are included.
            Follow-up tests (pre vs. post, cross-session, change scores, group) in correlation_consistency_iconic_memory_stats().
            Saves the included and excluded participants (with reason) in higher_level/task-consistency/:
                correlation_consistency_iconic_memory_sample.csv
                correlation_consistency_iconic_memory_excluded.csv
        ''' 
        
        IM = pd.read_csv(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv') )
        CON = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_anova.csv'))        
        
        # keep only participants with both sessions (trained and untrained) in both tasks (merge on subject)
        conds = ['session1_untrained', 'session1_trained', 'session2_untrained', 'session2_trained']
        merged = CON[['subject'] + conds].merge(IM[['subject'] + conds], on='subject', how='outer', suffixes=('_con', '_im'))
        complete = merged.notna().all(axis=1)
        merged['group'] = merged['subject'].astype(int).map(self.group_map)

        # report who is left out and why
        excluded = []
        for _, row in merged[~complete].iterrows():
            reasons = []
            for task, sfx in [('consistency', '_con'), ('iconic memory', '_im')]:
                missing = [c for c in conds if pd.isna(row[c + sfx])]
                if len(missing) == len(conds):
                    reasons.append('no {} data'.format(task))
                elif missing:
                    reasons.append('{} missing {}'.format(task, ', '.join(missing)))
            excluded.append({'subject': int(row['subject']), 'reason': '; '.join(reasons)})
        excluded = pd.DataFrame(excluded, columns=['subject', 'reason'])
        out_dir = os.path.join(self.behav_dir, 'task-consistency')
        merged[complete][['subject']].to_csv(os.path.join(out_dir, 'correlation_consistency_iconic_memory_sample.csv'), index=False)
        excluded.to_csv(os.path.join(out_dir, 'correlation_consistency_iconic_memory_excluded.csv'), index=False)
        print('Correlation consistency x iconic memory: N = {} with both sessions in both tasks, {} excluded'.format(int(complete.sum()), len(excluded)))
        if len(excluded):
            print(excluded.to_string(index=False))

        merged = merged[complete]
        CON = merged[['subject'] + [c + '_con' for c in conds]].rename(columns=lambda c: c.replace('_con', ''))
        IM = merged[['subject'] + [c + '_im' for c in conds]].rename(columns=lambda c: c.replace('_im', ''))
        IM[conds] = IM[conds] * 100 # for percentage

        fig = plt.figure(figsize=(8,4))
        
        ########################
        # subplot 1 trained
        ax = fig.add_subplot(121)
        # PRE TRAINING
        x = np.array(CON['session1_trained'])
        y = np.array(IM['session1_trained'])
        r,pval = stats.pearsonr(x,y)
        ax.plot(x, y, 'o',color='purple',alpha=0.5,label='pre r={},p={}'.format(np.round(r, 2), np.round(pval, 3)))
        m, b = np.polyfit(x, y, 1)
        ax.plot(x, m*x+b,color='purple',alpha=0.5)
        # POST TRAINING
        x = np.array(CON['session2_trained'])
        y = np.array(IM['session2_trained'])
        r,pval = stats.pearsonr(x,y)
        ax.plot(x, y, 'o',color='purple',alpha=1, label='post r={},p={}'.format(np.round(r, 2), np.round(pval, 3)))
        m, b = np.polyfit(x, y, 1)
        ax.plot(x, m*x+b,color='purple',alpha=1)
        
        # ax.set_ylim([0,75])
        # ax.set_xlim([10,160])
        ax.set_xlabel('Consistency color distance')
        ax.set_ylabel('Iconic memory accuracy')
        ax.set_title('Trained letters N={}'.format(len(x)))
        ax.legend(loc='lower left')
                
        ########################
        # subplot 2 untrained
        ax = fig.add_subplot(122)

        x = np.array(CON['session1_untrained'])
        y = np.array(IM['session1_untrained'])
        r,pval = stats.pearsonr(x,y)
        ax.plot(x, y, 'o',color='purple',alpha=0.5,label='pre r={},p={}'.format(np.round(r, 2), np.round(pval, 3)))
        m, b = np.polyfit(x, y, 1)
        ax.plot(x, m*x+b,color='purple',alpha=0.5)
        
        x = np.array(CON['session2_untrained'])
        y = np.array(IM['session2_untrained'])
        r,pval = stats.pearsonr(x,y)
        ax.plot(x, y, 'o',color='purple',alpha=1,label='post r={},p={}'.format(np.round(r, 2),np.round(pval, 3)))
        m, b = np.polyfit(x, y, 1)
        ax.plot(x, m*x+b,color='purple',alpha=1)
        
        # ax.set_ylim([0,75])
        # ax.set_xlim([10,160])
        ax.set_xlabel('Consistency color distance')
        ax.set_ylabel('Iconic memory accuracy')
        ax.set_title('Untrained letters N={}'.format(len(x)))
        ax.legend(loc='lower left')
                
        # whole figure format
        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'correlation_consistency_iconic_memory.pdf'))

        ########## FOLLOW-UP STATISTICS ##########
        self.correlation_consistency_iconic_memory_stats(CON, IM, merged['group'].values, out_dir)
        print('success: correlation_consistency_iconic_memory')


    @staticmethod
    def steiger_test(r_jk, r_hm, r_jh, r_jm, r_kh, r_km, n):
        '''Steiger (1980) test of two dependent, non-overlapping correlations r_jk and r_hm (same participants).

        Notes:
            Here j, k = consistency and iconic memory before training; h, m = the same after training.
            Uses Fisher z and the pooled correlation (Steiger's Z2*). Returns z and two-sided p.
        '''
        r_bar = (r_jk + r_hm) / 2.0
        psi = 0.5 * ((r_jh - r_bar * r_kh) * (r_km - r_kh * r_bar)
                     + (r_jm - r_jh * r_bar) * (r_kh - r_bar * r_jh)
                     + (r_jh - r_jm * r_bar) * (r_km - r_bar * r_jm)
                     + (r_jm - r_bar * r_km) * (r_kh - r_km * r_bar))
        c = psi / (1 - r_bar ** 2) ** 2
        z = (np.arctanh(r_jk) - np.arctanh(r_hm)) * np.sqrt(n - 3) / np.sqrt(2 - 2 * c)
        return z, 2 * stats.norm.sf(abs(z))


    def correlation_consistency_iconic_memory_stats(self, CON, IM, groups, out_dir):
        '''Follow-up tests for the correlation between consistency (color distance) and iconic memory accuracy (%).

        Notes:
        ------
            Conditions: trained letters, untrained letters, and the average of both.
            1. Pearson and Spearman correlation pre and post training; Bonferroni over the 4 pre/post x trained/untrained tests.
            2. Pre vs. post correlation: Steiger (1980) test for dependent, non-overlapping correlations.
            3. Cross-session: consistency post x iconic memory pre, and consistency pre x iconic memory post
               (a correlation here suggests a stable trait rather than a training-related relationship).
            4. Change: (post - pre) consistency x (post - pre) iconic memory.
            4b. Trained vs. untrained letters: Steiger test of r(consistency, iconic memory) for trained vs. untrained letters,
                per session (dependent, non-overlapping correlations; planned comparison).
            5. Group: post correlation controlling for group (partial correlation), and per group.
            Output: higher_level/task-consistency/correlation_consistency_iconic_memory_stats.csv
        '''
        n = len(CON)
        groups = np.asarray(groups)
        sets = {
            'trained': ('session1_trained', 'session2_trained'),
            'untrained': ('session1_untrained', 'session2_untrained'),
        }
        # average over trained and untrained letters
        con = {'trained': CON[list(sets['trained'])].values, 'untrained': CON[list(sets['untrained'])].values}
        im = {'trained': IM[list(sets['trained'])].values, 'untrained': IM[list(sets['untrained'])].values}
        con['average'] = (con['trained'] + con['untrained']) / 2
        im['average'] = (im['trained'] + im['untrained']) / 2

        def partial_r(x, y, covariate):
            # correlation of x and y after regressing out the covariate (df = n - 3)
            X = np.column_stack([np.ones(len(covariate)), covariate])
            rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
            ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
            r = np.corrcoef(rx, ry)[0, 1]
            df = len(x) - 3
            t = r * np.sqrt(df / (1 - r ** 2))
            return r, 2 * stats.t.sf(abs(t), df), df

        rows = []
        def add(condition, test, r, p, n_used, df=None, extra=''):
            rows.append({'condition': condition, 'test': test, 'r': r, 'p': p, 'N': n_used,
                         'df': df if df is not None else n_used - 2, 'note': extra})

        is_pref = (groups == 'preferred').astype(float)
        for cond in ['trained', 'untrained', 'average']:
            c_pre, c_post = con[cond][:, 0], con[cond][:, 1]
            i_pre, i_post = im[cond][:, 0], im[cond][:, 1]

            # 1. pre and post correlations
            r_pre, p_pre = stats.pearsonr(c_pre, i_pre)
            r_post, p_post = stats.pearsonr(c_post, i_post)
            add(cond, 'pre: consistency x iconic memory (Pearson)', r_pre, p_pre, n)
            add(cond, 'post: consistency x iconic memory (Pearson)', r_post, p_post, n)
            rho, p = stats.spearmanr(c_pre, i_pre); add(cond, 'pre: consistency x iconic memory (Spearman)', rho, p, n)
            rho, p = stats.spearmanr(c_post, i_post); add(cond, 'post: consistency x iconic memory (Spearman)', rho, p, n)

            # 2. pre vs post (Steiger): j = con pre, k = im pre, h = con post, m = im post
            r_jh = np.corrcoef(c_pre, c_post)[0, 1]   # consistency pre-post
            r_jm = np.corrcoef(c_pre, i_post)[0, 1]   # con pre x im post
            r_kh = np.corrcoef(i_pre, c_post)[0, 1]   # im pre x con post
            r_km = np.corrcoef(i_pre, i_post)[0, 1]   # iconic memory pre-post
            z, p = self.steiger_test(r_pre, r_post, r_jh, r_jm, r_kh, r_km, n)
            rows.append({'condition': cond, 'test': 'pre vs post correlation (Steiger z)', 'r': r_post - r_pre, 'p': p,
                         'N': n, 'df': np.nan, 'note': 'z = {:.3f}; r = difference post - pre'.format(z)})

            # 3. cross-session correlations and test-retest of each task
            add(cond, 'consistency post x iconic memory pre', r_kh, stats.pearsonr(c_post, i_pre)[1], n)
            add(cond, 'consistency pre x iconic memory post', r_jm, stats.pearsonr(c_pre, i_post)[1], n)
            add(cond, 'consistency pre x post (test-retest)', r_jh, stats.pearsonr(c_pre, c_post)[1], n)
            add(cond, 'iconic memory pre x post (test-retest)', r_km, stats.pearsonr(i_pre, i_post)[1], n)

            # 4. change scores
            r, p = stats.pearsonr(c_post - c_pre, i_post - i_pre)
            add(cond, 'change (post - pre): consistency x iconic memory', r, p, n)

            # 5. group: partial correlation and per group (post)
            r, p, df = partial_r(c_post, i_post, is_pref)
            add(cond, 'post: partial correlation controlling for group', r, p, n, df=df)
            for g in ['preferred', 'yoked']:
                sel = groups == g
                r, p = stats.pearsonr(c_post[sel], i_post[sel])
                add(cond, 'post: {} group only'.format(g), r, p, int(sel.sum()))

        # 4b. trained vs untrained letters, per session (j,k = trained consistency, iconic memory; h,m = untrained)
        for ses, label in [(0, 'pre'), (1, 'post')]:
            ct, it = con['trained'][:, ses], im['trained'][:, ses]
            cu, iu = con['untrained'][:, ses], im['untrained'][:, ses]
            r_t, r_u = np.corrcoef(ct, it)[0, 1], np.corrcoef(cu, iu)[0, 1]
            z, p = self.steiger_test(r_t, r_u, np.corrcoef(ct, cu)[0, 1], np.corrcoef(ct, iu)[0, 1],
                                     np.corrcoef(it, cu)[0, 1], np.corrcoef(it, iu)[0, 1], n)
            rows.append({'condition': 'trained vs untrained', 'test': '{}: trained vs untrained correlation (Steiger z)'.format(label),
                         'r': r_t - r_u, 'p': p, 'N': n, 'df': np.nan,
                         'note': 'z = {:.3f}; r = trained {:.3f} - untrained {:.3f}'.format(z, r_t, r_u)})

        res = pd.DataFrame(rows)

        # Bonferroni over the 4 main tests (pre/post x trained/untrained, Pearson)
        main = res['test'].str.contains(r'^(pre|post): consistency x iconic memory \(Pearson\)') & res['condition'].isin(['trained', 'untrained'])
        res['p_bonferroni'] = np.nan
        res.loc[main, 'p_bonferroni'] = np.minimum(res.loc[main, 'p'] * main.sum(), 1)

        res.to_csv(os.path.join(out_dir, 'correlation_consistency_iconic_memory_stats.csv'), index=False)
        with pd.option_context('display.width', 200, 'display.max_colwidth', 60):
            print(res.round(3).to_string(index=False))
        

    def dataframe_subjects_stroop(self,):
        ''' Concatenates all behavioral logfiles of the Stroop task.

        Notes:
        ------
            Only the behavioral cohort (sub-3xx/4xx) did the Stroop task: participants are selected by their
            session folders (ses-01/ses-02), not by mri_cohort, so MRI participants are never included.
            Each trial shows one of the participant's trained letters in one of the trained colors;
            congruent = the letter is shown in its trained color.
            The congruent column is recomputed from the participant's trained letter-color pairs (colors file;
            partner's for yoked), with a warning if it differs from the logfile (e.g. wrong subject number entered).
            Counts trials without a response (no RT), then drops them.
            Saves higher_level/task-stroop/task-stroop_subjects.csv and task-stroop_missing.csv
        '''
        subjects = [sub for sub in self.subjects['participant_id'] if self.sessions_for(sub)[0] == 'ses-01']
        dfout = pd.DataFrame()
        for subject in subjects:
            trained = self.trained_colors(subject) # letter-color pairs this participant was trained with
            if trained is None:
                continue
            trained = trained[['letter', 'r', 'g', 'b']].rename(columns={'r': 'r_trained', 'g': 'g_trained', 'b': 'b_trained'})

            for ss, session in enumerate(self.sessions_for(subject)):
                this_df_path = self.behav_logfile(subject, session, 'stroop')
                if this_df_path is None:
                    continue
                this_df = pd.read_csv(this_df_path, sep=None, engine='python')  # .csv files can be tab-separated
                this_df = this_df.loc[:, ~this_df.columns.str.contains('^Unnamed')]
                this_df = self.fix_subject_number(this_df, subject, this_df_path)
                this_df['session'] = ss + 1

                ########## CONGRUENT FROM THE TRAINED COLORS ##########
                this_df = this_df.merge(trained, on='letter', how='left')
                is_congruent = ((this_df['r'].round() == this_df['r_trained'].round())
                                & (this_df['g'].round() == this_df['g_trained'].round())
                                & (this_df['b'].round() == this_df['b_trained'].round())).astype(int)
                n_wrong = int((is_congruent != this_df['congruent']).sum())
                if n_wrong:
                    print('WARNING congruent recoded for {} of {} trials: {}'.format(n_wrong, len(this_df), os.path.basename(this_df_path)))
                if this_df['r_trained'].isna().any():
                    print('WARNING {} trials with letters that are not trained letters: {}'.format(int(this_df['r_trained'].isna().sum()), os.path.basename(this_df_path)))
                this_df['congruent'] = is_congruent
                this_df = this_df.drop(columns=['r_trained', 'g_trained', 'b_trained'])

                # correct may be stored as True/False text
                this_df['correct'] = this_df['correct'].astype(str).str.strip().str.lower().map({'true': 1, '1': 1, '1.0': 1, 'false': 0, '0': 0, '0.0': 0})
                dfout = pd.concat([dfout, this_df], axis=0)

        if dfout.empty:
            print('No Stroop data in stream {} (only the behavioral cohort did the Stroop task): Stroop analyses skipped'.format(self.stream))
            return

        ########## COUNT MISSING TRIALS PER SUBJECT ##########
        missing = dfout.groupby(['subject', 'session'])['RT'].apply(lambda x: x.isna().sum()).rename('n_missing_RT')
        missing.to_csv(os.path.join(self.behav_dir, 'task-stroop', 'task-stroop_missing.csv'))

        ########## DROP MISSING TRIALS ##########
        dfout.dropna(subset=['RT'], inplace=True)

        ########## ADD COLUMN FOR GROUP ##########
        dfout['group'] = dfout['subject'].astype(int).map(self.group_map) # preferred / yoked (replaces the logfile's group code)

        dfout.to_csv(os.path.join(self.behav_dir, 'task-stroop', 'task-stroop_subjects.csv'), index=False)
        print('success: dataframe_subjects_stroop ({} participants)'.format(dfout['subject'].nunique()))


    def dataframe_anova_stroop(self, min_rt=0.2, sd_cut=2.5):
        ''' Create dataframes for JASP input (mixed ANOVA): group x session (pre/post) x congruency.

        Notes:
        ------
            RT: correct trials only; trials with RT < min_rt (s) or more than sd_cut SD from the participant's
            mean in that session are excluded. Accuracy: all trials with a response.
            Columns: session1_incongruent, session1_congruent, session2_incongruent, session2_congruent
            Saves in higher_level/task-stroop/:
                task-stroop_anova.csv (mean RT, s), task-stroop_anova_accuracy.csv (proportion correct),
                task-stroop_trials_excluded.csv (number of trials excluded per participant and session)
        '''
        out_dir = os.path.join(self.behav_dir, 'task-stroop')
        if not os.path.isfile(os.path.join(out_dir, 'task-stroop_subjects.csv')):
            print('No Stroop data in stream {}: dataframe_anova_stroop skipped'.format(self.stream))
            return
        dfin = pd.read_csv(os.path.join(out_dir, 'task-stroop_subjects.csv'))

        def to_wide(series):
            wide = series.unstack(['session', 'congruent'])
            wide.columns = ['session{}_{}'.format(int(ses), 'congruent' if int(c) == 1 else 'incongruent') for ses, c in wide.columns]
            return wide[['session1_incongruent', 'session1_congruent', 'session2_incongruent', 'session2_congruent']]

        ########## ACCURACY ##########
        acc = to_wide(dfin.groupby(['group', 'subject', 'session', 'congruent'])['correct'].mean())
        acc.to_csv(os.path.join(out_dir, 'task-stroop_anova_accuracy.csv'))

        ########## RT: CORRECT TRIALS, OUTLIERS TRIMMED ##########
        rt = dfin[dfin['correct'] == 1].copy()
        mean = rt.groupby(['subject', 'session'])['RT'].transform('mean')
        sd = rt.groupby(['subject', 'session'])['RT'].transform('std')
        keep = (rt['RT'] >= min_rt) & ((rt['RT'] - mean).abs() <= sd_cut * sd)
        n_trials = dfin.groupby(['subject', 'session']).size().rename('n_trials')
        n_error = dfin[dfin['correct'] != 1].groupby(['subject', 'session']).size().rename('n_errors')
        n_outlier = rt[~keep].groupby(['subject', 'session']).size().rename('n_rt_outliers')
        excl = pd.concat([n_trials, n_error, n_outlier], axis=1).fillna(0).astype(int)
        excl.to_csv(os.path.join(out_dir, 'task-stroop_trials_excluded.csv'))
        print('Stroop trials excluded: {:.1f}% errors, {:.1f}% RT outliers'.format(
            100 * excl['n_errors'].sum() / excl['n_trials'].sum(), 100 * excl['n_rt_outliers'].sum() / excl['n_trials'].sum()))

        g1 = to_wide(rt[keep].groupby(['group', 'subject', 'session', 'congruent'])['RT'].mean())
        g1.to_csv(os.path.join(out_dir, 'task-stroop_anova.csv'))
        print('success: dataframe_anova_stroop')


    def plot_anova_stroop(self,):
        # plot the bar graphs for the 2x2 ANOVA (collapse over groups): mean RT on correct trials, complete cases

        if not os.path.isfile(os.path.join(self.behav_dir, 'task-stroop', 'task-stroop_anova.csv')):
            print('No Stroop data in stream {}: plot_anova_stroop skipped'.format(self.stream))
            return
        df = pd.read_csv(os.path.join(self.behav_dir, 'task-stroop', 'task-stroop_anova.csv'))
        df = df[['session1_incongruent', 'session1_congruent', 'session2_incongruent', 'session2_congruent']].dropna()

        labels = ['Pre', 'Post']
        incongruent_means = [df['session1_incongruent'].mean(), df['session2_incongruent'].mean()]
        congruent_means = [df['session1_congruent'].mean(), df['session2_congruent'].mean()]
        incongruent_sems = [stats.sem(df['session1_incongruent']), stats.sem(df['session2_incongruent'])]
        congruent_sems = [stats.sem(df['session1_congruent']), stats.sem(df['session2_congruent'])]

        x = np.arange(len(labels))  # the label locations
        width = 0.45  # the width of the bars

        fig = plt.figure(figsize=(2,2))
        ax = fig.add_subplot(111)
        ax.bar(x - width/2, incongruent_means, yerr=incongruent_sems, width=width, label='Incongruent', color='black', alpha=0.3, edgecolor=None, linewidth=0)
        ax.bar(x + width/2, congruent_means, yerr=congruent_sems, width=width, label='Congruent', color='black', alpha=0.6, edgecolor=None, linewidth=0)
        all_means = np.array(incongruent_means + congruent_means)
        ax.set_ylim([all_means.min() - 0.1, all_means.max() + 0.05])
        ax.set_ylabel('RT (s)')
        ax.set_title('Stroop N={}'.format(len(df)))
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.legend(loc='upper left')

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir,'anova_stroop.pdf'))
        print('success: plot_anova_stroop')


    def correlate_variables(self,):
        '''Relationships between the color experience (qualia) and the cognitive measures.

        Notes:
        ------
            Qualia (questionnaire, post-training only): vividness (main), PA score (exploratory).
            Cognitive measures, one per task and session (pre = session 1, post = session 2):
                consistency: mean CIELUV distance, average of trained and untrained letters (lower = more consistent)
                iconic memory: accuracy (%), average of trained and untrained letters
                Stroop: Stroop effect = incongruent - congruent RT (ms), behavioral cohort only
                trained-color match: % of consistency choices for trained letters matching the trained color (consistency_trained_match())
                reading amount: word count (1000s of words), no pre/post
            All tests are rank-based, so single extreme values (e.g. sub-334's post-training Stroop effect) cannot dominate.
            Predictors: vividness (main), PA score (exploratory), reading amount (words read, 1000s).
            1. Rank-based regression per task and predictor: rank(post) ~ rank(pre) + rank(predictor) + group
               (group effect-coded: preferred = +0.5, yoked = -0.5; ranks within the participants of that model).
               The predictor term is the test: does the color experience (or reading amount) predict post-training
               performance beyond pre-training performance? Reported as a partial Spearman correlation (predictor x post,
               controlling for pre and group), with t, df and p of the predictor term.
               Each model uses all participants with complete data for that task (pairwise N).
               FDR correction (Benjamini-Hochberg) over the 12 tests (4 tasks x 3 predictors).
            2. Descriptive: Spearman correlation matrix of all variables, pairwise N, FDR over all pairs.
            Outputs in higher_level/task-questionnaires/:
                qualia_cognitive_regressions.csv, qualia_cognitive_correlations.csv, qualia_cognitive_data.csv
            Figures: figures/qualia_cognitive_correlation_matrix.pdf, figures/qualia_cognitive_regressions.pdf
        '''
        from statsmodels.stats.multitest import multipletests
        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')

        ########## PARTICIPANT TABLE ##########
        df = pd.read_csv(os.path.join(out_dir, 'participants_qualia.csv'))
        df['subject'] = df['participant_id'].str.replace('sub-', '').astype(int)
        df = df[['subject', 'participant_id', 'group', 'vividness', 'PA_score']]

        def task_table(path, cond_pre, cond_post, name, scale=1.0):
            t = pd.read_csv(path)
            out = pd.DataFrame({'subject': t['subject'].astype(int)})
            out['{}_pre'.format(name)] = t[cond_pre].mean(axis=1, skipna=False) * scale
            out['{}_post'.format(name)] = t[cond_post].mean(axis=1, skipna=False) * scale
            return out

        cons = task_table(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_anova.csv'),
                          ['session1_trained', 'session1_untrained'], ['session2_trained', 'session2_untrained'], 'consistency')
        icon = task_table(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv'),
                          ['session1_trained', 'session1_untrained'], ['session2_trained', 'session2_untrained'], 'iconic_memory', scale=100)
        stroop_path = os.path.join(self.behav_dir, 'task-stroop', 'task-stroop_anova.csv')
        stroop_in = pd.read_csv(stroop_path) if os.path.isfile(stroop_path) else pd.DataFrame(  # no Stroop in the MRI cohort
            columns=['subject', 'session1_incongruent', 'session1_congruent', 'session2_incongruent', 'session2_congruent'])
        stroop = pd.DataFrame({'subject': stroop_in['subject'].astype(int),
                               'stroop_pre': (stroop_in['session1_incongruent'] - stroop_in['session1_congruent']) * 1000,
                               'stroop_post': (stroop_in['session2_incongruent'] - stroop_in['session2_congruent']) * 1000})
        match_in = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_trained_match.csv'))
        match = pd.DataFrame({'subject': match_in['subject'].astype(int),
                              'trained_match_pre': match_in['session1_match'] * 100,
                              'trained_match_post': match_in['session2_match'] * 100})
        wc = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'wordcounts.csv'), thousands=',')
        wc['words_k'] = pd.to_numeric(wc['words'].astype(str).str.replace(r'[,\s]', '', regex=True), errors='coerce') / 1000
        wc['subject'] = wc['participant_id'].str.replace('sub-', '').astype(int)

        for t in [cons, icon, stroop, match, wc[['subject', 'words_k']]]:
            df = df.merge(t, on='subject', how='left')
        df['group_c'] = np.where(df['group'] == 'preferred', 0.5, -0.5)
        df.to_csv(os.path.join(out_dir, 'qualia_cognitive_data.csv'), index=False)

        tasks = {'consistency': 'Consistency distance (lower = more consistent)',
                 'iconic_memory': 'Iconic memory accuracy (%)',
                 'stroop': 'Stroop effect (ms)',
                 'trained_match': 'Trained-color match (%)'}
        tasks = {t: lab for t, lab in tasks.items() if df['{}_post'.format(t)].notna().sum() >= 10}  # e.g. no Stroop in the MRI cohort
        qualia = {'vividness': 'main', 'PA_score': 'exploratory', 'words_k': 'reading amount'}  # predictors
        predictor_labels = {'vividness': 'Vividness', 'PA_score': 'PA score', 'words_k': 'Words read (k)'}

        ########## 1. RANK-BASED REGRESSIONS: rank(post) ~ rank(pre) + rank(qualia) + group ##########
        rows, fits = [], {}
        for q, role in qualia.items():
            for task in tasks:
                pre, post = '{}_pre'.format(task), '{}_post'.format(task)
                d = df.dropna(subset=[pre, post, q]).copy()
                for c in [pre, post, q]:
                    d['r_' + c] = d[c].rank()
                fit = smf.ols('r_{} ~ r_{} + r_{} + group_c'.format(post, pre, q), data=d).fit()
                # partial Spearman correlation: correlation of the ranks of qualia and post after removing pre and group
                X = np.column_stack([np.ones(len(d)), d['r_' + pre], d['group_c']])
                res_y = d['r_' + post] - X @ np.linalg.lstsq(X, d['r_' + post], rcond=None)[0]
                res_x = d['r_' + q] - X @ np.linalg.lstsq(X, d['r_' + q], rcond=None)[0]
                rows.append({'qualia': q, 'role': role, 'task': task, 'N': int(fit.nobs),
                             'rho_partial': np.corrcoef(res_x, res_y)[0, 1],
                             'b_rank': fit.params['r_' + q], 't': fit.tvalues['r_' + q], 'df': fit.df_resid,
                             'p': fit.pvalues['r_' + q], 'b_rank_pre': fit.params['r_' + pre], 'p_pre': fit.pvalues['r_' + pre],
                             'b_group': fit.params['group_c'], 'p_group': fit.pvalues['group_c'], 'R2': fit.rsquared})
                fits[(q, task)] = (res_x, res_y)
        reg = pd.DataFrame(rows)
        reg['p_fdr'] = multipletests(reg['p'], method='fdr_bh')[1]
        reg.to_csv(os.path.join(out_dir, 'qualia_cognitive_regressions.csv'), index=False)
        print('Rank-based regressions rank(post) ~ rank(pre) + rank(predictor) + group (FDR over {} tests):'.format(len(reg)))
        print(reg[['qualia', 'task', 'N', 'rho_partial', 't', 'df', 'p', 'p_fdr']].round(3).to_string(index=False))

        ########## 2. DESCRIPTIVE SPEARMAN MATRIX ##########
        variables = ['vividness', 'PA_score', 'words_k', 'consistency_pre', 'consistency_post',
                     'iconic_memory_pre', 'iconic_memory_post', 'stroop_pre', 'stroop_post', 'trained_match_pre', 'trained_match_post']
        labels = ['Vividness', 'PA score', 'Words read (k)', 'Consistency pre', 'Consistency post',
                  'Iconic memory pre', 'Iconic memory post', 'Stroop pre', 'Stroop post', 'Trained match pre', 'Trained match post']
        keep = [v for v in variables if df[v].notna().sum() >= 10]
        labels = [lab for v, lab in zip(variables, labels) if v in keep]
        variables = keep
        pairs = []
        for i, j in itertools.combinations(range(len(variables)), 2):
            d = df[[variables[i], variables[j]]].dropna()
            rho, p = stats.spearmanr(d[variables[i]], d[variables[j]])
            pairs.append({'var1': variables[i], 'var2': variables[j], 'N': len(d), 'rho': rho, 'p': p})
        corr = pd.DataFrame(pairs)
        corr['p_fdr'] = multipletests(corr['p'], method='fdr_bh')[1]
        corr.to_csv(os.path.join(out_dir, 'qualia_cognitive_correlations.csv'), index=False)

        n = len(variables)
        R = np.eye(n); P = np.zeros((n, n))
        for _, r in corr.iterrows():
            i, j = variables.index(r['var1']), variables.index(r['var2'])
            R[i, j] = R[j, i] = r['rho']; P[i, j] = P[j, i] = r['p_fdr']
        annot = np.empty((n, n), dtype=object)
        for i in range(n):
            for j in range(n):
                stars = ''.join('*' for t in [.05, .01, .001] if P[i, j] <= t) if i != j else ''
                annot[i, j] = '' if i == j else '{:.2f}{}'.format(R[i, j], stars)
        # lower triangle only: drop the empty first row and last column
        mask = np.triu(np.ones((n, n), dtype=bool))[1:, :-1]
        fig = plt.figure(figsize=(7.5, 6.5))
        ax = fig.add_subplot(111)
        sns.heatmap(R[1:, :-1], mask=mask, annot=annot[1:, :-1], fmt='', annot_kws={'size': 6}, vmin=-1, vmax=1, center=0,
                    cmap=sns.diverging_palette(20, 220, n=200), square=True,
                    xticklabels=labels[:-1], yticklabels=labels[1:], cbar_kws={'label': 'Spearman rho', 'shrink': 0.7}, ax=ax)
        ax.set_xticklabels(labels[:-1], rotation=45, horizontalalignment='right')
        ax.set_title('Spearman correlations, pairwise N (FDR: * <.05, ** <.01, *** <.001)')
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'qualia_cognitive_correlation_matrix.pdf'))

        ########## FIGURE: PARTIAL RANK PLOTS (ranks adjusted for pre and group) ##########
        fig = plt.figure(figsize=(3 * len(tasks), 3 * len(qualia)))
        for r_i, q in enumerate(qualia):
            for c_i, task in enumerate(tasks):
                res_x, res_y = fits[(q, task)]
                row = reg[(reg['qualia'] == q) & (reg['task'] == task)].iloc[0]
                ax = fig.add_subplot(len(qualia), len(tasks), r_i * len(tasks) + c_i + 1)
                ax.scatter(res_x, res_y, s=10, color='grey', alpha=0.6)
                slope = np.polyfit(res_x, res_y, 1)[0]
                xs = np.array([res_x.min(), res_x.max()])
                ax.plot(xs, slope * xs, color={'vividness': 'green', 'PA_score': 'purple', 'words_k': 'tab:blue'}[q], lw=1.5)
                ax.set_xlabel('{} rank (adjusted)'.format(predictor_labels[q]))
                ax.set_ylabel('{} post rank (adjusted)'.format(tasks[task].split(' (')[0]))
                ax.set_title('partial rho={:.2f}, p={:.3f}, p_FDR={:.3f}, N={}'.format(row['rho_partial'], row['p'], row['p_fdr'], row['N']), fontsize=7)
        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'qualia_cognitive_regressions.pdf'))
        print('success: correlate_variables')


    def split_by_qualia(self,):
        '''Exploratory (post hoc): median splits on vividness and PA score; data for half x group x session ANOVAs (JASP).

        Notes:
        ------
            Median split within this stream's participants with questionnaire data:
                vividness: high = above the median, low = at or below the median
                PA score:  high (less associator-like) = above the median, low = at or below the median
            Measures (pre = session 1, post = session 2):
                consistency: CIELUV distance, average of trained and untrained letters (lower = more consistent)
                iconic memory: accuracy (%), average of trained and untrained letters
                Stroop effect: incongruent - congruent RT (ms), behavioral cohort only
                trained-color match rate (%, trained letters, consistency_trained_match())
            Statistics are run in JASP: mixed ANOVA per measure and split,
                between: <score>_half (high/low) x group (preferred/yoked); within: session (pre/post).
            Balance check: preferred/yoked per half (Fisher's exact test).
            Outputs in task-questionnaires/:
                qualia_split_data.csv (one row per participant: halves, group, pre/post per measure; JASP input)
                qualia_split_balance.csv (median, N per half and group)
            Figures (Stroop: median and IQR because of one extreme participant; others: mean and SEM; N per panel):
                figures/qualia_split_prepost.pdf: pre/post per half, separate panels for preferred and yoked
                figures/qualia_split_effects.pdf: level (mean of pre and post) and change (post - pre) per half x group,
                                                   with individual participants (the half main effect and half x session interaction)
        '''
        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')

        ########## PARTICIPANT TABLE AND SPLITS ##########
        df = pd.read_csv(os.path.join(out_dir, 'participants_qualia.csv'))
        df['subject'] = df['participant_id'].str.replace('sub-', '').astype(int)
        df = df.dropna(subset=['vividness', 'PA_score'])[['subject', 'participant_id', 'group', 'vividness', 'PA_score']]

        splits = {'vividness': 'Vividness', 'PA_score': 'PA score'}
        balance = []
        for score in splits:
            med = df[score].median()
            df['{}_half'.format(score)] = np.where(df[score] > med, 'high', 'low')
            tab = pd.crosstab(df['{}_half'.format(score)], df['group']).reindex(index=['high', 'low'], columns=['preferred', 'yoked'], fill_value=0)
            balance.append({'split': score, 'median': med,
                            'high_preferred': int(tab.loc['high', 'preferred']), 'high_yoked': int(tab.loc['high', 'yoked']),
                            'low_preferred': int(tab.loc['low', 'preferred']), 'low_yoked': int(tab.loc['low', 'yoked']),
                            'p_fisher_group': stats.fisher_exact(tab.values)[1]})
        balance = pd.DataFrame(balance)
        balance.to_csv(os.path.join(out_dir, 'qualia_split_balance.csv'), index=False)
        print('Median splits (low = at or below the median):')
        print(balance.round(3).to_string(index=False))

        ########## MEASURES: PRE AND POST ##########
        def average_letters(path, name, scale=1.0):
            t = pd.read_csv(path)
            return pd.DataFrame({'subject': t['subject'].astype(int),
                                 name + '_pre': t[['session1_trained', 'session1_untrained']].mean(axis=1, skipna=False) * scale,
                                 name + '_post': t[['session2_trained', 'session2_untrained']].mean(axis=1, skipna=False) * scale})

        cons = average_letters(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_anova.csv'), 'consistency')
        icon = average_letters(os.path.join(self.behav_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv'), 'iconic_memory', scale=100)
        stroop_path = os.path.join(self.behav_dir, 'task-stroop', 'task-stroop_anova.csv')
        stroop_in = pd.read_csv(stroop_path) if os.path.isfile(stroop_path) else pd.DataFrame(  # no Stroop in the MRI cohort
            columns=['subject', 'session1_incongruent', 'session1_congruent', 'session2_incongruent', 'session2_congruent'])
        stroop = pd.DataFrame({'subject': stroop_in['subject'].astype(int),
                               'stroop_effect_pre': (stroop_in['session1_incongruent'] - stroop_in['session1_congruent']) * 1000,
                               'stroop_effect_post': (stroop_in['session2_incongruent'] - stroop_in['session2_congruent']) * 1000})
        match_in = pd.read_csv(os.path.join(self.behav_dir, 'task-consistency', 'task-consistency_trained_match.csv'))
        match = pd.DataFrame({'subject': match_in['subject'].astype(int),
                              'trained_match_pre': match_in['session1_match'] * 100,
                              'trained_match_post': match_in['session2_match'] * 100})
        for t in [cons, icon, stroop, match]:
            df = df.merge(t, on='subject', how='left')
        df.to_csv(os.path.join(out_dir, 'qualia_split_data.csv'), index=False)

        measures = {'consistency': 'Consistency (distance)',
                    'iconic_memory': 'Iconic memory (%)',
                    'stroop_effect': 'Stroop effect (ms)',
                    'trained_match': 'Trained-color match (%)'}
        measures = {m: lab for m, lab in measures.items() if df[m + '_post'].notna().sum() >= 10}  # e.g. no Stroop in the MRI cohort

        ########## FIGURES ##########
        # Stroop: median and interquartile range (one extreme participant, sub-334), others: mean +/- SEM
        def center_and_error(v, m):
            v = np.asarray(v, dtype=float)
            if m == 'stroop_effect':
                q1, med, q3 = np.percentile(v, [25, 50, 75])
                return med, [[med - q1], [q3 - med]]
            return v.mean(), [[stats.sem(v)], [stats.sem(v)]]
        stat_label = lambda m: 'median, IQR' if m == 'stroop_effect' else 'mean, SEM'
        halves = {'high': 'tab:green', 'low': 'tab:gray'}
        groups = ['preferred', 'yoked']

        def complete(score, m, h, g):
            sel = (df['{}_half'.format(score)] == h) & (df['group'] == g)
            return df[sel][[m + '_pre', m + '_post']].dropna()

        # A: pre/post per half, separate panels for preferred and yoked
        fig, axes = plt.subplots(len(splits), 2 * len(measures), figsize=(1.7 * 2 * len(measures), 2.6 * len(splits)))
        for r_i, score in enumerate(splits):
            for c_i, m in enumerate(measures):
                pair = axes[r_i, 2 * c_i: 2 * c_i + 2]
                for k, g in enumerate(groups):
                    ax = pair[k]
                    ns = []
                    for j, (h, color) in enumerate(halves.items()):
                        w = complete(score, m, h, g)
                        ns.append(len(w))
                        pts = [center_and_error(w[col], m) for col in [m + '_pre', m + '_post']]
                        x = np.array([0, 1]) + (j - 0.5) * 0.06
                        ax.plot(x, [p[0] for p in pts], color=color, marker='o', ms=3, label='{} {}'.format(h, splits[score]))
                        for xi, (c, e) in zip(x, pts):
                            ax.errorbar(xi, c, yerr=e, color=color, lw=1)
                    ax.set_title('{}\n{} (N high={}, low={})'.format(measures[m], g, ns[0], ns[1]), fontsize=6)
                    ax.set_xticks([0, 1])
                    ax.set_xticklabels(['Pre', 'Post'])
                    ax.set_xlim([-0.4, 1.4])
                    ax.ticklabel_format(axis='y', style='plain', useOffset=False)
                    if k == 1:
                        ax.tick_params(labelleft=False)
                lims = [min(p.get_ylim()[0] for p in pair), max(p.get_ylim()[1] for p in pair)]
                for p in pair:
                    p.set_ylim(lims)
                pair[0].set_ylabel(stat_label(m), fontsize=6)
            axes[r_i, -1].legend(frameon=False, fontsize=6, loc='center left', bbox_to_anchor=(1.0, 0.5))
        sns.despine(offset=5)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'qualia_split_prepost.pdf'), bbox_inches='tight')

        # B: ANOVA effects: level (mean of pre and post) and change (post - pre) per half x group, with individual participants
        rng = np.random.default_rng(1)
        cells = [(h, g) for g in groups for h in halves]          # high/low within preferred, then yoked
        xpos = [0, 1, 2.5, 3.5]
        fig, axes = plt.subplots(len(splits), 2 * len(measures), figsize=(1.9 * 2 * len(measures), 2.6 * len(splits)))
        for r_i, score in enumerate(splits):
            for c_i, m in enumerate(measures):
                for k, (effect, label) in enumerate([('level', 'Level (mean of pre, post)'), ('change', 'Change (post - pre)')]):
                    ax = axes[r_i, 2 * c_i + k]
                    values = {}
                    for h, g in cells:
                        w = complete(score, m, h, g)
                        values[(h, g)] = (w[m + '_pre'] + w[m + '_post']) / 2 if effect == 'level' else w[m + '_post'] - w[m + '_pre']
                    # Stroop: y-axis limited to the 2nd-98th percentile; points beyond are drawn at the edge as triangles
                    allv = pd.concat(values.values())
                    lo, hi = (np.percentile(allv, [2, 98]) if m == 'stroop_effect' else (allv.min(), allv.max()))
                    pad = 0.08 * (hi - lo)
                    lo, hi = lo - pad, hi + pad
                    for x, cell in zip(xpos, cells):
                        v = values[cell]
                        jit = x + rng.uniform(-0.18, 0.18, len(v))
                        inside = (v >= lo) & (v <= hi)
                        ax.scatter(jit[inside.values], v[inside], s=4, color=halves[cell[0]], alpha=0.35, lw=0)
                        ax.scatter(jit[~inside.values], np.clip(v[~inside], lo, hi), s=10, marker='^', color=halves[cell[0]], lw=0)
                        c, e = center_and_error(v, m)
                        ax.errorbar(x, c, yerr=e, color='k', marker='o', ms=3, lw=1, zorder=3)
                    ax.set_ylim([lo, hi])
                    if effect == 'change':
                        ax.axhline(0, color='k', lw=0.5, ls=':')
                    ax.set_xticks(xpos)
                    ax.set_xticklabels(['high', 'low', 'high', 'low'], fontsize=5)
                    ax.set_xlabel('preferred        yoked', fontsize=6)
                    ax.set_title('{}\n{}'.format(measures[m], label), fontsize=6)
                    ax.ticklabel_format(axis='y', style='plain', useOffset=False)
                    if k == 0:
                        ax.set_ylabel('{} split ({})'.format(splits[score], stat_label(m)), fontsize=6)
        sns.despine(offset=5)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'qualia_split_effects.pdf'), bbox_inches='tight')
        print('success: split_by_qualia')


    def define_group_level_rois(self,):
        """Define the group-level ROIs based on the functional localizer higher-level analysis.

        Notes:
            Group-level: runs once (moved from letter_color_first_level.py).
            Input: the group localizer FEATs in higher_level/ (task-letters_symbols-letters.gfeat, task-colors.gfeat).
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
                thresh_img = os.path.join(self.higher_level_dir, '{}.gfeat'.format(gfeats[t]), 'cope1.feat', 'thresh_zstat1.nii.gz')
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
        

    def extract_voxels_rsa_letters(self, task='rsa'):
        """Extract the zstats from the masked voxels for each letter in the oddball task for all participants.
        
        Notes:
            Outputs a dataframe with all letters per subject as rows and voxel values as columns. Letter-color pairs included as separate column.
            For SVM, extract zstats.
        """        
        
        roi = 'roi-colors_top200voxels'
        stat = 'zstat'
        
        df_out = pd.DataFrame() # output tstat dataframe for all subjects
        for session in ['ses-mri01', 'ses-mri02']:
            for subject in self.get_mri_sample()['participant_id']:
                # where is the mask?
                mask_path = os.path.join(self.first_level_dir, 'task-rsa', subject, '{}_masks'.format(subject), '{}_{}.nii.gz'.format(subject, roi))
                mask_data = np.array(nib.load(mask_path).get_fdata(),dtype=bool) # boolean mask
                # path to first level feat directory
                this_path = os.path.join(self.first_level_dir, 'task-rsa', subject, '{}_{}_task-rsa_letters.feat'.format(subject, session), 'stats')
            
                # 52 EVs alphabet in black, then alphabet in color
                for ev in np.arange(1,53):
                    bold = os.path.join(this_path, '{}{}.nii.gz'.format(stat, ev)) 
                    # statistic
                    nii = nib.load(bold).get_fdata()[mask_data] # flattens
                    # temporary DF for concatenation
                    columns1 = ['subject', 'session', 'ev', 'condition', 'stat']
                    columns2 = [f'voxel_{i}' for i in range(len(nii))]
                    columns1.extend(columns2) # extends in place
                    
                    this_df = pd.DataFrame(columns = columns1)
                    
                    # columns
                    this_df.loc[0, 'subject']   = subject
                    this_df.loc[0, 'session']   = session
                    this_df.loc[0, 'ev']        = ev
                    this_df.loc[0, 'condition'] = self.ev_labels[ev-1]
                    this_df.loc[0, 'stat']      = stat
                    this_df.loc[0, columns2]    = nii

                    # concat data frames
                    df_out = pd.concat([df_out,this_df],axis=0)
                            
        df_out.to_csv(os.path.join(self.higher_level_dir, 'extract_voxels_rsa_letters_{}_{}.csv'.format(roi, stat)))
        print('success: extract_voxels_rsa_letters')
        
    
    def extract_whole_brain_rsa_letters(self, task='rsa'):
        """Extract the zstats from the WHOLE BRAIN for each letter in the oddball task for all participants.
        
        Notes:
            Outputs a dataframe with all letters per subject as rows and voxel values as columns. Letter-color pairs included as separate column.
            For SVM, extract zstats.
        """        
        
        # write unix commands to job to run in parallel
        machine_dir = os.path.join(self.higher_level_dir, 'machine_learning')
        if not os.path.isdir(machine_dir):
            os.mkdir(machine_dir)
        
        # roi = 'harvardoxford_MNI152NlLin6Asym_2mm'
        stat = 'zstat'
        # make sure to use the same brain mask used in transform_mni_atlas_space.flatten_labels_harvard_oxford.py
        brain_mask_path = os.path.join(self.mask_dir, 'harvardoxford_MNI152NlLin6Asym_2mm', 'HarvardOxford-{}-maxprob-thr0-2mm.nii.gz'.format('sub'))
        mask_data = np.array(nib.load(brain_mask_path).get_fdata(), dtype=bool) # binary mask

        
        for subject in self.get_mri_sample()['participant_id']:
            df_out = pd.DataFrame() # output tstat dataframe for each subject because of size of dataframe
            
            for session in ['ses-mri01', 'ses-mri02']:
            
                print(subject)
                # path to first level feat directory
                this_path = os.path.join(self.first_level_dir, 'task-rsa', subject, '{}_{}_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat'.format(subject, session), 'stats')
            
                # 52 EVs alphabet in black, then alphabet in color
                for ev in np.arange(1,53):

                    bold = os.path.join(this_path, '{}{}.nii.gz'.format(stat, ev)) 
                    # statistic
                    nii = nib.load(bold).get_fdata()[mask_data] # flattens

                    # temporary DF for concatenation
                    columns1 = ['subject', 'session', 'ev', 'condition', 'stat']
                    columns2 = [f'voxel_{i}' for i in range(len(nii))]
                    columns1.extend(columns2) # extends in place
                    
                    this_df = pd.DataFrame(columns = columns1)
                    
                    # columns
                    this_df.loc[0, 'subject']   = subject
                    this_df.loc[0, 'session']   = session
                    this_df.loc[0, 'ev']        = ev
                    this_df.loc[0, 'condition'] = self.ev_labels[ev-1]
                    this_df.loc[0, 'stat']      = stat
                    this_df.loc[0, columns2]    = nii

                    # concat data frames
                    df_out = pd.concat([df_out,this_df],axis=0)
                    print(ev)
            df_out.to_csv(os.path.join(machine_dir, '{}_extract_voxels_rsa_letters_{}_{}.csv'.format(subject, 'harvardoxford_MNI152NlLin6Asym_2mm', stat)), index=False)        
        print('success: extract_whole_brain_rsa_letters')
        
        
    def add_letter_conditions_whole_brain_rsa_letters(self, ):
        """Matches the flattened whole brain data to the letter conditions per subject.
        
        Notes:
            Output overwrites the original dataframe with additional columns.
        """        
        ###################################       
        # Put letter conditions, group info into dataframe
        stat = 'zstat'
        machine_dir = os.path.join(self.higher_level_dir, 'machine_learning')
                
        for subject in self.get_mri_sample()['participant_id']:
            
            # load flattened mri data
            df = pd.read_csv(os.path.join(machine_dir, '{}_extract_voxels_rsa_letters_{}_{}.csv'.format(subject, 'harvardoxford_MNI152NlLin6Asym_2mm', stat)))
            df = df.loc[:, ~df.columns.str.contains('^Unnamed')]
            if 'color_name' in df.columns.values: # already processed
                pass
            else:
                df.drop('stat', axis=1, inplace=True)
                # Extract the letter and color condition from the condition column (e.g., "a_black" -> "a")
                df["letter"] = df["condition"].str.split("_").str[0]
                df["trial_type_color"] = df["condition"].str.split("_").str[1]
            
                # load rsa logfiles per session and concantenate (only load 1 session as stimuli were identical)
                letters = pd.read_csv(os.path.join(self.first_level_dir, 'task-rsa', subject, '{}_{}_task-rsa_run-concat_events.tsv'.format(subject, 'ses-mri01')) , sep='\t')
                letters = letters.loc[:, ~letters.columns.str.contains('^Unnamed')]

                # get columns of interest and only unique values (black and color alwasy the same for each letter per subject)
                letters_subset = letters[['letter', 'trial_type_color', 'trial_type_letter', 'color_name']].drop_duplicates()
            
                # Merge on letter + black/color
                merged = df.merge(letters_subset, on=['letter', 'trial_type_color'], how='left')
            
                # add column for group
                merged['group'] = np.where(merged['subject'].str.extract(r'(\d+)').astype(int)[0] < 200, 1, 2)
                # move meaningful columns to front
                cols_to_move = ['group', 'subject', 'session', 'ev', 'condition', 'letter', 'trial_type_letter', 'trial_type_color', 'color_name']
                new_order = cols_to_move + [col for col in merged.columns if col not in cols_to_move]
                merged = merged[new_order]
                                                
                print(merged.shape)
                merged.head()       
                merged.to_csv(os.path.join(machine_dir, '{}_extract_voxels_rsa_letters_{}_{}.csv'.format(subject, 'harvardoxford_MNI152NlLin6Asym_2mm', stat)), index=False)
                print(subject)
            
        print('success: add_letter_conditions_whole_brain_rsa_letters')