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

from IPython import embed as shell # for Oly's debugging only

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
    def __init__(self, subjects, analysis_dir, bids_dir, deriv_dir, mask_dir, template_dir, TR):        
        self.subjects       = subjects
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

        if not os.path.isdir(os.path.join(self.higher_level_dir, 'task-questionnaires')):
            os.mkdir(os.path.join(self.higher_level_dir, 'task-questionnaires'))
        if not os.path.isdir(os.path.join(self.higher_level_dir, 'task-iconic_memory')):
            os.mkdir(os.path.join(self.higher_level_dir, 'task-iconic_memory'))
        if not os.path.isdir(os.path.join(self.higher_level_dir, 'task-consistency')):
            os.mkdir(os.path.join(self.higher_level_dir, 'task-consistency'))
        if not os.path.isdir(os.path.join(self.higher_level_dir, 'task-choose_pairs')):
            os.mkdir(os.path.join(self.higher_level_dir, 'task-choose_pairs'))
        if not os.path.isdir(os.path.join(self.higher_level_dir, 'task-stroop')):
            os.mkdir(os.path.join(self.higher_level_dir, 'task-stroop'))
            
        self.figure_dir =  os.path.join(self.higher_level_dir, 'figures')
        if not os.path.isdir(self.figure_dir):
            os.mkdir(self.figure_dir)
        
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
    
        
    def word_counts_exclusion(self, count_col='words', thresholds=(100000, 75000, 50000, 25000)):
        '''Plot word counts per group and mark whether participants meet reading thresholds.

        Notes:
            All four participant series pooled; boxplots per group (preferred vs. yoked).
            Reading amount is used as a covariate for training effects, not for exclusion.
            Adds columns meets_100k, meets_75k, meets_50k, meets_25k (missing word count -> empty).
            Saves figure: figures/word_counts_boxplot.pdf
            Saves table:  higher_level/task-questionnaires/word_counts_thresholds.csv
        '''
        wc = pd.read_csv(os.path.join(self.bids_dir, 'phenotype', 'wordcounts.csv'))
        wc[count_col] = pd.to_numeric(wc[count_col].astype(str).str.replace(r'[,\s]', '', regex=True), errors='coerce')
        df = self.subjects[['participant_id', 'mri_cohort', 'group']].merge(wc, on='participant_id', how='left')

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
        ax.set_title('Filled = MRI, open = behavioral')

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir, 'word_counts_boxplot.pdf'))

        ########## SAVE + SUMMARY ##########
        df.to_csv(os.path.join(self.higher_level_dir, 'task-questionnaires', 'word_counts_thresholds.csv'), index=False)
        meets_cols = ['meets_{}k'.format(t // 1000) for t in thresholds]
        print('Participants NOT meeting each threshold (all / MRI only):')
        for col in meets_cols:
            print('  {}: {} / {}'.format(col, int((df[col] == False).sum()),
                                         int(((df[col] == False) & (df['mri_cohort'] == 1)).sum())))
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
        subjects = self.subjects[self.subjects['mri_cohort'] == '1']['participant_id']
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
        
        
    def dataframe_qualia(self,):    
        # calculate the PA score from the Reading Questionnaire
        # see PAscoring 2020.xls for details
        # PA score = projector - associator
        
        flip_scores = ['7', '15', '5', '6', '8', '16'] # flip the response direction of the Likert scale from 5 to 1 for these questions
        # associator = ['7', '15', '5', '6', '8', '16', '10', '3', '14', '12', '18', '1'] # include the "not" questions
        # projector = ['7', '15', '5', '6', '8', '16', '17', '2', '9', '11', '4', '13']
        
        ## use original scoring:
        associator = [ '10', '3', '14', '12', '18', '1']
        projector = ['17', '2', '9', '11', '4', '13']

        DF = pd.read_csv(os.path.join(self.higher_level_dir, 'task-questionnaires', 'participants_qualia.tsv'))
        DF = DF.loc[:, ~DF.columns.str.contains('^Unnamed')] # remove all unnamed columns
        
        DF2 = DF.copy()
        # DF2[flip_scores] = np.max(DF[flip_scores]) + 1 - DF[flip_scores] # flip the likert scale
        
        DF2['associator'] = np.mean(DF[associator],axis=1)
        DF2['projector'] = np.mean(DF[projector],axis=1)
        DF['PA_score'] = DF2['projector'] - DF2['associator']
        
        ########## ADD COLUMN FOR GROUP ##########
        group = [
            # updating
            (DF['subject'] < 400), # group 1 300s
            (DF['subject'] >= 400) # group 2 400s
            ]
        values = [1,2]
        DF['group'] = np.select(group, values)
        
        DF.to_csv(os.path.join(self.higher_level_dir, 'task-questionnaires','participants_qualia.tsv'), sep='\t')
        print('success: dataframe_qualia')
    
    
    def plot_qualia(self,):
        # plots histograms of the PA scores, whole sample and per group
        # plots means of the PA scores, whole sample and per group
        
        ######### HISTOGRAM #########
        DF = pd.read_csv(os.path.join(self.higher_level_dir, 'task-questionnaires', 'participants_qualia.tsv'), sep='\t')
        DF.dropna(inplace=True)
        fig = plt.figure(figsize=(6,4))
        
        ######### whole sample #########
        ax = fig.add_subplot(231) 
        PA = np.array(DF['PA_score'])
        ax.hist(PA,bins=10,rwidth=2)
        ax.set_xlabel('PA score')
        ax.set_ylabel('Frequency')
        ax.set_title('N={}'.format(len(PA)))
        # ax.axvline(0, lw=1, alpha=0.3, color = 'k') # Add vertical line at t=0
        ax.set_xlim([-1.5,1.5]) # centered around 0
        ax.set_ylim([0,20]) # centered around 0
        
        ######### group 1 #########
        ax = fig.add_subplot(232) 
        PA1 = np.array(DF[DF['group'] == 1]['PA_score'])
        
        n,bins,patches = ax.hist(PA1,bins=10,rwidth=2)
        
        ax.set_xlabel('PA score')
        ax.set_ylabel('Frequency')
        ax.set_title('Group 1 N={}'.format(len(PA1)))
        # ax.axvline(0, lw=1, alpha=0.3, color = 'k') # Add vertical line at t=0
        ax.set_xlim([-1.5,1.5]) # centered around 0
        ax.set_ylim([0,20]) # centered around 0
        
        ######### group 2 #########
        ax = fig.add_subplot(233) 
        PA2 = np.array(DF[DF['group'] == 2]['PA_score'])
        # make sure to use the same bins as group 1
        ax.hist(PA2,bins=bins,rwidth=2)
        
        ax.set_xlabel('PA score')
        ax.set_ylabel('Frequency')
        ax.set_title('Group 2 N={}'.format(len(PA2)))
        # ax.axvline(0, lw=1, alpha=0.3, color = 'k') # Add vertical line at t=0
        ax.set_xlim([-1.5,1.5]) # centered around 0
        ax.set_ylim([0,20]) # centered around 0
        
        ######### MEANS #########
        ax = fig.add_subplot(234) 

        xlabels = ['All','Group 1','Group2']
        means = [np.mean(PA),np.mean(PA1),np.mean(PA2)]
        sems = [stats.sem(PA),stats.sem(PA1),stats.sem(PA2)]
        xind = np.arange(len(means))

        ax.bar(xind, means, yerr=sems, color='green',alpha=0.5)
        
        ax.set_xticklabels(xlabels)
        ax.set_ylabel('PA score')
        # stats.ttest_ind(PA1,PA2)
        
        ## whole figure
        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir,'histogram_PA_scores.pdf'))
        print('success: plot_qualia')
        
        
    def dataframe_choose_pairs(self,):
        # put all of group 1 and group 2's color choices together in a single dataframe
        DFOUT = pd.DataFrame()
        for s,subject in enumerate(self.subjects):
            if int(subject) < 400: # group 1 get colors file
                this_df = pd.read_csv(os.path.join(self.deriv_dir,'sub-{}'.format(subject),'sub-{}_colors.tsv'.format(subject)),sep='\t')
            else: # group 2 get preference file
                files = [f for f in os.listdir(os.path.join(self.deriv_dir, 'sub-{}'.format(subject), 'ses-01', 'behav')) if 'prefs' in f]
                if len(files) == 1:
                    this_df_path = os.path.join(self.deriv_dir, 'sub-{}'.format(subject), 'ses-01', 'behav', files[0])
                else:
                    print("Error check Preference logfiles sub-{}".format(subject))
                this_df = pd.read_csv(this_df_path, sep='\t')
            this_df = this_df.loc[:, ~this_df.columns.str.contains('^Unnamed')] # remove all unnamed columns
            DFOUT = pd.concat([DFOUT,this_df],axis=0) #concant on rows\
        
        ########## ADD COLUMN FOR GROUP ##########
        group = [
            # updating
            (DFOUT['subject'] < 400), # group 1
            (DFOUT['subject'] >= 400) # group 2
            ]
        values = [1,2]
        DFOUT['group'] = np.select(group, values)
        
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
        DFOUT['hex_codes'] = np.select(rgb_codes, hex_codes)
        DFOUT['color_name'] = np.select(rgb_codes, color_names)
        
        DFOUT.to_csv(os.path.join(self.higher_level_dir,'task-choose_pairs','task-choose_pairs_subjects.tsv'),sep='\t')
        print('success: dataframe_choose_pairs')
        
        
    def plot_choose_pairs(self,):
        # pie charts for frequency of letter-color pairs
        # group by letter and group1 vs. group2 (preference)
        DF = pd.read_csv(os.path.join(self.higher_level_dir, 'task-choose_pairs', 'task-choose_pairs_subjects.tsv'),sep='\t')
        DF = DF.loc[:, ~DF.columns.str.contains('^Unnamed')] # remove all unnamed columns
        
        G = pd.DataFrame(DF.groupby(['letter','group','hex_codes','color_name'])['subject'].count())
        G.reset_index(inplace=True)

        fig = plt.figure(figsize=(24,12))
        # loop through letters for each group
        counter = 1 # subplots
        ########## group 1 ##########
        for letter_set in self.letter_sets_lower:
            G1 = G[G['group']==1]
    
            for L in letter_set:
                ax = fig.add_subplot(5,13,counter)
                G1L = G1[G1['letter']==L]
                ax.pie(np.array(G1L['subject']),startangle=90, colors=np.array(G1L['hex_codes']))
                ax.set_title('Group 1, {}'.format(L))
                counter += 1
        
        ########## group 2 ##########
            G2 = G[G['group']==2]
            for L in letter_set:
                ax = fig.add_subplot(5,13,counter) # shift over and down
                G2L = G2[G2['letter']==L]
                ax.pie(np.array(G2L['subject']),startangle=90, colors=np.array(G2L['hex_codes']))
                ax.set_title('Group 2, {}'.format(L))
                counter += 1
        # last subplot show all colors
        ax = fig.add_subplot(5,13,counter) 
        all_colors = np.unique(np.array(G2L['hex_codes']))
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
        ''' 
        
        dfout = pd.DataFrame()
        for s, subject in enumerate(self.subjects):
            for ss, session in enumerate(self.sessions):
                files = [f for f in os.listdir(os.path.join(self.deriv_dir, 'sub-{}'.format(subject), session, 'behav')) if 'task-iconic_behav' in f]
                if len(files) == 1:
                    this_df_path = os.path.join(self.deriv_dir, 'sub-{}'.format(subject), session, 'behav', files[0])
                else:
                    print("Error check Iconic Memory logfiles:  sub-{}".format(subject))
                this_df = pd.read_csv(this_df_path, dtype={'subject':np.int32, 'session':np.int32, 'letter_set':np.int32, 'trained':np.int32, 'trial_number':np.int32,
                'block_trial_number':np.int32,'target_position':np.int32,'correct':np.int32},sep='\t')
                
                dfout = pd.concat([dfout,this_df],axis=0) #concant on rows
        dfout = dfout.loc[:, ~dfout.columns.str.contains('^Unnamed')] # remove all unnamed columns
        
        ########## COUNT MISSING TRIALS PER SUBJECT ##########
        missing = dfout.groupby(['subject', 'session']).count().rsub(dfout.groupby(['subject', 'session']).size(), axis=0)['RT']
        missing = pd.DataFrame(missing)
        missing.to_csv(os.path.join(self.higher_level_dir, 'task-iconic_memory', 'task-iconic_memory_missing.csv'))
        
        ########## DROP MISSING TRIALS ##########
        dfout.dropna(subset=['RT'],inplace=True)
    
        ########## ADD COLUMN FOR GROUP ##########
        group = [
            # updating
            (dfout['subject'] < 400), # group 1
            (dfout['subject'] >= 400) # group 2
            ]
        values = [1,2]
        dfout['group'] = np.select(group, values)

        # resave log file with new columns in higher_level folder
        dfout.to_csv(os.path.join(self.higher_level_dir, 'task-iconic_memory', 'task-iconic_memory_subjects.csv'))
        print('success: dataframe_subjects_iconic_memory')
      
      
    def dataframe_anova_iconic_memory(self,):
        ''' Create dataframe for JASP input: mixed ANOVA.
        
        Notes:
        ------
            Group (1 vs. 2), session (1 vs. 2), letter condition (trained vs. untrained)
            Columns: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained
        ''' 
        
        dfin = pd.read_csv(os.path.join(self.higher_level_dir, 'task-iconic_memory', 'task-iconic_memory_subjects.csv'))
        
        # groupby
        g = dfin.groupby(['group','session','trained','subject'])['correct'].mean()
        # unstack: subjects as rows, cols = session x letter condition and group membership
        g0 = g.unstack(level=1)
        g1 = g0.unstack(level=1)
        
        # drop first two rows and replace cols with: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained	
        g1.columns = g1.columns.droplevel()
        g1.columns = ['session1_untrained', 'session1_trained',	'session2_untrained', 'session2_trained']
        g1.to_csv(os.path.join(self.higher_level_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv'))
        print('success: dataframe_anova_iconic_memory')
    
    
    def plot_anova_iconic_memory(self,):
        ''' Plot the bar graphs for the 2x2 ANOVA (collapse over groups)
        
        Notes:
        ------
            Drop subject 435 - only responded on 1 trial in ses-01.
        
        ''' 
        
        df = pd.read_csv(os.path.join(self.higher_level_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv'))
        ### drop subject 435
        df = df[df['subject'] != 435]
        
        df = df.multiply(100) # for percentage
    
        labels = ['Pre', 'Post']
        untrained_means = [df.mean()[2], df.mean()[4]]
        trained_means = [df.mean()[3], df.mean()[5]]
            
        untrained_sems = [stats.sem(df)[2], stats.sem(df)[4]]
        trained_sems = [stats.sem(df)[3], stats.sem(df)[5]]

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
            Converts RGB to CIELUV space (save as separate data frame in higher_level/consistency directory)
        ''' 
        ################################################################################################
        # converts RGB to CIELUV space (save as separate data frame in higher_level/consistency directory)
        dfout = pd.DataFrame() 
        for s,subject in enumerate(self.subjects):
            # check if missing file either session
            for ss, session in enumerate(self.sessions):
                print(subject)
                print(session)
                
                files = [f for f in os.listdir(os.path.join(self.deriv_dir, 'sub-{}'.format(subject), session, 'behav')) if 'task-consistency' in f]
                if len(files) == 1:
                    this_df_path = os.path.join(self.deriv_dir, 'sub-{}'.format(subject), session, 'behav', files[0])
                else:
                    print("Error check Consistency logfiles:  sub-{}".format(subject))
                    
                this_df_path = os.path.join(this_df_path)

                try: # have for comma vs. tab separated
                    this_df = pd.read_csv(this_df_path,header=0)
                except:
                    this_df = pd.read_csv(this_df_path,header=0,sep='\t')
                if len(this_df.columns.values) < 2:
                    this_df = pd.read_csv(this_df_path,header=0,sep='\t')
                    
                ########## DROP MISSING LETTERS ##########
                this_df.dropna(subset=['hex'],inplace=True)
                ########## COLOR CONVERSION ##########
                
                this_df[['r', 'g', 'b']] = this_df[['r', 'g', 'b']] / 255.0
                rgb = this_df[['r', 'g', 'b']].values   # shape (n, 3)
                
                luv = rgb2luv(rgb.reshape(-1,1,3)).reshape(-1,3)
                
                this_df['L'] = luv[:,0] # store as separate columns
                this_df['U'] = luv[:,0] # store as separate columns
                this_df['V'] = luv[:,0] # store as separate columns
                this_df['session'] = np.repeat(ss+1, len(this_df))
                this_df = this_df.loc[:, ~this_df.columns.str.contains('^Unnamed')] # remove all unnamed columns
                
                ########## ADD COLUMN FOR GROUP ##########
                group = [
                    # updating
                    (this_df['subject'] < 400), # group 1
                    (this_df['subject'] >= 400) # group 2
                    ]
                values = [1,2]
                this_df['group'] = np.select(group, values)
                
                dfout = pd.concat([dfout,this_df[['subject','session','group','choice','letter','hex','rgb','L','U','V']]],axis=0) #concant on rows
            dfout.to_csv(os.path.join(self.higher_level_dir,'task-consistency','task-consistency_cieluv_subjects.csv')) # save
        print('success: dataframe_subjects_cieluv')
        
        
    def dataframe_subjects_consistency(self,):        
        ''' Calculate Euclidean distance between choice 1 and 2 for each letter, session, subject. 
        
        Notes:
        ------
            Save dataframe higher_level/consistency directory)
            Adds column for group membership
        ''' 

        choices = pd.read_csv(os.path.join(self.higher_level_dir,'task-consistency','task-consistency_cieluv_subjects.tsv'),sep='\t') # save
        dfout = pd.DataFrame(columns=['subject','session','group','letter','trained','distance']) 
        counter = 0
        for s,subject in enumerate(np.unique(choices['subject'])):         
            
            # load colors file to match letters to training conditions
            this_colors = pd.read_csv(os.path.join(self.deriv_dir,'sub-{}'.format(subject),'sub-{}_colors.tsv'.format(subject)),sep='\t')
               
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
                        dfout.to_csv(os.path.join(self.higher_level_dir,'task-consistency','task-consistency_cieluv_letters.csv'))
                        counter += 1        
        print('success: dataframe_subjects_consistency')
    
    
    def dataframe_anova_consistency(self,):
        ''' Create dataframe for JASP input: mixed ANOVA
        
        Notes:
        ------ 
            Group (1 vs. 2), session (1 vs. 2), letter condition (trained vs. untrained)
        ''' 
        
        dfin = pd.read_csv(os.path.join(self.higher_level_dir, 'task-consistency', 'task-consistency_cieluv_letters.csv'))
        
        # groupby
        g = dfin.groupby(['group', 'session', 'trained', 'subject'])['distance'].mean()
        # unstack: subjects as rows, cols = session x letter condition and group membership
        g0 = g.unstack(level=1)
        g1 = g0.unstack(level=1)
        
        # drop first two rows and replace cols with: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained	
        g1.columns = g1.columns.droplevel()
        g1.columns = ['session1_untrained', 'session1_trained',	'session2_untrained', 'session2_trained']
        
        g1.to_csv(os.path.join(self.higher_level_dir,'task-consistency', 'task-consistency_anova.csv'))
        print('success: dataframe_anova_consistency')
    
    
    def plot_anova_consistency(self,):
        # plot the bar graphs for the 2x2 ANOVA (collapse over groups)
        
        DF = pd.read_csv(os.path.join(self.higher_level_dir, 'task-consistency', 'task-consistency_anova.csv'))

        DF.dropna(inplace=True)
        
        labels = ['Pre', 'Post']
        untrained_means = [DF.mean()[2],DF.mean()[4]]
        trained_means = [DF.mean()[3],DF.mean()[5]]
            
        untrained_sems = [stats.sem(DF)[2],stats.sem(DF)[4]]
        trained_sems = [stats.sem(DF)[3],stats.sem(DF)[5]]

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
        
        
    def correlation_consistency_iconic_memory(self,):
        ''' Test the correlation in the letter conditions between consistency scores and iconic memory performance 
        
        Notes:
        ------
            Drop sub-435 who didn't respond on iconic memory test in ses-01
        ''' 
        
        IM = pd.read_csv(os.path.join(self.higher_level_dir, 'task-iconic_memory', 'task-iconic_memory_anova.csv') )
        CON = pd.read_csv(os.path.join(self.higher_level_dir, 'task-consistency', 'task-consistency_anova.csv'))
        
        ### drop subject 435
        IM = IM[IM['subject'] != 435]
        CON = CON[CON['subject'] != 435]
        
        
        # remove missing subjects        
        # missing = list(set(np.array(IM['subject'])).difference(np.array(CON['subject'])))
        # IM = IM[np.array(IM['subject'])!=missing]
        IM = IM.multiply(100) # for percentage 
        # CON = CON[np.array(CON['subject'])!=missing]
        #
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
        print('success: correlation_consistency_iconic_memory')
        

    def dataframe_subjects_stroop(self,):
        ''' Concantenates all behavioral logfiles of the stroop task
        
        Notes:
        ------
            Saves as large CSV file in higher_level/stroop directory
            Counts missing, then drops missings trials
            Adds column for group membership
        ''' 
        
        dfout = pd.DataFrame()
        for s, subject in enumerate(self.subjects):
            for ss, session in enumerate(self.sessions):
                files = [f for f in os.listdir(os.path.join(self.deriv_dir, 'sub-{}'.format(subject), session, 'behav')) if 'stroop' in f]
                if len(files) == 1:
                    this_df_path = os.path.join(self.deriv_dir, 'sub-{}'.format(subject), session, 'behav', files[0])
                else:
                    print("Error check Stroop logfiles:  sub-{}".format(subject))
                print(subject)
                print(session)
                try:
                    this_df = pd.read_csv(this_df_path, sep='\t')
                except:
                    continue
            
                dfout = pd.concat([dfout,this_df],axis=0) #concant on rows

        dfout = dfout.loc[:, ~dfout.columns.str.contains('^Unnamed')] # remove all unnamed columns
        
        ########## COUNT MISSING TRIALS PER SUBJECT ##########
        missing = dfout.groupby(['subject', 'session']).count().rsub(dfout.groupby(['subject', 'session']).size(), axis=0)['RT']
        missing = pd.DataFrame(missing)
        missing.to_csv(os.path.join(self.higher_level_dir,'task-stroop', 'task-stroop_missing.csv'))
        
        ########## DROP MISSING TRIALS ##########
        dfout.dropna(subset=['RT'],inplace=True)
    
        ########## ADD COLUMN FOR GROUP ##########
        group = [
            # updating
            (dfout['subject'] < 400), # group 1
            (dfout['subject'] >= 400) # group 2
            ]
        values = [1,2]
        dfout['group'] = np.select(group, values)

        # resave log file with new columns in higher_level folder
        dfout.to_csv(os.path.join(self.higher_level_dir,'task-stroop','task-stroop_subjects.csv'))
        print('success: dataframe_subjects_stroop')


    def dataframe_anova_stroop(self,):
        # create dataframe for JASP input: mixed ANOVA
        # group (1 vs. 2), session (1 vs. 2), letter condition (trained vs. untrained)
        # columns: 'session1_incongruent', 'session1_congruent',	'session2_incongruent', 'session2_congruent'
        
        dfin = pd.read_csv(os.path.join(self.higher_level_dir,'task-stroop','task-stroop_subjects.csv'))
        
        # groupby
        g = dfin.groupby(['group','session','congruent','subject'])['RT'].mean()
        # unstack: subjects as rows, cols = session x letter condition and group membership
        g = g.unstack(level=1)
        g1 = g0.unstack(level=1)
        
        # drop first two rows and replace cols with: ses-01_untrained	ses-01_trained	ses-02_untrained ses-02_trained	
        g1.columns = g1.columns.droplevel()
        g1.columns = ['session1_incongruent', 'session1_congruent',	'session2_incongruent', 'session2_congruent']
        g1.to_csv(os.path.join(self.higher_level_dir,'task-stroop','task-stroop_anova.csv'))
        print('success: dataframe_anova_stroop')
    

    def plot_anova_stroop(self,):
        # plot the bar graphs for the 2x2 ANOVA (collapse over groups)
        
        df = pd.read_csv(os.path.join(self.higher_level_dir, 'task-stroop', 'task-stroop_anova.csv'))
        
        df.dropna(inplace=True)
        
        labels = ['Pre', 'Post']
        untrained_means = [df.mean()[2], df.mean()[4]]
        trained_means = [df.mean()[3], df.mean()[5]]
            
        untrained_sems = [stats.sem(df)[2], stats.sem(df)[4]]
        trained_sems = [stats.sem(df)[3], stats.sem(df)[5]]

        x = np.arange(len(labels))  # the label locations
        width = 0.45  # the width of the bars

        fig = plt.figure(figsize=(2,2))
        ax = fig.add_subplot(111)
                
        rects1 = ax.bar(x - width/2, untrained_means, yerr=untrained_sems, width=width, label='Incongruent',color='black',alpha=0.3,edgecolor=None,linewidth=0)
        rects2 = ax.bar(x + width/2, trained_means, yerr=trained_sems, width=width, label='Congruent',color='black',alpha=0.6,edgecolor=None,linewidth=0)
        # chance level
        # ax.axhline(0.125, lw=1, alpha=0.3, color = 'k') # Add horizontal line at t=0
        # Add some text for labels, title and custom x-axis tick labels, etc.
        ax.set_ylim([0.75,0.9])
        ax.set_ylabel('RT')
        ax.set_title('Stroop')
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.legend(loc='upper left')

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        fig.savefig(os.path.join(self.figure_dir,'anova_stroop.pdf'))
        print('success: plot_anova_stroop')


    def correlate_variables(self,):
        # Correlates all relevant task variables
        
        # PA score
        df_pa = pd.read_csv(os.path.join(self.higher_level_dir, 'task-questionnaires', 'participants_qualia.tsv'), sep='\t')
        pa_effect = df_pa['PA_score']
        
        # stroop effect
        df_stroop = pd.read_csv(os.path.join(self.higher_level_dir,'task-stroop','task-stroop_anova.tsv'),sep='\t')
        stroop_effect = df_stroop["session2_incongruent"] - df_stroop["session2_congruent"]
        # stroop_effect = (df_stroop["session2_incongruent"] - df_stroop["session2_congruent"]) - (df_stroop["session1_incongruent"] - df_stroop["session1_congruent"])
        
        # iconic memory effect
        df_iconic = pd.read_csv(os.path.join(self.higher_level_dir,'task-iconic_memory','task-iconic_memory_anova.tsv'),sep='\t')
        df_iconic = df_iconic.multiply(100) # for percentage
        # iconic_effect = df_iconic["session2_trained"] - df_iconic["session2_untrained"]
        # iconic_effect = (df_iconic["session2_trained"] - df_iconic["session2_untrained"]) - (df_iconic["session1_trained"] - df_iconic["session1_untrained"])
        iconic_effect = df_iconic["session2_trained"]
        
        # consistency
        df_consistency = pd.read_csv(os.path.join(self.higher_level_dir,'task-consistency','task-consistency_anova.tsv'),sep='\t')
        # consistency_effect = df_consistency["session2_trained"] - df_consistency["session2_untrained"]
        # consistency_effect = (df_consistency["session2_trained"] - df_consistency["session2_untrained"]) - (df_consistency["session1_trained"] - df_consistency["session1_untrained"])
        consistency_effect = df_consistency["session2_trained"]
        

        df_combined = pd.DataFrame()
        df_combined['pa_effect'] = pa_effect
        df_combined['stroop_effect'] = stroop_effect
        df_combined['iconic_effect'] = iconic_effect
        df_combined['consistency_effect'] = consistency_effect
        
        df_combined.dropna(inplace=True)
    
        # plot correlation matrix
        fig = plt.figure(figsize=(6,6))
        ax = fig.add_subplot(111)
        
        rval = df_combined.corr()
        
        pval = df_combined.corr(method=lambda x, y: stats.pearsonr(x, y)[1]) - np.eye(*rval.shape)
        p = pval.applymap(lambda x: ''.join(['*' for t in [.05, .01, .001] if x<=t]))
        
        print(pval)
        print(p)
        
        ax = sns.heatmap(
            rval, 
            annot=True,
            vmin=-1, vmax=1, center=0,
            cmap=sns.diverging_palette(20, 220, n=200),
            square=True
        )

        sns.despine(offset=10, trim=True)
        plt.tight_layout()
        
        ax.set_xticklabels(
            ax.get_xticklabels(),
            rotation=45,
            horizontalalignment='right'
        );
        
        fig.savefig(os.path.join(self.figure_dir,'correlated_variables.pdf'))
        print('success: correlate_variables')
    
    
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
            for s,subject in enumerate(self.subjects):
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

        
        for s,subject in enumerate(self.subjects):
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
                
        for s,subject in enumerate(self.subjects):
            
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