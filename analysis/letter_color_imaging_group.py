#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_imaging_group.py (formerly letter_color_fmri_group.py)
Created by O.Colizoli, 2026
Python version 3.9

Imaging, across participants: head motion, group localizer FEATs and ROIs, level-3 FEAT (2x2), voxel extraction.
Participants: the fMRI sample within a selection (STREAMS['fmri'] in letter_color_common.py).
Shared by all selections (higher_level/fmri/): head motion, group localizer FEATs/ROIs, per-participant voxel data.
Per selection (higher_level/fmri/<selection>/): level-3 FEATs and extracted ROI data.
Levels 1 and 2 (per participant) are in letter_color_imaging_subject.py. Run script: run_imaging.py.
"""

import os, subprocess, glob
import pandas as pd
import numpy as np
import nibabel as nib

from IPython import embed as shell # for Oly's debugging only
from fsf_tools import write_higher_level_fsf # shared with letter_color_imaging_subject.py
from letter_color_common import common_class, usable_localizer_sessions


class imaging_group_class(common_class):
    def __init__(self, subjects, analysis_dir, bids_dir, deriv_dir, mask_dir, selection='all'):
        """selection: participant selection within the fMRI sample (STREAMS['fmri']: all, words_50k, words_75k).
            head_motion_summary() can run before the sample exists (it uses all MRI participants).
        """
        super().__init__(subjects, bids_dir, deriv_dir, 'fmri', selection)
        self.selection       = selection
        self.analysis_dir    = str(analysis_dir)                          # job scripts in analysis_dir/jobs
        self.mask_dir        = str(mask_dir)                              # anatomical and group-level ROI masks
        self.fmriprep_dir    = os.path.join(self.deriv_dir, 'fmriprep')   # preprocessed fMRI data
        self.first_level_dir = os.path.join(self.deriv_dir, 'first_level')
        os.makedirs(os.path.join(self.analysis_dir, 'jobs'), exist_ok=True)

        # group localizer FEATs in higher_level/fmri/ (loc_group_level_fsf() writes them, define_group_level_rois() reads them)
        self.loc_group_names = {'letters': 'task-letters_symbols-letters', 'colors': 'task-colors'}
        self.loc_group_contrasts = {'letters': [('letters>symbols', [1]), ('symbols>letters', [-1])],
                                    'colors': [('colors>black', [1])]}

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


    def sample(self):
        """fMRI sample of this selection, with group and word count (get_mri_sample() restricted to self.subjects)."""
        if self.subjects is None:
            raise FileNotFoundError('No head motion summary yet: run head_motion_summary() first (run_imaging.py, step 2)')
        sample = self.get_mri_sample()
        return sample[sample['participant_id'].isin(self.subjects['participant_id'])].reset_index(drop=True)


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
            Saves higher_level/fmri/task-motion/head_motion_runs.csv (one row per subject x session x task x run)
                  higher_level/fmri/task-motion/head_motion_subjects.csv (one row per subject)
        '''
        subjects = self.subjects_all[self.subjects_all['mri_cohort'] == '1']['participant_id']
        out_dir = os.path.join(self.fmri_dir, 'task-motion')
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


    def rsa_2x2_level3_fsf(self, task='rsa', n_first_level_copes=10):
        """Level 3 (group, FLAME 1): preferred vs. yoked, without covariate and with one covariate per model:
        word count, PA score or vividness.

        Notes:
            One analysis per first-level contrast K; inputs are the participants' level-2 copeK.feat folders.
            Each level-3 .gfeat contains cope1-4.feat = level-2 contrasts (ses-mri01, ses-mri02, mean, post>pre).
            Models: groups, groups_wordcount, groups_PA, groups_vividness (one covariate each, not combined).
            Contrasts: all participants (+/-), preferred>yoked, yoked>preferred (+ covariate +/- in covariate models).
            Covariates are demeaned over the final sample of this selection:
                word count in 1000s of words (cope = change in effect per 1000 words read);
                PA score and vividness in questionnaire units (cope = change in effect per scale point).
            PA score and vividness come from <fmri_dir>/<selection>/task-questionnaires/participants_qualia.csv
            (behavior_class(stream='fmri', selection=...).dataframe_qualia() in run_paper1_analysis.py; run it first).
            Output: higher_level/fmri/<selection>/task-rsa_2x2/task-rsa_2x2_copeK_{model}.gfeat
            Job file: analysis/jobs/job_rsa_2x2_level3_<selection>.sh (run after level 2 has finished,
                      see imaging_subject_class.rsa_2x2_second_level_fsf())
        """
        preprocessed_tag = 'space-MNI152NLin6Asym_res-2'
        
        sample = self.sample()
        
        assert sample['words'].notna().all(), 'missing word counts: {}'.format(
            sample.loc[sample['words'].isna(), 'participant_id'].tolist())
        
        words_dm = ((sample['words'] - sample['words'].mean()) / 1000).round(3).tolist()  # in 1000s of words

        # subjective experience: PA score and vividness from the questionnaire output of this selection
        qualia_path = os.path.join(self.out_dir, 'task-questionnaires', 'participants_qualia.csv')
        if not os.path.isfile(qualia_path):
            raise FileNotFoundError('{} not found: run behavior_class(stream=\'fmri\', selection=\'{}\').dataframe_qualia() first'.format(
                qualia_path, self.selection))
        qualia = pd.read_csv(qualia_path)[['participant_id', 'PA_score', 'vividness']]
        sample = sample.merge(qualia, on='participant_id', how='left')
        assert sample[['PA_score', 'vividness']].notna().all().all(), 'missing PA score or vividness: {}'.format(
            sample.loc[sample[['PA_score', 'vividness']].isna().any(axis=1), 'participant_id'].tolist())
        pa_dm = (sample['PA_score'] - sample['PA_score'].mean()).round(3).tolist()
        viv_dm = (sample['vividness'] - sample['vividness'].mean()).round(3).tolist()
        
        pref = (sample['group'] == 'preferred').astype(int).tolist()
        yoked = (sample['group'] == 'yoked').astype(int).tolist()

        out_root = os.path.join(self.out_dir, 'task-{}_2x2'.format(task))
        os.makedirs(out_root, exist_ok=True)
        
        job_path = os.path.join(self.analysis_dir, 'jobs', 'job_rsa_2x2_level3_{}.sh'.format(self.selection))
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
        }
        # one covariate per model (demeaned), added to the two group EVs
        for model, cov_name, cov in [('groups_wordcount', 'wordcount', words_dm),
                                     ('groups_PA', 'PA_score', pa_dm),
                                     ('groups_vividness', 'vividness', viv_dm)]:
            models[model] = {
                'ev_names': ['preferred', 'yoked', cov_name],
                'ev_values': [[p, y, c] for p, y, c in zip(pref, yoked, cov)],
                'contrasts': [(n, v + [0]) for n, v in group_contrasts] + [('{}_pos'.format(cov_name), [0, 0, 1]),
                                                                           ('{}_neg'.format(cov_name), [0, 0, -1])],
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
        sample.assign(words_demeaned=words_dm, PA_score_demeaned=pa_dm, vividness_demeaned=viv_dm).to_csv(os.path.join(out_root, 'task-{}_2x2_level3_sample.csv'.format(task)), index=False)
        print('success: rsa_2x2_level3_fsf ({} participants, jobs in {})'.format(len(sample), job_path))


    def loc_group_level_fsf(self, tasks=('letters', 'colors')):
        """Group localizer FEATs (FLAME 1, one-sample): the basis of the group-level ROIs.

        Notes:
            Full fMRI sample only (selection 'all'), so the ROIs do not depend on a participant selection.
            Input per participant (localizer contrast 1: Letter>Symbol, Color>Black):
                both sessions usable -> level 2 (fixed effects over sessions): sub-xxx_task-{task}_{tag}.gfeat/cope1.feat
                one session usable   -> that session's level 1: sub-xxx_{ses}_task-{task}_{tag}.feat
                no usable session    -> not included
            FLAME uses the lower-level variances, so level-1 and level-2 inputs can be combined.
            Usable sessions: usable_localizer_sessions() in letter_color_common.py (same rule as the first level).
            Group contrasts (self.loc_group_contrasts): letters: 1 letters>symbols, 2 symbols>letters (= the negative of
            the group mean of Letter>Symbol); colors: 1 colors>black. Cluster thresholding Z > 3.1, p < .05
            (define_group_level_rois() uses cope1.feat/thresh_zstat1, i.e. letters>symbols and colors>black).
            Output: higher_level/fmri/<self.loc_group_names[task]>.gfeat, plus a table of the inputs per participant
                    (higher_level/fmri/task-{task}_group_level_inputs.csv) for the methods.
            An existing .gfeat (e.g. made in the FEAT GUI) is not overwritten: the task is skipped with a message.
            Job file: analysis/jobs/job_loc_group_level.sh
        """
        if self.selection != 'all':
            raise ValueError('loc_group_level_fsf() runs on the full fMRI sample only (selection \'all\')')
        tag = 'space-MNI152NLin6Asym_res-2_desc-preproc_bold'
        sample = self.sample()

        job_path = os.path.join(self.analysis_dir, 'jobs', 'job_loc_group_level.sh')
        with open(job_path, 'w') as job:
            job.write('#!/bin/bash\n')

        for task in tasks:
            name = self.loc_group_names[task]
            if os.path.isdir(os.path.join(self.fmri_dir, name + '.gfeat')):
                print('{}.gfeat exists, skipped (delete or rename it to rerun with this function)'.format(name))
                continue

            rows, inputs = [], []
            for subject in sample['participant_id']:
                task_dir = os.path.join(self.first_level_dir, 'task-{}'.format(task), subject)
                sessions = usable_localizer_sessions(subject, task, self.deriv_dir)
                if len(sessions) == 2:
                    path, level = os.path.join(task_dir, '{}_task-{}_{}.gfeat'.format(subject, task, tag), 'cope1.feat'), 'level 2'
                elif len(sessions) == 1:
                    path, level = os.path.join(task_dir, '{}_{}_task-{}_{}.feat'.format(subject, sessions[0], task, tag)), 'level 1'
                else:
                    rows.append({'participant_id': subject, 'input_level': 'none', 'sessions': '', 'input': ''})
                    continue
                if not os.path.isfile(os.path.join(path, 'stats', 'cope1.nii.gz')):
                    print('WARNING {} {}: input not finished ({}), participant left out'.format(subject, task, path))
                    rows.append({'participant_id': subject, 'input_level': 'missing', 'sessions': ','.join(sessions), 'input': path})
                    continue
                inputs.append(path)
                rows.append({'participant_id': subject, 'input_level': level, 'sessions': ','.join(sessions), 'input': path})

            pd.DataFrame(rows).to_csv(os.path.join(self.fmri_dir, 'task-{}_group_level_inputs.csv'.format(task)), index=False)
            fsf_path = os.path.join(self.fmri_dir, name + '.fsf')
            write_higher_level_fsf(fsf_path, os.path.join(self.fmri_dir, name), inputs,
                                   ev_names=['group_mean'], ev_values=[[1] for _ in inputs],
                                   contrasts=self.loc_group_contrasts[task],
                                   mixed_yn=2, ncopeinputs=1, poststats=True)
            with open(job_path, 'a') as job:
                job.write('feat {}\n'.format(fsf_path))
            print('{}: {} participants ({} level 2, {} level 1) -> {}'.format(
                task, len(inputs), sum(r['input_level'] == 'level 2' for r in rows),
                sum(r['input_level'] == 'level 1' for r in rows), fsf_path))
        print('success: loc_group_level_fsf (jobs in {})'.format(job_path))


    def roi_quality_summary(self, N=100, rois=('V4_R', 'V4_L', 'LSA_L', 'LSA_R', 'SPL_L', 'SPL_R', 'AG_R', 'AG_L')):
        """Summary of the participant ROIs (step 7) for the methods, one row per ROI, for the fMRI sample of this selection.

        Input:  first_level/all_subjects_roi_zstats.csv and all_subjects_voxel_counts.csv
                (roi_zstat_summary() and count_roi_voxels() in letter_color_imaging_subject.py)
        Output (per ROI size N): first_level/roi_quality_summary_top<N>.csv  (one row per ROI)
                first_level/roi_quality_pairs_top<N>.csv    (one row per ROI pair: overlap, distance between individual peaks)
                first_level/roi_inclusion_top<N>.csv        (one row per participant: include_<ROI> True/False)
        Notes:
            A participant of the sample without a row for an ROI (no ROI file) counts as excluded for that ROI.
        """
        sample = self.sample()['participant_id']
        z = pd.read_csv(os.path.join(self.first_level_dir, 'all_subjects_roi_zstats.csv'))
        z = z[z['subject'].isin(sample) & (z['N'] == N)]
        counts = pd.read_csv(os.path.join(self.first_level_dir, 'all_subjects_voxel_counts.csv'))
        counts = counts[counts['subject'].isin(sample) & (counts['N'] == N)]

        rows, incl = [], pd.DataFrame({'subject': sample.values})
        for roi in rois:
            g = z[z['roi'] == roi]
            if g.empty:
                continue
            missing = sorted(set(sample) - set(g['subject']))
            excluded = sorted(g.loc[~g['include'].astype(bool), 'subject'].tolist() + missing)
            incl['include_{}'.format(roi)] = ~incl['subject'].isin(excluded)
            row = {
                'roi': roi, 'contrast': g['contrast'].iloc[0], 'anatomical_mask': g['anatomical_mask'].iloc[0],
                'selection': g['selection'].iloc[0], 'N': N,
                'search_centre_x': g['group_peak_x'].iloc[0], 'search_centre_y': g['group_peak_y'].iloc[0], 'search_centre_z': g['group_peak_z'].iloc[0],
                'n_sample': len(sample), 'n_with_roi': len(g), 'n_single_session': int((g['zstat_source'] == 'single_session').sum()),
                'n_full_N': int((g['n_voxels'] == N).sum()),
                'n_included': len(sample) - len(excluded), 'n_excluded': len(excluded), 'excluded': ' '.join(excluded),
                'n_search_median': g['n_search'].median(),
                'z_mean_median': g['z_mean'].median(), 'z_mean_min': g['z_mean'].min(), 'z_mean_max': g['z_mean'].max(),
                'n_z_above_1.64_median': g['n_z_above_1.64'].median(), 'n_z_above_1.64_min': g['n_z_above_1.64'].min(),
                'n_all_N_above_1.64': int((g['n_z_above_1.64'] == N).sum()),
                'peak_dist_to_centre_mean': g['peak_dist_to_group_mm'].mean(), 'peak_dist_to_centre_sd': g['peak_dist_to_group_mm'].std(),
                'peak_dist_to_centre_max': g['peak_dist_to_group_mm'].max(),
            }
            rows.append(row)

        # pairwise overlap and distance between individual peaks
        pairs = []
        for i, r1 in enumerate(rois):
            for r2 in rois[i + 1:]:
                ov, dist = 'overlap_{}_{}'.format(r1, r2), 'peak_distance_{}_{}_mm'.format(r1, r2)
                if ov not in counts or dist not in counts:
                    continue
                v, dd = counts[ov].dropna(), counts[dist].dropna()
                pairs.append({'roi_1': r1, 'roi_2': r2, 'n_participants': len(v),
                              'overlap_voxels_total': v.sum(), 'n_participants_with_overlap': int((v > 0).sum()),
                              'peak_distance_mean_mm': dd.mean(), 'peak_distance_sd_mm': dd.std(),
                              'peak_distance_min_mm': dd.min()})
        pd.DataFrame(pairs).to_csv(os.path.join(self.first_level_dir, 'roi_quality_pairs_top{}.csv'.format(N)), index=False)

        out = os.path.join(self.first_level_dir, 'roi_quality_summary_top{}.csv'.format(N))
        pd.DataFrame(rows).to_csv(out, index=False)
        incl.to_csv(os.path.join(self.first_level_dir, 'roi_inclusion_top{}.csv'.format(N)), index=False)
        print('Saved: {}'.format(out))
        print('Saved: {}'.format(os.path.join(self.first_level_dir, 'roi_quality_pairs_top{}.csv'.format(N))))
        print('Saved: {}'.format(os.path.join(self.first_level_dir, 'roi_inclusion_top{}.csv'.format(N))))
        print('success: roi_quality_summary')


    def define_group_level_rois(self,):
        """Define the group-level ROIs based on the functional localizer higher-level analysis.

        Notes:
            Group-level: runs once, on the full fMRI sample.
            Input: the group localizer FEATs in higher_level/fmri/ (self.loc_group_names; loc_group_level_fsf()).
            Delete old ROI images if you want to start over! The output is saved in the mask directory, also saves binary mask.
            Uses _MNI152NLin6Asym space anatomical images to be consistent with fmriprep output (run transform_mni_atlas_space.py).
            
            First, mask thresholded functional data with pre-defined anatomical regions of interest per localizer.
            >> fslmaths thresh_zstat1.nii.gz -mas OFG_R_MNI152NLin6Asym.nii.gz colors_OFG_R_MNI152NLin6Asym.nii.gz
            >> fslmaths thresh_zstat1.nii.gz -mas VOT_L_MNI152NLin6Asym.nii.gz symbols_VOT_L_MNI152NLin6Asym.nii.gz
        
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
        
        gfeats = [self.loc_group_names['letters'], self.loc_group_names['colors']] # gfeat directory names (letters, colors)
        for t,task in enumerate(['letters', 'colors']): # make sure in same order as anatomical mask
            
            output_img = os.path.join(self.mask_dir, 'anatomical', '{}_{}_MNI152NLin6Asym_zstat.nii.gz'.format(task, masks[t]))
            if not os.path.isfile(output_img):
                
                #### First, mask thresholded functional data with pre-defined anatomical regions of interest per localizer.
                thresh_img = os.path.join(self.fmri_dir, '{}.gfeat'.format(gfeats[t]), 'cope1.feat', 'thresh_zstat1.nii.gz')
                anat_mask = os.path.join(self.mask_dir, 'anatomical', '{}_MNI152NLin6Asym.nii.gz'.format(masks[t]))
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
                out_topN_mask = os.path.join(self.mask_dir, 'anatomical', '{}_{}_topN_MNI152NLin6Asym'.format(task, masks[t]))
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


    def extract_roi_patterns(self, rois=('V4_R', 'V4_L', 'LSA_L', 'LSA_R', 'SPL_L', 'SPL_R', 'AG_R', 'AG_L'), N=100, stat='zstat'):
        """Voxel patterns of the 52 letter conditions (26 letters in black, 26 in color) in each participant ROI,
        per session, for the RSA (letter design, unsmoothed; rsa_letters_fsf()).

        Input:  first_level/task-rsa/sub-xxx/sub-xxx_ses-mri0X_task-rsa_space-MNI152NLin6Asym_res-2_letters.feat/stats/<stat>K
                (contrast K is matched to its condition by name in design.con)
                first_level/task-rsa/sub-xxx/sub-xxx_masks/sub-xxx_roi-<ROI>_top<N>_space-MNI152NLin6Asym_res-2.nii.gz (step 7)
                first_level/task-rsa/sub-xxx/sub-xxx_ses-mri0X_task-rsa_run-concat_events.tsv (trained/untrained, color name)
        Output: higher_level/fmri/rsa/task-rsa_roi-<ROI>_top<N>_patterns_<stat>.csv
                one row per participant x session x condition; columns subject, group, session, condition, letter,
                trial_type_color (black/color), trial_type_letter (trained/untrained), color_name, voxel_0 ... voxel_<N-1>
        Notes:
            Everyone of the fMRI sample with an ROI file is extracted; inclusion per ROI (roi_inclusion_top<N>.csv) is applied
            on the analysis side (letter_color_rsa.py). Shared by all selections, so written to higher_level/fmri/rsa/.
        """
        rsa_dir = os.path.join(self.fmri_dir, 'rsa')
        os.makedirs(rsa_dir, exist_ok=True)
        sample = self.sample()
        tag = 'space-MNI152NLin6Asym_res-2'

        def contrast_names(feat_dir):
            names = {}
            with open(os.path.join(feat_dir, 'design.con')) as f:
                for line in f:
                    if line.startswith('/ContrastName'):
                        key, _, name = line.strip().partition('\t')
                        names[name.strip()] = int(key.replace('/ContrastName', ''))
            return names

        for roi in rois:
            rows = []
            for _, p in sample.iterrows():
                subject = p['participant_id']
                subj_dir = os.path.join(self.first_level_dir, 'task-rsa', subject)
                mask_file = os.path.join(subj_dir, '{}_masks'.format(subject), '{}_roi-{}_top{}_{}.nii.gz'.format(subject, roi, N, tag))
                if not os.path.exists(mask_file):
                    print('{} {}: no ROI file, skipped'.format(subject, roi))
                    continue
                mask = nib.load(mask_file).get_fdata() > 0
                for session in ['ses-mri01', 'ses-mri02']:
                    feat_dir = os.path.join(subj_dir, '{}_{}_task-rsa_{}_letters.feat'.format(subject, session, tag))
                    names = contrast_names(feat_dir)
                    missing = [c for c in self.ev_labels if c not in names]
                    if missing:
                        raise ValueError('{}: contrasts {} not found in design.con'.format(feat_dir, missing))
                    events = pd.read_csv(os.path.join(subj_dir, '{}_{}_task-rsa_run-concat_events.tsv'.format(subject, session)), sep='\t')
                    info = events[['letter', 'trial_type_color', 'trial_type_letter', 'color_name']].drop_duplicates()
                    for condition in self.ev_labels:
                        letter, color = condition.split('_')
                        match = info[(info['letter'] == letter) & (info['trial_type_color'] == color)]
                        if len(match) != 1:
                            raise ValueError('{} {}: {} rows in the events file for {}'.format(subject, session, len(match), condition))
                        img = nib.load(os.path.join(feat_dir, 'stats', '{}{}.nii.gz'.format(stat, names[condition])))
                        values = img.get_fdata()[mask]
                        row = {'subject': subject, 'group': p['group'], 'session': session, 'condition': condition,
                               'letter': letter, 'trial_type_color': color,
                               'trial_type_letter': match['trial_type_letter'].iloc[0], 'color_name': match['color_name'].iloc[0]}
                        row.update({'voxel_{}'.format(i): v for i, v in enumerate(values)})
                        rows.append(row)
                print('{} {}: extracted'.format(subject, roi))
            out = os.path.join(rsa_dir, 'task-rsa_roi-{}_top{}_patterns_{}.csv'.format(roi, N, stat))
            pd.DataFrame(rows).to_csv(out, index=False)
            print('Saved: {}'.format(out))
        print('success: extract_roi_patterns')


