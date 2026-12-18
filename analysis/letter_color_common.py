#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_common.py
Created by O.Colizoli, 2026
Python version 3.9

Shared by letter_color_fmri_group.py (paper 1) and letter_color_behavior.py (papers 1 and 2):
streams and participant selections (STREAMS), paths, and the final fMRI sample (get_mri_sample()),
so that the fMRI analyses and the behavior of paper 1 always use the same participants.

Output folders (derivatives/higher_level/), one per paper, one subfolder per participant selection:
    fmri/                  paper 1, shared by all selections: task-motion/ (defines the fMRI sample),
                           group localizer FEATs (ROIs), machine_learning/ (per-participant voxel data)
    fmri/<selection>/      paper 1: level-3 FEATs, extracted ROI data and behavior of that selection
    memory/<selection>/    paper 2: behavioral analyses of that selection
"""

import os
import pandas as pd

from IPython import embed as shell # for Oly's debugging only

# Streams (one per paper) and participant selections within each stream. Same code, different participants.
# Outputs of each selection go to derivatives/higher_level/<stream>/<selection>/.
# Selection keys:
#   min_words: exclude participants who read fewer words (wordcounts.csv); None = no word-count exclusion.
#              Only the low readers themselves are excluded; their yoked partners stay in.
#   cohort: '1' = MRI cohort only (sub-1xx/2xx), '0' = behavioral cohort only (sub-3xx/4xx); None = both.
#   fmri_sample: True = only the final fMRI sample (get_mri_sample(): MRI cohort minus sub-127 and head-motion exclusions).
# Keys can be combined to make a new selection, e.g. 'cohort_mri_words_50k': {'cohort': '1', 'min_words': 50000}
FMRI_SAMPLE = {'cohort': '1', 'fmri_sample': True}
STREAMS = {
    'fmri': {                                                   # paper 1: always within the fMRI sample
        'all':          dict(FMRI_SAMPLE),                      # main analysis
        'words_50k':    dict(FMRI_SAMPLE, min_words=50000),     # read at least 50,000 words
        'words_75k':    dict(FMRI_SAMPLE, min_words=75000),     # read at least 75,000 words
    },
    'memory': {                                                 # paper 2
        'all':          {},                                     # main analysis: both cohorts
        'cohort_mri':   {'cohort': '1'},                        # MRI cohort only (no Stroop)
        'cohort_behav': {'cohort': '0'},                        # behavioral cohort only
        'words_50k':    {'min_words': 50000},                   # read at least 50,000 words
        'words_75k':    {'min_words': 75000},                   # read at least 75,000 words
    },
}


class common_class(object):
    def __init__(self, subjects, bids_dir, deriv_dir, stream, selection='all'):
        self.subjects_all   = subjects     # everyone (head motion, yoked partners, word count tables)
        self.bids_dir       = str(bids_dir)
        self.deriv_dir      = str(deriv_dir)

        if stream not in STREAMS:
            raise ValueError('Unknown stream {}; choose from {}'.format(stream, list(STREAMS)))
        if selection not in STREAMS[stream]:
            raise ValueError('Unknown selection {} for stream {}; choose from {}'.format(selection, stream, list(STREAMS[stream])))
        self.stream     = '{}/{}'.format(stream, selection)   # label for printouts

        # higher level output: one folder per paper, one subfolder per selection
        self.higher_level_dir = os.path.join(self.deriv_dir, 'higher_level')
        self.fmri_dir         = os.path.join(self.higher_level_dir, 'fmri')                   # paper 1, shared by all selections
        self.out_dir          = os.path.join(self.higher_level_dir, stream, selection)        # this selection
        os.makedirs(self.out_dir, exist_ok=True)

        # participants of this selection (the fMRI sample needs the head motion summary first)
        filters = STREAMS[stream][selection]
        if filters.get('fmri_sample') and not os.path.isfile(os.path.join(self.fmri_dir, 'task-motion', 'head_motion_subjects.csv')):
            print('No head motion summary yet: participants of {} not selected (run head_motion_summary() first)'.format(self.stream))
            self.subjects = None
        else:
            self.subjects = self.select_subjects(**filters)   # participants of this selection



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


    def select_subjects(self, min_words=None, cohort=None, fmri_sample=False):
        """Participants of this stream and selection (STREAMS).

        Notes:
            min_words: exclude participants with fewer words read (phenotype/wordcounts.csv);
                       participants without a word count are kept (flagged in the table).
            cohort: keep only the MRI cohort ('1') or the behavioral cohort ('0'); None = both.
            fmri_sample: keep only the final fMRI sample (get_mri_sample(): MRI cohort minus fixed and head-motion
                         exclusions), so that behavior-brain analyses use exactly the fMRI participants.
            Yoked partners of excluded participants are kept (pairs are always within one cohort).
            Saves: <out_dir>/included_participants.csv (all participants, word count, included, reason)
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
        df.to_csv(os.path.join(self.out_dir, 'included_participants.csv'), index=False)

        included = self.subjects_all[self.subjects_all['participant_id'].isin(df.loc[df['included'], 'participant_id'])]
        excluded = df.loc[~df['included'] & (df['reason'] != 'other cohort'), 'participant_id'].tolist()
        print('Stream {}: N = {} of {} ({}), excluded: {}'.format(
            self.stream, len(included), len(self.subjects_all), included['group'].value_counts().to_dict(), excluded))
        return included.reset_index(drop=True)
