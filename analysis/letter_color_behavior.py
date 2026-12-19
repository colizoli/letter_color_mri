#!/usr/bin/env python
# encoding: utf-8

"""
letter_color_behavior.py
Created by O.Colizoli, 2026
Python version 3.9

Behavioral analyses (papers 1 and 2): questionnaire (color experience), choose pairs, iconic memory, consistency,
trained-color matching, Stroop, correlations and individual differences.
Participants and output folder are set by the stream ('fmri' = paper 1, 'memory' = paper 2) and the participant
selection within it (STREAMS in letter_color_common.py). Outputs in derivatives/higher_level/<stream>/<selection>/.
"""

import os, glob
import pandas as pd
import numpy as np
from scipy import stats
import itertools
from skimage.color import rgb2luv
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
import statsmodels.formula.api as smf

from IPython import embed as shell # for Oly's debugging only
from letter_color_common import common_class, STREAMS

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


class behavior_class(common_class):
    def __init__(self, subjects, bids_dir, deriv_dir, stream='memory', selection='all'):
        """stream: 'fmri' (paper 1) or 'memory' (paper 2); selection: participant selection within the stream
            (STREAMS in letter_color_common.py). Outputs in higher_level/<stream>/<selection>/.
        """
        super().__init__(subjects, bids_dir, deriv_dir, stream, selection)

        # group per subject number (logfiles store subject as a number without 'sub-')
        self.group_map = dict(zip(self.subjects_all['participant_id'].str.replace('sub-', '').astype(int), self.subjects_all['group']))

        # Letter sets, from experiment/general_parameters.py
        self.letter_sets_lower = [
            ['b','c','d','e','g','n','o','p','q','r','w','x','y'], # 0 False 
            ['a','f','h','i','j','k','l','m','s','t','u','v','z']  # 1 True 
        ]

        if self.subjects is None:
            raise FileNotFoundError('Stream {} needs the head motion summary first (run_imaging.py, step 2: head motion)'.format(self.stream))
        self.behav_dir = self.out_dir
        sub_dirs = ['task-questionnaires', 'task-iconic_memory', 'task-consistency', 'task-choose_pairs', 'figures']
        if STREAMS[stream][selection].get('cohort') != '1':
            sub_dirs.append('task-stroop')   # no Stroop task in the MRI cohort
        for sub_dir in sub_dirs:
            os.makedirs(os.path.join(self.behav_dir, sub_dir), exist_ok=True)
        self.figure_dir = os.path.join(self.behav_dir, 'figures')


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


    def demographics(self):
        """Age and sex per cohort and group, and group comparisons within each cohort (participants of this selection).

        Notes:
            Columns from participants_combined.csv: age, gender (sex as reported), handedness.
            Group differences: Welch t-test (age) and chi-square / Fisher exact test (sex), preferred vs. yoked within each cohort
            and overall, and MRI vs. behavioral cohort.
            Saves <behav_dir>/demographics.csv (one row per cohort x group, plus totals)
                  <behav_dir>/demographics_tests.csv (preferred vs. yoked; MRI vs. behavioral)
        """
        df = self.subjects.copy()
        df['age'] = pd.to_numeric(df['age'], errors='coerce')
        df['gender'] = df['gender'].astype(str).str.strip().str.lower().replace({'nan': np.nan})
        df['cohort'] = np.where(df['mri_cohort'].astype(str) == '1', 'MRI', 'behavioral')

        def welch(a, b):
            a, b = a.dropna(), b.dropna()
            t, p = stats.ttest_ind(a, b, equal_var=False)
            va, vb = a.var() / len(a), b.var() / len(b)
            dof = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
            return t, dof, p

        def describe(d, cohort, group):
            return {'cohort': cohort, 'group': group, 'N': len(d),
                    'age_mean': d['age'].mean(), 'age_sd': d['age'].std(), 'age_min': d['age'].min(), 'age_max': d['age'].max(),
                    'age_missing': int(d['age'].isna().sum()),
                    'n_female': int((d['gender'] == 'female').sum()), 'n_male': int((d['gender'] == 'male').sum()),
                    'n_other_or_missing': int((~d['gender'].isin(['female', 'male'])).sum()),
                    'n_right_handed': int((d['handedness'].astype(str).str.strip().str.lower() == 'right').sum())}

        rows, tests = [], []
        for cohort, dc in list(df.groupby('cohort')) + [('total', df)]:
            for group, dg in dc.groupby('group'):
                rows.append(describe(dg, cohort, group))
            rows.append(describe(dc, cohort, 'total'))
            pref, yoked = dc[dc['group'] == 'preferred'], dc[dc['group'] == 'yoked']
            if len(pref) > 1 and len(yoked) > 1:
                t, dof, p = welch(pref['age'], yoked['age'])
                tests.append({'cohort': cohort, 'comparison': 'preferred vs yoked', 'variable': 'age', 'test': 'Welch t', 'statistic': t, 'df': dof, 'p': p})
                table = pd.crosstab(dc['group'], dc['gender']).reindex(columns=['female', 'male'], fill_value=0)
                if (table.values < 5).any():
                    odds, p = stats.fisher_exact(table.values)
                    tests.append({'cohort': cohort, 'comparison': 'preferred vs yoked', 'variable': 'sex', 'test': 'Fisher exact (odds ratio)', 'statistic': odds, 'df': np.nan, 'p': p})
                else:
                    chi2, p, dof, _ = stats.chi2_contingency(table.values, correction=False)
                    tests.append({'cohort': cohort, 'comparison': 'preferred vs yoked', 'variable': 'sex', 'test': 'chi-square', 'statistic': chi2, 'df': dof, 'p': p})
        # MRI vs. behavioral cohort (if both are in this selection)
        mri, beh = df[df['cohort'] == 'MRI'], df[df['cohort'] == 'behavioral']
        if len(mri) > 1 and len(beh) > 1:
            t, dof, p = welch(mri['age'], beh['age'])
            tests.append({'cohort': 'total', 'comparison': 'MRI vs behavioral', 'variable': 'age', 'test': 'Welch t', 'statistic': t, 'df': dof, 'p': p})
            table = pd.crosstab(df['cohort'], df['gender']).reindex(columns=['female', 'male'], fill_value=0)
            chi2, p, dof, _ = stats.chi2_contingency(table.values, correction=False)
            tests.append({'cohort': 'total', 'comparison': 'MRI vs behavioral', 'variable': 'sex', 'test': 'chi-square', 'statistic': chi2, 'df': dof, 'p': p})
        out = pd.DataFrame(rows).round(2)
        out.to_csv(os.path.join(self.behav_dir, 'demographics.csv'), index=False)
        pd.DataFrame(tests).round(4).to_csv(os.path.join(self.behav_dir, 'demographics_tests.csv'), index=False)
        print(out.to_string(index=False))
        print('success: demographics')


    def behav_missing_files(self, tasks={'iconic_memory': 'task-iconic_behav', 'stroop': 'stroop', 'consistency': 'task-consistency'}):
        '''Overview of available behavioral logfiles per participant, session and task.

        Notes:
            Number of matching files per participant x session x task (should be 1).
            Saves <behav_dir>/task-questionnaires/behav_logfiles_overview.csv (one row per participant)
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
            Saves tables: <behav_dir>/task-questionnaires/word_counts_thresholds.csv (one row per participant)
                          <behav_dir>/task-questionnaires/word_counts_summary.csv (per group x cohort, per group,
                          per cohort and overall: N, mean, SD, median, range, n below each threshold)
                          <behav_dir>/task-questionnaires/word_counts_tests.csv (preferred vs. yoked, MRI vs. behavioral;
                          Mann-Whitney U, as word counts are skewed)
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
        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')
        df.to_csv(os.path.join(out_dir, 'word_counts_thresholds.csv'), index=False)

        df['cohort'] = np.where(df['mri_cohort'].astype(str) == '1', 'MRI', 'behavioral')
        samples = [('all', 'all', df)]
        samples += [(g, 'all', d) for g, d in df.groupby('group')]
        samples += [('all', c, d) for c, d in df.groupby('cohort')]
        samples += [(g, c, d) for (g, c), d in df.groupby(['group', 'cohort'])]
        rows = []
        for g, c, d in samples:
            w = d[count_col].dropna()
            row = {'group': g, 'cohort': c, 'N': len(w), 'n_missing': int(d[count_col].isna().sum()),
                   'mean': w.mean(), 'sd': w.std(), 'median': w.median(), 'min': w.min(), 'max': w.max()}
            for t in thresholds:
                row['n_below_{}k'.format(t // 1000)] = int((w < t).sum())
            rows.append(row)
        pd.DataFrame(rows).round(1).to_csv(os.path.join(out_dir, 'word_counts_summary.csv'), index=False)

        tests = []
        for factor, (lev1, lev2) in [('group', ('preferred', 'yoked')), ('cohort', ('MRI', 'behavioral'))]:
            a = df.loc[df[factor] == lev1, count_col].dropna()
            b = df.loc[df[factor] == lev2, count_col].dropna()
            if len(a) < 2 or len(b) < 2:
                continue   # e.g. only one cohort in this selection
            u, p = stats.mannwhitneyu(a, b, alternative='two-sided')
            tests.append({'comparison': '{} vs {}'.format(lev1, lev2), 'test': 'Mann-Whitney U', 'N_1': len(a), 'N_2': len(b),
                          'median_1': a.median(), 'median_2': b.median(), 'U': u, 'p': p})
        pd.DataFrame(tests).round(4).to_csv(os.path.join(out_dir, 'word_counts_tests.csv'), index=False)
        meets_cols = ['meets_{}k'.format(t // 1000) for t in thresholds]
        print('Participants NOT meeting each threshold (all / MRI only):')
        for col in meets_cols:
            print('  {}: {} / {}'.format(col, int((df[col] == False).sum()),
                                         int(((df[col] == False) & (df['mri_cohort'].astype(str) == '1')).sum())))
        print('success: word_counts_exclusion')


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
            Output: <behav_dir>/task-questionnaires/participants_qualia.csv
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
                    task-questionnaires/qualia_descriptives.csv (per scale: N, mean, SD, range; PA score: n < 0, = 0, > 0)
                    task-questionnaires/qualia_tests.csv (associator vs. projector, preferred vs. yoked, MRI vs. behavioral
                    cohort, PA score x vividness)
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

        ######### DESCRIPTIVES AND TESTS #########
        out_dir = os.path.join(self.behav_dir, 'task-questionnaires')
        scales = ['associator', 'projector', 'new_negative', 'PA_score', 'vividness']
        desc = []
        for col in scales:
            row = {'measure': col, 'N': int(DF[col].notna().sum()), 'mean': DF[col].mean(), 'sd': DF[col].std(),
                   'min': DF[col].min(), 'max': DF[col].max()}
            if col == 'PA_score':   # PA = projector - associator: < 0 associator-like, > 0 projector-like
                zero = np.isclose(DF[col], 0)
                row.update({'n_negative': int(((DF[col] < 0) & ~zero).sum()), 'n_zero': int(zero.sum()),
                            'n_positive': int(((DF[col] > 0) & ~zero).sum())})
            desc.append(row)
        pd.DataFrame(desc).round(3).to_csv(os.path.join(out_dir, 'qualia_descriptives.csv'), index=False)

        def welch(a, b):
            res = stats.ttest_ind(a, b, equal_var=False)
            va, vb = a.var() / len(a), b.var() / len(b)
            dof = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
            return res.statistic, dof, res.pvalue

        tests = []
        t = stats.ttest_rel(DF['associator'], DF['projector'])
        diff = DF['associator'] - DF['projector']
        tests.append({'comparison': 'associator vs projector', 'measure': 'associator - projector', 'test': 'paired t',
                      'mean_1': DF['associator'].mean(), 'mean_2': DF['projector'].mean(), 'statistic': t.statistic,
                      'df': len(DF) - 1, 'p': t.pvalue, 'effect_size': diff.mean() / diff.std(), 'N': len(DF)})
        DF['cohort'] = np.where(DF['mri_cohort'].astype(str) == '1', 'MRI', 'behavioral')
        for factor, (lev1, lev2) in [('group', ('preferred', 'yoked')), ('cohort', ('MRI', 'behavioral'))]:
            a_df, b_df = DF[DF[factor] == lev1], DF[DF[factor] == lev2]
            if len(a_df) < 2 or len(b_df) < 2:
                continue   # e.g. only one cohort in this selection
            for col in scales:
                tt, dof, p = welch(a_df[col], b_df[col])
                tests.append({'comparison': '{} vs {}'.format(lev1, lev2), 'measure': col, 'test': 'Welch t',
                              'mean_1': a_df[col].mean(), 'mean_2': b_df[col].mean(), 'statistic': tt, 'df': dof, 'p': p,
                              'effect_size': np.nan, 'N': len(a_df) + len(b_df)})
        rho, p = stats.spearmanr(DF['PA_score'], DF['vividness'])
        tests.append({'comparison': 'PA score x vividness', 'measure': 'PA_score, vividness', 'test': 'Spearman rho',
                      'mean_1': np.nan, 'mean_2': np.nan, 'statistic': rho, 'df': len(DF) - 2, 'p': p,
                      'effect_size': rho, 'N': len(DF)})
        pd.DataFrame(tests).round(4).to_csv(os.path.join(out_dir, 'qualia_tests.csv'), index=False)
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
            Outputs in <behav_dir>/task-questionnaires/:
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
            Outputs in <behav_dir>/task-questionnaires/:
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
        # copied from imaging_subject_class.rsa_combine_events()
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
            Outputs in <behav_dir>/task-choose_pairs/:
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
            Saves as large CSV file in <behav_dir>/iconic_memory directory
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
                
        ax.bar(x - width/2, untrained_means, yerr=untrained_sems, width=width, label='Untrained', color='black', alpha=0.3, edgecolor=None, linewidth=0)
        ax.bar(x + width/2, trained_means, yerr=trained_sems, width=width, label='Trained', color='black', alpha=0.6, edgecolor=None, linewidth=0)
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
            Converts RGB to CIELUV space (save as separate data frame in <behav_dir>/consistency directory)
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
            Save dataframe <behav_dir>/consistency directory)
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
        
        ax.bar(x - width/2, untrained_means, yerr=untrained_sems, width=width, label='Untrained',color='black',alpha=0.3,edgecolor=None,linewidth=0)
        ax.bar(x + width/2, trained_means, yerr=trained_sems, width=width, label='Trained',color='black',alpha=0.6,edgecolor=None,linewidth=0)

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
            Saves the included and excluded participants (with reason) in <behav_dir>/task-consistency/:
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
            Output: <behav_dir>/task-consistency/correlation_consistency_iconic_memory_stats.csv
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
            Saves <behav_dir>/task-stroop/task-stroop_subjects.csv and task-stroop_missing.csv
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
            Saves in <behav_dir>/task-stroop/:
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


    def stroop_congruency_effect(self, outlier_sd=3):
        """Congruency effect (incongruent - congruent RT, ms) per participant and session, its change with training,
        and a robustness check without participants with an extreme congruency effect.

        Notes:
            Input: task-stroop/task-stroop_anova.csv (mean RT of correct, trimmed trials; dataframe_anova_stroop()),
                   task-stroop_anova_accuracy.csv, task-stroop_trials_excluded.csv.
            Participants with data from both sessions only (same as the JASP ANOVA).
            Robustness: participants whose congruency effect in either session is more than outlier_sd SD from the
            sample mean of that session are removed, and the change is tested again.
            Saves in <behav_dir>/task-stroop/:
                task-stroop_congruency_effect.csv (one row per participant; flag 'outlier')
                task-stroop_congruency_effect_stats.csv (descriptives and tests; all participants and without outliers)
        """
        out_dir = os.path.join(self.behav_dir, 'task-stroop')
        rt_path = os.path.join(out_dir, 'task-stroop_anova.csv')
        if not os.path.isfile(rt_path):
            print('No Stroop data in stream {}: stroop_congruency_effect skipped'.format(self.stream))
            return
        rt = pd.read_csv(rt_path).dropna()
        acc = pd.read_csv(os.path.join(out_dir, 'task-stroop_anova_accuracy.csv'))
        acc = acc[acc['subject'].isin(rt['subject'])]
        excl = pd.read_csv(os.path.join(out_dir, 'task-stroop_trials_excluded.csv'))
        excl = excl[excl['subject'].isin(rt['subject'])]

        df = rt[['group', 'subject']].copy()
        for ses in [1, 2]:
            df['effect_session{}'.format(ses)] = 1000 * (rt['session{}_incongruent'.format(ses)] - rt['session{}_congruent'.format(ses)])
        df['effect_change'] = df['effect_session2'] - df['effect_session1']
        z = (df[['effect_session1', 'effect_session2']] - df[['effect_session1', 'effect_session2']].mean()) / df[['effect_session1', 'effect_session2']].std()
        df['outlier'] = (z.abs() > outlier_sd).any(axis=1)
        df.round(2).to_csv(os.path.join(out_dir, 'task-stroop_congruency_effect.csv'), index=False)

        rows = []
        for sample, d in [('all', df), ('without outliers', df[~df['outlier']])]:
            r = rt[rt['subject'].isin(d['subject'])]
            row = {'sample': sample, 'N': len(d), 'excluded': ', '.join(str(x) for x in df.loc[df['outlier'], 'subject']) if sample != 'all' else ''}
            for ses in [1, 2]:
                e = d['effect_session{}'.format(ses)]
                row.update({'effect_session{}_mean'.format(ses): e.mean(), 'effect_session{}_median'.format(ses): e.median(),
                            'effect_session{}_sd'.format(ses): e.std(),
                            'rt_session{}_incongruent'.format(ses): 1000 * r['session{}_incongruent'.format(ses)].mean(),
                            'rt_session{}_congruent'.format(ses): 1000 * r['session{}_congruent'.format(ses)].mean()})
            t = stats.ttest_rel(d['effect_session2'], d['effect_session1'])
            w = stats.wilcoxon(d['effect_session2'], d['effect_session1'])
            row.update({'change_t': t.statistic, 'change_df': len(d) - 1, 'change_t_p': t.pvalue,
                        'change_wilcoxon_W': w.statistic, 'change_wilcoxon_p': w.pvalue})
            rows.append(row)
        res = pd.DataFrame(rows)
        # accuracy and excluded trials (all participants)
        for col in ['session1_incongruent', 'session1_congruent', 'session2_incongruent', 'session2_congruent']:
            res['accuracy_{}'.format(col)] = 100 * acc[col].mean()
        res['pct_error_trials'] = 100 * excl['n_errors'].sum() / excl['n_trials'].sum()
        res['pct_rt_outlier_trials'] = 100 * excl['n_rt_outliers'].sum() / excl['n_trials'].sum()
        res.round(4).to_csv(os.path.join(out_dir, 'task-stroop_congruency_effect_stats.csv'), index=False)
        print(res.T.to_string())
        print('success: stroop_congruency_effect')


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
            Outputs in <behav_dir>/task-questionnaires/:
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
