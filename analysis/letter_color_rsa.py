#!/usr/bin/env python
# encoding: utf-8
"""
letter_color_rsa.py
Created by O.Colizoli
Last update: 23-12-2026
Python version 3.9

Representational similarity analysis (RSA) of the letter patterns in each ROI (analysis side, tables only).
Input: higher_level/fmri/rsa/task-rsa_roi-<ROI>_top<N>_patterns_zstat.csv (run_imaging.py step 9, extract_roi_patterns())
       first_level/roi_inclusion_top<N>.csv (run_imaging.py step 7, roi_quality_summary())
Output: higher_level/fmri/<selection>/task-rsa_demeaned_top<N>/ (or task-rsa_top<N>/ with demean=False)
ROIs: both hemispheres (_L, _R); hypothesis hemispheres V4_R, LSA_L, SPL_L, AG_R.

Conditions: UB/TB = untrained/trained letters in black, UC/TC = untrained/trained letters in color.
Each session has one z-map per letter x black/color (52 patterns); similarity = Pearson r between two patterns,
Fisher z-transformed (arctanh).

Measures (per participant, session and ROI):
  1. Same-letter similarity (main test): a letter in black vs. the same letter in color (its trained color for trained
     letters, its single display color for untrained letters), averaged over trained and over untrained letters.
     z_same:  same-letter black-color similarity.
     z_other: the letter in black vs. the other letters in color of the same training condition (baseline).
     z_index: z_same - z_other (letter-specific black-color similarity).
  2. Condition similarity (4x4, as in the prediction figure): mean similarity of all pairs of DIFFERENT letters
     between (or within) two conditions. Same-letter pairs are left out, so this matrix is separate from measure 1.
     Diagonal cells = similarity between different letters of the same condition.
Shared component: with demean=True (default), the mean pattern over the 52 conditions is subtracted from every pattern,
per participant and session, before correlating (removes the response common to all letters; outputs in task-rsa_demeaned_top<N>/).
With demean=False the raw patterns are used (outputs in task-rsa_top<N>/).
Tests: training x session interaction = (post - pre, trained) - (post - pre, untrained), one-sample t-test against 0
(= the F of the 2x2 within interaction, t^2 = F); simple effects post - pre per condition; preferred vs. yoked
difference in the interaction (independent t-test). JASP tables (wide, per ROI and measure) for the mixed ANOVAs.
Individual differences: the training effect per participant, (1) change = interaction contrast above and (2) post = post-training
trained - untrained, related to word count (1000s of words), PA score and vividness (Pearson and Spearman correlations,
and an OLS model outcome ~ covariate + group).
"""

import os
import itertools
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from IPython import embed as shell # for Oly's debugging only
from letter_color_common import common_class

CONDS = ['UB', 'TB', 'UC', 'TC']
COND_OF = {('untrained', 'black'): 'UB', ('trained', 'black'): 'TB',
           ('untrained', 'color'): 'UC', ('trained', 'color'): 'TC'}
SESSIONS = {'ses-mri01': 'pre', 'ses-mri02': 'post'}
# condition pairs (lower triangle incl. diagonal) and the cross-format pairs of the predictions
COND_PAIRS = [(a, b) for i, a in enumerate(CONDS) for b in CONDS[:i + 1]]


def fisher_z(r):
    return np.arctanh(np.clip(r, -0.999999, 0.999999))


class rsa_class(common_class):
    def __init__(self, subjects, bids_dir, deriv_dir, selection='all', rois=('V4_R', 'V4_L', 'LSA_L', 'LSA_R', 'SPL_L', 'SPL_R', 'AG_R', 'AG_L'), N=100, stat='zstat', demean=True):
        """RSA for the fMRI sample of this selection (stream 'fmri'); rois in order of the hypotheses (V4 primary).
        N: ROI size (number of voxels); demean: subtract the mean pattern over the 52 conditions per participant and session.
        Outputs in task-rsa_demeaned_top<N>/ (demean=True) or task-rsa_top<N>/ (demean=False)."""
        super().__init__(subjects, bids_dir, deriv_dir, stream='fmri', selection=selection)
        self.rois, self.N, self.stat, self.demean = list(rois), N, stat, demean
        self.rsa_in = os.path.join(self.fmri_dir, 'rsa')
        self.rsa_dir = os.path.join(self.out_dir, '{}_top{}'.format('task-rsa_demeaned' if demean else 'task-rsa', N))
        self.figure_dir = os.path.join(self.rsa_dir, 'figures')
        os.makedirs(self.figure_dir, exist_ok=True)


    def included(self, roi):
        """Participants of this selection who pass the ROI inclusion criterion (roi_inclusion_top<N>.csv)."""
        incl = pd.read_csv(os.path.join(self.deriv_dir, 'first_level', 'roi_inclusion_top{}.csv'.format(self.N)))
        ok = incl.loc[incl['include_{}'.format(roi)].astype(bool), 'subject']
        return sorted(set(ok) & set(self.subjects['participant_id']))


    def rsa_similarity(self):
        """Similarity measures per participant, session and ROI (see module notes).

        Output: task-rsa/task-rsa_roi-<ROI>_same_letter.csv       (one row per participant x session x letter)
                task-rsa/task-rsa_roi-<ROI>_condition_pairs.csv   (one row per participant x session x condition pair)
        """
        for roi in self.rois:
            df = pd.read_csv(os.path.join(self.rsa_in, 'task-rsa_roi-{}_top{}_patterns_{}.csv'.format(roi, self.N, self.stat)))
            subjects = self.included(roi)
            df = df[df['subject'].isin(subjects)]
            vox = [c for c in df.columns if c.startswith('voxel_')]
            same_rows, pair_rows = [], []
            for (subject, session), d in df.groupby(['subject', 'session']):
                d = d.reset_index(drop=True)
                X = d[vox].to_numpy(dtype=float)
                if self.demean:
                    X = X - X.mean(axis=0, keepdims=True)   # remove the pattern shared by all 52 conditions
                z = fisher_z(np.corrcoef(X))
                cond = np.array([COND_OF[(t, c)] for t, c in zip(d['trial_type_letter'], d['trial_type_color'])])
                letter = d['letter'].to_numpy()
                info = dict(subject=subject, group=d['group'].iloc[0], session=SESSIONS[session])

                # 1. same-letter black-color similarity
                for i in np.where(d['trial_type_color'] == 'black')[0]:
                    training = d.loc[i, 'trial_type_letter']
                    color_cond = COND_OF[(training, 'color')]
                    j_same = np.where((letter == letter[i]) & (cond == color_cond))[0]
                    j_other = np.where((letter != letter[i]) & (cond == color_cond))[0]
                    same_rows.append(dict(info, letter=letter[i], training=training,
                        color_name=d.loc[j_same[0], 'color_name'],
                        z_same=z[i, j_same[0]], z_other=z[i, j_other].mean(),
                        z_index=z[i, j_same[0]] - z[i, j_other].mean()))

                # 2. condition pairs, different letters only
                diff_letter = letter[:, None] != letter[None, :]
                for a, b in COND_PAIRS:
                    m = (cond[:, None] == a) & (cond[None, :] == b) & diff_letter
                    if a == b:
                        m &= np.triu(np.ones_like(m), 1).astype(bool)   # each pair once
                    pair_rows.append(dict(info, pair='{}-{}'.format(a, b), z=z[m].mean(), n_pairs=int(m.sum())))

            pd.DataFrame(same_rows).to_csv(os.path.join(self.rsa_dir, 'task-rsa_roi-{}_same_letter.csv'.format(roi)), index=False)
            pd.DataFrame(pair_rows).to_csv(os.path.join(self.rsa_dir, 'task-rsa_roi-{}_condition_pairs.csv'.format(roi)), index=False)
            print('{}: N = {}'.format(roi, len(subjects)))
        print('success: rsa_similarity')


    def subject_table(self, roi, measure):
        """Wide table, one row per participant: group, pre_untrained, pre_trained, post_untrained, post_trained.
        measure: 'z_same', 'z_other' or 'z_index' (same-letter measures), or 'pairs' (condition pairs:
        trained = TC-TB, untrained = UC-UB, i.e. black vs. color for different letters)."""
        if measure == 'pairs':
            d = pd.read_csv(os.path.join(self.rsa_dir, 'task-rsa_roi-{}_condition_pairs.csv'.format(roi)))
            d = d[d['pair'].isin(['TC-TB', 'UC-UB'])].copy()
            d['training'] = d['pair'].map({'TC-TB': 'trained', 'UC-UB': 'untrained'})
            value = 'z'
        else:
            d = pd.read_csv(os.path.join(self.rsa_dir, 'task-rsa_roi-{}_same_letter.csv'.format(roi)))
            value = measure
        w = d.groupby(['group', 'subject', 'session', 'training'])[value].mean().unstack(['session', 'training'])
        w.columns = ['{}_{}'.format(s, t) for s, t in w.columns]
        return w[['pre_untrained', 'pre_trained', 'post_untrained', 'post_trained']].reset_index()


    def rsa_tests(self, measures=('z_same', 'z_index', 'pairs')):
        """Training x session tests per ROI and measure, and JASP tables.

        Output: task-rsa/task-rsa_tests.csv (one row per ROI x measure x test)
                task-rsa/jasp/task-rsa_roi-<ROI>_<measure>_jasp.csv (wide: group, pre/post x untrained/trained)
        Tests (paired over participants):
            interaction:      (post - pre, trained) - (post - pre, untrained) vs. 0
            change_trained:   post - pre, trained letters vs. 0
            change_untrained: post - pre, untrained letters vs. 0
            interaction_group: interaction preferred vs. yoked (independent t-test, Welch)
        """
        os.makedirs(os.path.join(self.rsa_dir, 'jasp'), exist_ok=True)
        tests = []
        for roi in self.rois:
            for measure in measures:
                w = self.subject_table(roi, measure)
                w.to_csv(os.path.join(self.rsa_dir, 'jasp', 'task-rsa_roi-{}_{}_jasp.csv'.format(roi, measure)), index=False)
                ch_t = w['post_trained'] - w['pre_trained']
                ch_u = w['post_untrained'] - w['pre_untrained']
                for name, x in [('interaction', ch_t - ch_u), ('change_trained', ch_t), ('change_untrained', ch_u)]:
                    t = stats.ttest_1samp(x, 0)
                    tests.append(dict(roi=roi, measure=measure, test=name, n=len(x), mean=x.mean(), sd=x.std(ddof=1),
                                      t=t.statistic, df=len(x) - 1, p=t.pvalue, dz=x.mean() / x.std(ddof=1)))
                inter = ch_t - ch_u
                groups = sorted(w['group'].unique())
                if len(groups) == 2:
                    a, b = inter[w['group'] == groups[0]], inter[w['group'] == groups[1]]
                    t = stats.ttest_ind(a, b, equal_var=False)
                    tests.append(dict(roi=roi, measure=measure, test='interaction_group ({} - {})'.format(*groups),
                                      n=len(inter), mean=a.mean() - b.mean(), sd=np.nan, t=t.statistic,
                                      df=np.nan, p=t.pvalue, dz=np.nan))
        out = os.path.join(self.rsa_dir, 'task-rsa_tests.csv')
        pd.DataFrame(tests).round(4).to_csv(out, index=False)
        print('Saved: {}'.format(out))
        print('success: rsa_tests')


    def condition_matrices(self, roi):
        """Group-mean 4x4 matrices (mean Fisher z over participants) for pre, post and post - pre."""
        d = pd.read_csv(os.path.join(self.rsa_dir, 'task-rsa_roi-{}_condition_pairs.csv'.format(roi)))
        mats = {}
        for session in ['pre', 'post']:
            g = d[d['session'] == session].groupby('pair')['z'].mean()
            m = np.full((4, 4), np.nan)
            for a, b in COND_PAIRS:
                i, j = CONDS.index(a), CONDS.index(b)
                m[i, j] = m[j, i] = g['{}-{}'.format(a, b)]
            mats[session] = m
        mats['change'] = mats['post'] - mats['pre']
        return mats


    def plot_rsa(self):
        """Per ROI: group-mean 4x4 condition matrices (pre, post, post - pre; as the prediction figure) and the
        same-letter similarity (trained vs. untrained, pre vs. post). Also saves the matrices as CSV.

        Output: task-rsa/figures/task-rsa_roi-<ROI>.pdf, task-rsa/task-rsa_roi-<ROI>_condition_matrices.csv
        """
        for roi in self.rois:
            mats = self.condition_matrices(roi)
            rows = []
            for k, m in mats.items():
                for i, a in enumerate(CONDS):
                    rows.append(dict(matrix=k, row=a, **{b: m[i, j] for j, b in enumerate(CONDS)}))
            pd.DataFrame(rows).to_csv(os.path.join(self.rsa_dir, 'task-rsa_roi-{}_condition_matrices.csv'.format(roi)), index=False)

            fig, axes = plt.subplots(1, 4, figsize=(15, 3.6))
            vmax = np.nanmax([mats['pre'], mats['post']])
            vmin = np.nanmin([mats['pre'], mats['post']])
            lim = np.nanmax(np.abs(mats['change']))
            for ax, k, title in zip(axes[:3], ['pre', 'post', 'change'], ['Before training', 'After training', 'After − before']):
                m = mats[k]
                cmap, lo, hi = ('RdBu_r', -lim, lim) if k == 'change' else ('viridis', vmin, vmax)
                im = ax.imshow(m, cmap=cmap, vmin=lo, vmax=hi)
                for i in range(4):
                    for j in range(4):
                        ax.text(j, i, '{:+.3f}'.format(m[i, j]) if k == 'change' else '{:.3f}'.format(m[i, j]),
                                ha='center', va='center', fontsize=7)
                ax.set_xticks(range(4), CONDS)
                ax.set_yticks(range(4), CONDS)
                ax.set_title(title, fontsize=10)
                fig.colorbar(im, ax=ax, shrink=0.75, label='Fisher z' if k != 'change' else 'Δ Fisher z')

            w = self.subject_table(roi, 'z_same')
            ax = axes[3]
            for training, color in [('untrained', '0.5'), ('trained', '#0072B2')]:
                means = [w['pre_{}'.format(training)].mean(), w['post_{}'.format(training)].mean()]
                sems = [w['pre_{}'.format(training)].sem(), w['post_{}'.format(training)].sem()]
                ax.errorbar([0, 1], means, yerr=sems, marker='o', color=color, label=training, capsize=3)
            ax.set_xticks([0, 1], ['pre', 'post'])
            ax.set_xlim(-0.4, 1.4)
            ax.set_ylabel('Same-letter black–color similarity (Fisher z)')
            ax.set_title('Same letter, black vs. color', fontsize=10)
            ax.legend(frameon=False, fontsize=8)
            ax.spines[['top', 'right']].set_visible(False)
            fig.suptitle('{} (N = {})'.format(roi, len(w)), fontsize=11)
            fig.tight_layout()
            fig.savefig(os.path.join(self.figure_dir, 'task-rsa_roi-{}.pdf'.format(roi)))
            plt.close(fig)
        print('success: plot_rsa')


    def covariates(self):
        """Word count (1000s of words), PA score and vividness per participant of this selection.
        PA score and vividness: <selection>/task-questionnaires/participants_qualia.csv (behavior.dataframe_qualia())."""
        sample = self.get_mri_sample()
        sample = sample[sample['participant_id'].isin(self.subjects['participant_id'])]
        qualia = pd.read_csv(os.path.join(self.out_dir, 'task-questionnaires', 'participants_qualia.csv'))[['participant_id', 'PA_score', 'vividness']]
        cov = sample.merge(qualia, on='participant_id', how='left')
        cov['words_1000'] = cov['words'] / 1000
        return cov.rename(columns={'participant_id': 'subject'})[['subject', 'words_1000', 'PA_score', 'vividness']]


    def rsa_individual_differences(self, measures=('z_same', 'z_index', 'pairs'), covariates=('words_1000', 'PA_score', 'vividness')):
        """Relate the training effect per participant to word count, PA score and vividness.

        Outcomes per ROI and measure (one value per participant):
            change: (post - pre, trained) - (post - pre, untrained)   (the interaction contrast of rsa_tests())
            post:   post-training trained - untrained
        Output: <rsa_dir>/task-rsa_individual_differences.csv       (one row per ROI x measure x outcome x covariate:
                    n, Pearson r and p, Spearman rho and p, OLS slope, t and p of outcome ~ covariate + group)
                <rsa_dir>/task-rsa_individual_differences_data.csv  (per participant: outcomes and covariates, for plots/JASP)
        Notes: participants with a missing covariate are left out of that test (n per row).
        """
        cov = self.covariates()
        rows, data = [], []
        for roi in self.rois:
            for measure in measures:
                w = self.subject_table(roi, measure)
                w['change'] = (w['post_trained'] - w['pre_trained']) - (w['post_untrained'] - w['pre_untrained'])
                w['post'] = w['post_trained'] - w['post_untrained']
                w = w.merge(cov, on='subject', how='left')
                data.append(w.assign(roi=roi, measure=measure)[['roi', 'measure', 'group', 'subject', 'change', 'post'] + list(covariates)])
                for outcome in ['change', 'post']:
                    for c in covariates:
                        d = w[['group', outcome, c]].dropna()
                        r = stats.pearsonr(d[outcome], d[c])
                        rho = stats.spearmanr(d[outcome], d[c])
                        fit = smf.ols('{} ~ {} + C(group)'.format(outcome, c), data=d).fit()
                        rows.append(dict(roi=roi, measure=measure, outcome=outcome, covariate=c, n=len(d),
                                         r=r[0], p_r=r[1], rho=rho[0], p_rho=rho[1],
                                         ols_slope=fit.params[c], ols_t=fit.tvalues[c], ols_p=fit.pvalues[c]))
        out = os.path.join(self.rsa_dir, 'task-rsa_individual_differences.csv')
        pd.DataFrame(rows).round(4).to_csv(out, index=False)
        pd.concat(data).to_csv(os.path.join(self.rsa_dir, 'task-rsa_individual_differences_data.csv'), index=False)
        print('Saved: {}'.format(out))
        print('success: rsa_individual_differences')


    def plot_individual_differences(self, measure='z_same', covariates=('words_1000', 'PA_score', 'vividness')):
        """Scatter plots of the training effect (change and post) against the covariates, one figure per ROI.
        Each panel shows the statistics of task-rsa_individual_differences.csv (Pearson r, Spearman rho, OLS p with group).
        Output: <rsa_dir>/figures/task-rsa_roi-<ROI>_<measure>_individual_differences.pdf"""
        d = pd.read_csv(os.path.join(self.rsa_dir, 'task-rsa_individual_differences_data.csv'))
        res = pd.read_csv(os.path.join(self.rsa_dir, 'task-rsa_individual_differences.csv'))
        fmt_p = lambda p: 'p < .001' if p < .001 else 'p = {}'.format('{:.3f}'.format(p).lstrip('0'))
        fmt_r = lambda r: '{}{}'.format('−' if r < 0 else '', '{:.2f}'.format(abs(r)).lstrip('0'))
        labels = {'words_1000': 'Words read (1000s)', 'PA_score': 'PA score', 'vividness': 'Vividness'}
        for roi in self.rois:
            g = d[(d['roi'] == roi) & (d['measure'] == measure)]
            fig, axes = plt.subplots(2, len(covariates), figsize=(3.3 * len(covariates), 6.4))
            for i, outcome in enumerate(['change', 'post']):
                for j, c in enumerate(covariates):
                    ax = axes[i, j]
                    for group, color in [('preferred', '#0072B2'), ('yoked', '#E69F00')]:
                        h = g[g['group'] == group]
                        ax.scatter(h[c], h[outcome], s=14, color=color, label=group, alpha=0.8)
                    h = g[[c, outcome]].dropna()
                    if len(h) > 2:
                        b = np.polyfit(h[c], h[outcome], 1)
                        xs = np.linspace(h[c].min(), h[c].max(), 10)
                        ax.plot(xs, np.polyval(b, xs), color='0.3', lw=1)
                    ax.axhline(0, color='0.7', lw=0.8, ls='--')
                    st = res[(res['roi'] == roi) & (res['measure'] == measure) & (res['outcome'] == outcome) & (res['covariate'] == c)]
                    if len(st):
                        st = st.iloc[0]
                        ax.text(0.02, 0.98, 'r = {}, {}\nρ = {}, {}\nOLS (+ group): {}\nn = {}'.format(
                                fmt_r(st['r']), fmt_p(st['p_r']), fmt_r(st['rho']), fmt_p(st['p_rho']), fmt_p(st['ols_p']), int(st['n'])),
                                transform=ax.transAxes, ha='left', va='top', fontsize=7,
                                bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.8))
                    ax.set_xlabel(labels.get(c, c))
                    if j == 0:
                        ax.set_ylabel('Training effect, {}'.format('change (post − pre)' if outcome == 'change' else 'post'))
                    ax.spines[['top', 'right']].set_visible(False)
            axes[0, 0].legend(frameon=False, fontsize=8, loc='lower right')
            fig.suptitle('{}: {} (trained − untrained)'.format(roi, measure), fontsize=11)
            fig.tight_layout()
            fig.savefig(os.path.join(self.figure_dir, 'task-rsa_roi-{}_{}_individual_differences.pdf'.format(roi, measure)))
            plt.close(fig)
        print('success: plot_individual_differences')
