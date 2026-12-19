#!/usr/bin/env python
# encoding: utf-8
"""
fsf_tools.py
Created by O.Colizoli, 2026
Python version 3.9

Shared helper for writing higher-level FEAT design files (.fsf).
Used by letter_color_imaging_subject.py (level 2: sessions per participant)
and letter_color_imaging_group.py (group localizers, level 3).
"""

def write_higher_level_fsf(fsf_path, output_dir, inputs, ev_names, ev_values, contrasts, mixed_yn, ncopeinputs, group_mem=None, poststats=False):
    """Write a higher-level FEAT design file (inputs = lower-level FEAT directories).

    Args:
        fsf_path (str): where to save the .fsf
        output_dir (str): FEAT output directory (FEAT adds .gfeat)
        inputs (list): lower-level FEAT directories, one per input
        ev_names (list): EV titles
        ev_values (list of lists): EV values per input, shape (n_inputs, n_evs)
        contrasts (list of (name, vector)): contrast names and weights over the EVs
        mixed_yn (int): 3 = fixed effects, 2 = FLAME 1
        ncopeinputs (int): number of lower-level copes; all are analysed
        group_mem (list): variance group per input (default: all 1)
        poststats (bool): cluster thresholding Z > 3.1, p < .05
    """
    n_in, n_ev, n_con = len(inputs), len(ev_names), len(contrasts)
    group_mem = group_mem if group_mem is not None else [1] * n_in
    L = []
    s = lambda key, val: L.append('set fmri({}) {}'.format(key, val))

    # general
    s('version', '6.00'); s('inmelodic', 0); s('level', 2); s('analysis', 2)
    s('relative_yn', 0); s('help_yn', 1); s('featwatcher_yn', 0); s('sscleanup_yn', 0)
    s('outputdir', '"{}"'.format(output_dir))
    s('tr', 3); s('npts', n_in); s('ndelete', 0); s('tagfirst', 1)
    s('multiple', n_in); s('inputtype', 1)
    # pre-stats (not used at higher level)
    s('filtering_yn', 0); s('brain_thresh', 10); s('critical_z', 5.3); s('noise', 0.66); s('noisear', 0.34)
    s('mc', 0); s('sh_yn', 0); s('regunwarp_yn', 0); s('gdc', '""'); s('dwell', 0.0); s('te', 0.0)
    s('signallossthresh', 10); s('unwarp_dir', 'y-'); s('st', 0); s('st_file', '""'); s('bet_yn', 0)
    s('smooth', 0); s('norm_yn', 0); s('perfsub_yn', 0); s('temphp_yn', 0); s('templp_yn', 0); s('melodic_yn', 0)
    # stats
    s('stats_yn', 1); s('prewhiten_yn', 1); s('motionevs', 0); s('motionevsbeta', '""'); s('scriptevsbeta', '""')
    s('robust_yn', 0); s('mixed_yn', mixed_yn); s('randomisePermutations', 5000)
    s('evs_orig', n_ev); s('evs_real', n_ev); s('evs_vox', 0)
    s('ncon_orig', n_con); s('ncon_real', n_con); s('nftests_orig', 0); s('nftests_real', 0); s('constcol', 0)
    # post-stats
    s('poststats_yn', int(poststats)); s('threshmask', '""'); s('thresh', 3); s('prob_thresh', 0.05); s('z_thresh', 3.1)
    s('zdisplay', 0); s('zmin', 2); s('zmax', 8); s('rendertype', 1); s('bgimage', 1); s('tsplot_yn', 0)
    # registration (not used at higher level)
    s('reginitial_highres_yn', 0); s('reginitial_highres_search', 90); s('reginitial_highres_dof', 3)
    s('reghighres_yn', 0); s('reghighres_search', 90); s('reghighres_dof', 'BBR')
    s('regstandard_yn', 0); s('alternateReference_yn', 0); s('regstandard', '""'); s('regstandard_search', 90)
    s('regstandard_dof', 12); s('regstandard_nonlinear_yn', 0); s('regstandard_nonlinear_warpres', 10)
    s('paradigm_hp', 100)
    # lower-level copes
    s('ncopeinputs', ncopeinputs)
    for c in range(1, ncopeinputs + 1):
        s('copeinput.{}'.format(c), 1)
    # inputs
    for i, path in enumerate(inputs, start=1):
        L.append('set feat_files({}) "{}"'.format(i, path))
    s('confoundevs', 0)
    # EVs
    for e, name in enumerate(ev_names, start=1):
        s('evtitle{}'.format(e), '"{}"'.format(name)); s('shape{}'.format(e), 2); s('convolve{}'.format(e), 0)
        s('convolve_phase{}'.format(e), 0); s('tempfilt_yn{}'.format(e), 0); s('deriv_yn{}'.format(e), 0)
        s('custom{}'.format(e), '"dummy"')
        for o in range(0, n_ev + 1):
            s('ortho{}.{}'.format(e, o), 0)
        for i in range(n_in):
            s('evg{}.{}'.format(i + 1, e), ev_values[i][e - 1])
    for i in range(n_in):
        s('groupmem.{}'.format(i + 1), group_mem[i])
    # contrasts
    s('con_mode_old', 'real'); s('con_mode', 'real')
    for c, (name, vec) in enumerate(contrasts, start=1):
        s('conpic_real.{}'.format(c), 1)
        s('conname_real.{}'.format(c), '"{}"'.format(name))
        for e, w in enumerate(vec, start=1):
            s('con_real{}.{}'.format(c, e), w)
    s('conmask_zerothresh_yn', 0)
    for c1 in range(1, n_con + 1):
        for c2 in range(1, n_con + 1):
            if c1 != c2:
                s('conmask{}_{}'.format(c1, c2), 0)
    s('conmask1_1', 0)
    # non-GUI options
    s('alternative_mask', '""'); s('init_initial_highres', '""'); s('init_highres', '""')
    s('init_standard', '""'); s('overwrite_yn', 0)

    with open(fsf_path, 'w') as f:
        f.write('\n'.join(L) + '\n')
