#!/usr/bin/env python
# encoding: utf-8
"""
add_letters_baseline_contrast.py
Run once. Adds contrast 3 'Letter+Symbol>baseline' (weights 1, 1) to the letters localizer templates:
    templates/task-letters_first_level_template.fsf   (level 1: 2 -> 3 contrasts)
    templates/task-letters_second_level_template.fsf  (level 2: 2 -> 3 lower-level copes)
Needed for the SPL ROI (letter_color_imaging_subject.py, ROI_DEFS['SPL']).
The original templates are kept as *_2contrasts.fsf.

Usage: python add_letters_baseline_contrast.py /project/3018051.01/ruggero/analysis/templates
"""
import os, re, sys, shutil

template_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.getcwd(), 'templates')
level1 = os.path.join(template_dir, 'task-letters_first_level_template.fsf')
level2 = os.path.join(template_dir, 'task-letters_second_level_template.fsf')


def backup(path):
    bak = path.replace('.fsf', '_2contrasts.fsf')
    if not os.path.exists(bak):
        shutil.copy(path, bak)
    return bak


def contrast_block(kind):
    return ('\n# Display images for contrast_{k} 3\nset fmri(conpic_{k}.3) 1\n\n'
            '# Title for contrast_{k} 3\nset fmri(conname_{k}.3) "Letter+Symbol>baseline"\n\n'
            '# Real contrast_{k} vector 3 element 1\nset fmri(con_{k}3.1) 1.0\n\n'
            '# Real contrast_{k} vector 3 element 2\nset fmri(con_{k}3.2) 1.0\n').format(k=kind)


# ---------- level 1 ----------
s = open(level1).read()
if 'conname_orig.3' in s:
    print('level 1: contrast 3 already present, nothing changed')
else:
    backup(level1)
    for key in ['ncon_orig', 'ncon_real']:
        s, n = re.subn(r'set fmri\({}\) 2\b'.format(key), 'set fmri({}) 3'.format(key), s)
        assert n == 1, key
    for kind in ['real', 'orig']:
        anchor = 'set fmri(con_{}2.2) 1.0\n'.format(kind)
        assert s.count(anchor) == 1, anchor
        s = s.replace(anchor, anchor + contrast_block(kind))
    masks = ''.join('\n# Mask real contrast/F-test {a} with real contrast/F-test {b}?\nset fmri(conmask{a}_{b}) 0\n'.format(a=a, b=b)
                    for a, b in [(1, 3), (2, 3), (3, 1), (3, 2)])
    anchor = '\n# Do contrast masking at all?'
    assert s.count(anchor) == 1
    s = s.replace(anchor, masks + anchor)
    open(level1, 'w').write(s)
    print('level 1: added contrast 3 (Letter+Symbol>baseline): {}'.format(level1))

# ---------- level 2 ----------
s = open(level2).read()
if 'copeinput.3)' in s:
    print('level 2: cope 3 already an input, nothing changed')
else:
    backup(level2)
    s, n = re.subn(r'set fmri\(ncopeinputs\) 2\b', 'set fmri(ncopeinputs) 3', s)
    assert n == 1, 'ncopeinputs 2 not found'
    m = re.search(r'set fmri\(copeinput\.2\) 1\n', s)
    assert m, 'copeinput.2 not found'
    s = s[:m.end()] + '\n# Use lower-level cope 3 for higher-level analysis\nset fmri(copeinput.3) 1\n' + s[m.end():]
    open(level2, 'w').write(s)
    print('level 2: cope 3 added as input: {}'.format(level2))
