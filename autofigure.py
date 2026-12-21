#!/usr/bin/env python3
"""Make a set of figures of a structure in the style of one of the templates here, in one go, with the running CueMol3.

  autofigure.py model.cif                      pastel look, into ./model_fig/
  autofigure.py model.cif --look vivid --site ATP
  autofigure.py model.cif --domains edited.tsv     with a corrected domain table
  autofigure.py design.pdb --look bk            N to C gradient (several protein chains: one colour each)
  autofigure.py model.cif --look at             saturated ribbons, grey inside the helices
  autofigure.py model.cif --look he             white loops, thick outlined sticks; membrane proteins also top.png;
                                                pocket.png, pocket_site.png; GPCRs (any look): Ballesteros-Weinstein numbers
  autofigure.py model.cif --look at --map emd_1234.map   also the cryo-EM map: map.png and a mesh in site.png
                                                (look he: the mesh in site_map.png, density not modelled grey)
  autofigure.py system.pdb --look at            a protein in its membrane (simulation, or membrane.py): condensed.png
  autofigure.py design.pdb --look bk --binder B --hotspot "chain A and resid 45,48"

Opens a new tab per figure in CueMol3 (which needs Command line access: run
`cuemol3 --tritium-cli` once while it is open) and writes
  front.png, side.png (turned 90 degrees), surface.png, site.png (close-up of a ligand), map.png (with --map),
  top.png (look he, membrane proteins: seen down the membrane normal, helices numbered TM1, TM2, ...),
  pocket.png and pocket_site.png (all looks but bk: the molecule as the close-up sees it with the close-up's place
  marked, and the two side by side; domain names, when the domain table's are short, on front.png),
  condensed.png and condensed_site.png (look at, when the model holds a membrane: 30 or more of one kind of molecule),
  the scenes as .qsc with the styles embedded, and the domain table.
Views: the long axis upright and the widest side to the front; the close-up looks at the
ligand from where the least protein is in the way. --flip turns the model upside down.
"""
import argparse
import os
import subprocess
import sys

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import autocolor as ac

HERE = os.path.dirname(os.path.abspath(__file__))
LOOKS = {  # template folder; overall, close-up, surface presets; palette; H-bond, dots, overall edge styles; slab depth;
         # renderer types of the chain and of the ligands in the overall and surface presets
    'pastel': ('ns', 'NsPastelRendPreset', 'NsPastelSiteRendPreset', 'NsVividSurfRendPreset', 'nspastel',
               'NsCyanAtomIntr', 'NsDisorder', ' EgLineNs', None, 'cartoon', 'ballstick'),
    'vivid': ('ns', 'NsVividRendPreset', 'NsVividSiteRendPreset', 'NsVividSurfRendPreset', 'nsvivid',
              'NsGreenAtomIntr', 'NsDisorder', '', None, 'cartoon', 'ballstick'),
    'bk': ('bk', 'BkRendPreset', 'BkSiteRendPreset', 'BkSurfRendPreset', 'bkpastel',
              'BkAtomIntr', 'BkDisorder', ' EgLineBk', 2.5, 'cartoon', 'ballstick'),  # a deep slab: the far side fades only a little
    'at': ('at', 'AtRendPreset', 'AtSiteRendPreset', 'AtSurfRendPreset', 'atmain',
           'AtAtomIntr', 'AtDisorder', ' EgLineAt', None, 'ribbon', 'cpk'),
    'he': ('he', 'HeRendPreset', 'HeSiteRendPreset', 'HeSurfRendPreset', 'hemain',
           'HeAtomIntr', 'HeDisorder', ' EgLineHe', None, 'ribbon', 'ballstick'),
}
# per look: commands for the overall views only (HE: loops as white tubes), and the weight of the residue labels
OVERALL_EXTRA = {'he': ['add_paint m, "(protein & !helix & !sheet)", hemain_9, object']}
LABEL_WEIGHT = {'he': 'normal'}
LABEL_SIZE = {'he': 46}
LABEL_BOX = {'he': (0.10, 0.045)}  # label size measured in the pictures where the font size alone misleads
LABEL_FONT = {'he': 'Arial'}
ONE_LETTER = {'he'}  # residue labels as Y116 rather than Tyr116


def label_style(look, rend='lab'):
    """Label renderers take no named style: black with a white rim, set one by one."""
    font = [('font_name', LABEL_FONT[look])] if look in LABEL_FONT else []  # otherwise CueMol's default font
    return [f'set m/{rend}.{k}, {v}' for k, v in [
        ('color', '#000000'), ('font_size', LABEL_SIZE.get(look, 14)), ('font_weight', LABEL_WEIGHT.get(look, 'bold')),
        *font, ('outline_color', '#FFFFFF'), ('outline_width', 2.5), ('label_on_top', 'true')]]


def res_label(look, res, num, sup=''):
    """Residue label; sup: a superscript after it (a GPCR's generic number)."""
    return (f'{ONE.get(res, res)}{num}' if look in ONE_LETTER else f'{res.capitalize()}{num}') + sup


def label_width(text):
    """Width of a label in characters, superscripts counted as 0.6."""
    return sum(0.6 if ch in SUP_CHARS else 1 for ch in text)


CUT_FRONT = {'he'}  # close-ups without the ribbon in front of the ligand (whole turns of it), as in their papers
SLAB_PAD = {'he': 10}  # close-ups: depth beyond the atoms drawn (more: the far side fades less)
# HE: grey bars at the membrane's boundaries beside the protein, a view from above the membrane with the
# transmembrane helices numbered, residues bonded to the ligand as sticks, and bridging waters in the close-up
MEMBRANE_FIGS = {'he'}
WATERS = {'he': 'HeSmallCPK HeWaterCPKColoring EgLineHeSite',  # ns: red balls (Siwi, IS621 close-ups)
          'pastel': 'NsSmallCPK DefaultCPKColoring EgLineNsSite', 'vivid': 'NsSmallCPK DefaultCPKColoring'}
LINKED = {'he': 'HeBallStick HeCPKColoring EgLineHe'}
# HE (after the GPCR paper): residue labels with the Ballesteros-Weinstein number as a superscript (from GPCRdb, by
# PDB ID), the ligand named in its own colour, and pocket.png: the receptor with the ligand as balls, seen as the
# close-up is, with a dashed box where the close-up is; pocket_site.png puts the two side by side
GPCR = set(LOOKS)  # GPCRs in any look: Ballesteros-Weinstein numbers, the extracellular side up
# pocket.png and pocket_site.png, after each look's papers: balls, the ligand's own style (None: as the overall view
# draws it); receptor, only the chains by the ligand; mark, how the close-up's place is shown (dashed: dashed box,
# box: black box, circle: red circle); join, dashed lines from it to the close-up; frame round the close-up
# (dashed, line, None); name, the ligand's name with a line to it
POCKET = {
    'he': dict(balls='HeCPK HeLigandCPKColoring EgLineHe', receptor=True, mark='dashed', join=True, frame='dashed', name=True),
    'at': dict(balls=None, receptor=False, mark='box', join=False, frame=None, name=False),  # ATP13A2 Fig 3A-B
    'pastel': dict(balls=None, receptor=False, mark='circle', join=False, frame='line', name=False),  # IS621 Fig 3a-c
    'vivid': dict(balls=None, receptor=False, mark='circle', join=False, frame='line', name=False),
}
LIGAND_NAME = {'he': 'colour', 'pastel': 'colour', 'vivid': 'colour', 'at': 'black'}  # the ligand's name in the close-up
# names of the domains on the overall views (names of 16 characters at most from the domain table; edit it to
# shorten them): outside the molecule in the domain's colour (he: GPCR Fig 1) or black with a line (at: ATP13A2
# Fig 3A), or white on the domain (ns: Siwi Fig 5)
DOMAIN_LABELS = {
    'he': dict(place='outside', colour='domain', line=False, bold=False),
    'at': dict(place='outside', colour='#000000', line=True, bold=False),
    'pastel': dict(place='inside', colour='#FFFFFF', line=False, bold=True),
    'vivid': dict(place='inside', colour='#FFFFFF', line=False, bold=True),
}
FONT_BOLD = '/usr/share/fonts/truetype/msttcorefonts/arialbd.ttf'
HB_CUT = {'he': 3.5}  # hydrogen bonds of side-chain-only close-ups (otherwise 3.3 A)
SUP = str.maketrans('0123456789.ECLIH', '⁰¹²³⁴⁵⁶⁷⁸⁹·ᴱᶜᴸᴵᴴ')
SUP_CHARS = set('⁰¹²³⁴⁵⁶⁷⁸⁹·ᴱᶜᴸᴵᴴ')
FONT_FILE = '/usr/share/fonts/truetype/msttcorefonts/Arial.ttf'  # for the labels drawn on the pictures, if there


def cli(*cmds, script=False, check=True):
    """Run commands in CueMol3; a list as one script. check=False: return None on an error instead of stopping."""
    tmp = None
    if script:
        tmp = os.path.join(OUT, '.cmd.txt')
        open(tmp, 'w').write('\n'.join(cmds) + '\n')
        cmds = (f'run {tmp}',)
    p = subprocess.run([ac.CLI, '-c', '; '.join(cmds)], capture_output=True, text=True, timeout=600)
    if tmp:
        os.unlink(tmp)
    if p.returncode:
        if not check:
            return None
        sys.exit('CueMol3: ' + (p.stdout + p.stderr).strip()[-800:])
    return p.stdout


def view(m, center, zoom, slab=None):
    """set_view for a rotation matrix m (rows: screen x, y and toward the viewer)."""
    x, y, z, w = Rotation.from_matrix(m.T).as_quat()
    c = ', '.join(f'{v:.3f}' for v in center)
    return f"set_view {zoom:.1f}, {slab or 'null'}, null, [{c}], [{w:.5f}, {x:.5f}, {y:.5f}, {z:.5f}], {'false' if slab else 'true'}"


def right_handed(x, y):
    return np.array([x, y, np.cross(x, y)])


def group(preset):
    """Name that CueMol gives to the renderer group of a preset in a new scene."""
    return preset.replace('RendPreset', '').lower() + '_1'


def framing(xyz, m, aspect, depth=None, side_margin=0):
    """Centre, zoom (height of the picture in angstroms) and slab that fit xyz in a picture of this aspect
    (and side_margin angstroms more to the left and right)."""
    v = xyz @ m.T
    lo, hi = v.min(0), v.max(0)
    size = hi - lo + 6 + [2 * side_margin, 0, 0]
    return m.T @ ((lo + hi) / 2), 1.08 * max(size[1], size[0] / aspect), depth and round(depth * size[2])


def tm_label_sites(tms, m, zoom, font=46):
    """Where to put "TM1", "TM2", ... in a picture looking along m[2] (zoom high, square): the CA, near the end of
    each helix that faces the viewer, on the side of the helix away from the bundle and clear of the labels already
    placed. Returns [(chain, number)] in helix order."""
    w, h = 0.075 * zoom * font / 46, 0.033 * zoom * font / 46  # size of a label, which runs right and up from the atom
    flat = lambda p: np.asarray(p) @ m[:2].T
    mid = flat(np.vstack([p for *_, p in tms])).mean(0)
    near = [p @ m[2] for *_, p in tms]
    order = sorted(range(len(tms)), key=lambda i: -np.linalg.norm(flat(tms[i][2]).mean(0) - mid))  # outer helices first
    boxes, out = [], [None] * len(tms)
    for i in order:
        ch, nums, p = tms[i]
        centre = flat(p).mean(0)
        best = None
        for j in np.flatnonzero(near[i] >= near[i].max() - 8):  # the last two turns or so
            x, y = flat(p[j])
            hit = sum(max(0, w - abs(x - u)) * max(0, h - abs(y - v)) for u, v in boxes) / (w * h)
            way = np.subtract((x + w / 2, y + h / 2), centre) @ (centre - mid) / (np.linalg.norm(centre - mid) + 1e-6)
            cost = 20 * hit - 0.3 * way - 0.2 * (near[i][j] - near[i].max())
            if best is None or cost < best[0]:
                best = cost, nums[j], (x, y)
        boxes.append(best[2])
        out[i] = (ch, best[1])
    return out


def overall(xyz, m, aspect, depth=None):
    return view(m, *framing(xyz, m, aspect, depth))


def helix_records(path):
    """(chain, first, last residue number) of the helices that the file lists (mmCIF _struct_conf, PDB HELIX)."""
    import re
    out = []
    if re.search(r'\.(cif|mmcif)$', path, re.I):
        cols = []
        for line in open(path):
            if line.startswith('_struct_conf.'):
                cols.append(line.split('.', 1)[1].strip())
            elif cols and line.startswith('HELX'):
                d = dict(zip(cols, ac._tokens(line)))
                try:
                    out.append((d['beg_auth_asym_id'], int(d['beg_auth_seq_id']), int(d['end_auth_seq_id'])))
                except (KeyError, ValueError):
                    pass
            elif cols and line.startswith('#'):  # end of the loop
                break
    else:
        for line in open(path):
            if line.startswith('HELIX '):
                try:
                    out.append((line[19].strip(), int(line[21:25]), int(line[33:37])))
                except ValueError:
                    pass
    return out


def tm_helices(path, chains, normal, centre):
    """Helices that cross the membrane, in chain and sequence order: [(chain, numbers, CA coordinates)]. Pieces of a
    kinked helix (at most 4 residues apart, running the same way along the normal) are joined; a helix is kept if it
    runs at least 15 A along the normal across the membrane's middle."""
    ca = {(ch, n): at['CA'] for (ch, kind), k in chains.items() if kind == 'protein' for n, at in zip(k['num'], k['atoms'])}
    parts = []
    for ch, b, e in sorted(helix_records(path)):
        nums = [n for n in range(b, e + 1) if (ch, n) in ca]
        if len(nums) < 4:
            continue
        z = (np.array([ca[ch, n] for n in nums]) - centre) @ normal
        way = np.sign(z[-1] - z[0])
        if parts and parts[-1][0] == ch and 0 <= nums[0] - parts[-1][1][-1] <= 5 and parts[-1][2] == way:
            parts[-1][1].extend(nums)
        else:
            parts.append([ch, nums, way])
    out = []
    for ch, nums, _ in parts:
        p = np.array([ca[ch, n] for n in nums])
        z = (p - centre) @ normal
        if np.ptp(z) >= 15 and z.min() < -5 and z.max() > 5:
            out.append((ch, nums, p))
    return out


def first_altloc(path, out):
    """The model with only the first of alternative conformations, written to out, or path itself if it has none
    (CueMol draws and labels every conformation, and its selections cannot tell them apart)."""
    import re
    lines, keep, cols, n = open(path).read().splitlines(), [], [], 0
    cif = re.search(r'\.(cif|mmcif)$', path, re.I)
    for line in lines:
        if cif and line.startswith('_atom_site.'):
            cols.append(line.split('.', 1)[1].strip())
        if line.startswith(('ATOM', 'HETATM')):
            alt = ac._tokens(line)[cols.index('label_alt_id')] if cif and 'label_alt_id' in cols else line[16] if not cif else '.'
            if alt not in '.? A1':
                n += 1
                continue
        keep.append(line)
    if not n:
        return path
    open(out, 'w').write('\n'.join(keep) + '\n')
    print(f'  {n} atoms of second conformations left out')
    return out


def membrane_bars(png, xyz, m, centre, normal, framing_, half=15):
    """Grey bars at the membrane's two boundaries, left and right of the protein, drawn onto a picture; returns
    them as (x, y, width, height)."""
    from PIL import Image, ImageDraw
    im = Image.open(png).convert('RGB')
    W, H = im.size
    c, zoom, _ = framing_
    k = H / zoom  # pixels per angstrom
    px = lambda v: (W / 2 + (v - c) @ m[0] * k, H / 2 - (v - c) @ m[1] * k)
    d = ImageDraw.Draw(im)
    rel = (xyz - centre) @ normal
    out = []
    for b in (half, -half):
        near = xyz[np.abs(rel - b) < 4]
        if not len(near):
            continue
        xs = (near - c) @ m[0] * k + W / 2
        _, y = px(centre + b * normal)
        for x0, x1 in ((xs.min() - 12 * k, xs.min() - 4 * k), (xs.max() + 4 * k, xs.max() + 12 * k)):
            d.rectangle([x0, y - 1.3 * k, x1, y + 1.3 * k], fill=(217, 217, 217))
            out.append((x0, y - 1.3 * k, x1 - x0, 2.6 * k))
    im.save(png)
    return out


HYDROPATHY = dict(zip('ILE VAL LEU PHE CYS MET ALA GLY THR SER TRP TYR PRO HIS GLU GLN ASP ASN LYS ARG'.split(),
                      (4.5, 4.2, 3.8, 2.8, 2.5, 1.9, 1.8, -.4, -.7, -.8, -.9, -1.3, -1.6, -3.2, -3.5, -3.5, -3.5, -3.5, -3.9, -4.5)))


def membrane_normal(chains, mids=None):
    """Mean axis of the transmembrane helices (19-residue hydrophobic stretches about 28 A long), or None.
    A list given as mids receives the middle point of each helix."""
    axes = []
    for (_, kind), c in chains.items():
        if kind != 'protein':
            continue
        kd = np.array([HYDROPATHY.get(n, 0) for n in c['name']])
        ca = np.array([a['CA'] for a in c['atoms']])
        i = 0
        while i + 19 <= len(kd):
            v = ca[i + 15:i + 19].mean(0) - ca[i:i + 4].mean(0)  # helix: 15 residues x 1.5 A
            if kd[i:i + 19].mean() > 1.6 and c['num'][i + 18] - c['num'][i] == 18 and 19 < np.linalg.norm(v) < 25:
                axes.append(v / np.linalg.norm(v))
                if mids is not None:
                    mids.append(ca[i:i + 19].mean(0))
                i += 19
            else:
                i += 1
    if len(axes) < 3:
        return None
    _, s, vt = np.linalg.svd(np.array(axes))
    return vt[0] if s[0] ** 2 / len(axes) > 0.75 else None  # only if they run side by side


def site_view(lig, xyz, sticks=None, polar=None, up=None):
    """Look at the ligand along the direction with the least in front of it, its broad side to the viewer.
    With sticks (one array of atoms per residue drawn), also keep the ligand clear of them, the sticks clear of
    each other and the hydrogen bonds (polar: pairs of ligand and residue atoms) across the view, not along it.
    up: a direction to keep upright (a membrane's normal), looking at most 20 degrees off the horizontal."""
    c = lig.mean(0)
    i = np.arange(800) + 0.5
    ph, th = np.arccos(1 - 2 * i / 800), np.pi * (1 + 5 ** 0.5) * i
    dirs = np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)
    rel = xyz - c
    depth = rel @ dirs.T
    off = np.sqrt(np.maximum((rel ** 2).sum(1)[:, None] - depth ** 2, 0))
    front = ((depth > 3) & (depth < 16) & (off < 7)).sum(0)
    area = 1 - np.abs((lig - c) @ dirs.T).mean(0) / (np.linalg.norm(lig - c, axis=1).mean() + 1e-6)
    score = front / (np.median(front) + 1) - 1.5 * area
    if sticks:
        s = np.vstack(sticks)
        owner = np.repeat(np.arange(len(sticks)), [len(k) for k in sticks])
        other = owner[:, None] != owner[None, :]
        d_ls, d_ss = lig[:, None] - s[None], s[:, None] - s[None]
        for k, z in enumerate(dirs):
            flat = lambda v: np.sqrt(np.maximum((v ** 2).sum(-1) - (v @ z) ** 2, 0))
            # ligand atoms behind a stick atom (the stick 0.5 A nearer the viewer, within 1.2 A on screen)
            hid = ((flat(d_ls) < 1.2) & (d_ls @ z < -0.5)).any(1).mean()
            # atoms of different residues on top of each other on screen
            clash = ((flat(d_ss) < 1.0) & other).sum() / 2 / len(s)
            score[k] += 8 * hid + 2 * clash
        if polar is not None and len(polar):
            v = polar / np.linalg.norm(polar, axis=1, keepdims=True)
            score += np.abs(v @ dirs.T).mean(0)  # hydrogen bonds seen end-on look like solid dots
    if up is not None:
        score = np.where(np.abs(dirs @ up) < np.sin(np.radians(20)), score, np.inf)
        z = dirs[np.argmin(score)]
        x = np.cross(up, z) / np.linalg.norm(np.cross(up, z))
        return np.array([x, np.cross(z, x), z]), c
    z = dirs[np.argmin(score)]
    p = (lig - c) - np.outer((lig - c) @ z, z)
    x = np.linalg.svd(p)[2][0]
    return np.array([x, np.cross(z, x), z]), c


def place_labels(residues, lig, m, c, zoom, lig_weight=3, font=14, aspect=10 / 9, box=None, widths=None):
    """For each residue pick the side-chain atom whose label covers the fewest atoms and labels and stays inside
    the picture (zoom high, aspect times as wide)."""
    # size of a label, which starts at the atom and runs to the right, as a fraction of the picture height
    w0, h = zoom * np.array(box or (0.065 * font / 14, 0.025 * font / 14))  # for 4 characters (widths: per label)
    flat = lambda p: ((np.asarray(p) - c) @ m.T)[:, :2]
    side = [{n: p for n, p in at.items() if n not in ('N', 'C', 'O') and (n != 'CA' or 'CB' not in at)} for *_, at in residues]
    busy = np.vstack([flat(list(d.values())) for d in side])
    lig, boxes, out = flat(lig), [], []
    for i, ((ch, num, res, at), d) in enumerate(zip(residues, side)):
        w = w0 * (widths[i] / 4 if widths else 1)
        best = None
        for n, p in d.items():
            x, y = flat([p])[0]
            inside = lambda q: int(((q[:, 0] > x - .1) & (q[:, 0] < x + w) & (q[:, 1] > y - .1) & (q[:, 1] < y + h)).sum())
            hit = sum(x - 0.1 * w < u + uw and u - 0.1 * w < x + w and abs(y - v) < h * 1.35 for u, v, uw in boxes)
            out_of_picture = x + w > zoom * aspect / 2 or x < -zoom * aspect / 2 or abs(y) + h > zoom / 2
            cost = 25 * hit + lig_weight * inside(lig) + inside(busy) - 0.3 * np.linalg.norm(np.subtract(p, at['CA'])) \
                + 30 * out_of_picture
            if best is None or cost < best[0]:
                best = cost, n, (x, y, w)
        boxes.append(best[2])
        out.append((ch, num, res, best[1]))
    return out


# ---------- GPCRs, the ligand's name and the pocket view ----------

def gpcr_numbers(pdb_id, chains):
    """Ballesteros-Weinstein numbers of a GPCR from GPCRdb, by PDB ID: {(chain, number): superscript} (ECL2 and the
    like in the loops) for the protein chains that align with GPCRdb's sequence (fusions and renumbering allowed),
    and the first residue of TM1 of each (its extracellular end): [(chain, number)]."""
    import re
    import urllib.error
    if not pdb_id or not re.fullmatch(r'[1-9][A-Za-z0-9]{3}', pdb_id):
        return {}, []
    try:
        st = ac.fetch(f'https://gpcrdb.org/services/structure/{pdb_id.upper()}/')
        res = ac.fetch(f"https://gpcrdb.org/services/residues/extended/{st['protein']}/") if st and 'protein' in st else None
    except (urllib.error.URLError, OSError, ValueError) as e:
        print('  GPCRdb not reached:', e)
        return {}, []
    if not res:
        return {}, []
    res = sorted(res, key=lambda x: x['sequence_number'])
    ref = ''.join(x['amino_acid'] for x in res)
    sup = []
    for x in res:
        bw = next((g['label'] for g in x.get('alternative_generic_numbers', []) if g['scheme'] == 'BW'), None) \
            or (x['display_generic_number'] or '').split('x')[0] or None
        seg = x.get('protein_segment') or ''
        sup.append(seg if re.fullmatch(r'[EI]CL\d', seg) else bw)  # the loops by name, as in the papers
    out, tm1 = {}, []
    for (ch, kind), k in chains.items():
        if kind != 'protein':
            continue
        seq = ''.join(ONE.get(n, 'X') for n in k['name'])
        pos = ac.align(seq, ref)
        same = [(num, p - 1) for num, a, p in zip(k['num'], seq, pos) if p and ref[p - 1] == a]
        if len(same) < 50 or len(same) < 0.8 * (pos > 0).sum():
            continue
        out.update({(ch, num): sup[q].translate(SUP) for num, q in same if sup[q]})
        first = [num for num, q in same if (sup[q] or '').startswith('1.')]
        if first:
            tm1.append((ch, first[0]))
    if out:
        print(f"  GPCRdb: {st['protein']}, Ballesteros-Weinstein numbers on the labels, extracellular side up")
    return out, tm1


def colour_of(name, folder):
    """Hex colour of a palette colour name (hemain_10) of a template, or the name if it is a hex colour already."""
    import re
    if name.startswith('#'):
        return name
    m = re.search(rf'<color id="{re.escape(name)}" value="(#[0-9A-Fa-f]{{6}})"', open(f'{HERE}/{folder}/{folder}_style.xml').read())
    return m[1] if m else '#000000'


def text_colour(hex_colour):
    """A colour for text on white: a light one (yellow) darkened until it reads."""
    rgb = np.array([int(hex_colour[i:i + 2], 16) for i in (1, 3, 5)], float)
    lum = rgb @ [0.299, 0.587, 0.114] / 255
    if lum > 0.6:
        rgb *= 0.6 / lum
    return '#%02X%02X%02X' % tuple(np.round(rgb).astype(int))


def ligand_label_site(mol, labels, m, c, zoom, box, text, aspect=10 / 9):
    """Atom of the ligand mol to put its name on: away from the middle of the ligand, clear of the residue labels
    (their atoms, as (x, y) on the picture) and inside the picture."""
    w, h = zoom * np.array(box) * [label_width(text) / 4, 1]
    flat = {n: (p - c) @ m[:2].T for n, p in mol.items() if not n.startswith('H')}
    mid = np.mean(list(flat.values()), axis=0)
    bw, bh = zoom * np.array(box)
    best = None
    for n, (x, y) in flat.items():
        hit = sum(x - 0.1 * w < u + bw * 1.6 and u < x + 1.1 * w and abs(y - v) < h * 1.35 for u, v in labels)
        out = x + w > zoom * aspect / 2 or x < -zoom * aspect / 2 or abs(y) + h > zoom / 2
        cost = 25 * hit + 30 * out - np.linalg.norm([x - mid[0], y - mid[1]])
        if best is None or cost < best[0]:
            best = cost, n
    return best[1]


def dashed(draw, a, b, width, dash, color=(0, 0, 0)):
    """A dashed straight line from a to b (pixels)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n = np.linalg.norm(b - a)
    for t in np.arange(0, n, 2 * dash):
        draw.line([tuple(a + (b - a) * t / n), tuple(a + (b - a) * min(n, t + dash) / n)], fill=color, width=width)


def dashed_box(draw, x0, y0, x1, y1, width, dash):
    for a, b in (((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))):
        dashed(draw, a, b, width, dash)


def font(size, bold=False):
    from PIL import ImageFont
    try:
        return ImageFont.truetype(FONT_BOLD if bold else FONT_FILE, size)
    except OSError:
        return ImageFont.load_default()


def site_box(size, m, centre, zoom, site_c, site_zoom):
    """Where the close-up (site_zoom high, 10:9) lies on a picture of this size, centre and zoom: x0, y0, x1, y1."""
    W, H = size
    sc = np.array([W / 2, H / 2]) + ((np.asarray(site_c) - centre) @ m[:2].T) * [1, -1] * H / zoom
    bw, bh = site_zoom * 10 / 9 / 2 * H / zoom, site_zoom / 2 * H / zoom
    return sc[0] - bw, sc[1] - bh, sc[0] + bw, sc[1] + bh


def pocket_figures(out, size, m, centre, zoom, site_c, site_zoom, lig_xyz, prot_xyz, name, colour, cfg):
    """Mark on pocket.png where the close-up is (cfg mark) and name the ligand with a line to it (cfg name); put
    pocket.png and site.png (framed as cfg frame says) side by side as pocket_site.png, joined by dashed lines
    if cfg join."""
    from PIL import Image, ImageDraw
    W, H = size
    px = lambda p: np.array([W / 2, H / 2]) + ((np.asarray(p) - centre) @ m[:2].T) * [1, -1] * H / zoom
    img = Image.open(f'{out}/pocket.png').convert('RGB')
    d = ImageDraw.Draw(img)
    lw, dash = max(2, H // 400), max(6, H // 90)
    x0, y0, x1, y1 = site_box(size, m, centre, zoom, site_c, site_zoom)
    if cfg['mark'] == 'dashed':
        dashed_box(d, x0, y0, x1, y1, lw, dash)
    elif cfg['mark'] == 'box':
        d.rectangle([x0, y0, x1, y1], outline=(0, 0, 0), width=lw)
    elif cfg['mark'] == 'circle':  # round the ligand
        lp = px(lig_xyz)
        r = 0.6 * np.ptp(lp, axis=0).max() + H / 40
        cx, cy = lp.mean(0)
        d.ellipse([cx - r, cy - r, cx + r, cy + r], outline=(230, 0, 0), width=lw + 1)
    if cfg['name']:
        f = font(H // 28)
        tw, th = d.textbbox((0, 0), name, font=f)[2:]
        lp, pp = px(lig_xyz).mean(0), px(prot_xyz)
        best = None
        for ang in np.radians(np.arange(0, 360, 15)):  # the name about a fifth of the picture from the ligand
            for r in (0.18, 0.25, 0.32):
                tx, ty = lp + r * H * np.array([np.cos(ang), -np.sin(ang)]) - [tw / 2, th / 2]
                if tx < 10 or ty < 10 or tx + tw > W - 10 or ty + th > H - 10:
                    continue
                cover = ((pp[:, 0] > tx - 10) & (pp[:, 0] < tx + tw + 10) & (pp[:, 1] > ty - 10) & (pp[:, 1] < ty + th + 10)).sum()
                in_box = tx + tw > x0 and tx < x1 and ty + th > y0 and ty < y1
                cost = cover + 1000 * in_box + 0.02 * r * H - 10 * (np.sin(ang) > 0)  # above the ligand if it can be
                if best is None or cost < best[0]:
                    best = cost, tx, ty
        if best:
            _, tx, ty = best
            end = np.array([tx + tw / 2, ty + th if ty < lp[1] else ty])
            d.line([tuple(end), tuple(lp)], fill=(0, 0, 0), width=lw)
            d.text((tx, ty), name, font=f, fill=colour, stroke_width=max(2, H // 500), stroke_fill=(255, 255, 255))
    img.save(f'{out}/pocket.png')
    site = Image.open(f'{out}/site.png').convert('RGB')
    s = H / site.height
    site = site.resize((round(site.width * s), H), Image.LANCZOS)
    if cfg['frame'] == 'dashed':
        dashed_box(ImageDraw.Draw(site), lw, lw, site.width - lw - 1, H - lw - 1, lw, dash)
    elif cfg['frame'] == 'line':
        ImageDraw.Draw(site).rectangle([0, 0, site.width - 1, H - 1], outline=(120, 120, 120), width=lw)
    gap = H // 6 if cfg['join'] else H // 25
    both = Image.new('RGB', (W + gap + site.width, H), 'white')
    both.paste(img, (0, 0))
    both.paste(site, (W + gap, 0))
    if cfg['join']:
        d = ImageDraw.Draw(both)
        dashed(d, (x1, y0), (W + gap, 0), lw, dash)
        dashed(d, (x1, y1), (W + gap, H - 1), lw, dash)
    both.save(f'{out}/pocket_site.png')


def domain_labels(png, doms, xyz, m, frame, cfg, avoid=()):
    """Write the names of domains on a picture of the molecule (frame: its centre, zoom): doms [(name, hex colour,
    coordinates)], xyz all atoms drawn. cfg place 'outside' (beside the molecule, with a line if cfg line) or
    'inside' (white with a dark rim, on the domain); clear of the rectangles avoid (x, y, width, height)."""
    from PIL import Image, ImageDraw
    im = Image.open(png).convert('RGB')
    W, H = im.size
    c, zoom, _ = frame
    k = H / zoom
    P = lambda v: np.c_[W / 2 + (np.asarray(v) - c) @ m[0] * k, H / 2 - (np.asarray(v) - c) @ m[1] * k]
    pts = P(xyz)
    tree = cKDTree(pts)
    mid = pts.mean(0)
    d = ImageDraw.Draw(im)
    f = font(H // 34, cfg['bold'])
    lw, pad = max(2, H // 500), H // 80
    placed = list(avoid)
    clear = lambda x, y, tw, th, gap: all(x > u + uw + gap or x + tw + gap < u or y > v + vh + gap or y + th + gap < v
                                          for u, v, uw, vh in placed)
    for name, col, dxyz in doms:
        q = P(dxyz)
        cen = q.mean(0)
        tw, th = d.textbbox((0, 0), name, font=f)[2:]
        spot = None
        if cfg['place'] == 'outside':
            way = cen - mid
            if np.linalg.norm(way) < H / 50:
                way = q[np.argmax(np.linalg.norm(q - mid, axis=1))] - mid
            way = way / (np.linalg.norm(way) + 1e-9)
            for turn in (0, 20, -20, 40, -40, 60, -60):
                a = np.radians(turn)
                u = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]) @ way
                for t in np.arange(0, 1.5 * H, H / 200):
                    x, y = cen + u * t - [tw / 2, th / 2]
                    if x < pad or y < pad or x + tw > W - pad or y + th > H - pad:
                        break
                    near = tree.query_ball_point([x + tw / 2, y + th / 2], np.hypot(tw, th) / 2 + pad)
                    if not near and clear(x, y, tw, th, pad):
                        spot = (x, y)
                        break
                if spot:
                    break
        if spot is None:  # on the domain: its atom nearest its middle where the name meets no other name
            for i in np.argsort(np.linalg.norm(q - cen, axis=1))[:400]:
                x, y = q[i] - [tw / 2, th / 2]
                if pad <= x <= W - tw - pad and pad <= y <= H - th - pad and clear(x, y, tw, th, pad / 2):
                    spot = (x, y)
                    break
            inside = True
        else:
            inside = False
        if spot is None:
            continue
        x, y = spot
        placed.append((x, y, tw, th))
        if inside or cfg['place'] == 'inside':
            fill = cfg['colour'] if cfg['colour'] != 'domain' else text_colour(col)
            rim = (0, 0, 0) if fill == '#FFFFFF' else (255, 255, 255)
        else:
            fill, rim = (text_colour(col) if cfg['colour'] == 'domain' else cfg['colour']), (255, 255, 255)
            if cfg['line']:
                end = q[np.argmin(np.linalg.norm(q - [x + tw / 2, y + th / 2], axis=1))]
                start = np.clip(end, [x, y], [x + tw, y + th])
                d.line([tuple(start), tuple(end)], fill=(0, 0, 0), width=lw)
        d.text((x, y), name, font=f, fill=fill, stroke_width=max(2, H // 400), stroke_fill=rim)
    im.save(png)


def domain_atoms(rows, chains, folder):
    """[(name, hex colour, coordinates)] of the protein rows of a domain table whose names are short enough to
    write on a figure."""
    xyz = {(ch, n): list(at.values()) for (ch, kind), k in chains.items() if kind == 'protein' for n, at in zip(k['num'], k['atoms'])}
    import re
    out, seen = [], set()
    for r in rows:
        name = r.get('name', '')
        if r.get('chain') == '-' or not r.get('ranges') or len(name) > 16 or name in seen or '>' in r.get('color', '') \
                or re.fullmatch(r'unclassified|(chain|strand) \w+|[\d.]+|', name.lower()):  # CATH codes, placeholders
            continue
        seen.add(name)
        p = [q for lo, hi in r['ranges'] for n in range(lo, hi + 1) for q in xyz.get((r['chain'], n), [])]
        if p:
            out.append((name, colour_of(r['color'], folder), np.array(p)))
    return out


# ---------- condensed systems: a protein in its membrane ----------

CONDENSED = {'at': ('AtCondensedRendPreset', 'AtThickBallStick AtCPKColoring EgLineAtThick')}
STICK_MAX = 14
ANCHOR = {'ARG', 'LYS', 'HIS', 'TRP', 'TYR', 'PHE'}  # residues that hold on to the lipid head groups, picked first
ONE = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))


def parse_residues(sel, chains):
    """Residues of a selection of the form [chain X and] resid 65:78,161: [(chain, number, name, atoms)]."""
    import re
    m = re.fullmatch(r'\s*(?:chain\s+(\S+)\s+and\s+)?resid\s+([\d:,\s]+)', sel)
    if not m:
        sys.exit(f'--sticks {sel!r}: give "resid 65:78,161" or "chain A and resid 65:78"')
    want = set()
    for part in m.group(2).replace(' ', '').split(','):
        lo, _, hi = part.partition(':')
        want.update(range(int(lo), int(hi or lo) + 1))
    return [(ch, num, res, atoms) for (ch, kind), k in chains.items() if kind == 'protein' and m.group(1) in (None, ch)
            for num, res, atoms in zip(k['num'], k['name'], k['atoms']) if num in want]


def lipid_contacts(chains, heads):
    """Residues whose side chain reaches the head groups (N, O, P atoms) of the system's molecules: Arg, Lys, His and
    the aromatics within 6 A first, then other residues within 4 A; the nearest first, none within 6 A of one already
    taken (so that the labels have room), at most STICK_MAX."""
    tree, pick = cKDTree(heads), []
    for (ch, kind), k in chains.items():
        if kind != 'protein':
            continue
        for num, res, atoms in zip(k['num'], k['name'], k['atoms']):
            side = [p for n, p in atoms.items() if n not in MAIN]
            if side:
                d = tree.query(np.array(side))[0].min()
                if d < (6 if res in ANCHOR else 4):
                    pick.append((res not in ANCHOR, d, ch, num, res, atoms))
    out, centres = [], []
    for *_, ch, num, res, atoms in sorted(pick, key=lambda x: x[:2]):
        c = np.mean([p for n, p in atoms.items() if n not in MAIN], 0)
        if len(out) < STICK_MAX and all(np.linalg.norm(c - o) > 6 for o in centres):
            out.append((ch, num, res, atoms))
            centres.append(c)
    return out


def condensed_view(m, sticks, prot):
    """Turn the view about its vertical axis (the membrane normal) so that the fewest stick atoms are behind the
    protein or on top of each other; the front view of the overall figures wins a tie."""
    s = np.vstack(sticks)
    owner = np.repeat(np.arange(len(sticks)), [len(k) for k in sticks])
    tree = cKDTree(prot)
    best = None
    for deg in range(0, 360, 10):
        t = np.deg2rad(deg)
        x = np.cos(t) * m[0] + np.sin(t) * m[2]
        v = right_handed(x, m[1])
        ps, pp = s @ v.T, prot @ v.T
        # protein atoms that are in front of a stick atom (more than 1.5 A nearer) and within 1.5 A of it on screen
        near = cKDTree(pp[:, :2]).query_ball_point(ps[:, :2], 1.5)
        hid = np.mean([any(pp[j, 2] > z + 1.5 for j in js) for js, z in zip(near, ps[:, 2])])
        d = np.linalg.norm(ps[:, None, :2] - ps[None, :, :2], axis=2)
        clash = ((d < 1.0) & (owner[:, None] != owner[None])).sum() / 2 / len(s)
        score = hid + 0.5 * clash + 0.001 * min(deg, 360 - deg) / 10
        if best is None or score < best[0]:
            best = score, v
    return best[1]


# ---------- cryo-EM maps (CCP4 / MRC) ----------

MAPS = {'at': ('AtIsoSurf', 'AtContour'), 'he': ('HeIsoSurf', 'HeContour')}  # looks with map styles: surface, mesh
MAP_REST = {'he': 'HeRestIsoSurf'}  # looks that show the density the model leaves out, grey
# close-ups with side chains only (the residues whose side chain is nearest the ligand, at most SIDE_MAX; no
# main-chain contacts; hydrogen bonds up to 3.3 A) and the ligand on its own renderer with these styles
SIDE_ONLY = {'at': 'AtLigandBallStick AtLigandCPKColoring EgLineAtSite', 'he': 'HeBallStick HeLigandCPKColoring EgLineHeSite'}
SIDE_MAX = 12
SIDE_MAX_LOOK = {'he': 9}  # their close-ups name eight or so residues
MESH_APART = {'he'}  # the mesh in a picture of its own (site_map.png), the close-up as in the paper without it
MAIN = ('N', 'C', 'O', 'CA')
MRC_MODES = {0: '<i1', 1: '<i2', 2: '<f4', 6: '<u2', 12: '<f2'}


def read_map(path):
    """Header (1024 bytes, as int32) and the values as an array [z, y, x]."""
    import gzip
    raw = (gzip.open if path.endswith('.gz') else open)(path, 'rb').read()
    head = np.frombuffer(raw, '<i4', 256).copy()
    n, mode, crs = head[0:3], head[3], head[16:19]
    if mode not in MRC_MODES or sorted(crs) != [1, 2, 3]:
        sys.exit(f'{path}: not a CCP4 / MRC map that can be read here (mode {mode})')
    d = np.frombuffer(raw, MRC_MODES[mode], int(np.prod(n)), 1024 + head[23]).astype('<f4').reshape(n[::-1])
    # put the columns, rows and sections in x, y, z order
    order = [3 - crs[2], 3 - crs[1], 3 - crs[0]]  # array axis (z, y, x = 0, 1, 2) of each stored axis
    d = np.transpose(d, np.argsort(order))
    head[0:3], head[4:7] = np.array(d.shape[::-1]), head[4:7][np.argsort(crs)]
    head[16:19] = (1, 2, 3)
    return head, d


def write_map(path, head, d, start, step):
    """Write values d [z, y, x] that sample the grid of head from index start (x, y, z) every step points."""
    h = head.copy()
    fine = round(1 / step)
    h[0:3], h[3], h[4:7], h[7:10], h[23] = d.shape[::-1], 2, np.round(np.asarray(start) * fine), h[7:10] * fine, 0
    with open(path, 'wb') as f:
        f.write(h.astype('<i4').tobytes())
        f.write(d.astype('<f4').tobytes())


def grid_of(head):
    """Grid spacing (x, y, z) and the position of index (0, 0, 0) relative to the start index."""
    cell = np.frombuffer(head[10:13].astype('<i4').tobytes(), '<f4')
    return cell / head[7:10], np.frombuffer(head[49:52].astype('<i4').tobytes(), '<f4')


def resample(d, lo, hi, step):
    """Values at grid indices lo..hi (x, y, z, inclusive) every step points, by cubic interpolation."""
    ax = [np.arange(l, h + 1e-6, step) for l, h in zip(lo, hi)]
    zz, yy, xx = np.meshgrid(ax[2], ax[1], ax[0], indexing='ij')
    return map_coordinates(d, [zz, yy, xx], order=3, mode='nearest')


def prepare_map(path, out, atoms, lig, mesh_sigma, level, frac, rest=None):
    """Maps for the figures, written beside them: the part around the model (atoms: their coordinates; on a finer
    grid if coarse) and the part around the ligand on a finer grid; the surface level (absolute) and the mesh level
    (mesh_sigma x the standard deviation of the whole map). rest: coordinates of the atoms drawn; also write the
    density they leave out (more than 3 A from them, pieces over 40 A^3), or None if there is none to speak of.
    The scenes keep a copy of the maps."""
    head, d = read_map(path)
    sp, org = grid_of(head)
    st = head[4:7]
    sigma = float(d.std())
    if level is None:  # enclose frac x the volume of the model (about 17 A^3 per heavy atom)
        vals = np.sort(d.ravel())[::-1]
        level = float(vals[min(len(vals) - 1, int(frac * len(atoms) * 17 / np.prod(sp)))])

    def box(xyz, margin):
        idx = (xyz - org) / sp - st  # array indices (x, y, z)
        lo = np.maximum(np.floor(idx.min(0) - margin / sp), 0).astype(int)
        hi = np.minimum(np.ceil(idx.max(0) + margin / sp), np.array(d.shape[::-1]) - 1).astype(int)
        return (lo, hi) if (hi > lo).all() else (None, None)

    lo, hi = box(atoms, 6 if rest is None else 10)
    if lo is None:
        sys.exit(f'{path}: the model lies outside the map')
    step = 0.5 if sp.max() > 1.0 and (hi - lo).max() <= 200 else 1  # coarse, small maps: halve the spacing
    whole = f'{out}_map.mrc'
    grid = resample(d, lo, hi, step)
    write_map(whole, head, grid, st + lo, step)
    left = None
    if rest is not None:
        from scipy.ndimage import distance_transform_edt, label
        at = np.round(((rest - org) / sp - st - lo) / step).astype(int)[:, ::-1]  # array indices (z, y, x)
        at = at[((at >= 0) & (at < grid.shape)).all(1)]
        free = np.ones(grid.shape, bool)
        free[tuple(at.T)] = False
        dist = distance_transform_edt(free, sampling=(sp * step)[::-1])
        cut = np.where(dist > 3, grid, np.minimum(grid, grid.min()))
        pieces, n = label(cut > level)
        big = np.bincount(pieces.ravel())[1:] * np.prod(sp * step) > 40
        if big.any():
            keep = np.concatenate([[False], big])[pieces]
            left = f'{out}_rest_map.mrc'
            write_map(left, head, np.where(keep, cut, grid.min()), st + lo, step)
    site = None
    if lig is not None:
        lo, hi = box(lig, 8)
        if lo is not None:
            site = f'{out}_site_map.mrc'
            step = 0.5 if sp.max() > 0.8 else 1
            write_map(site, head, resample(d, lo, hi, step), st + lo, step)
    return whole, site, level, mesh_sigma * sigma, sigma, left


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('model')
    ap.add_argument('--look', choices=LOOKS, default='pastel')
    ap.add_argument('--palette')
    ap.add_argument('--by', choices=('auto', 'coords', 'chain', 'pfam', 'gradient'),
                    help='auto: domains from CATH, SCOP or TED by PDB ID, else from the coordinates (default, except for bk: '
                         'gradient along a single protein chain, else chain)')
    ap.add_argument('--id', help='PDB ID or UniProt accession to look up, of the protein or a relative (default: from the file)')
    ap.add_argument('--search', action='store_true', help='look up by sequence if the ID gives nothing (sends the sequence to CATH and RCSB)')
    ap.add_argument('--domains', help='domain table to use instead of searching')
    ap.add_argument('--binder', metavar='CHAINS', help='bk look: designed binder, e.g. B or B,C (lavender cartoon on the sand surface of the other chains)')
    ap.add_argument('--hotspot', metavar='SELECTION', help='with --binder: part of the target in orange, e.g. "chain A and resid 45,48"')
    ap.add_argument('--site', help='residue name of the ligand for the close-up (default: the largest that is no additive)')
    ap.add_argument('--show-additives', action='store_true', help='draw lipids, detergents and buffer molecules too')
    ap.add_argument('--no-labels', action='store_true', help='no residue labels in the close-up')
    ap.add_argument('--ligand-name', help='name of the ligand on the figures (default: its residue name)')
    ap.add_argument('--flip', action='store_true', help='upside down')
    ap.add_argument('--size', default='1600x1800', help='image size of the overall views')
    ap.add_argument('--site-zoom', type=float, default=24, help='height of the close-up in angstroms')
    ap.add_argument('--map', help='cryo-EM map (CCP4 / MRC, also .gz) fitting the model: map.png, and a mesh in site.png (look at; look he: site_map.png)')
    ap.add_argument('--map-level', type=float, help='surface level of the map, absolute (default: enclose 0.4 x the volume of the model)')
    ap.add_argument('--mesh-sigma', type=float, default=3.5, help='level of the mesh around the ligand, in standard deviations of the map')
    ap.add_argument('--sticks', metavar='SELECTION', help='condensed.png: residues as thick sticks, e.g. "resid 65:78,161:172" '
                    '(default: those holding on to the lipid head groups)')
    ap.add_argument('-o', '--outdir')
    a = ap.parse_args()
    folder, over, close, surf, pal, hb, disorder, edge, depth, chain, balls = LOOKS[a.look]
    if a.binder and (a.look != 'bk' or a.domains or a.by):
        sys.exit('--binder goes with --look bk, without --by and --domains')
    if a.hotspot and not a.binder:
        sys.exit('--hotspot needs --binder')
    pal = a.palette or pal
    if a.map and a.look not in MAPS:
        sys.exit(f'--map goes with --look {" or ".join(MAPS)}')
    name = os.path.splitext(os.path.basename(a.model))[0]
    OUT = os.path.abspath(a.outdir or name + '_fig')
    os.makedirs(OUT, exist_ok=True)
    model = os.path.abspath(a.model)
    if ' ' in model + OUT:
        sys.exit('paths with spaces are not supported')
    trimmed = first_altloc(model, os.path.join(OUT, '.' + os.path.basename(model)))
    if trimmed != model:  # the scenes keep their own copy of the coordinates: the trimmed file goes at the end
        import atexit
        atexit.register(os.unlink, trimmed)
        model = trimmed

    chains, het = ac.read_model(model)
    prot = [ch for ch, kind in chains if kind == 'protein']
    binder = [c.strip() for c in a.binder.split(',')] if a.binder else []
    if set(binder) - set(prot) or (binder and not set(prot) - set(binder)):
        sys.exit(f'--binder {a.binder}: give some, not all, of the protein chains {",".join(prot)}')
    by = a.by or ('auto' if a.look != 'bk' else 'chain' if binder or len(prot) > 1 else 'gradient')
    if a.domains:
        rows = ac.read_tsv(a.domains)
    else:
        rows = ac.table(chains, by, a.id or ac.entry_id(model), a.search) + ac.ligand_rows(het)
        for r in rows:
            if binder and r['kind'] == 'protein':
                r['color'] = 'bkpastel_1' if r['chain'] in binder else 'bkpastel_8'
        if a.hotspot:
            rows.append(dict(chain='-', sel=a.hotspot, name='hotspot', kind='hotspot', key='hotspot', color='bkpastel_9'))  # the last paint wins
        ac.assign(rows, pal)
        ac.write_tsv(rows, f'{OUT}/{name}_domains.tsv')
    for r in rows:
        print(f"  {r['chain']:<3}{r['name'][:40]:<41}{r['color']:<14}{r.get('sel') or ac.fmt(r['ranges'])}")

    sup, tm1 = gpcr_numbers(a.id or ac.entry_id(model), chains) if a.look in GPCR else ({}, [])
    xyz = np.vstack([c['xyz'] for c in chains.values()])
    ax = np.linalg.svd(xyz - xyz.mean(0), full_matrices=False)[2]
    y, x = ax[0], ax[1]
    mids = []
    normal = membrane_normal(chains, mids)
    if normal is not None:
        mids = np.array(mids)
        centre = mids.mean(0) + normal * np.median((mids - mids.mean(0)) @ normal)  # middle of the membrane  # stand a membrane protein on its membrane, its widest side to the front
        print('  transmembrane helices found: membrane normal upright')
        y = normal * np.sign(normal @ ax[0])
        ca = {(ch, n): at['CA'] for (ch, kind), k in chains.items() for n, at in zip(k['num'], k['atoms']) if 'CA' in at}
        ends = [ca[x] for x in tm1 if x in ca]
        if ends and (np.mean(ends, 0) - centre) @ y < 0:  # a GPCR: the extracellular side up
            y = -y
        flat = xyz - xyz.mean(0) - np.outer((xyz - xyz.mean(0)) @ y, y)
        x = np.linalg.svd(flat, full_matrices=False)[2][0]
    y = y * (-1 if a.flip else 1)
    m = right_handed(x, y)
    side = np.array([[0, 0, -1], [0, 1, 0], [1, 0, 0]]) @ m
    w, h = map(int, a.size.split('x'))
    paint = [l for l in ac.script(rows, 'm').splitlines() if not l.startswith(('#', 'clear'))]
    head = [f'load_style_file {HERE}/{folder}/{folder}_style.xml', f'run {HERE}/{folder}/{folder}_scene.txt', f'load_file {model}, null, null, m, null, null, %s, false']

    def scene(tag, preset, extra=()):
        cli(f'create_scene {name}_{tag}')
        cli(*[c.replace('%s', preset) for c in head], *paint, *extra, script=True)

    def shot(tag, v, size):
        cli(v)
        cli(f'export_image {OUT}/{tag}.png, {size[0]}, {size[1]}')
        print('wrote', f'{OUT}/{tag}.png')

    def save(tag):
        cli(f'save_scene {OUT}/{name}_{tag}.qsc, true')

    grp = group(over)
    dots = ['create_renderer m, disorder, dots', f'set m/dots.target, {grp}{chain}',
            f'set_renderer_styles m/dots, {disorder} DefaultHSCPaint{edge}']
    # molecules of a simulated system (lipids and the like, 30 or more copies): only in condensed.png
    system = [n for n in het if len(het[n]) >= 30 and len(het[n][0]) > 5]
    grey = [] if a.show_additives else [n for n in het if (n in ac.ADDITIVE or n in system) and len(het[n][0]) > 5]
    # (console quirk: a comma after a closed bracket splits the argument, hence the outer brackets)
    STICK = 'ligand & !elem H' + (' & (byres (ligand & elem C))' if balls == 'ballstick' else '')
    if grey:
        hide = f'set_renderer_selection m/%s{balls}, "({STICK} & !{ac.resn(grey)})"'
        dots.append(hide % grp)
        print('  not drawn:', ' '.join(grey), '(--show-additives)')
    cand = [n for n in het if n == a.site] if a.site else \
        [r['name'] for r in ac.ligand_rows(het) if r['key'] != 'rest']
    lig = max(cand, key=lambda n: len(het[n][0])) if cand else None
    linked = []
    if a.look in LINKED and lig:  # residues bonded to the ligand (a retinal's lysine), as sticks
        lp = np.array([p for x in het[lig] for p in x.values()])
        linked = [f'(chain {ch} and resid {num})' for (ch, kind), k in chains.items() if kind == 'protein'
                  for num, at in zip(k['num'], k['atoms'])
                  if np.linalg.norm(lp[:, None] - np.array(list(at.values()))[None], axis=2).min() < 2.0]
    link = [f'create_renderer m, ballstick, link, "(({" or ".join(linked)}) and !elem H and !name N,C,O)"',
            f'set_renderer_styles m/link, {LINKED[a.look]}'] if linked else []
    scene('overall', over, (dots if any(k[1] == 'protein' for k in chains) else dots[3:]) + OVERALL_EXTRA.get(a.look, []) + link)
    bars = 14 if a.look in MEMBRANE_FIGS and normal is not None else 0  # room for the membrane's bars
    f_side, f_front = framing(xyz, side, w / h, depth, bars), framing(xyz, m, w / h, depth, bars)
    shot('side', view(side, *f_side), (w, h))
    shot('front', view(m, *f_front), (w, h))
    save('overall')
    doms = domain_atoms(rows, chains, folder) if a.look in DOMAIN_LABELS and not a.no_labels else []
    bar_boxes = []
    if a.look in MEMBRANE_FIGS and normal is not None:
        heavy = np.array([p for (ch, kind), k in chains.items() if kind == 'protein' for at in k['atoms'] for p in at.values()])
        membrane_bars(f'{OUT}/side.png', heavy, side, centre, normal, f_side)
        bar_boxes = membrane_bars(f'{OUT}/front.png', heavy, m, centre, normal, f_front)
        # looking down the membrane normal from the side where less of the protein sticks out (so that the helices
        # show), the transmembrane helices numbered at their near ends (the numbers are not kept in the scene file)
        out = (heavy - centre) @ m[1]
        top = np.array([m[0], -m[2], m[1]]) if (out > 18).sum() <= (out < -18).sum() else np.array([m[0], m[2], -m[1]])
        tms = tm_helices(model, chains, normal, centre)
        if tms and not a.no_labels:
            ends = tm_label_sites(tms, top, framing(xyz, top, 1)[1])
            cli(*[f'set_atom_labels m, "chain {ch} and resid {n} and name CA", "TM{i}", tm' for i, (ch, n) in enumerate(ends, 1)],
                *label_style(a.look, 'tm'), script=True)
        shot('top', overall(xyz, top, 1, depth), (w, w))
        print(f'  membrane: bars at +-15 A in side.png and front.png; top.png with {len(tms)} transmembrane helices')
    if doms:  # (after the bars, which would cover them)
        domain_labels(f'{OUT}/front.png', doms, xyz, m, f_front, DOMAIN_LABELS[a.look], bar_boxes)
        print('  domain names on front.png:', ', '.join(n for n, *_ in doms))
    extra = [hide % group(surf)] if grey else []
    if binder:
        me = 'chain ' + ','.join(binder)
        extra += [f'set_renderer_selection m/{group(surf)}dsurface, "(protein and !({me}))"',
                  f'set_renderer_selection m/{group(surf)}cartoon, "(protein and {me})"']
    scene('surface', surf, extra)
    shot('surface', overall(xyz, m, w / h, depth), (w, h))
    save('surface')

    if a.map:
        heavy = np.array([p for k in chains.values() for at in k['atoms'] for p in at.values()] +
                         [p for mols in het.values() for x in mols for p in x.values()])
        drawn = np.array([p for k in chains.values() for at in k['atoms'] for p in at.values()] +
                         [p for n, mols in het.items() if n not in grey for x in mols for p in x.values()])
        mp, site_map, level, mesh_level, sigma, left = prepare_map(
            os.path.abspath(a.map), f'{OUT}/{name}', heavy, np.array(list(het[lig][0].values())) if lig else None,
            a.mesh_sigma, a.map_level, 0.4, drawn if a.look in MAP_REST else None)
        print(f'  map: surface at {level:.4g}, mesh at {mesh_level:.4g} ({a.mesh_sigma} x sd {sigma:.3g})')
        isosurf, contour = MAPS[a.look]
        # the surface takes the colours of the molecule and is cut to 3 A around it; ambient occlusion as in the papers
        scene('map', over, ['hide m/*', f'load_ccp4 {mp}, isosurf, null, em, iso, null, false',
                            f'set_renderer_styles em/iso, {isosurf}', 'set em/iso.region_mode, full', f'set em/iso.level, {level:.6g}',
                            'set em/iso.target, m', 'set em/iso.bndry_molname, m', 'set aoEnabled, true']
              + ([f'set em/iso.bndry_sel, "(!{ac.resn(grey)})"'] if grey else [])
              + ([f'load_ccp4 {left}, isosurf, null, emr, rest, null, false', f'set_renderer_styles emr/rest, {MAP_REST[a.look]}',
                  'set emr/rest.region_mode, full', f'set emr/rest.level, {level:.6g}'] if left else []))
        shot('map', overall(xyz, m, w / h, depth), (w, h))
        save('map')
        if doms and a.look == 'he':  # the GPCR paper names the parts of its maps
            domain_labels(f'{OUT}/map.png', doms, xyz, m, framing(xyz, m, w / h, depth), DOMAIN_LABELS[a.look])

    if system and a.look in CONDENSED:
        preset, thick = CONDENSED[a.look]
        res = parse_residues(a.sticks, chains) if a.sticks else \
            lipid_contacts(chains, np.array([p for n in system for x in het[n] for k, p in x.items() if k[0] in 'NOP']))
        pick = ' or '.join(f'(chain {ch} and resid {num})' for ch, num, _, _ in res) or 'none'
        g = group(preset)
        extra = [f'set_renderer_selection m/{g}ballstick, "({ac.resn(system + cand)})"',
                 f'create_renderer m, ballstick, thick, "(({pick}) and !elem H and !name N,C,O)"', f'set_renderer_styles m/thick, {thick}']
        scene('condensed', preset, extra)
        prot = np.array([p for (ch, kind), k in chains.items() if kind == 'protein' for at in k['atoms'] for p in at.values()])
        sticks = [np.array([p for n, p in at.items() if n not in MAIN[:3]]) for *_, at in res]
        cv = condensed_view(m, sticks, prot) if sticks else m
        if not a.sticks:  # of residues on top of each other in this view, the first picked stays
            keep, seen = [], []
            for i, st in enumerate(sticks):
                p = st.mean(0) @ cv[:2].T
                if all(np.linalg.norm(p - q) > 5 for q in seen):
                    keep.append(i)
                    seen.append(p)
            res, sticks = [res[i] for i in keep], [sticks[i] for i in keep]
            pick = ' or '.join(f'(chain {ch} and resid {num})' for ch, num, _, _ in res)
            cli(f'set_renderer_selection m/thick, "(({pick}) and !elem H and !name N,C,O)"')
        shot('condensed', overall(xyz, cv, w / h, depth), (w, h))
        print('  condensed system:', ', '.join(system), '| sticks:', ' '.join(f'{ONE.get(r, r)}{n}' for _, n, r, _ in res) or 'none')
        if sticks:  # the sticks close up, labelled with one-letter codes
            pts = np.vstack(sticks)
            v = (pts - pts.mean(0)) @ cv.T
            lo, hi = v.min(0), v.max(0)
            c = pts.mean(0) + cv.T @ ((lo + hi) / 2)
            zoom = max(hi[1] - lo[1], (hi[0] - lo[0]) * 0.9) + 10
            if not a.no_labels:
                lab = place_labels(res, np.zeros((0, 3)), cv, c, zoom, font=36)
                cli(*[f'set_atom_labels m, "chain {ch} and resid {num} and name {tip}", "{ONE.get(r, r)}{num}", lab' for ch, num, r, tip in lab],
                    *[f'set m/lab.{k}, {v}' for k, v in (('color', '#000000'), ('font_size', 36), ('font_weight', 'bold'),
                                                       ('outline_color', '#FFFFFF'), ('outline_width', 2.5), ('label_on_top', 'true'))],
                    script=True)
            shot('condensed_site', view(cv, c, zoom), (w, w * 9 // 10))
        save('condensed')

    if not cand:
        print('no ligand for a close-up' + (f' ({a.site} not found)' if a.site else ''))
        return
    mol = het[lig][0]
    pts = np.array(list(mol.values()))
    lig_name = a.ligand_name or lig
    lig_colour = text_colour(colour_of(next((r['color'] for r in rows if r.get('sel') == ac.resn([lig])), '#000000'), folder))
    # Side chains that touch this ligand; a contact through the main chain shows the whole residue
    near, label, side = {}, [], []
    for (ch, kind), k in chains.items():
        for num, res, atoms in zip(k['num'], k['name'], k['atoms']):
            d = {n: np.linalg.norm(pts - p, axis=1).min() for n, p in atoms.items()}
            if a.look in SIDE_ONLY:
                dist = min((v for n, v in d.items() if n not in MAIN), default=9)
                if kind == 'protein' and dist < 4:
                    side.append((dist, ch, num, res, atoms))
            elif kind == 'protein' and min(d.values()) < 4:
                main = min((d[n] for n in ('N', 'O') if n in d), default=9) < 3.5
                near.setdefault((ch, main), []).append(num)
                label.append((ch, num, res, atoms))
    sticks, polar, side_polar = [], [], []
    for _, ch, num, res, atoms in sorted(side, key=lambda x: x[0])[:SIDE_MAX_LOOK.get(a.look, SIDE_MAX)]:
        near.setdefault((ch, False), []).append(num)
        label.append((ch, num, res, atoms))
        side_polar += [p for n, p in atoms.items() if n[0] in 'NO' and n not in MAIN]
        sticks.append(np.array([p for n, p in atoms.items() if n not in MAIN[:3]]))
        polar += [np.subtract(q, p) for n, q in atoms.items() if n[0] in 'NO' and n not in MAIN
                  for m, p in mol.items() if m[0] in 'NO' and np.linalg.norm(np.subtract(q, p)) < 3.3]
    sv, c = site_view(pts, np.vstack([list(d.values()) for k in chains.values() for d in k['atoms']]),
                      sticks or None, np.array(polar) if polar else None,
                      m[1] if normal is not None else None)
    texts = {(ch, num): res_label(a.look, res, num, sup.get((ch, num), '')) for ch, num, res, _ in label}
    label = place_labels(label, pts, sv, c, a.site_zoom, 10 if a.look in SIDE_ONLY else 3, LABEL_SIZE.get(a.look, 14),
                         box=LABEL_BOX.get(a.look),  # measured boxes are for 4 characters: longer labels wider
                         widths=[label_width(texts[ch, num]) for ch, num, *_ in label] if a.look in LABEL_BOX else None)
    here = f'chain {mol.chain} and resid {mol.num} and {ac.resn([lig])}'
    sel = [f'({here})'] + [f"(chain {ch} and resid {','.join(map(str, ns))}" + ('' if main else ' and !(name C,O or (name N and !resn PRO))') + ')'
                           for (ch, main), ns in near.items()]
    g = group(close)
    hbonds = []  # each pair of commands on its own: CueMol stops with an error when it finds no hydrogen bond
    if a.look in SIDE_ONLY:  # the ligand thin, on a renderer of its own; hydrogen bonds to the side chains drawn
        partner = '(' + ' or '.join(sel[1:]) + ') and !elem H' if sel[1:] else 'none'
        waters = []
        if a.look in WATERS:  # waters that bridge two polar atoms of the ligand and the side chains drawn, at most 6
            pol = np.array([p for n, p in mol.items() if n[0] in 'NO'] + side_polar)
            for ch, num, _, res, atom, p in ac._atoms(model):
                if res in ac.WATER and atom[0] == 'O' and len(pol):
                    d = np.linalg.norm(pol - p, axis=1)
                    if (d < 3.3).sum() >= 2:
                        waters.append((np.linalg.norm(pts - p, axis=1).min(), ch, num, res))
            waters = [f'(chain {ch} and resid {num} and {ac.resn([res])})' for _, ch, num, res in sorted(waters)[:6]]
        extra = [f'set_renderer_selection m/{g}ballstick, "(({" or ".join(sel[1:]) or "none"}) and !elem H)"',
                 f'create_renderer m, ballstick, lig, "(({here}) and !elem H)"', f'set_renderer_styles m/lig, {SIDE_ONLY[a.look]}']
        if waters:
            ws = ' or '.join(waters)
            extra += [f'create_renderer m, cpk, wat, "({ws})"', f'set_renderer_styles m/wat, {WATERS[a.look]}']
            hbonds.append([f'analyze_interactions m, "({ws})", 3.3, null, null, null, hbw, null, "(({here}) or ({partner}) or ({ws}))"',
                           f'set_renderer_styles m/hbw, {hb}'])
        hbonds.insert(0, [f'analyze_interactions m, "{here}", {HB_CUT.get(a.look, 3.3)}, null, null, null, hb, null, "({partner})"', f'set_renderer_styles m/hb, {hb}'])
    else:
        extra = [f'set_renderer_selection m/{g}ballstick, "(({" or ".join(sel)}) and !elem H)"']
        hbonds.append([f'analyze_interactions m, "{here}", 3.5, null, null, null, hb, null, protein', f'set_renderer_styles m/hb, {hb}'])
    if not a.no_labels:
        extra += [f'set_atom_labels m, "chain {ch} and resid {num} and name {tip}", "{texts[ch, num]}", lab'
                  for ch, num, res, tip in label]
        extra += label_style(a.look)
        if a.look in LIGAND_NAME:  # the ligand's name, in its own colour or black
            colour = lig_colour if LIGAND_NAME[a.look] == 'colour' else '#000000'
            at_xyz = {(ch, n): at for (ch, kind), k in chains.items() for n, at in zip(k['num'], k['atoms'])}
            spots = [(at_xyz[ch, num][tip] - c) @ sv[:2].T for ch, num, _, tip in label]
            f = LABEL_SIZE.get(a.look, 14)
            box = LABEL_BOX.get(a.look, (0.065 * f / 14 * 4 / 6, 0.025 * f / 14))  # the default box is for Tyr251
            tip = ligand_label_site(mol, spots, sv, c, a.site_zoom, box, lig_name)
            extra += [f'set_atom_labels m, "({here}) and name {tip}", "{lig_name}", ligl', *label_style(a.look, 'ligl'),
                      f'set m/ligl.color, {colour}']
    print(f'  close-up: {lig} {mol.chain}{mol.num};', ' '.join(texts[ch, n] for ch, n, _, _ in label))
    mesh = []
    if a.map and site_map:
        mesh += [f'load_ccp4 {site_map}, contour, null, em, mesh, null, false', f'set_renderer_styles em/mesh, {contour}',
                  'set em/mesh.region_mode, full', f'set em/mesh.level, {mesh_level:.6g}', 'set em/mesh.bndry_molname, m',
                  f'set em/mesh.bndry_sel, "({here})"']
        if a.look not in MESH_APART:
            extra, mesh = extra + mesh, []
    if a.look in CUT_FRONT:  # residues whose CA is nearer the viewer than the ligand and over it on screen, +-4 along the chain
        flat_lig = (pts - c) @ sv.T
        cut = []
        for (ch, kind), k in chains.items():
            if kind != 'protein':
                continue
            rel = (np.array([at['CA'] for at in k['atoms']]) - c) @ sv.T
            above = np.linalg.norm(rel[:, None, :2] - flat_lig[None, :, :2], axis=2).min(1) < 7
            front = np.nonzero(above & (rel[:, 2] > flat_lig[:, 2].max() + 1))[0]
            mask = np.zeros(len(rel), bool)
            for i in front:
                mask[max(0, i - 4):i + 5] = True
            if mask.any():
                cut.append(f"(chain {ch} and resid {','.join(str(n) for n, x in zip(k['num'], mask) if x)})")
        if cut:
            extra.append(f'set_renderer_selection m/{g}ribbon, "(protein and !({" or ".join(cut)}))"')
    scene('site', close, extra)
    for cmds in hbonds:
        if cli(*cmds, script=True, check=False) is None:
            print('  no hydrogen bonds found by', cmds[0].split(',')[0], cmds[0].split('"')[1][:40])
    slab = 40
    if sticks:  # only as deep as the ligand and the side chains drawn: no ribbon in front of them
        slab = max(16, round(2 * (np.abs((np.vstack([pts] + sticks) - c) @ sv[2]).max() + SLAB_PAD.get(a.look, 3))))
    shot('site', view(sv, c, a.site_zoom, slab), (w, w * 9 // 10))
    if mesh:
        cli(*mesh, script=True)
        shot('site_map', view(sv, c, a.site_zoom, slab), (w, w * 9 // 10))
    save('site')

    if a.look in POCKET:  # the molecule (he: only the chains by the ligand) seen as the close-up is
        cfg = POCKET[a.look]
        rec = (sorted({ch for ch, *_ in label}) or [mol.chain]) if cfg['receptor'] else [ch for ch, kind in chains if kind == 'protein']
        rec_xyz = np.array([p for (ch, kind), k in chains.items() if kind == 'protein' and ch in rec for at in k['atoms'] for p in at.values()])
        g = group(over)
        if cfg['receptor']:
            scene('pocket', over, OVERALL_EXTRA.get(a.look, []) + link + [
                f'set_renderer_selection m/{g}{chain}, "(protein and chain {",".join(rec)})"',
                f'set_renderer_selection m/{g}{balls}, "none"', f'set_renderer_selection m/{g}cpk, "none"',
                f'create_renderer m, cpk, ball, "(({here}) and !elem H)"', f'set_renderer_styles m/ball, {cfg["balls"]}',
                'create_renderer m, disorder, dots', f'set m/dots.target, {g}{chain}', f'set_renderer_styles m/dots, {disorder} DefaultHSCPaint{edge}'])
        else:  # as the overall view
            scene('pocket', over, (dots if any(k[1] == 'protein' for k in chains) else dots[3:]) + OVERALL_EXTRA.get(a.look, []) + link)
        H = w * 9 // 10
        v = rec_xyz @ sv.T
        W = int(H * np.clip((np.ptp(v[:, 0]) + 6) / (np.ptp(v[:, 1]) + 6), 0.6, 1.2))
        pc, pz, _ = framing(np.vstack([rec_xyz, c + a.site_zoom / 2 * np.outer([1, -1], sv[1] + sv[0] * 10 / 9)]), sv, W / H)
        shot('pocket', view(sv, pc, pz), (W, H))
        save('pocket')
        if a.look in DOMAIN_LABELS and not cfg['receptor'] and not a.no_labels:
            x0, y0, x1, y1 = site_box((W, H), sv, pc, pz, c, a.site_zoom)
            domain_labels(f'{OUT}/pocket.png', doms, xyz, sv, (pc, pz, None), DOMAIN_LABELS[a.look], [(x0, y0, x1 - x0, y1 - y0)])
        pocket_figures(OUT, (W, H), sv, pc, pz, c, a.site_zoom, pts, rec_xyz, lig_name, lig_colour, cfg)
        print('wrote', f'{OUT}/pocket_site.png')


if __name__ == '__main__':
    main()
