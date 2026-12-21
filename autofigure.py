#!/usr/bin/env python3
"""Make a set of figures of a structure in the style of one of the templates here, in one go, with the running CueMol3.

  autofigure.py model.cif                      pastel look, into ./model_fig/
  autofigure.py model.cif --look vivid --site ATP
  autofigure.py model.cif --domains edited.tsv     with a corrected domain table
  autofigure.py design.pdb --look bk            N to C gradient (several protein chains: one colour each)
  autofigure.py model.cif --look at             saturated ribbons, grey inside the helices
  autofigure.py model.cif --look he             one colour per protein, white loops, thick outlined sticks
  autofigure.py model.cif --look at --map emd_1234.map   also the cryo-EM map: map.png and a mesh in site.png
  autofigure.py system.pdb --look at            a protein in its membrane (simulation, or membrane.py): condensed.png
  autofigure.py design.pdb --look bk --binder B --hotspot "chain A and resid 45,48"

Opens a new tab per figure in CueMol3 (which needs Command line access: run
`cuemol3 --tritium-cli` once while it is open) and writes
  front.png, side.png (turned 90 degrees), surface.png, site.png (close-up of a ligand), map.png (with --map),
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
BY_CHAIN = {'he'}  # looks with one colour per protein chain by default, as in their papers
# per look: commands for the overall views only (HE: loops as white tubes), and the weight of the residue labels
OVERALL_EXTRA = {'he': ['add_paint m, "(protein & !helix & !sheet)", hemain_9, object']}
LABEL_WEIGHT = {'he': 'normal'}
LABEL_SIZE = {'he': 30}
CUT_FRONT = {'he'}  # close-ups without the ribbon in front of the ligand (whole turns of it), as in their papers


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


def overall(xyz, m, aspect, depth=None):
    v = xyz @ m.T
    lo, hi = v.min(0), v.max(0)
    size = hi - lo + 6
    return view(m, m.T @ ((lo + hi) / 2), 1.08 * max(size[1], size[0] / aspect), depth and round(depth * size[2]))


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


def site_view(lig, xyz, sticks=None, polar=None):
    """Look at the ligand along the direction with the least in front of it, its broad side to the viewer.
    With sticks (one array of atoms per residue drawn), also keep the ligand clear of them, the sticks clear of
    each other and the hydrogen bonds (polar: pairs of ligand and residue atoms) across the view, not along it."""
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
    z = dirs[np.argmin(score)]
    p = (lig - c) - np.outer((lig - c) @ z, z)
    x = np.linalg.svd(p)[2][0]
    return np.array([x, np.cross(z, x), z]), c


def place_labels(residues, lig, m, c, zoom, lig_weight=3, font=14):
    """For each residue pick the side-chain atom whose label covers the fewest atoms and labels."""
    w, h = 0.065 * zoom * font / 14, 0.025 * zoom * font / 14  # size of a label, which starts at the atom and runs to the right
    flat = lambda p: ((np.asarray(p) - c) @ m.T)[:, :2]
    side = [{n: p for n, p in at.items() if n not in ('N', 'C', 'O') and (n != 'CA' or 'CB' not in at)} for *_, at in residues]
    busy = np.vstack([flat(list(d.values())) for d in side])
    lig, boxes, out = flat(lig), [], []
    for (ch, num, res, at), d in zip(residues, side):
        best = None
        for n, p in d.items():
            x, y = flat([p])[0]
            inside = lambda q: int(((q[:, 0] > x - .1) & (q[:, 0] < x + w) & (q[:, 1] > y - .1) & (q[:, 1] < y + h)).sum())
            hit = sum(abs(x - u) < w * 1.05 and abs(y - v) < h * 1.1 for u, v in boxes)
            cost = 10 * hit + lig_weight * inside(lig) + inside(busy) - 0.3 * np.linalg.norm(np.subtract(p, at['CA']))
            if best is None or cost < best[0]:
                best = cost, n, (x, y)
        boxes.append(best[2])
        out.append((ch, num, res, best[1]))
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

MAPS = {'at': ('AtIsoSurf', 'AtContour')}  # looks with map styles: surface, mesh
# close-ups with side chains only (the residues whose side chain is nearest the ligand, at most SIDE_MAX; no
# main-chain contacts; hydrogen bonds up to 3.3 A) and the ligand on its own renderer with these styles
SIDE_ONLY = {'at': 'AtLigandBallStick AtLigandCPKColoring EgLineAtSite', 'he': 'HeBallStick HeCPKColoring EgLineHeSite'}
SIDE_MAX = 12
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


def prepare_map(path, out, atoms, lig, mesh_sigma, level, frac):
    """Maps for the figures, written beside them: the part around the model (atoms: their coordinates; on a finer
    grid if coarse) and the part around the ligand on a finer grid; the surface level (absolute) and the mesh level
    (mesh_sigma x the standard deviation of the whole map). The scenes keep a copy of the maps."""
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

    lo, hi = box(atoms, 6)
    if lo is None:
        sys.exit(f'{path}: the model lies outside the map')
    step = 0.5 if sp.max() > 1.0 and (hi - lo).max() <= 200 else 1  # coarse, small maps: halve the spacing
    whole = f'{out}_map.mrc'
    write_map(whole, head, resample(d, lo, hi, step), st + lo, step)
    site = None
    if lig is not None:
        lo, hi = box(lig, 8)
        if lo is not None:
            site = f'{out}_site_map.mrc'
            step = 0.5 if sp.max() > 0.8 else 1
            write_map(site, head, resample(d, lo, hi, step), st + lo, step)
    return whole, site, level, mesh_sigma * sigma, sigma


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('model')
    ap.add_argument('--look', choices=LOOKS, default='pastel')
    ap.add_argument('--palette')
    ap.add_argument('--by', choices=('auto', 'coords', 'chain', 'pfam', 'gradient'),
                    help='auto: domains from CATH, SCOP or TED by PDB ID, else from the coordinates (default, except for bk: '
                         'gradient along a single protein chain, else chain; he: chain)')
    ap.add_argument('--id', help='PDB ID or UniProt accession to look up, of the protein or a relative (default: from the file)')
    ap.add_argument('--search', action='store_true', help='look up by sequence if the ID gives nothing (sends the sequence to CATH and RCSB)')
    ap.add_argument('--domains', help='domain table to use instead of searching')
    ap.add_argument('--binder', metavar='CHAINS', help='bk look: designed binder, e.g. B or B,C (lavender cartoon on the sand surface of the other chains)')
    ap.add_argument('--hotspot', metavar='SELECTION', help='with --binder: part of the target in orange, e.g. "chain A and resid 45,48"')
    ap.add_argument('--site', help='residue name of the ligand for the close-up (default: the largest that is no additive)')
    ap.add_argument('--show-additives', action='store_true', help='draw lipids, detergents and buffer molecules too')
    ap.add_argument('--no-labels', action='store_true', help='no residue labels in the close-up')
    ap.add_argument('--flip', action='store_true', help='upside down')
    ap.add_argument('--size', default='1600x1800', help='image size of the overall views')
    ap.add_argument('--site-zoom', type=float, default=24, help='height of the close-up in angstroms')
    ap.add_argument('--map', help='cryo-EM map (CCP4 / MRC, also .gz) fitting the model: map.png, and a mesh in site.png (look at)')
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

    chains, het = ac.read_model(model)
    prot = [ch for ch, kind in chains if kind == 'protein']
    binder = [c.strip() for c in a.binder.split(',')] if a.binder else []
    if set(binder) - set(prot) or (binder and not set(prot) - set(binder)):
        sys.exit(f'--binder {a.binder}: give some, not all, of the protein chains {",".join(prot)}')
    by = a.by or ('chain' if a.look in BY_CHAIN else 'auto' if a.look != 'bk' else 'chain' if binder or len(prot) > 1 else 'gradient')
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

    xyz = np.vstack([c['xyz'] for c in chains.values()])
    ax = np.linalg.svd(xyz - xyz.mean(0), full_matrices=False)[2]
    y, x = ax[0], ax[1]
    normal = membrane_normal(chains)
    if normal is not None:  # stand a membrane protein on its membrane, its widest side to the front
        print('  transmembrane helices found: membrane normal upright')
        y = normal * np.sign(normal @ ax[0])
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
        hide = f'set_renderer_selection m/%s{balls}, "({STICK} & !resn {",".join(grey)})"'
        dots.append(hide % grp)
        print('  not drawn:', ' '.join(grey), '(--show-additives)')
    scene('overall', over, (dots if any(k[1] == 'protein' for k in chains) else dots[3:]) + OVERALL_EXTRA.get(a.look, []))
    shot('side', overall(xyz, side, w / h, depth), (w, h))
    shot('front', overall(xyz, m, w / h, depth), (w, h))
    save('overall')
    extra = [hide % group(surf)] if grey else []
    if binder:
        me = 'chain ' + ','.join(binder)
        extra += [f'set_renderer_selection m/{group(surf)}dsurface, "(protein and !({me}))"',
                  f'set_renderer_selection m/{group(surf)}cartoon, "(protein and {me})"']
    scene('surface', surf, extra)
    shot('surface', overall(xyz, m, w / h, depth), (w, h))
    save('surface')

    cand = [n for n in het if n == a.site] if a.site else \
        [r['name'] for r in ac.ligand_rows(het) if r['key'] != 'rest']
    lig = max(cand, key=lambda n: len(het[n][0])) if cand else None
    if a.map:
        heavy = np.array([p for k in chains.values() for at in k['atoms'] for p in at.values()] +
                         [p for mols in het.values() for x in mols for p in x.values()])
        mp, site_map, level, mesh_level, sigma = prepare_map(
            os.path.abspath(a.map), f'{OUT}/{name}', heavy, np.array(list(het[lig][0].values())) if lig else None,
            a.mesh_sigma, a.map_level, 0.4)
        print(f'  map: surface at {level:.4g}, mesh at {mesh_level:.4g} ({a.mesh_sigma} x sd {sigma:.3g})')
        isosurf, contour = MAPS[a.look]
        # the surface takes the colours of the molecule and is cut to 3 A around it; ambient occlusion as in the papers
        scene('map', over, ['hide m/*', f'load_ccp4 {mp}, isosurf, null, em, iso, null, false',
                            f'set_renderer_styles em/iso, {isosurf}', 'set em/iso.region_mode, full', f'set em/iso.level, {level:.6g}',
                            'set em/iso.target, m', 'set em/iso.bndry_molname, m', 'set aoEnabled, true']
              + ([f'set em/iso.bndry_sel, "(!resn {",".join(grey)})"'] if grey else []))
        shot('map', overall(xyz, m, w / h, depth), (w, h))
        save('map')

    if system and a.look in CONDENSED:
        preset, thick = CONDENSED[a.look]
        res = parse_residues(a.sticks, chains) if a.sticks else \
            lipid_contacts(chains, np.array([p for n in system for x in het[n] for k, p in x.items() if k[0] in 'NOP']))
        pick = ' or '.join(f'(chain {ch} and resid {num})' for ch, num, _, _ in res) or 'none'
        g = group(preset)
        extra = [f'set_renderer_selection m/{g}ballstick, "(resn {",".join(system + cand)})"',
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
    sticks, polar = [], []
    for _, ch, num, res, atoms in sorted(side, key=lambda x: x[0])[:SIDE_MAX]:
        near.setdefault((ch, False), []).append(num)
        label.append((ch, num, res, atoms))
        sticks.append(np.array([p for n, p in atoms.items() if n not in MAIN[:3]]))
        polar += [np.subtract(q, p) for n, q in atoms.items() if n[0] in 'NO' and n not in MAIN
                  for m, p in mol.items() if m[0] in 'NO' and np.linalg.norm(np.subtract(q, p)) < 3.3]
    sv, c = site_view(pts, np.vstack([list(d.values()) for k in chains.values() for d in k['atoms']]),
                      sticks or None, np.array(polar) if polar else None)
    label = place_labels(label, pts, sv, c, a.site_zoom, 10 if a.look in SIDE_ONLY else 3, LABEL_SIZE.get(a.look, 14))
    here = f'chain {mol.chain} and resid {mol.num} and resn {lig}'
    sel = [f'({here})'] + [f"(chain {ch} and resid {','.join(map(str, ns))}" + ('' if main else ' and !(name C,O or (name N and !resn PRO))') + ')'
                           for (ch, main), ns in near.items()]
    g = group(close)
    if a.look in SIDE_ONLY:  # the ligand thin, on a renderer of its own; hydrogen bonds to the side chains drawn
        partner = '(' + ' or '.join(sel[1:]) + ') and !elem H' if sel[1:] else 'none'
        extra = [f'set_renderer_selection m/{g}ballstick, "(({" or ".join(sel[1:]) or "none"}) and !elem H)"',
                 f'create_renderer m, ballstick, lig, "(({here}) and !elem H)"', f'set_renderer_styles m/lig, {SIDE_ONLY[a.look]}',
                 f'analyze_interactions m, "{here}", 3.3, null, null, null, hb, null, "({partner})"', f'set_renderer_styles m/hb, {hb}']
    else:
        extra = [f'set_renderer_selection m/{g}ballstick, "(({" or ".join(sel)}) and !elem H)"',
                 f'analyze_interactions m, "{here}", 3.5, null, null, null, hb, null, protein', f'set_renderer_styles m/hb, {hb}']
    if not a.no_labels:
        extra += [f'set_atom_labels m, "chain {ch} and resid {num} and name {tip}", "{res.capitalize()}{num}", lab' for ch, num, res, tip in label]
        # label renderers take no named style: black with a white rim, set one by one
        extra += [f'set m/lab.{k}, {v}' for k, v in (('color', '#000000'), ('font_size', LABEL_SIZE.get(a.look, 14)),
                                                     ('font_weight', LABEL_WEIGHT.get(a.look, 'bold')),
                                                     ('outline_color', '#FFFFFF'), ('outline_width', 2.5), ('label_on_top', 'true'))]
    print(f'  close-up: {lig} {mol.chain}{mol.num};', ' '.join(f'{r.capitalize()}{n}' for _, n, r, _ in label))
    if a.map and site_map:
        extra += [f'load_ccp4 {site_map}, contour, null, em, mesh, null, false', f'set_renderer_styles em/mesh, {contour}',
                  'set em/mesh.region_mode, full', f'set em/mesh.level, {mesh_level:.6g}', 'set em/mesh.bndry_molname, m',
                  f'set em/mesh.bndry_sel, "({here})"']
    if a.look in CUT_FRONT:  # residues whose CA is nearer the viewer than the ligand and over it on screen, +-4 along the chain
        flat_lig = (pts - c) @ sv.T
        cut = []
        for (ch, kind), k in chains.items():
            if kind != 'protein':
                continue
            rel = (np.array([at['CA'] for at in k['atoms']]) - c) @ sv.T
            over = np.linalg.norm(rel[:, None, :2] - flat_lig[None, :, :2], axis=2).min(1) < 7
            front = np.nonzero(over & (rel[:, 2] > flat_lig[:, 2].max() + 1))[0]
            mask = np.zeros(len(rel), bool)
            for i in front:
                mask[max(0, i - 4):i + 5] = True
            if mask.any():
                cut.append(f"(chain {ch} and resid {','.join(str(n) for n, x in zip(k['num'], mask) if x)})")
        if cut:
            extra.append(f'set_renderer_selection m/{g}ribbon, "(protein and !({" or ".join(cut)}))"')
    # hydrogen bonds on their own: CueMol stops with an error when there are none
    hbonds = [c for c in extra if c.startswith(('analyze_interactions', 'set_renderer_styles m/hb'))]
    scene('site', close, [c for c in extra if c not in hbonds])
    if cli(*hbonds, script=True, check=False) is None:
        print('  no hydrogen bonds to draw')
    slab = 40
    if sticks:  # only as deep as the ligand and the side chains drawn: no ribbon in front of them
        slab = max(16, round(2 * (np.abs((np.vstack([pts] + sticks) - c) @ sv[2]).max() + 3)))
    shot('site', view(sv, c, a.site_zoom, slab), (w, w * 9 // 10))
    save('site')


if __name__ == '__main__':
    main()
