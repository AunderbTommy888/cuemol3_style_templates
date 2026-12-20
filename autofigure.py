#!/usr/bin/env python3
"""Make a set of figures of a structure in the style of one of the templates here, in one go, with the running CueMol3.

  autofigure.py model.cif                      pastel look, into ./model_fig/
  autofigure.py model.cif --look vivid --site ATP
  autofigure.py model.cif --domains edited.tsv     with a corrected domain table
  autofigure.py design.pdb --look bk            N to C gradient (several protein chains: one colour each)
  autofigure.py design.pdb --look bk --binder B --hotspot "chain A and resid 45,48"

Opens a new tab per figure in CueMol3 (which needs Command line access: run
`cuemol3 --tritium-cli` once while it is open) and writes
  front.png, side.png (turned 90 degrees), surface.png, site.png (close-up of a ligand),
  the scenes as .qsc with the styles embedded, and the domain table.
Views: the long axis upright and the widest side to the front; the close-up looks at the
ligand from where the least protein is in the way. --flip turns the model upside down.
"""
import argparse
import os
import subprocess
import sys

import numpy as np
from scipy.spatial.transform import Rotation

import autocolor as ac

HERE = os.path.dirname(os.path.abspath(__file__))
LOOKS = {  # template folder; overall, close-up, surface presets; palette; H-bond, dots, overall edge styles; slab depth
    'pastel': ('ns', 'NsPastelRendPreset', 'NsPastelSiteRendPreset', 'NsVividSurfRendPreset', 'nspastel',
               'NsCyanAtomIntr', 'NsDisorder', ' EgLineNs', None),
    'vivid': ('ns', 'NsVividRendPreset', 'NsVividSiteRendPreset', 'NsVividSurfRendPreset', 'nsvivid',
              'NsGreenAtomIntr', 'NsDisorder', '', None),
    'bk': ('bk', 'BkRendPreset', 'BkSiteRendPreset', 'BkSurfRendPreset', 'bkpastel',
              'BkAtomIntr', 'BkDisorder', ' EgLineBk', 2.5),  # a deep slab: the far side fades only a little
}


def cli(*cmds, script=False):
    """Run commands in CueMol3; a list as one script."""
    tmp = None
    if script:
        tmp = os.path.join(OUT, '.cmd.txt')
        open(tmp, 'w').write('\n'.join(cmds) + '\n')
        cmds = (f'run {tmp}',)
    p = subprocess.run([ac.CLI, '-c', '; '.join(cmds)], capture_output=True, text=True, timeout=600)
    if tmp:
        os.unlink(tmp)
    if p.returncode:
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


def membrane_normal(chains):
    """Mean axis of the transmembrane helices (19-residue hydrophobic stretches about 28 A long), or None."""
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
                i += 19
            else:
                i += 1
    if len(axes) < 3:
        return None
    _, s, vt = np.linalg.svd(np.array(axes))
    return vt[0] if s[0] ** 2 / len(axes) > 0.75 else None  # only if they run side by side


def site_view(lig, xyz):
    """Look at the ligand along the direction with the least in front of it, its broad side to the viewer."""
    c = lig.mean(0)
    i = np.arange(800) + 0.5
    ph, th = np.arccos(1 - 2 * i / 800), np.pi * (1 + 5 ** 0.5) * i
    dirs = np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)
    rel = xyz - c
    depth = rel @ dirs.T
    off = np.sqrt(np.maximum((rel ** 2).sum(1)[:, None] - depth ** 2, 0))
    front = ((depth > 3) & (depth < 16) & (off < 7)).sum(0)
    area = 1 - np.abs((lig - c) @ dirs.T).mean(0) / (np.linalg.norm(lig - c, axis=1).mean() + 1e-6)
    z = dirs[np.argmin(front / (np.median(front) + 1) - 1.5 * area)]
    p = (lig - c) - np.outer((lig - c) @ z, z)
    x = np.linalg.svd(p)[2][0]
    return np.array([x, np.cross(z, x), z]), c


def place_labels(residues, lig, m, c, zoom):
    """For each residue pick the side-chain atom whose label covers the fewest atoms and labels."""
    w, h = 0.065 * zoom, 0.025 * zoom  # size of a label, which starts at the atom and runs to the right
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
            cost = 10 * hit + 3 * inside(lig) + inside(busy) - 0.3 * np.linalg.norm(np.subtract(p, at['CA']))
            if best is None or cost < best[0]:
                best = cost, n, (x, y)
        boxes.append(best[2])
        out.append((ch, num, res, best[1]))
    return out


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
    ap.add_argument('--flip', action='store_true', help='upside down')
    ap.add_argument('--size', default='1600x1800', help='image size of the overall views')
    ap.add_argument('--site-zoom', type=float, default=24, help='height of the close-up in angstroms')
    ap.add_argument('-o', '--outdir')
    a = ap.parse_args()
    folder, over, close, surf, pal, hb, disorder, edge, depth = LOOKS[a.look]
    if a.binder and (a.look != 'bk' or a.domains or a.by):
        sys.exit('--binder goes with --look bk, without --by and --domains')
    if a.hotspot and not a.binder:
        sys.exit('--hotspot needs --binder')
    pal = a.palette or pal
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
    dots = ['create_renderer m, disorder, dots', f'set m/dots.target, {grp}cartoon',
            f'set_renderer_styles m/dots, {disorder} DefaultHSCPaint{edge}']
    grey = [] if a.show_additives else [n for n in het if n in ac.ADDITIVE and len(het[n][0]) > 5]
    # (console quirk: a comma after a closed bracket splits the argument, hence the outer brackets)
    STICK = 'ligand & (byres (ligand & elem C)) & !elem H'
    if grey:
        hide = f'set_renderer_selection m/%sballstick, "({STICK} & !resn {",".join(grey)})"'
        dots.append(hide % grp)
        print('  not drawn:', ' '.join(grey), '(--show-additives)')
    scene('overall', over, dots if any(k[1] == 'protein' for k in chains) else dots[3:])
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
    if not cand:
        print('no ligand for a close-up' + (f' ({a.site} not found)' if a.site else ''))
        return
    lig = max(cand, key=lambda n: len(het[n][0]))
    mol = het[lig][0]
    pts = np.array(list(mol.values()))
    sv, c = site_view(pts, np.vstack([list(d.values()) for k in chains.values() for d in k['atoms']]))
    # Side chains that touch this ligand; a contact through the main chain shows the whole residue
    near, label = {}, []
    for (ch, kind), k in chains.items():
        for num, res, atoms in zip(k['num'], k['name'], k['atoms']):
            d = {n: np.linalg.norm(pts - p, axis=1).min() for n, p in atoms.items()}
            if kind == 'protein' and min(d.values()) < 4:
                main = min((d[n] for n in ('N', 'O') if n in d), default=9) < 3.5
                near.setdefault((ch, main), []).append(num)
                label.append((ch, num, res, atoms))
    label = place_labels(label, pts, sv, c, a.site_zoom)
    here = f'chain {mol.chain} and resid {mol.num} and resn {lig}'
    sel = [f'({here})'] + [f"(chain {ch} and resid {','.join(map(str, ns))}" + ('' if main else ' and !(name C,O or (name N and !resn PRO))') + ')'
                           for (ch, main), ns in near.items()]
    g = group(close)
    extra = [f'set_renderer_selection m/{g}ballstick, "(({" or ".join(sel)}) and !elem H)"',
             f'analyze_interactions m, "{here}", 3.5, null, null, null, hb, null, protein', f'set_renderer_styles m/hb, {hb}']
    if not a.no_labels:
        extra += [f'set_atom_labels m, "chain {ch} and resid {num} and name {tip}", "{res.capitalize()}{num}", lab' for ch, num, res, tip in label]
        # label renderers take no named style: black with a white rim, set one by one
        extra += [f'set m/lab.{k}, {v}' for k, v in (('color', '#000000'), ('font_size', 14), ('font_weight', 'bold'),
                                                     ('outline_color', '#FFFFFF'), ('outline_width', 2.5), ('label_on_top', 'true'))]
    print(f'  close-up: {lig} {mol.chain}{mol.num};', ' '.join(f'{r.capitalize()}{n}' for _, n, r, _ in label))
    scene('site', close, extra)
    shot('site', view(sv, c, a.site_zoom, 40), (w, w * 9 // 10))
    save('site')


if __name__ == '__main__':
    main()
