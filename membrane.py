#!/usr/bin/env python3
"""Put a membrane protein into a POPC bilayer, to draw it as a condensed system (autofigure.py --look at: condensed.png).

  membrane.py model.cif                  writes model_membrane.cif: the model with the lipids added as a chain of its own
  membrane.py model.pdb -o out.pdb --margin 50 --seed 2

The bilayer is a drawing aid, not a simulation: copies of a few POPC conformations (lipids/POV.pdb) on a jittered
lattice, 65 A^2 per lipid, phosphates 36 A apart, turned at random. Each lipid tries other conformations, turns and
small shifts until it touches neither the protein nor another lipid, or its place stays empty. The membrane plane
comes from the transmembrane helices of the model (as in autofigure.py).
For a figure of a simulated system, give autofigure.py the simulation's coordinates instead.
"""
import argparse
import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import autocolor as ac
from autofigure import membrane_normal

HERE = os.path.dirname(os.path.abspath(__file__))


def read_conformers(path):
    """[(atom names, elements, coordinates)] of each MODEL of a template."""
    out, names, el, xyz = [], [], [], []
    for line in open(path):
        if line.startswith('HETATM'):
            names.append(line[12:16].strip())
            el.append(line[76:78].strip())
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        elif line.startswith('ENDMDL'):
            out.append((names, el, np.array(xyz)))
            names, el, xyz = [], [], []
    return out


def atoms_of(path):
    """Coordinates of all atoms of the first model (hydrogens too) and the chain IDs in use."""
    xyz, chains = [], set()
    for ch, num, lab, name, atom, p in ac._atoms(path):
        xyz.append(p)
        chains.add(ch)
    return np.array(xyz), chains


def build(model, area, half, margin, seed):
    """Lipids as [(names, elements, coordinates)] around the protein."""
    chains, _ = ac.read_model(model)
    mids = []
    n = membrane_normal(chains, mids)
    if n is None:
        sys.exit(f'{model}: no transmembrane helices found (19 hydrophobic residues in a row, side by side)')
    mids = np.array(mids)
    centre = mids.mean(0) + n * (np.median((mids - mids.mean(0)) @ n))
    x = np.cross(n, [1, 0, 0] if abs(n[0]) < 0.9 else [0, 1, 0])
    x /= np.linalg.norm(x)
    frame = np.array([x, np.cross(n, x), n])  # rows: in-plane x, y and the normal
    xyz, _ = atoms_of(model)
    rel = (xyz - centre) @ frame.T
    band = rel[np.abs(rel[:, 2]) < half + 5]
    radius = np.linalg.norm(band[:, :2], axis=1).max() + margin
    protein = cKDTree(rel)
    confs = read_conformers(os.path.join(HERE, 'lipids', 'POV.pdb'))
    heavy = [np.array([e != 'H' for e in el]) for _, el, _ in confs]
    rng = np.random.default_rng(seed)
    a = np.sqrt(2 * area / np.sqrt(3))  # hexagonal lattice with this area per point
    k = int(radius / a) + 2
    grid = np.array([(a * (i + 0.5 * (j % 2)), a * np.sqrt(3) / 2 * j) for i in range(-k, k + 1) for j in range(-k, k + 1)])
    grid = grid[np.linalg.norm(grid, axis=1) < radius]
    placed, kept = [], []  # coordinates in the membrane frame, for the lipid-lipid check
    for side in (1, -1):
        for p in rng.permutation(grid) + rng.uniform(-1, 1, (len(grid), 2)):
            for attempt in range(20):
                c = rng.integers(len(confs))
                names, el, pos = confs[c]
                tilt = Rotation.from_rotvec(np.append(rng.normal(0, 0.12, 2), 0))
                spin = Rotation.from_rotvec([0, 0, rng.uniform(0, 2 * np.pi)])
                r = (tilt * spin).as_matrix()
                if side < 0:
                    r = np.diag([1, -1, -1]) @ r  # the lower leaflet upside down
                q = pos @ r.T + [p[0] + rng.normal(0, 0.7 * (attempt > 0)), p[1] + rng.normal(0, 0.7 * (attempt > 0)),
                                 side * (half + rng.normal(0, 0.7))]
                if protein.query_ball_point(q[heavy[c]], 2.8, return_length=True).any() or \
                        kept and cKDTree(q[heavy[c]]).count_neighbors(cKDTree(np.vstack(kept)), 2.0):
                    continue  # another conformation, turn or shift may fit; else the place stays empty
                placed.append((names, el, q))
                kept.append(q[heavy[c]])
                break
    return [(names, el, q @ frame + centre) for names, el, q in placed]


def free_chain(used):
    for c in 'MLZYXWVUTSRQPONKJIHGFEDCBA':
        if c not in used:
            return c
    sys.exit('no free chain ID for the lipids')


def write_cif(model, out, lipids, chain):
    lines = open(model).read().splitlines()
    cols, last, ids = [], None, []
    for i, line in enumerate(lines):
        if line.startswith('_atom_site.'):
            cols.append(line.split('.', 1)[1].strip())
        elif cols and line.startswith(('ATOM', 'HETATM')):
            last = i
            ids.append(line.split()[cols.index('id')] if 'id' in cols else '0')
        elif cols and last is not None and not line.startswith(('ATOM', 'HETATM')):
            break
    serial = max((int(s) for s in ids if s.isdigit()), default=0)
    rows = []
    for num, (names, el, q) in enumerate(lipids, 1):
        for name, e, p in zip(names, el, q):
            serial += 1
            v = dict(group_PDB='HETATM', id=serial, type_symbol=e, label_atom_id=name, label_alt_id='.', label_comp_id='POV',
                     label_asym_id=chain + 'LIP', label_entity_id='.', label_seq_id='.', pdbx_PDB_ins_code='?',
                     Cartn_x=f'{p[0]:.3f}', Cartn_y=f'{p[1]:.3f}', Cartn_z=f'{p[2]:.3f}', occupancy='1.00', B_iso_or_equiv='0.00',
                     pdbx_formal_charge='?', auth_seq_id=num, auth_comp_id='POV', auth_asym_id=chain, auth_atom_id=name,
                     pdbx_PDB_model_num=1)
            rows.append(' '.join(str(v.get(c, '?')) for c in cols))
    open(out, 'w').write('\n'.join(lines[:last + 1] + rows + lines[last + 1:]) + '\n')


def write_pdb(model, out, lipids, chain):
    lines = open(model).read().splitlines()
    at = [i for i, l in enumerate(lines) if l.startswith(('ATOM', 'HETATM'))]
    end = next((i for i, l in enumerate(lines) if l.startswith('ENDMDL')), at[-1] + 1)
    last = max(i for i in at if i < end)
    serial = int(lines[last][6:11]) if lines[last][6:11].strip().isdigit() else len(at)
    rows = ['TER']
    for num, (names, el, q) in enumerate(lipids, 1):
        for name, e, p in zip(names, el, q):
            serial += 1
            nm = name if len(name) == 4 else ' ' + name
            rows.append(f'HETATM{serial % 100000:5d} {nm:<4} POV {chain}{num % 10000:4d}    '
                        f'{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          {e:>2}')
    open(out, 'w').write('\n'.join(lines[:last + 1] + rows + lines[last + 1:]) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('model')
    ap.add_argument('-o', '--out', help='output (default: model_membrane with the same extension)')
    ap.add_argument('--margin', type=float, default=40, help='width of the bilayer around the protein, in angstroms')
    ap.add_argument('--area', type=float, default=65, help='area per lipid in each leaflet, square angstroms')
    ap.add_argument('--thickness', type=float, default=36, help='distance between the phosphates of the two leaflets')
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    base, ext = os.path.splitext(a.model)
    out = a.out or base + '_membrane' + ext
    if bool(re.search(r'\.(cif|mmcif)$', a.model, re.I)) != bool(re.search(r'\.(cif|mmcif)$', out, re.I)):
        sys.exit('the output must be of the same format as the model')
    lipids = build(a.model, a.area, a.thickness / 2, a.margin, a.seed)
    chain = free_chain(atoms_of(a.model)[1])
    (write_cif if re.search(r'\.(cif|mmcif)$', a.model, re.I) else write_pdb)(a.model, out, lipids, chain)
    print(f'wrote {out}: {len(lipids)} POPC (residue POV) as chain {chain}')


if __name__ == '__main__':
    main()
