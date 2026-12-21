#!/usr/bin/env python3
"""Colour a structure by domain (or chain) for CueMol3, with the palettes of this folder.

  autocolor.py 2hck.cif                      domains from the databases, else from the coordinates
  autocolor.py model.pdb --id 1sui           unpublished model: borders of a relative (PDB ID or UniProt accession)
  autocolor.py model.pdb --search            unpublished model: CATH by sequence (SENDS THE SEQUENCE to CATH and RCSB)
  autocolor.py model.cif --by coords         from the coordinates only (nothing is sent anywhere)
  autocolor.py model.cif --by chain          one colour per chain
  autocolor.py model.cif --by gradient       each protein chain from peach (N) over rose and lavender to blue (C)
  autocolor.py 5guh.cif  --by pfam           Pfam families
  autocolor.py model.cif --domains edited.tsv      your own (edited) domain table

Writes <stem>_domains.tsv (edit it, then pass it back with --domains) and
<stem>_paint.txt, a CueMol script:  run <stem>_paint.txt
With --apply NAME it paints the object NAME of the running CueMol3 at once.

Databases, the first that covers at least half of the chain wins:
  CATH, SCOP2, SCOP   the domains of this PDB entry
  TED                 the CATH team's automatic domains of the AlphaFold model of the same UniProt entry
They are asked by the ID in the file or the one given with --id; only that ID and the accessions and
CATH codes found with it are sent. The entry need not be the same protein: the sequences are aligned
here, and the borders carried over from 30% identity. Only --search sends a sequence: to CATH, and if
CATH recognises less than half of it to RCSB, for a relative with known domains.
Residues outside the database's domains go to the domain they touch most; a large part that it
misses is split off.

From the coordinates: each chain's residue contact graph is cut in two where the fewest contacts
cross for the size of the parts, again and again, until no cut is cheap enough. It knows nothing
of function, so read the result as a first draft. Needs numpy and scipy.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.linalg import eigh
from scipy.spatial.distance import cdist

HERE = os.path.dirname(os.path.abspath(__file__))
CLI = os.path.expanduser('~/.local/opt/CueMol3/resources/cli/tritium_cli')
# Lipids, detergents, buffer and cryo-protectant molecules: drawn grey, never the subject of a close-up
ADDITIVE = set("""LMT LMN DMU BOG BNG LDA C8E C12 Y01 CLR CHS PC1 PCW POV PEE PEF 3PE PX4 LHG LMG CDL PLM OLA OLB OLC MYR STE
 PEG PG4 PGE 1PE P6G EDO GOL MPD DMS SO4 PO4 ACT ACY FMT CIT TRS MES EPE BME DTT IMD NAG BMA MAN FUC""".split())
WATER = {'HOH', 'WAT', 'DOD', 'TIP', 'TIP3', 'SOL'}

# Palette entries by role: protein domains in order, then nucleic-acid strands, then ligands
ROLES = {
    'nspastel': ([4, 2, 1, 3, 5, 6, 7], [8, 4, 2, 3], [8, 2, 1, 3]),
    'nsvivid': ([1, 2, 3, 4, 5, 8, 7], [6, 5, 4, 3], [6, 3, 7, 4]),
    'atmain': ([1, 3, 4, 5, 2, 6, 7], [6, 1, 3, 7], [8]),
    'hemain': ([1, 2, 3, 4, 5, 6, 7, 8], [8, 4, 2, 3], [10, 11, 12, 5]),
    'bkpastel': ([1, 2, 3, 4, 5, 6, 10, 11], [4, 5, 10, 6], [7]),
    'bkpaper': ([1, 3, 6, 4, 7, 5, 8], [9, 4, 7], [2]),
    'nscas': ([1, 2, 3, 4, 5, 6, 7, 8], [9, 10, 6, 4], [9, 6, 3, 4]),
}

# --by gradient: peach, rose, lavender, deep blue of the bk template. In a domain table, any
# colours joined by '>' make a gradient along the row's residues.
GRADIENT = '#FFC29C>#FF9CA3>#9494C4>#5064AC'
GRADIENT_STEPS = 60

# Chosen on a CATH benchmark (see README)
CUT, MIN_SIZE, SWITCH = 1.4, 40, 12


# ---------- reading ----------

def _tokens(line):
    return [a or b or c for a, b, c in re.findall(r"""'((?:[^']|'(?=\S))*)'(?=\s|$)|"((?:[^"]|"(?=\S))*)"(?=\s|$)|(\S+)""", line)]


def _atoms(path):
    """(chain, resseq, label_seq, resname, atom, xyz) of the first model, first altloc."""
    if re.search(r'\.(cif|mmcif)$', path, re.I):
        cols = []
        for line in open(path):
            if line.startswith('_atom_site.'):
                cols.append(line.split('.')[1].strip())
            elif cols and line.startswith(('ATOM', 'HETATM')):
                d = dict(zip(cols, _tokens(line)))
                if d.get('pdbx_PDB_model_num', '1') != '1' or d.get('label_alt_id', '.') not in '.?A1':
                    continue
                ls = d.get('label_seq_id', '.')
                yield (d.get('auth_asym_id') or d['label_asym_id'], int(d.get('auth_seq_id') or ls),
                       int(ls) if ls not in '.?' else None, d.get('auth_comp_id') or d['label_comp_id'],
                       d['label_atom_id'], (float(d['Cartn_x']), float(d['Cartn_y']), float(d['Cartn_z'])))
    else:
        for line in open(path):
            if line.startswith('ENDMDL'):
                return
            if line.startswith(('ATOM', 'HETATM')) and line[16] in ' A1':
                yield (line[21].strip(), int(line[22:26]), None, line[17:20].strip(), line[12:16].strip(),
                       (float(line[30:38]), float(line[38:46]), float(line[46:54])))


class Het(dict):
    """{atom: xyz} of one hetero group, hydrogens left out, with its chain and residue number."""
    def __init__(self, atoms, chain, num):
        super().__init__(atoms)
        self.chain, self.num = chain, num


def read_model(path):
    """{chain: {'kind': protein|nucleic, 'num', 'label', 'name', 'xyz'}} and {residue name: [{atom: xyz}]} of the rest."""
    res = {}
    for ch, num, lab, name, atom, xyz in _atoms(path):
        if name not in WATER:
            res.setdefault((ch, num, name), {'label': lab})[atom] = xyz
    chains, het = {}, {}
    for (ch, num, name), r in res.items():
        if 'CA' in r and 'C' in r and 'N' in r:
            kind, xyz = 'protein', r.get('CB', r['CA'])
        elif 'CA' in r and len(r) == 2 and name != 'CA':  # CA-only trace, not a calcium ion
            kind, xyz = 'protein', r['CA']
        elif "C1'" in r:
            kind, xyz = 'nucleic', r["C1'"]
        else:
            het.setdefault(name, []).append(Het({k: v for k, v in r.items() if k != 'label' and not re.match(r'[0-9]*[HD]', k)}, ch, num))
            continue
        c = chains.setdefault((ch, kind), {'num': [], 'label': [], 'name': [], 'xyz': [], 'atoms': []})
        atoms = {k: v for k, v in r.items() if k != 'label' and not re.match(r'[0-9]*[HD]', k)}
        for k, v in zip(('num', 'label', 'name', 'xyz', 'atoms'), (num, r['label'], name, xyz, atoms)):
            c[k].append(v)
    for c in chains.values():
        c['xyz'] = np.array(c['xyz'])
    # A lone amino acid or nucleotide in a chain is a ligand, not a polymer
    for (ch, kind), c in chains.items():
        if len(c['num']) <= 3:
            for num, name, atoms in zip(c['num'], c['name'], c['atoms']):
                het.setdefault(name, []).append(Het(atoms, ch, num))
    return {k: c for k, c in chains.items() if len(c['num']) > 3}, het


# ---------- domains from coordinates ----------

def contacts(xyz):
    w = 1 / (1 + np.exp(np.clip((cdist(xyz, xyz) - 8) / 1.0, -50, 50)))
    np.fill_diagonal(w, 0)
    return w


def best_cut(w, min_size):
    """The cheapest two-way split: (score, mask). Score = contacts cut / (nA nB)^0.43."""
    n = len(w)
    if n < 2 * min_size:
        return np.inf, None
    deg = w.sum(1) + 1e-9
    s = 1 / np.sqrt(deg)
    _, vec = eigh(np.eye(n) - s[:, None] * w * s[None], subset_by_index=[1, min(3, n - 1)])
    best = (np.inf, None)
    for v in (vec * s[:, None]).T:
        o = np.argsort(v)
        p = w[np.ix_(o, o)]
        inside = np.cumsum(2 * np.tril(p, -1).sum(1))  # weight inside the first k
        cut = np.cumsum(p.sum(1)) - inside
        k = np.arange(1, n + 1)
        ok = slice(min_size - 1, n - min_size)
        sc = cut[ok] / (k[ok] * (n - k[ok])) ** 0.43
        i = int(np.argmin(sc))
        if sc[i] < best[0]:
            m = np.zeros(n, bool)
            m[o[:i + min_size]] = True
            best = (sc[i], m)
    return best


def smooth(w, lab, switch, fixed=None):
    """Relabel along the sequence (Viterbi): contacts to one's own domain against a cost per switch."""
    k = lab.max() + 1
    for turn in range(5):
        # With fixed residues, look at those alone at first: the others have no label worth counting yet
        known = fixed if fixed is not None and turn == 0 else np.ones(len(lab), bool)
        u = np.stack([w[:, known & (lab == j)].sum(1) for j in range(k)], 1)
        if fixed is not None:
            u[fixed, lab[fixed]] += 1e6
        sc, back = u[0].copy(), []
        for i in range(1, len(lab)):
            stay, jump = sc, sc.max() - switch
            back.append(np.where(stay >= jump, np.arange(k), sc.argmax()))
            sc = np.maximum(stay, jump) + u[i]
        new = [int(sc.argmax())]
        for b in reversed(back):
            new.append(int(b[new[-1]]))
        new = np.array(new[::-1])
        if (new == lab).all() and turn:
            break
        lab = new
    return lab


def absorb(w, lab, min_size):
    """Give a domain left too small to the one it touches most."""
    while True:
        ids, n = np.unique(lab, return_counts=True)
        if len(ids) < 2 or n.min() >= min_size:
            return lab
        m = lab == ids[n.argmin()]
        others = [j for j in ids if j != ids[n.argmin()]]
        lab = np.where(m, others[int(np.argmax([w[np.ix_(m, lab == j)].sum() for j in others]))], lab)


def find_domains(xyz, cut=CUT, min_size=MIN_SIZE, switch=SWITCH):
    """Domain label (0, 1, ... in sequence order) of each residue of one chain."""
    w = contacts(xyz)
    todo, done = [np.arange(len(xyz))], []
    while todo:
        idx = todo.pop()
        score, m = best_cut(w[np.ix_(idx, idx)], min_size)
        if score < cut:
            todo += [idx[m], idx[~m]]
        else:
            done.append(idx)
    lab = np.zeros(len(xyz), int)
    for j, idx in enumerate(done):
        lab[idx] = j
    if len(done) > 1:
        lab = absorb(w, smooth(w, lab, switch), min_size)
    first = {}
    return np.array([first.setdefault(j, len(first)) for j in lab])


# ---------- domain tables ----------

def runs(nums, labs):
    """[(label, [(first, last), ...])] with residue numbers, in sequence order."""
    out, prev = {}, None
    for n, j in zip(nums, labs):
        if j == prev:
            out[j][-1][1] = n
        else:
            out.setdefault(j, []).append([n, n])
        prev = j
    return list(out.items())


def stretches(nums):
    """[(first, last), ...] without the numbers that are missing from the model."""
    nums = sorted(set(nums))
    cut = [i for i in range(1, len(nums)) if nums[i] > nums[i - 1] + 1]
    return [(nums[a], nums[b - 1]) for a, b in zip([0] + cut, cut + [len(nums)])]


# ---------- domains from databases ----------

AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))
RCSB = '''query($id:String!){entry(entry_id:$id){polymer_entities{
 entity_poly{pdbx_seq_one_letter_code_can}
 rcsb_polymer_entity_align{reference_database_name reference_database_accession
  aligned_regions{entity_beg_seq_id ref_beg_seq_id length}}
 polymer_entity_instances{rcsb_polymer_entity_instance_container_identifiers{auth_asym_id auth_to_entity_poly_seq_mapping}
  rcsb_polymer_instance_feature{type name feature_id feature_positions{beg_seq_id end_seq_id}}}}}}'''
_cache = {}


def fetch(url, data=None):
    """JSON from a URL; None if it has no such entry (404)."""
    key = (url, data)
    if key not in _cache:
        req = urllib.request.Request(url, data, {'Content-Type': 'application/json', 'User-Agent': 'python-urllib'})
        try:
            _cache[key] = json.load(urllib.request.urlopen(req, timeout=30))
        except urllib.error.HTTPError as e:
            if e.code != 404:
                raise
            _cache[key] = None
    return _cache[key]


def entry_id(path):
    """PDB ID, or UniProt accession of an AlphaFold model, from the file or its name; None if there is none."""
    pid = None
    for n, line in enumerate(open(path)):
        if line.startswith('HEADER'):
            pid = line[62:66]
        elif line.startswith('_entry.id') and len(line.split()) > 1:
            pid = line.split()[1].strip('\'"')
        if pid or n > 200:
            break
    for x in (pid, os.path.splitext(os.path.basename(path))[0]):
        af = re.match(r'AF-([A-Z0-9]{6,10})-F1\b', x or '')
        if af:
            return af[1]
        if x and re.fullmatch(r'[1-9][A-Za-z0-9]{3}', x) and not x.isdigit():
            return x.lower()
    return None


def superfamily(code):
    """Name of a CATH superfamily; the code itself if it has none."""
    try:
        d = fetch(f'https://www.cathdb.info/version/v4_3_0/api/rest/superfamily/{code}') if code.count('.') == 3 else None
        return (d or {}).get('data', {}).get('classification_name') or code
    except (OSError, ValueError):
        return code


def ted(accession, where):
    """{domain: (name, [(first, last)])} of a UniProt entry; where: {its residue number: position in our sequence}."""
    out = {}
    for x in (fetch(f'https://ted.cathdb.info/api/v1/uniprot/summary/{accession}') or {}).get('data', []):
        pos = []
        for seg in x['chopping'].split('_'):
            a, b = map(int, seg.split('-'))
            pos += [where[n] for n in range(a, b + 1) if n in where]
        if pos:
            name = superfamily(x['cath_label']) if x['cath_label'] not in ('-', '', None) else 'unclassified'
            out[x['ted_id']] = (name, [(p, p) for p in pos])
    return out


def annotation(ref):
    """What is known of a PDB entry or a UniProt accession:
    {chain: {'num': {residue number: position}, 'seq', 'sources': function giving (source, {domain: (name, [(first, last)])})}}"""
    if len(ref) == 4:
        return pdb_annotation(ref)
    req = urllib.request.Request(f'https://rest.uniprot.org/uniprotkb/{ref.upper()}.fasta', headers={'User-Agent': 'python-urllib'})
    try:
        fasta = urllib.request.urlopen(req, timeout=30).read().decode()
    except urllib.error.HTTPError as e:
        raise LookupError(f'{ref}: UniProt says {e.code}')
    seq = ''.join(fasta.split('\n')[1:])
    if not seq:
        raise LookupError(f'{ref}: no sequence in UniProt')
    return {'': dict(num={}, seq=seq, sources=lambda: iter([('TED', ted(ref.upper(), {n: n for n in range(1, len(seq) + 1)}))]))}


def pdb_annotation(pdb_id):
    body = json.dumps({'query': RCSB, 'variables': {'id': pdb_id.upper()}}).encode()
    entry = ((fetch('https://data.rcsb.org/graphql', body) or {}).get('data') or {}).get('entry')
    if not entry:
        raise LookupError(f'{pdb_id}: no such PDB entry')

    def cath(ch):
        for kind in ('cath', 'cath_b'):  # the release, then the daily update
            d, out = fetch(f'https://www.ebi.ac.uk/pdbe/api/mappings/{kind}/{pdb_id.lower()}') or {}, {}
            for code, x in next(iter(next(iter(d.values()), {}).values()), {}).items():
                for m in x['mappings']:
                    if m['chain_id'] == ch:
                        out.setdefault(m['domain'], (code, []))[1].append((m['start']['residue_number'], m['end']['residue_number']))
            yield 'CATH', {k: (superfamily(c), v) for k, (c, v) in out.items()}

    def sources(ch, inst, regions, seq):
        yield from cath(ch)
        feats = inst['rcsb_polymer_instance_feature'] or []
        for source, kind in (('SCOP2', 'SCOP2_FAMILY'), ('SCOP2', 'SCOP2_SUPERFAMILY'), ('SCOP2', 'SCOP2B_SUPERFAMILY'), ('SCOP', 'SCOP')):
            out = {}
            for f in feats:
                if f['type'] == kind:
                    out.setdefault(f['feature_id'], (f['name'], []))[1].extend((p['beg_seq_id'], p['end_seq_id']) for p in f['feature_positions'])
            yield source, out
        out = {}
        for al in regions:
            if al['reference_database_name'] == 'UniProt':
                # Aligned here: the regions that RCSB gives ignore the gaps of isoforms. They only bound a fusion part.
                acc = al['reference_database_accession']
                try:
                    at = align(seq, annotation(acc)['']['seq'])
                except LookupError:  # an accession that UniProt has withdrawn
                    continue
                part = {p for g in al['aligned_regions'] for p in range(g['entity_beg_seq_id'], g['entity_beg_seq_id'] + g['length'])}
                out.update(ted(acc, {int(n): p for p, n in enumerate(at, 1) if n and p in part}))
        yield 'TED', out

    chains = {}
    for e in entry['polymer_entities']:
        for inst in e['polymer_entity_instances']:
            ids = inst['rcsb_polymer_entity_instance_container_identifiers']
            ch = ids['auth_asym_id']
            num = {int(n): i for i, n in enumerate(ids['auth_to_entity_poly_seq_mapping'] or [], 1) if re.fullmatch(r'-?\d+', n or '')}
            seq = e['entity_poly']['pdbx_seq_one_letter_code_can'].replace('\n', '')
            chains[ch] = dict(num=num, seq=seq, sources=lambda ch=ch, inst=inst, al=e['rcsb_polymer_entity_align'] or [], seq=seq:
                              sources(ch, inst, al, seq))
    return chains


BLOSUM62 = """4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
 4 2 -3 1 0 -3 -2 -1 -3 -1 3 4 -2 2 0 -3 -2 -1 -2 -1 1 5 -1 -3 -1 0 -1 -3 -2 -2 5 0 -2 -1 -1 -1 -1 1 6 -4 -2 -2 1 3 -1 7 -1 -1 -4 -3 -2
 4 1 -3 -2 -2 5 -2 -2 0 11 2 -3 7 -1 4"""


def align(a, b):
    """Position (1...) in b of each residue of a, 0 for none: best overlap alignment, BLOSUM62, gaps 11 + 1."""
    m = np.zeros((21, 21))
    m[np.triu_indices(20)[0], np.triu_indices(20)[1]] = [int(x) for x in BLOSUM62.split()]
    m = np.maximum(m, m.T) + np.minimum(m, m.T)
    m[np.arange(21), np.arange(21)] /= 2
    code = {x: i for i, x in enumerate(AA.values())}
    sub = m[np.ix_([code.get(x, 20) for x in a], [code.get(x, 20) for x in b])]
    n, k = len(a), len(b)
    h, up, left = np.zeros((n + 1, k + 1)), np.full((n + 1, k + 1), -1e9), np.full((n + 1, k + 1), -1e9)
    j = np.arange(k + 1)
    for i in range(1, n + 1):
        up[i] = np.maximum(h[i - 1] - 11, up[i - 1]) - 1
        best = up[i].copy()
        best[1:] = np.maximum(best[1:], h[i - 1, :-1] + sub[i - 1])
        best[0] = 0
        left[i, 1:] = np.maximum.accumulate(best + j)[:-1] - 11 - j[1:]
        h[i] = np.maximum(best, left[i])
    pos = np.zeros(n, int)
    i, j = (n, int(h[n].argmax())) if h[n].max() >= h[:, k].max() else (int(h[:, k].argmax()), k)
    while i and j:
        if h[i, j] == h[i - 1, j - 1] + sub[i - 1, j - 1]:
            pos[i - 1] = j
            i, j = i - 1, j - 1
        elif h[i, j] == up[i, j]:
            while up[i, j] != h[i - 1, j] - 12:
                i -= 1
            i -= 1
        else:
            g = 1
            while left[i, j] != h[i, j - g] - 11 - g:
                g += 1
            j -= g
    return pos


def place(ch, c, known):
    """(chain of the reference, positions in it, identity) for a chain of the file; None if nothing is alike."""
    if ch in known:  # the entry itself, with the same numbers?
        k = known[ch]
        pos = np.array([k['num'].get(n, 0) for n in c['num']])
        hit = [AA.get(x) in (None, k['seq'][p - 1]) for x, p in zip(c['name'], pos) if p]
        if len(hit) > 0.9 * len(pos) and sum(hit) > 0.9 * len(hit):
            return ch, pos, sum(hit) / len(hit)
    seq, best, done = [AA.get(x, 'X') for x in c['name']], None, set()
    for other, k in known.items():
        if k['seq'] in done or len(k['seq']) < 30:
            continue
        done.add(k['seq'])
        pos = align(seq, k['seq'])
        same = sum(x == k['seq'][p - 1] for x, p in zip(seq, pos) if p)
        if best is None or same > best[0]:
            best = same, other, pos
    if not best:
        return None
    paired = int((best[2] > 0).sum())
    if paired > 0.6 * len(seq) and best[0] > 0.3 * paired:
        return best[1], best[2], best[0] / paired
    print(f'chain {ch}: the closest chain, {best[1]}, has {best[0] / max(paired, 1):.0%} identity over {paired} of {len(seq)} residues',
          file=sys.stderr)
    return None


def relatives(c):
    """PDB IDs of entries with a similar sequence, best first. Sends the sequence to RCSB."""
    seq = ''.join(AA.get(x, 'X') for x in c['name'])
    q = {'query': {'type': 'terminal', 'service': 'sequence', 'parameters': {
            'evalue_cutoff': 1e-3, 'identity_cutoff': 0.3, 'sequence_type': 'protein', 'value': seq}},
         'return_type': 'polymer_entity', 'request_options': {'paginate': {'start': 0, 'rows': 40}, 'scoring_strategy': 'sequence'}}
    req = urllib.request.Request('https://search.rcsb.org/rcsbsearch/v2/query', json.dumps(q).encode(),
                                 {'Content-Type': 'application/json', 'User-Agent': 'python-urllib'})
    text = urllib.request.urlopen(req, timeout=60).read()
    return list(dict.fromkeys(h['identifier'].split('_')[0] for h in json.loads(text)['result_set'])) if text else []


def cath_search(c):
    """(source, {domain: (name, [(first, last)])}) of a chain from CATH's own search, as its web page runs it: BLAST
    against the sequences of the CATH domains. Sends the sequence to CATH."""
    seq = ''.join(AA.get(x, 'X') for x in c['name'])
    req = urllib.request.Request('https://www.cathdb.info/search/by_domains', urllib.parse.urlencode({'fasta': '>query\n' + seq}).encode(),
                                 {'Accept': 'text/plain, */*; q=0.01', 'User-Agent': 'python-urllib'})
    hits = []
    for line in urllib.request.urlopen(req, timeout=90).read().decode().splitlines():
        t = line.split('\t')  # query, length, domain, its length, type, region in the query, region in the hit, aligned, E-value
        if len(t) < 9 or t[4] != 'domain':
            continue
        e = 0.0 if t[8] == '-' else float(t[8])
        if e < 1e-5 and int(t[7]) > 0.6 * int(t[3]):  # most of the domain, not a piece of it
            hits.append((e, -int(t[7]), t[2], [tuple(map(int, x.split('-'))) for x in t[5].split(',')]))
    taken, out = set(), {}
    for e, _, dom, parts in sorted(hits):
        res = {n for a, b in parts for n in range(a, b + 1)}
        if len(res - taken) > 0.8 * len(res):
            taken |= res
            d = fetch(f'https://www.cathdb.info/version/v4_3_0/api/rest/domain_summary/{dom}') or {}
            out[dom] = (superfamily(d.get('data', {}).get('superfamily_id') or dom), parts)
    return 'CATH', out


def search_domains(ch, c):
    """Domains by sequence: CATH's own search, else the closest relative that CATH or SCOP knows, else TED's."""
    at = ('', np.arange(1, len(c['num']) + 1), None)
    try:
        known = dict(sources=lambda: iter([cath_search(c)]))
        found = database_domains(c, known, at[1])
        if found:
            return found, 'its sequence search', at
    except (OSError, ValueError) as e:
        print(f'WARNING: chain {ch}: the CATH search did not answer ({e})', file=sys.stderr)
    ids = relatives(c)
    print(f'chain {ch}: CATH recognises less than half of the sequence; {len(ids)} similar PDB entries', ' '.join(ids[:8]))

    def look(pid, only):
        known = annotation(pid)
        at = place(ch, c, known)
        found = at and database_domains(c, known[at[0]], at[1], only)
        return found and (found, pid, at)
    with ThreadPoolExecutor(6) as pool:
        for only, some in (('CATH', 'SCOP2', 'SCOP'), ids), (('TED',), ids[:6]):
            hit = next((x for x in pool.map(lambda i: look(i, only), some) if x), None)
            if hit:
                return hit
    return None


def database_domains(c, known, pos, only=None, min_size=MIN_SIZE, switch=SWITCH):
    """(source, label of each residue, {label: name}, share covered), or None if no database knows the chain.
    pos: position of each residue in the sequence of the known chain, 0 for none."""
    for source, doms in known['sources']():
        if only and source not in only:
            continue
        lab, names = np.full(len(pos), -1), []
        for name, parts in sorted(doms.values(), key=lambda d: min(d[1])):
            m = np.zeros(len(pos), bool)
            for a, b in parts:
                m |= (pos >= a) & (pos <= b)
            m &= lab < 0
            if m.sum() >= 10:
                lab[m] = len(names)
                names.append(name)
        covered = float((lab >= 0).mean())
        if covered < 0.5:
            continue
        # A part as large as a domain that the database leaves out, as seen from the coordinates
        geo = find_domains(c['xyz'])
        for j in range(geo.max() + 1):
            m = geo == j
            out = m & (lab < 0)
            if out.sum() >= max(min_size, 0.7 * m.sum()):
                lab[out] = len(names)
                names.append('unassigned')
        # The rest (linkers, ends) to the domain it touches most
        w, fixed = contacts(c['xyz']), lab >= 0
        if not fixed.all():
            near = np.flatnonzero(fixed)
            start = np.array([lab[near[np.abs(near - i).argmin()]] for i in range(len(lab))])
            lab = smooth(w, start, switch, fixed)
        return source, lab, dict(enumerate(names)), covered
    return None


def pfam(pdb_id):
    d = fetch(f'https://www.ebi.ac.uk/pdbe/api/mappings/pfam/{pdb_id.lower()}')
    out = {}
    for x in (d[pdb_id.lower()]['Pfam'] if d else {}).values():
        for m in x['mappings']:
            out.setdefault(m['chain_id'], []).append((m['start']['residue_number'], m['end']['residue_number'], x['identifier']))
    return out


def table(chains, by, pdb_id=None, search=False, **kw):
    """Rows {chain, ranges, name, kind, key}: key says which rows share a colour (equal chains do)."""
    rows, seen, ann, known = [], {}, {}, {}
    if by == 'pfam':
        if not pdb_id:
            sys.exit('--by pfam needs the PDB ID: give --id')
        ann = pfam(pdb_id)
    elif by == 'auto' and not pdb_id and not search:
        print('No PDB ID in the file. To take the domains from CATH: --id (PDB ID or UniProt accession of the protein or\n'
              'a relative), or --search (asks CATH by sequence, so the sequence is sent).', file=sys.stderr)
    elif by == 'auto' and pdb_id:
        try:
            known = annotation(pdb_id)
        except (OSError, LookupError, ValueError) as e:
            print(f'WARNING: databases not used ({e}); domains from the coordinates', file=sys.stderr)
    for (ch, kind), c in chains.items():
        seq = tuple(c['name'])
        nums = c['num']
        if kind == 'nucleic':
            rows.append(dict(chain=ch, ranges=[(min(nums), max(nums))], name='strand ' + ch, kind=kind, key=('nuc', ch)))
            continue
        # Copies of a chain (the same numbered residues, give or take disordered ends) take the same colours
        ident = dict(zip(nums, seq))
        copy = next((k for k, v in seen.items() if len(v.items() & ident.items()) > 0.8 * max(len(v), len(ident))), None)
        seen.setdefault(ch, ident)
        if by in ('chain', 'gradient'):
            rows.append(dict(chain=ch, ranges=[(min(nums), max(nums))], name='chain ' + ch, kind=kind, key=('chain', ch)))
            if by == 'gradient':
                rows[-1].update(color=GRADIENT, ranges=stretches(nums))
            continue
        if by == 'pfam':
            lab = ['rest'] * len(nums)
            for a, b, name in sorted(ann.get(ch, []), key=lambda t: t[0] or 0):
                for i, l in enumerate(c['label']):
                    if l is not None and a <= l <= b:
                        lab[i] = f'{name} ({a}-{b})'
            parts = [(n, r, n) for n, r in runs(nums, lab)]
        elif copy is not None:  # reuse the first copy's borders, so that copies look alike
            ref = {n: (r['name'], r['key'][1]) for r in rows if r['chain'] == copy for a, b in r['ranges'] for n in range(a, b + 1)}
            lab, last = [], next(iter(ref.values()))
            for n in nums:
                last = ref.get(n, last)
                lab.append(last)
            parts = [(n, r, k) for (n, k), r in runs(nums, lab)]
        else:
            found = None
            try:
                at = place(ch, c, known) if known else None
                if at:
                    found = database_domains(c, known[at[0]], at[1])
                    found = found and (found, pdb_id, at)
                elif known:
                    print(f'WARNING: chain {ch} is not like {pdb_id} (needs 30% over 60%)', file=sys.stderr)
                if not found and search and by == 'auto':
                    found = search_domains(ch, c)
            except (OSError, ValueError, KeyError, LookupError) as e:
                print(f'WARNING: chain {ch}: a database did not answer ({e})', file=sys.stderr)
            if found:
                (source, lab, names, covered), ref, (rch, _, ident) = found
                print(f"chain {ch}: {len(set(lab))} domain(s) from {source} of {ref}{' chain ' + rch if rch else ''}"
                      f"{f' ({ident:.0%} identical)' if ident else ''}, which covers {covered:.0%} of it")
                parts = [(names[j], r, j) for j, r in runs(nums, lab)]
            else:
                print(f'chain {ch}: domains from the coordinates (a first draft)')
                parts = [(f'D{j + 1}', r, f'D{j + 1}') for j, r in runs(nums, find_domains(c['xyz'], **kw))]
        for name, r, key in parts:
            rows.append(dict(chain=ch, ranges=[tuple(x) for x in r], name=name, kind=kind,
                             key='rest' if name == 'rest' else (copy or ch, key)))
    return rows


# residues of chains: one cut off from its chain by gaps is no ligand (painting "resn PHE" would colour every Phe)
STANDARD = set("""ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE SEC PYL
 A C G U I DA DC DG DT DI""".split())


def resn(names):
    """resn selection of residue names; a name that starts with a digit (12P) is quoted, or CueMol rejects it."""
    return 'resn ' + ','.join(f"'{n}'" if n[:1].isdigit() else n for n in names)


def ligand_rows(het):
    """Rows for molecules with carbon: each kind its own colour, additives grey. Ions keep the element colour."""
    organic = [n for n, mols in het.items() if any(re.match(r'C(?![a-z])', a) for a in mols[0]) and len(mols[0]) > 1
               and n not in STANDARD]
    organic.sort(key=lambda n: -len(het[n][0]))  # the largest first: it gets the first ligand colour
    # additives and the molecules of a simulated system (ten or more copies, e.g. lipids) share the grey
    return [dict(chain='-', sel=resn([n]), name=n, kind='ligand', key='rest' if n in ADDITIVE or len(het[n]) >= 10 else ('lig', n))
            for n in organic]


def palette_size(palette):
    """Number of colours of a palette defined in one of the style files here (0 = not found)."""
    n = 0
    for d in os.listdir(HERE):
        f = os.path.join(HERE, d, d + '_style.xml')
        if os.path.isfile(f):
            n = max([n] + [int(x) for x in re.findall(rf'<color id="{re.escape(palette)}_(\d+)"', open(f).read())])
    return n


def assign(rows, palette):
    n = palette_size(palette)
    if not n:
        sys.exit(f'unknown palette: {palette}')
    back = list(range(n, 0, -1))
    prot, nuc, lig = ROLES.get(palette, (list(range(1, n + 1)), back, back))
    have_nuc = any(r['kind'] == 'nucleic' for r in rows)
    if have_nuc:  # keep the first two strands' colours out of the protein, while enough colours are left
        used = nuc[:min(2, sum(r['kind'] == 'nucleic' for r in rows))]
        prot = [i for i in prot if i not in used] or prot
    # Past five domains the palettes have pale colours left: those go to the smallest domains
    size = {}
    for r in rows:
        if r['kind'] == 'protein' and r['key'] != 'rest':
            size[r['key']] = max(size.get(r['key'], 0), sum(b - a + 1 for a, b in r['ranges']))
    if 5 < len(size) <= len(prot):
        small = set(sorted(size, key=size.get)[:len(size) - 5])
        first, last = iter(prot[:5]), iter(prot[5:])
        prot = [next(last) if k in small else next(first) for k in size]
    pools = {'protein': prot, 'nucleic': nuc}
    col, cnt = {}, {'protein': 0, 'nucleic': 0, 'ligand': 0}
    for r in rows:
        if r.get('color'):  # a gradient
            continue
        if r['key'] == 'rest':
            r['color'] = '#BFBFBF'
            continue
        if r['key'] not in col:
            if r['kind'] == 'ligand' and 'ligand' not in pools:  # colours no polymer has, if there are any
                pools['ligand'] = [i for i in lig if f'{palette}_{i}' not in col.values()] or lig
            pool = pools[r['kind']]
            col[r['key']] = f"{palette}_{pool[cnt[r['kind']] % len(pool)]}"
            cnt[r['kind']] += 1
        r['color'] = col[r['key']]
    if cnt['protein'] > len(prot):
        print(f"note: {cnt['protein']} domains but {len(prot)} colours in {palette}; colours repeat", file=sys.stderr)


def fmt(ranges):
    return ','.join(f'{a}:{b}' for a, b in ranges)


def where(r):
    return r.get('sel') or f"chain {r['chain']} and resid {fmt(r['ranges'])}"


def write_tsv(rows, path):
    with open(path, 'w') as f:
        f.write('# chain\tranges\tname\tcolor   (edit, then: autocolor.py MODEL --domains THIS_FILE)\n')
        for r in rows:
            f.write(f"{r['chain']}\t{r.get('sel') or fmt(r['ranges'])}\t{r['name']}\t{r['color']}\n")


def read_tsv(path):
    rows = []
    for n, line in enumerate(open(path), 1):
        if not line.strip() or line.startswith('#'):
            continue
        t = line.rstrip('\n').split('\t')
        if len(t) == 4 and t[0] == '-':  # any CueMol selection
            rows.append(dict(chain='-', sel=t[1], name=t[2], color=t[3].strip()))
            continue
        if len(t) != 4 or not re.fullmatch(r'-?\d+:-?\d+(,-?\d+:-?\d+)*', t[1].replace(' ', '')):
            sys.exit(f'{path}:{n}: expected chain<TAB>first:last[,first:last]<TAB>name<TAB>color')
        rows.append(dict(chain=t[0], ranges=[tuple(map(int, x.split(':'))) for x in t[1].replace(' ', '').split(',')],
                         name=t[2], color=t[3].strip()))
    return rows


def gradient(r):
    """Split a row into short stretches, each with its colour on the way through the row's '>'-joined stops."""
    stops = [[int(c.strip().lstrip('#')[i:i + 2], 16) for i in (0, 2, 4)] for c in r['color'].split('>')]
    nums = [n for a, b in r['ranges'] for n in range(a, b + 1)]
    for part in np.array_split(nums, min(GRADIENT_STEPS, len(nums))):
        t = (nums.index(part[0]) + nums.index(part[-1])) / 2 / max(len(nums) - 1, 1) * (len(stops) - 1)
        i = min(int(t), len(stops) - 2)
        rgb = [round(p + (q - p) * (t - i)) for p, q in zip(stops[i], stops[i + 1])]
        yield f"chain {r['chain']} and resid {part[0]}:{part[-1]}", '#%02X%02X%02X' % tuple(rgb)


def script(rows, obj):
    out = [f'# domain colours for the object {obj}', f'clear_paint {obj}, object']
    for r in rows:
        out.append(f"# {r['name']}")
        for sel, color in gradient(r) if '>' in r['color'] else [(where(r), r['color'])]:
            out.append(f'add_paint {obj}, "{sel}", {color}, object')
    return '\n'.join(out) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('model', help='.pdb or .cif file')
    ap.add_argument('--by', choices=('auto', 'coords', 'chain', 'pfam', 'gradient'), default='auto',
                    help='auto: databases, else coordinates (default)')
    ap.add_argument('--id', help='PDB ID or UniProt accession to look up, of the protein or a relative (default: from the file)')
    ap.add_argument('--search', action='store_true', help='look up by sequence if the ID gives nothing (sends the sequence to CATH and RCSB)')
    ap.add_argument('--domains', help='domain table (.tsv) to use instead of searching')
    ap.add_argument('--palette', default='nspastel', help='nspastel, nsvivid, nscas, atmain, bkpastel, bkpaper, or another template\'s')
    ap.add_argument('--object', help='name of the molecule in CueMol (default: the file name without extension)')
    ap.add_argument('--apply', metavar='NAME', help='paint this object of the running CueMol3 now')
    ap.add_argument('--cut', type=float, default=CUT, help=f'larger = more domains (default {CUT})')
    ap.add_argument('--min-size', type=int, default=MIN_SIZE, help=f'smallest domain (default {MIN_SIZE})')
    ap.add_argument('-o', '--out', help='prefix of the output files (default: <model> without extension)')
    a = ap.parse_args()
    stem = os.path.splitext(a.model)[0]
    out, obj = a.out or stem, a.apply or a.object or os.path.basename(stem)
    if a.domains:
        rows = read_tsv(a.domains)
    else:
        chains, het = read_model(a.model)
        if not chains:
            sys.exit('no protein or nucleic acid chains found')
        rows = table(chains, a.by, a.id or entry_id(a.model), a.search, cut=a.cut, min_size=a.min_size)
        rows += ligand_rows(het)
        assign(rows, a.palette)
        write_tsv(rows, out + '_domains.tsv')
        print('wrote', out + '_domains.tsv')
    text = script(rows, obj)
    open(out + '_paint.txt', 'w').write(text)
    print('wrote', out + '_paint.txt')
    for r in rows:
        print(f"  {r['chain']:<3}{r['name'][:40]:<41}{r['color']:<14}{r.get('sel') or fmt(r['ranges'])}")
    if a.apply:
        with tempfile.NamedTemporaryFile('w', suffix='.txt', delete=False) as f:
            f.write(text)
        try:
            p = subprocess.run([CLI, '-c', f'run {f.name}'], capture_output=True, text=True, timeout=120)
        finally:
            os.unlink(f.name)
        if p.returncode:
            sys.exit('CueMol3 did not take the colours:\n' + (p.stdout + p.stderr).strip())
        print('painted', obj)


if __name__ == '__main__':
    main()
