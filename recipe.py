#!/usr/bin/env python3
"""Recipes: what each look of autofigure.py does, as one YAML file per look in recipes/ (docs: docs/recipes.md).

  recipe.py list                       the looks and their one-line descriptions
  recipe.py show he                    a look's recipe in full (base resolved), with the colours, outline widths
                                       and scene settings of its style file
  recipe.py new mine --from he         a new look: mine/mine_style.xml and mine_scene.txt copied from he's with every
                                       name renamed (He... -> Mine..., hemain -> minemain), and recipes/mine.yaml
  recipe.py new big --from he --variant   only recipes/big.yaml with `base: he`: the same styles, your own settings
  recipe.py table                      the looks side by side, as a Markdown table (for docs/recipes.md)

autofigure.py --look takes a look's name (recipes/<name>.yaml) or the path of a recipe file.
"""
import argparse
import copy
import os
import re
import sys

try:
    import yaml
except ImportError:  # pragma: no cover
    sys.exit('recipes need PyYAML: pip install pyyaml')

HERE = os.path.dirname(os.path.abspath(__file__))
RECIPES = os.path.join(HERE, 'recipes')

# Every key a recipe may hold, with the value it takes when neither the recipe nor its base gives one
DEFAULTS = {
    'description': '',
    'base': None,
    'folder': None,
    'palette': None,
    'palette_roles': None,
    'presets': {'overall': None, 'close_up': None, 'surface': None},
    'renderers': {'chain': 'cartoon', 'ligand': 'ballstick'},
    'styles': {'hbond': None, 'disorder': None, 'edge': None},
    'colouring': {'default_by': 'auto', 'default_by_multichain': None},
    'overall': {'depth': None, 'extra': [], 'linked': None},
    'labels': {'size': 14, 'weight': 'bold', 'font': None, 'one_letter': False, 'box': None},
    'close_up': {'side_chains_only': False, 'ligand_style': None, 'max_residues': 12, 'hbond_cutoff': 3.5,
                 'cut_front': False, 'slab_pad': 3, 'waters': None, 'ligand_name': None},
    'gpcr_numbers': True,
    'membrane_figures': False,
    'pocket': None,
    'domain_labels': None,
    'map': None,
    'condensed': None,
    'binder': None,
}
# Sections a look may leave out (null): the keys they hold when they are there
SECTIONS = {
    'pocket': {'balls': None, 'receptor': False, 'mark': 'box', 'join': False, 'frame': None, 'name': False},
    'domain_labels': {'place': 'outside', 'colour': '#000000', 'line': False, 'bold': False, 'on_map': False},
    'map': {'surface': None, 'mesh': None, 'rest': None, 'mesh_apart': False},
    'condensed': {'preset': None, 'sticks': None},
    'binder': {'binder': None, 'target': None, 'hotspot': None},
}
CHOICES = {
    ('colouring', 'default_by'): ('auto', 'coords', 'chain', 'pfam', 'gradient'),
    ('colouring', 'default_by_multichain'): (None, 'auto', 'coords', 'chain', 'pfam', 'gradient'),
    ('renderers', 'chain'): ('cartoon', 'ribbon'),
    ('renderers', 'ligand'): ('ballstick', 'cpk'),
    ('labels', 'weight'): ('bold', 'normal'),
    ('pocket', 'mark'): ('dashed', 'box', 'circle'),
    ('pocket', 'frame'): (None, 'dashed', 'line'),
    ('domain_labels', 'place'): ('outside', 'inside'),
}
REQUIRED = [('folder',), ('palette',), ('presets', 'overall'), ('presets', 'close_up'), ('presets', 'surface'),
            ('styles', 'hbond'), ('styles', 'disorder')]


class Recipe(dict):
    """A recipe as nested dicts, also readable as attributes: r.close_up.max_residues."""

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k) from None


def _wrap(d):
    return Recipe({k: _wrap(v) for k, v in d.items()}) if isinstance(d, dict) else d


def names():
    """Looks with a recipe in recipes/."""
    return sorted(f[:-5] for f in os.listdir(RECIPES) if f.endswith('.yaml'))


def path_of(look, rel=None):
    """recipes/<look>.yaml for a name; a path as it is, a relative one from rel (default: the working directory)."""
    if look.endswith(('.yaml', '.yml')) or os.sep in look:
        return os.path.abspath(os.path.join(rel or os.getcwd(), look))
    return os.path.join(RECIPES, look + '.yaml')


def _merge(into, new, where, top=False):
    for k, v in new.items():
        if k not in into or (top and k in ('name', 'path')):
            sys.exit(f'{where}: unknown key {k!r} (known: {", ".join(x for x in into if x not in ("name", "path"))})')
        if top and k in SECTIONS:
            if v is None:
                into[k] = None
            elif isinstance(v, dict):
                into[k] = _merge(copy.deepcopy(into[k] if isinstance(into[k], dict) else SECTIONS[k]), v, f'{where}.{k}')
            else:
                sys.exit(f'{where}.{k}: give a mapping (keys {", ".join(SECTIONS[k])}) or null')
        elif isinstance(into[k], dict):
            if not isinstance(v, dict):
                sys.exit(f'{where}.{k}: give a mapping (keys {", ".join(into[k])})')
            into[k] = _merge(into[k], v, f'{where}.{k}')
        else:
            into[k] = v
    return into


def raw(path):
    try:
        with open(path, encoding='utf-8') as f:
            d = yaml.safe_load(f) or {}
    except FileNotFoundError:
        sys.exit(f'no recipe {path} (looks: {", ".join(names())})')
    if not isinstance(d, dict):
        sys.exit(f'{path}: a recipe is a mapping of keys')
    return d


def load(look, _seen=()):
    """The recipe of a look (a name or a path), its bases resolved, checked."""
    path = path_of(look)
    if path in _seen:
        sys.exit(f'{path}: base loops back to itself')
    d = raw(path)
    base = d.get('base')
    r = load(path_of(base, os.path.dirname(path)), _seen + (path,)) if base else _wrap(copy.deepcopy(DEFAULTS))
    r = _merge(copy.deepcopy(dict(r)), d, os.path.basename(path), top=True)
    r['base'] = base
    r['name'] = os.path.splitext(os.path.basename(path))[0]
    r['path'] = path
    if not _seen:
        check(r)
    return _wrap(r)


def _colour(v):
    return isinstance(v, str) and re.fullmatch(r'#[0-9A-Fa-f]{6}', v)


def check(r):
    """Stop with a message on a recipe autofigure.py cannot use."""
    where = os.path.basename(r['path'])
    for keys in REQUIRED:
        v = r
        for k in keys:
            v = v[k]
        if not v:
            sys.exit(f'{where}: {".".join(keys)} is needed')
    for (sec, k), ok in CHOICES.items():
        if r.get(sec) is not None and r[sec][k] not in ok:
            sys.exit(f'{where}: {sec}.{k} is {r[sec][k]!r}; one of {", ".join(map(str, ok))}')
    hint = ' (in YAML, quote colours: "#FFFFFF", since # starts a comment)'
    n = r['close_up']['ligand_name']
    if n is not None and n != 'colour' and not _colour(n):
        sys.exit(f'{where}: close_up.ligand_name is null, colour or a colour like "#000000"{hint}')
    if r['domain_labels'] and r['domain_labels']['colour'] != 'domain' and not _colour(r['domain_labels']['colour']):
        sys.exit(f'{where}: domain_labels.colour is domain or a colour like "#FFFFFF"{hint}')
    if r['close_up']['side_chains_only'] and not r['close_up']['ligand_style']:
        sys.exit(f'{where}: close_up.side_chains_only needs close_up.ligand_style')
    if r['map'] and not (r['map']['surface'] and r['map']['mesh']):
        sys.exit(f'{where}: map needs surface and mesh styles')
    if r['condensed'] and not (r['condensed']['preset'] and r['condensed']['sticks']):
        sys.exit(f'{where}: condensed needs preset and sticks')
    if r['pocket'] and r['pocket']['receptor'] and not r['pocket']['balls']:
        sys.exit(f'{where}: pocket.receptor needs pocket.balls (the ligand drawn as balls)')
    box = r['labels']['box']
    if box is not None and not (isinstance(box, list) and len(box) == 2):
        sys.exit(f'{where}: labels.box is [width, height] or null')
    roles = r['palette_roles']
    if roles is not None and not (isinstance(roles, dict) and set(roles) == {'protein', 'nucleic', 'ligand'}):
        sys.exit(f'{where}: palette_roles has protein, nucleic and ligand: lists of colour numbers')


def style_file(r):
    return os.path.join(HERE, r['folder'], r['folder'] + '_style.xml')


def scene_file(r):
    return os.path.join(HERE, r['folder'], r['folder'] + '_scene.txt')


# ---------- show ----------

def style_summary(r):
    """Palette colours, outline widths and preset contents of the look's style file; scene settings."""
    xml = open(style_file(r), encoding='utf-8').read()
    out = []
    pal = r['palette']
    cols = re.findall(rf'<color id="{re.escape(pal)}_(\d+)" value="(#[0-9A-Fa-f]{{6}})"/>\s*'
                      rf'(?:<palette_color_label id="{re.escape(pal)}_\d+" value="([^"]*)"/>)?', xml)
    out.append(f'palette {pal}:')
    out += [f'  {pal}_{n:<3} {v}  {lab}' for n, v, lab in cols]
    out.append('outlines (eglinew in angstroms):')
    out += [f'  {i:<18} {w}  {c}' for i, w, c in re.findall(r'<style id="(EgLine\w*)"[^>]*eglinew="([\d.]+)"[^>]*egcolor="([^"]+)"', xml)]
    for key in ('overall', 'close_up', 'surface'):
        p = r['presets'][key]
        m = re.search(rf'<style id="{re.escape(p)}"[^>]*>(.*?)</style>', xml, re.S)
        out.append(f'preset {key}: {p}')
        if m:
            out += [f'  {t:<10} {s:<52} {st}' for t, s, st in
                    re.findall(r'<renderer type="(\w+)"(?: sel="([^"]*)")?[^>]*?style="([^"]*)"', m.group(1).replace('&amp;', '&'))]
    if os.path.exists(scene_file(r)):
        out.append(f'scene ({r["folder"]}_scene.txt):')
        out += [f'  {l.strip()}' for l in open(scene_file(r), encoding='utf-8') if l.strip() and not l.startswith('#')]
    return '\n'.join(out)


def roles_of(r):
    if r['palette_roles']:
        return r['palette_roles']
    sys.path.insert(0, HERE)
    import autocolor
    t = autocolor.ROLES.get(r['palette'])
    return dict(zip(('protein', 'nucleic', 'ligand'), t)) if t else None


def dump(r):
    d = {k: (dict(v) if isinstance(v, dict) else v) for k, v in r.items() if k not in ('name', 'path')}
    return yaml.safe_dump(d, allow_unicode=True, sort_keys=False, default_flow_style=False, width=120)


# ---------- new ----------

def renames(xml, old, new):
    """Map every id of the style file that carries the template's prefix (He..., EgLineHe..., hemain...) to the new
    prefix's form of it."""
    Old, New = old[0].upper() + old[1:], new[0].upper() + new[1:]
    ids = set(re.findall(r'<(?:style|color|palette_label|palette_color_label|styles)\s+id="([^"]+)"', xml))
    out, left = {}, []
    for i in ids:
        if i == old:
            out[i] = new
        elif i.startswith('EgLine' + Old):
            out[i] = 'EgLine' + New + i[len('EgLine' + Old):]
        elif i.startswith(Old):
            out[i] = New + i[len(Old):]
        elif i.startswith(old):
            out[i] = new + i[len(old):]
        else:
            left.append(i)
    if left:
        print('note: names without the prefix, kept (they may clash with the original):', ', '.join(sorted(left)))
    return out


def rename_text(text, table):
    if not table:
        return text
    pat = re.compile(r'(?<![\w])(' + '|'.join(sorted(map(re.escape, table), key=len, reverse=True)) + r')(?![\w])')
    return pat.sub(lambda m: table[m.group(1)], text)


def new(name, base, variant=False, force=False):
    if not re.fullmatch(r'[a-z][a-z0-9]*', name):
        sys.exit('the name: lower-case letters and digits, starting with a letter (it becomes the prefix of every style name)')
    dest = os.path.join(RECIPES, name + '.yaml')
    if os.path.exists(dest) and not force:
        sys.exit(f'{dest} exists (--force to overwrite)')
    r = load(base)
    if variant:
        text = (f'# {name}: {base} with settings of your own. Keys left out come from {base} '
                f'(recipe.py show {name} prints them all; docs/recipes.md explains each).\n'
                f'description: "{base}, changed: ..."\nbase: {base}\n\n'
                f'# examples, uncomment and change:\n# labels:\n#   size: 60\n# close_up:\n#   max_residues: 6\n'
                f'#   hbond_cutoff: 3.3\n# domain_labels:\n#   colour: "#000000"\n')
        open(dest, 'w', encoding='utf-8').write(text)
        print('wrote', dest)
        return
    old = r['folder']
    folder = os.path.join(HERE, name)
    if os.path.exists(folder) and not force:
        sys.exit(f'{folder} exists (--force to overwrite)')
    os.makedirs(folder, exist_ok=True)
    xml = open(style_file(r), encoding='utf-8').read()
    table = renames(xml, old, name)
    up_old, up_new = old.upper(), name.upper()
    # names shown in CueMol's menus: desc="HE: overall", <palette_label value="HE"/>
    out = rename_text(xml, table)
    out = re.sub(r'((?:desc|value)="[^"]*)', lambda m: re.sub(rf'\b{up_old}\b', up_new, m.group(1)), out)
    out = re.sub(r'<!--.*?-->', lambda m: m.group(0).replace(up_old + ':', f'{up_new} (copied from {up_old}):', 1), out, count=1, flags=re.S)
    open(os.path.join(folder, f'{name}_style.xml'), 'w', encoding='utf-8').write(out)
    scene = open(scene_file(r), encoding='utf-8').read() if os.path.exists(scene_file(r)) else ''
    scene = scene.replace(f'/{old}/{old}_scene.txt', f'/{name}/{name}_scene.txt')
    open(os.path.join(folder, f'{name}_scene.txt'), 'w', encoding='utf-8').write(
        f'# {name}: copied from {old}_scene.txt\n' + scene)
    # the recipe: the base's own file with the names changed (its comments kept), if it stands alone
    src = path_of(base)
    if not raw(src).get('base'):
        text = open(src, encoding='utf-8').read()
        for a, b in ((f'{old}/{old}_style.xml', f'{name}/{name}_style.xml'), (f'{old}/{old}_scene.txt', f'{name}/{name}_scene.txt'),
                     (f'--look {r["name"]} ', f'--look {name} '), (f'recipe.py show {r["name"]}', f'recipe.py show {name}')):
            text = text.replace(a, b)
        text = re.sub(rf'^# {re.escape(r["name"])}: (.*)$', rf'# {name}: {r["name"]} のレシピをコピーしたもの（元: \1）', text, count=1, flags=re.M)
        text = rename_text(text, {k: v for k, v in table.items() if k != old})  # (the bare folder name is also a word in the comments)
        text = re.sub(r'^folder:.*$', f'folder: {name}', text, count=1, flags=re.M)
    else:  # a variant: its settings in full
        d = copy.deepcopy(dict(r))
        d['folder'] = name
        text = rename_text(dump(_wrap(d)), table)
    text = re.sub(r'^description:.*$', f'description: "copied from {r["name"]}: ..."', text, count=1, flags=re.M)
    roles = roles_of(r)
    if roles:  # the new palette is not in autocolor.ROLES: keep the order of colours here
        line = 'palette_roles: {' + ', '.join(f'{k}: {list(v)}' for k, v in roles.items()) + '}'
        if re.search(r'^palette_roles:.*$', text, flags=re.M):
            text = re.sub(r'^palette_roles:.*$', line, text, count=1, flags=re.M)
        else:
            text = re.sub(r'^(palette:.*)$', r'\1\n' + line, text, count=1, flags=re.M)
    open(dest, 'w', encoding='utf-8').write(text)
    print('wrote', os.path.join(folder, f'{name}_style.xml'))
    print('wrote', os.path.join(folder, f'{name}_scene.txt'))
    print('wrote', dest)
    print(f'next: edit them, run ./install.sh, restart CueMol3, then ./autofigure.py model.cif --look {name}')


# ---------- table ----------

def edge_of(r, key):
    """Outline width of the first renderer of a preset (from the style file): '0.08 Å' or 'なし'."""
    xml = open(style_file(r), encoding='utf-8').read()
    m = re.search(rf'<style id="{re.escape(r["presets"][key])}"[^>]*>(.*?)</style>', xml, re.S)
    eg = re.search(r'style="[^"]*?(EgLine\w*)', m.group(1)) if m else None
    w = re.search(rf'<style id="{eg.group(1)}"[^>]*eglinew="([\d.]+)"', xml) if eg else None
    return f'{w.group(1)} Å' if w else 'なし'


def scene_of(r, key):
    try:
        text = open(scene_file(r), encoding='utf-8').read()
    except FileNotFoundError:
        return ''
    m = re.search(rf'^set {key}, (\S+)', text, re.M)
    return m.group(1) if m else ''


NAMED = {'#FFFFFF': '白', '#000000': '黒'}

ROWS = [
    ('スタイル', lambda r: f"`{r['folder']}/`"),
    ('パレット', lambda r: f"`{r['palette']}`"),
    ('全体図のプリセット', lambda r: f"`{r['presets']['overall']}`"),
    ('拡大図のプリセット', lambda r: f"`{r['presets']['close_up']}`"),
    ('タンパク質のレンダラー', lambda r: r['renderers']['chain']),
    ('輪郭線（全体図 / 拡大図）', lambda r: f"{edge_of(r, 'overall')} / {edge_of(r, 'close_up')}"),
    ('AO、明るさ', lambda r: f"{'あり' if scene_of(r, 'aoEnabled') == 'true' else 'なし'}、{scene_of(r, 'lightBrightness')}"),
    ('既定の塗り分け', lambda r: r['colouring']['default_by'] + (f" (複数鎖: {r['colouring']['default_by_multichain']})"
                                                         if r['colouring']['default_by_multichain'] else '')),
    ('残基名', lambda r: f"{'1 文字' if r['labels']['one_letter'] else '3 文字'}、{r['labels']['size']} pt、"
                       f"{'太字' if r['labels']['weight'] == 'bold' else '普通'}"),
    ('拡大図の残基', lambda r: f"側鎖だけ {r['close_up']['max_residues']} 個まで" if r['close_up']['side_chains_only'] else '4 Å 以内すべて'),
    ('水素結合', lambda r: f"{r['close_up']['hbond_cutoff']} Å"),
    ('手前のリボンを除く', lambda r: '○' if r['close_up']['cut_front'] else ''),
    ('水', lambda r: '○' if r['close_up']['waters'] else ''),
    ('リガンド名', lambda r: {None: '', 'colour': 'リガンドの色', **NAMED}.get(r['close_up']['ligand_name'], r['close_up']['ligand_name'])),
    ('膜の図 (バー、top.png)', lambda r: '○' if r['membrane_figures'] else ''),
    ('GPCR の番号', lambda r: '○' if r['gpcr_numbers'] else ''),
    ('ポケットの図', lambda r: '' if not r['pocket'] else
        {'dashed': '点線の四角', 'box': '黒い四角', 'circle': '赤い丸'}[r['pocket']['mark']]
        + ('、受容体だけ' if r['pocket']['receptor'] else '')),
    ('ドメイン名', lambda r: '' if not r['domain_labels'] else
        {'outside': '分子の外', 'inside': 'ドメインの上'}[r['domain_labels']['place']] + '、'
        + ('ドメインの色' if r['domain_labels']['colour'] == 'domain' else NAMED.get(r['domain_labels']['colour'], r['domain_labels']['colour']))
        + ('、引き出し線' if r['domain_labels']['line'] else '') + ('、太字' if r['domain_labels']['bold'] else '')),
    ('マップ (`--map`)', lambda r: '' if not r['map'] else '○' + ('、灰色の残り' if r['map']['rest'] else '')
        + ('、メッシュは別画像' if r['map']['mesh_apart'] else '')),
    ('condensed system', lambda r: '○' if r['condensed'] else ''),
    ('バインダー (`--binder`)', lambda r: '○' if r['binder'] else ''),
]


def table(looks):
    rs = [load(n) for n in looks]
    out = ['| | ' + ' | '.join(f'`{n}`' for n in looks) + ' |', '|---' * (len(looks) + 1) + '|']
    out += [f'| {head} | ' + ' | '.join(str(f(r)) for r in rs) + ' |' for head, f in ROWS]
    return '\n'.join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('list')
    s = sub.add_parser('show')
    s.add_argument('look')
    n = sub.add_parser('new')
    n.add_argument('name')
    n.add_argument('--from', dest='base', required=True, help='the look to start from')
    n.add_argument('--variant', action='store_true', help='only a recipe with base: (the same style file)')
    n.add_argument('--force', action='store_true')
    t = sub.add_parser('table')
    t.add_argument('looks', nargs='*')
    a = ap.parse_args()
    if a.cmd == 'list':
        for k in names():
            r = load(k)
            print(f'{k:<10} {r.description}' + (f'  (base: {r.base})' if r.base else ''))
    elif a.cmd == 'show':
        r = load(a.look)
        print(f'# {r.path}' + (f' (base: {r.base})' if r.base else ''))
        print(dump(r))
        print(style_summary(r))
    elif a.cmd == 'new':
        new(a.name, a.base, a.variant, a.force)
    else:
        print(table(a.looks or names()))


if __name__ == '__main__':
    main()
