# 参考文献とライセンス

各テンプレートが参考にした論文、見本に使った構造、ドメイン分けに使うデータベースの一覧。
論文の PDF と図はこのリポジトリに含めない（手元では各テンプレートのフォルダに置き、`.gitignore` で除いている）。取り入れたのは色の値、線の太さ、リボンの形などの設定だけで、図はすべて CueMol3 で描いたもの。
ライセンスは、論文は出版社が Crossref に登録した情報、データベースは各サイトの記載で確認した（2026-12-21）。

## ns

| 論文 | DOI | ライセンス | 参考にした点 | PDF の置き場所（git の対象外） |
|---|---|---|---|---|
| Matsumoto, N. et al. Crystal Structure of Silkworm PIWI-Clade Argonaute Siwi Bound to piRNA. *Cell* 167, 484–497.e9 (2016) | [10.1016/j.cell.2016.09.002](https://doi.org/10.1016/j.cell.2016.09.002) | Elsevier user license 1.0（オープンライセンスではない） | pastel: 配色 `nspastel`、輪郭線、拡大図、水の赤い球、ドメインの上の白抜きのドメイン名（図 5） | `ns/PIIS0092867416312302.pdf` |
| Kato, K. et al. Structure and engineering of the type III-E CRISPR-Cas7-11 effector complex. *Cell* 185, 2324–2337.e16 (2022) | [10.1016/j.cell.2022.05.003](https://doi.org/10.1016/j.cell.2022.05.003) | Elsevier user license 1.0（オープンライセンスではない） | vivid: 輪郭線なしの表現。配色 `nscas` | `ns/PIIS0092867422005815.pdf` |
| Soma, T. et al. Structure and engineering of the large serine recombinase Bxb1 for gene integration. *Molecular Cell* 86, 2247–2262.e7 (2026) | [10.1016/j.molcel.2026.05.018](https://doi.org/10.1016/j.molcel.2026.05.018) | CC BY 4.0 | vivid: 配色 `nsvivid` | `ns/PIIS1097276526003242.pdf` |
| Hiraizumi, M. et al. Structural mechanism governing the directionality of bridge recombination. *Nature* 658, 269–278 (2026) | [10.1038/s41586-026-10903-y](https://doi.org/10.1038/s41586-026-10903-y) | CC BY 4.0 | vivid: 配色 `nsvivid`、板状の塩基、ポケットの図（全体図の赤い丸と枠付きの拡大図、図 3a–c） | `ns/s41586-026-10903-y.pdf` |

## bk

色の値とリボンの比率は、PyMOL 用の設定集
[leslieqin-omg/pymol-publication-styles](https://github.com/leslieqin-omg/pymol-publication-styles)（commit `78b8805`）の `baker_rfd` に倣った。
この設定集にはライセンス表示がないので、コードと画像は含めていない。スタイルとスクリプトは CueMol 用に書いたもの。

設定集が元にしたと書いている論文（ここでは論文の図を直接は参照していない）:

| 論文 | DOI | ライセンス |
|---|---|---|
| Watson, J. L. et al. De novo design of protein structure and function with RFdiffusion. *Nature* 620, 1089–1100 (2023) | [10.1038/s41586-023-06415-8](https://doi.org/10.1038/s41586-023-06415-8) | CC BY 4.0 |
| Krishna, R. et al. Generalized biomolecular modeling and design with RoseTTAFold All-Atom. *Science* 384 (2024) | [10.1126/science.adl2528](https://doi.org/10.1126/science.adl2528) | Crossref に登録なし（未確認） |
| Ahern, W. et al. Atom-level enzyme active site scaffolding using RFdiffusion2. *Nature Methods* 23, 96–105 | [10.1038/s41592-025-02975-x](https://doi.org/10.1038/s41592-025-02975-x) | CC BY-NC-ND 4.0（改変版の配布と商用利用は不可） |
| Butcher, J. et al. De novo Design of All-atom Biomolecular Interactions with RFdiffusion3. *bioRxiv* (2025) | [10.1101/2025.09.18.676967](https://doi.org/10.1101/2025.09.18.676967) | CC BY 4.0 |

## at

| 論文 | DOI | ライセンス | 参考にした点 | PDF の置き場所（git の対象外） |
|---|---|---|---|---|
| Tomita, A. et al. Cryo-EM reveals mechanistic insights into lipid-facilitated polyamine export by human ATP13A2. *Molecular Cell* 81, 4799–4809 (2021) | [10.1016/j.molcel.2021.11.001](https://doi.org/10.1016/j.molcel.2021.11.001) | CC BY 4.0 | 配色 `atmain`、リボン、円柱、輪郭線、拡大図、マップの表面とメッシュ（EMD-32068 の図）、condensed system（図 7A）、ポケットの図（黒い四角と膜に平行な拡大図）と引き出し線付きのドメイン名（図 3A–B） | `at/PIIS1097276521009497.pdf` |
| 富田篤弘. 生物物理 63, 30–32 (2023) | [10.2142/biophys.63.30](https://doi.org/10.2142/biophys.63.30) | PDF にも Crossref にも記載なし（未確認。転載できないものとして扱う） | 上の論文と同じ図柄の確認 | `at/63_30.pdf` |

## he

同じ研究室の 4 本。CueMol で描いた図（輪郭線のあるもの）から見た目を、GPCR の論文（ChimeraX で描かれたもの）から図の構成を参考にした。

| 論文 | DOI | ライセンス | 参考にした点 | PDF の置き場所（git の対象外） |
|---|---|---|---|---|
| Kishi, K. E. et al. Structural basis for channel conduction in the pump-like channelrhodopsin ChRmine. *Cell* 185, 672–689 (2022) | [10.1016/j.cell.2022.01.007](https://doi.org/10.1016/j.cell.2022.01.007) | CC BY 4.0 | リボン、白いループ、輪郭線、スティック、水、破線、残基名、配色（図 1E、2A） | `he/PIIS0092867422000319.pdf` |
| Tajima, S. et al. Structural basis for ion selectivity in potassium-selective channelrhodopsins. *Cell* 186, 4325–4344 (2023) | [10.1016/j.cell.2023.08.009](https://doi.org/10.1016/j.cell.2023.08.009) | CC BY 4.0 | 奥を霞ませる拡大図、配色（図 2A、5D） | `he/PIIS0092867423008632.pdf` |
| Kugawa, M. et al. Structural insights into lipid chain-length selectivity and allosteric regulation of FFA2. *Nature Communications* 16, 2809 (2025) | [10.1038/s41467-025-57983-4](https://doi.org/10.1038/s41467-025-57983-4) | CC BY 4.0 | 図の構成: マップをモデルの色で塗り、ない部分は灰色（図 1a、c）、ポケットの全体図と点線の枠の拡大図（図 2b–c、4e–g）、残基名の上付きの Ballesteros–Weinstein 番号、リガンドの名前をリガンドの色で、リガンドは球、ハロゲンは緑 | `he/s41467-025-57983-4.pdf` |
| Tajima, S. et al. A comparative structural framework for channelrhodopsin assembly and functional tuning. *bioRxiv* 2026.12.10.772807 (2026) | [10.64898/2026.12.10.772807](https://doi.org/10.64898/2026.12.10.772807) | CC BY-NC-ND 4.0（改変版の配布不可。図はこのリポジトリに入れない） | マップのメッシュの色 | `he/2026.12.10.772807v1.full.pdf` |

## 見本に使った構造

PDB の構造データは [CC0 1.0](https://www.rcsb.org/pages/policies)。視点は元の図に合わせていない。

| PDB ID | 使った所 |
|---|---|
| [7N78](https://www.rcsb.org/structure/7N78) | `examples/7N78/`（座標ファイルも同梱） |
| [2HCK](https://www.rcsb.org/structure/2HCK)、[3KTQ](https://www.rcsb.org/structure/3KTQ)、[9WHX](https://www.rcsb.org/structure/9WHX) | `ns/preview/`（`pocket_site_*` のドメイン名は表を手で短くしたもの） |
| [1RX2](https://www.rcsb.org/structure/1RX2)、[6WVS](https://www.rcsb.org/structure/6WVS)、[7UHB](https://www.rcsb.org/structure/7UHB)、[5AN7](https://www.rcsb.org/structure/5AN7) | `bk/preview/` |
| [1XIO](https://www.rcsb.org/structure/1XIO) | `he/preview/`（参考にした論文にない微生物型ロドプシンを選んだ） |
| [2RH1](https://www.rcsb.org/structure/2RH1) | `he/preview/pocket_site_2RH1.png`（参考にした論文にない GPCR を選んだ） |
| [8Y6W](https://www.rcsb.org/structure/8Y6W)、[8Y6Y](https://www.rcsb.org/structure/8Y6Y) | `he/preview/*_8Y6W.png`、`*_8Y6Y.png`（Kugawa 2025 の構造。視点は `autofigure.py` が自動で決めたもので、論文の図の構図は再現していない。ドメイン名は表を手で短くしたもの） |
| [1VFP](https://www.rcsb.org/structure/1VFP) | `at/preview/`（2 分子のうち A 鎖だけ。`condensed_*` は `membrane.py` で POPC 膜を足したもの。ドメイン名は表を手で短くしたもの） |

脂質のひな型 `lipids/POV.pdb` は、wwPDB の化合物辞書（Chemical Component Dictionary、[CC0](https://www.wwpdb.org/about/usage-policies)）にある POPC（`POV`）の理想座標から、
二面角を回して 2 本の鎖をそろえたもの。

EMDB のマップデータも [CC0](https://www.ebi.ac.uk/emdb/documentation/policies)。マップ自体はリポジトリに含めない（qsc に切り出した部分のコピーが入る）。

| EMDB ID | 使った所 |
|---|---|
| [EMD-24223](https://www.ebi.ac.uk/emdb/EMD-24223)（7N78 のマップ） | `examples/7N78/at/` の `map.png`、`site.png`、`examples/7N78/he/` の `map.png`、`site_map.png` とその qsc |
| [EMD-39003](https://www.ebi.ac.uk/emdb/EMD-39003)（8Y6W のマップ） | `he/preview/map_8Y6W.png`、`site_map_8Y6W.png` |

## GPCR の残基番号

`autofigure.py` が実行時に [GPCRdb](https://gpcrdb.org/)（Pándy-Szekeres, G. et al. *Nucleic Acids Res.* 51, D395–D402 (2023)）に
PDB ID を送り、Ballesteros–Weinstein 番号を得る。データはリポジトリに入れない（`he/preview/pocket_site_2RH1.png`、`pocket_site_8Y6W.png`、`pocket_site_8Y6Y.png` のラベルに番号が出る）。

## ドメインのデータベース

`autocolor.py` と `autofigure.py` が実行時に問い合わせる。
`ns/preview/` と `at/preview/` の塗り分けは CATH の定義による（`vivid_plate.png` を除く）。
`examples/7N78/` の `pastel`、`vivid`、`at`、`he` のドメイン表は TED の定義を加工したもの（範囲から漏れた残基を隣のドメインに割り当て、
名前は ATP13A2 の論文の呼び方 NTD、A domain、N domain、P domain、M1–M2、M3–M10 にした）。

| データベース | 文献 | データのライセンス |
|---|---|---|
| [CATH](https://www.cathdb.info/) | Waman, V. P. et al. *Nucleic Acids Research* 53, D348–D355 [10.1093/nar/gkae1087](https://doi.org/10.1093/nar/gkae1087) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)（サイトの記載） |
| [TED](https://ted.cathdb.info/) | Lau, A. M. et al. *Science* 386, eadq4946 (2024) [10.1126/science.adq4946](https://doi.org/10.1126/science.adq4946) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)（[Zenodo のデータセット](https://zenodo.org/records/13908086)の記載） |
| SCOP2 | Andreeva, A. et al. *Nucleic Acids Research* 48, D376–D382 [10.1093/nar/gkz1064](https://doi.org/10.1093/nar/gkz1064) | 未確認（データは同梱していない） |
