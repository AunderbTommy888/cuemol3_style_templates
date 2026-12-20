# 参考文献とライセンス

各テンプレートが参考にした論文、見本に使った構造、ドメイン分けに使うデータベースの一覧。
論文の PDF と図はこのリポジトリに含めない。取り入れたのは色の値、線の太さ、リボンの形などの設定だけで、図はすべて CueMol3 で描いたもの。
ライセンスは、論文は出版社が Crossref に登録した情報、データベースは各サイトの記載で確認した（2026-12-21）。

## ns

| 論文 | DOI | ライセンス | 参考にした点 | PDF の名前（リポジトリ外） |
|---|---|---|---|---|
| Matsumoto, N. et al. Crystal Structure of Silkworm PIWI-Clade Argonaute Siwi Bound to piRNA. *Cell* 167, 484–497.e9 (2016) | [10.1016/j.cell.2016.09.002](https://doi.org/10.1016/j.cell.2016.09.002) | Elsevier user license 1.0（オープンライセンスではない） | pastel: 配色 `nspastel`、輪郭線、拡大図 | `PIIS0092867416312302.pdf` |
| Kato, K. et al. Structure and engineering of the type III-E CRISPR-Cas7-11 effector complex. *Cell* 185, 2324–2337.e16 (2022) | [10.1016/j.cell.2022.05.003](https://doi.org/10.1016/j.cell.2022.05.003) | Elsevier user license 1.0（オープンライセンスではない） | vivid: 輪郭線なしの表現。配色 `nscas` | `PIIS0092867422005815.pdf` |
| Soma, T. et al. Structure and engineering of the large serine recombinase Bxb1 for gene integration. *Molecular Cell* 86, 2247–2262.e7 (2026) | [10.1016/j.molcel.2026.05.018](https://doi.org/10.1016/j.molcel.2026.05.018) | CC BY 4.0 | vivid: 配色 `nsvivid` | `PIIS1097276526003242.pdf` |
| Hiraizumi, M. et al. Structural mechanism governing the directionality of bridge recombination. *Nature* 658, 269–278 (2026) | [10.1038/s41586-026-10903-y](https://doi.org/10.1038/s41586-026-10903-y) | CC BY 4.0 | vivid: 配色 `nsvivid`、板状の塩基 | `s41586-026-10903-y.pdf` |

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

## 見本に使った構造

PDB の構造データは [CC0 1.0](https://www.rcsb.org/pages/policies)。視点は元の図に合わせていない。

| PDB ID | 使った所 |
|---|---|
| [7N78](https://www.rcsb.org/structure/7N78) | `examples/7N78/`（座標ファイルも同梱） |
| [2HCK](https://www.rcsb.org/structure/2HCK)、[3KTQ](https://www.rcsb.org/structure/3KTQ)、[9WHX](https://www.rcsb.org/structure/9WHX) | `ns/preview/` |
| [1RX2](https://www.rcsb.org/structure/1RX2)、[6WVS](https://www.rcsb.org/structure/6WVS)、[7UHB](https://www.rcsb.org/structure/7UHB)、[5AN7](https://www.rcsb.org/structure/5AN7) | `bk/preview/` |

## ドメインのデータベース

`autocolor.py` と `autofigure.py` が実行時に問い合わせる。
`ns/preview/` の塗り分けは CATH の定義による（`vivid_plate.png` を除く）。
`examples/7N78/` の `pastel` と `vivid` のドメイン表は TED の定義を加工したもの（範囲から漏れた残基を隣のドメインに割り当て、CATH のファミリー名を付けた）。

| データベース | 文献 | データのライセンス |
|---|---|---|
| [CATH](https://www.cathdb.info/) | Waman, V. P. et al. *Nucleic Acids Research* 53, D348–D355 [10.1093/nar/gkae1087](https://doi.org/10.1093/nar/gkae1087) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)（サイトの記載） |
| [TED](https://ted.cathdb.info/) | Lau, A. M. et al. *Science* 386, eadq4946 (2024) [10.1126/science.adq4946](https://doi.org/10.1126/science.adq4946) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)（[Zenodo のデータセット](https://zenodo.org/records/13908086)の記載） |
| SCOP2 | Andreeva, A. et al. *Nucleic Acids Research* 48, D376–D382 [10.1093/nar/gkz1064](https://doi.org/10.1093/nar/gkz1064) | 未確認（データは同梱していない） |
