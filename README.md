# cuemol3_style_templates

CueMol3 の表示スタイルのテンプレート集。1 フォルダー = 1 テンプレート。

> **注意:** これは試作段階のジョークリポジトリで、遊び用です。論文の図の雰囲気を真似て遊ぶためのもので、
> 見た目の再現度、スクリプトの動作、図の科学的な正しさは保証しません。仕様は予告なく変わります。

| フォルダー | 内容 |
|---|---|
| [`ns/`](ns/) | 輪郭線ありの淡色系 (pastel) と、輪郭線なしの鮮やか系 (vivid) |
| [`bk/`](bk/) | つや消しの淡色、細い濃灰の輪郭線、影なし。N 末端→C 末端のグラデーション、バインダー設計の図 |
| [`at/`](at/) | 鮮やかな色のリボン（ヘリックスの内側は灰色）、細い黒の輪郭線、影なし。円柱表示、cryo-EM マップの表面とメッシュ、膜に埋めた系全体の図（condensed system）もある |
| [`he/`](he/) | タンパク質ごとに 1 色の平たいリボン（内側も同じ色）、白いループ、黒の輪郭線、影なし。拡大図は太いスティックで、手前のリボンを除く |

見本は [`ns/preview/`](ns/preview/)、[`bk/preview/`](bk/preview/)、[`at/preview/`](at/preview/)、[`he/preview/`](he/preview/)、[`examples/7N78/`](examples/7N78/)（`at/` にはマップの図もある）。
参考にした論文、使った構造とデータベース、それぞれのライセンスは [`REFERENCES.md`](REFERENCES.md)。
各スタイルの作り方（レシピ）の一覧と、自分の設定の作り方は [`docs/recipes.md`](docs/recipes.md)。

以下の `/path/to/cuemol3_style_templates` は、このフォルダーの絶対パスに読み替える。

## 使い方

1. 初回とテンプレート追加時に `./install.sh` を実行し、CueMol3 を再起動する（`~/.cuemol/styles/` にリンクを作る）。
2. 分子を開き、New Renderer か File Open の **Presets** から選ぶ。先にある既定の表示は隠すか消す。
3. コンソールで `run /path/to/cuemol3_style_templates/ns/ns_scene.txt`（白背景、AO、明るさ、アンチエイリアス）。
4. 分子（オブジェクト）を塗る。プリセットのカートゥーン、核酸、スティックの炭素はすべて分子の色に従う。

コンソールだけで行う例:

```
load_file /path/to/cuemol3_style_templates/examples/7N78/7N78.cif, null, null, mol
hide mol/*
create_preset_renderer mol, NsPastelSiteRendPreset, fig
add_paint mol, protein, nspastel_4, object
add_paint mol, resn SPM, nspastel_2, object
run /path/to/cuemol3_style_templates/ns/ns_scene.txt
```

選択式にカンマがあるときは引用符で囲む: `add_paint mol, "chain A,B", nspastel_1, object`

## 自動で図を作る・ドメインを塗り分ける

どちらも起動中の CueMol3 を操作する。CueMol3 を開いた状態で一度 `cuemol3 --tritium-cli` を実行し、Command line access を許可しておく。
numpy、scipy、PyYAML が必要。

```
./autofigure.py model.cif                        # 淡色系の一式を ./model_fig/ に作る
./autofigure.py model.cif --look vivid --site ATP   # 鮮やか系。拡大図のリガンドを指定
./autofigure.py model.cif --domains model_fig/model_domains.tsv   # 表を直してから作り直す
./autofigure.py design.pdb --look bk          # bk。N 末端→C 末端のグラデーション
./autofigure.py design.pdb --look bk --binder B --hotspot "chain A and resid 45,48"   # バインダー設計の図
./autofigure.py model.cif --look at              # at。ドメインごとの鮮やかな色
./autofigure.py model.cif --look at --map emd_1234.map.gz   # cryo-EM マップの図と、拡大図のメッシュも作る
./autofigure.py model.cif --look he              # he。ドメインごとの色、ループは白。膜タンパク質なら top.png、ポケットの図も作る
./autofigure.py 8y6w.cif --look he --ligand-name TUG-1375 --map emd_39003.map.gz   # GPCR: 番号付きの残基名、マップの図
./autofigure.py system.pdb --look at             # 膜を含む系（MD のスナップショットなど）: condensed.png も作る
./membrane.py model.cif                          # 膜タンパク質の周りに POPC 膜を組んで model_membrane.cif に書く
./autofigure.py model.cif --look recipes/local/mine.yaml   # 自分のレシピで（docs/recipes.md）
```

スタイルごとの図の組み方（ラベル、拡大図の残基、ポケット・マップ・膜の図、ドメイン名など）は `recipes/<名前>.yaml` に書いてある（**レシピ**）。
`./recipe.py show he` で中身とスタイルの色・線を一覧でき、`./recipe.py new big --from he --variant` で一部だけ変えた自分の設定を作れる。
キーの意味、変えたいことごとの変え方は [`docs/recipes.md`](docs/recipes.md)。

できるもの: 正面・側面・サーフェス・リガンド拡大図の PNG、編集できる qsc（スタイル埋め込み済み）、ドメイン表 `_domains.tsv`。
bk 以外では、拡大図と同じ向きの全体図に拡大図の場所を示した `pocket.png` と、それと拡大図を並べた `pocket_site.png` も作る。
見本は [`examples/7N78/`](examples/7N78/)（`./autofigure.py 7N78.cif --flip`。`at/` は `--look at --map emd_24223.map.gz --mesh-sigma 6`、`he/` は `--look he --domains he/7N78_domains.tsv --map emd_24223.map.gz`）。

- 上下が逆なら `--flip`。膜貫通ヘリックスが 3 本以上あれば、膜の法線を縦に合わせる。拡大図も膜を縦にしたまま（水平から 20° 以内で）見る。
- GPCR（PDB ID で [GPCRdb](https://gpcrdb.org/) に問い合わせる。送るのは PDB ID だけ）は、どのスタイルでも細胞外側を上にし、
  拡大図の残基名に Ballesteros–Weinstein 番号を上付きで付ける（`Arg255⁷·³⁵`、`R255⁷·³⁵`）。
- **ドメイン名**（pastel、vivid、at、he）: ドメイン表の名前が 16 文字以内なら、`front.png`（at はポケットの図にも、he はマップの図にも）に書く。
  CATH などの長い名前や番号、`unclassified` は書かないので、表の名前を短く直して（`A domain`、`SH3` など）`--domains` で作り直す。
  書き方は各スタイルの論文に倣う: pastel、vivid はドメインの上に白抜きの太字（Siwi 図 5）、at は分子の外に黒字と引き出し線（ATP13A2 図 3A）、
  he は分子の外にドメインの色の字（FFA2 図 1）。画像に直接描くので qsc には入らない。
- **ポケットの図**: pastel、vivid は全体図のリガンドを赤い丸で囲み、細い灰色の枠の拡大図と並べる（IS621 図 3a–c）。
  at は全体図の拡大図の範囲を黒い四角で示し、拡大図と並べる（ATP13A2 図 3A–B）。he は後述。
- 拡大図にリガンドの名前を付ける（pastel、vivid、he はリガンドの色、at は黒。既定は残基名。`--ligand-name ATP` で変える）。
  pastel、vivid、he では、リガンドと側鎖の極性原子の 2 つ以上から 3.3 Å 以内にある水を小さい球で描く（ns は赤、he は淡い色）。
- 脂質、界面活性剤、緩衝液成分は描かない（`--show-additives` で描く）。糖 (NAG など) もこの扱い。対象は `autocolor.py` の `ADDITIVE`。
- 拡大図は、リガンドから 4 Å 以内の残基、水素結合の破線、残基名を付ける（`--no-labels` で残基名なし、`--site-zoom` で倍率）。
  `--look at` では論文に合わせて、側鎖がリガンドから 4 Å 以内の残基を近い順に 12 個まで側鎖だけで描き、リガンドは球棒、水素結合は描いた側鎖との 3.3 Å 以内だけにする。
  視点は、リガンドが側鎖に隠れず、側鎖どうしが重ならず、水素結合が視線に沿わない向きを選び、奥行きは描いた原子の範囲に絞る（手前のリボンを切る）。
- `--map`（`--look at` と `--look he`）: モデルに合わせた cryo-EM マップ（CCP4 / MRC、`.gz` も可）から、
  ドメインの色で塗ったマップの図 `map.png` と、リガンドを囲む緑のメッシュ入りの `site.png` を作る。
  - マップはモデルの周り 6 Å に切り詰め、格子が 1 Å より粗ければ 2 倍に細かくして（3 次補間）`_map.mrc` に書く。
    リガンドの周りは 0.8 Å より粗ければ 2 倍にして `_site_map.mrc` に書く。qsc にはマップのコピーが入る。
  - 表面のレベルは、モデルの体積の 0.4 倍を囲む値（`--map-level` で絶対値を指定）。モデルから 3 Å より遠い部分と、描かない添加物の周りは切る。
  - メッシュはマップ全体の標準偏差の 3.5 倍（`--mesh-sigma`）、リガンドから 2.5 Å 以内。
    標準偏差は箱の大きさ（溶媒の多さ）で変わるので、メッシュが広がりすぎるときは `--mesh-sigma` を上げる。
- condensed system（今は `--look at` だけ）: 同じ残基名の分子が 30 個以上ある（脂質など）モデルでは、系全体の `condensed.png` と、
  太いスティックの残基を寄りで見た `condensed_site.png`（1 文字表記の残基名付き）も作る。リボンは半透明、脂質は細く淡く描く。
  - 太いスティックにする残基は `--sticks "resid 65:78,161:172"`（`chain A and resid ...` も可）。
    指定がなければ、脂質の頭部（N、O、P）に届く残基を選ぶ: Arg、Lys、His、芳香族は 6 Å 以内、その他は 4 Å 以内、近い順に 14 個まで、
    互いに 6 Å 以内のものと、画面上で重なるものは後のほうを外す。
  - 向きは膜の法線を縦にし、法線の周りで、スティックがタンパク質の陰に隠れず互いに重ならない角度を選ぶ。
  - 膜のない構造には `membrane.py` で POPC 膜を組める。これは作図用の飾りで、シミュレーションではない:
    いくつかの POPC 立体配座（`lipids/POV.pdb`、PDB の化合物辞書 CCD の理想座標から作った）を 1 分子 65 Å²、
    リン同士 36 Å の二重膜に並べ、タンパク質や他の脂質と重なるものは向きや位置を変えて置き直す（置けなければ空ける）。
    膜の面は膜貫通ヘリックスから決める。シミュレーションの図には、その座標をそのまま渡す。

色だけ付けるときは `autocolor.py`。`--id`、`--search`、`--by`、`--domains` は `autofigure.py` でも使える。

```
./autocolor.py 2hck.cif                        # ファイル中の PDB ID で DB を引く
./autocolor.py model.pdb --id 1abc             # 未登録の構造: 同じタンパク質か近縁の PDB ID / UniProt ID を渡す
./autocolor.py model.pdb --search              # 未登録の構造: CATH を配列で検索（配列を外部に送る）
./autocolor.py model.cif --by coords           # 座標だけで分ける（通信しない）
./autocolor.py model.cif --by chain            # 鎖ごと
./autocolor.py model.cif --by pfam             # Pfam の範囲
./autocolor.py model.cif --by gradient         # 鎖ごとに桃→ピンク→藤色→青のグラデーション
./autocolor.py model.cif --apply model         # 開いている分子 model をその場で塗る
```

### ドメインの決め方

上から順に見て、鎖の半分以上を覆うものを使う。どれを使ったかは実行時に表示される。

1. **CATH** → **SCOP2** → **SCOP**: その PDB 構造のドメイン定義。
2. **TED**: CATH のチームが AlphaFold モデルを自動分割したもの。CATH に未登録の構造はここで見つかることが多い。予測モデルに基づくので、人が確認した定義ではない。
3. `--search` を付けたとき: **CATH の配列検索**。足りなければ RCSB で近縁の構造を探し、その定義を移す。
4. **座標からの計算**: どこにもないとき。

DB の範囲から漏れた残基は、最も多く接触しているドメインに含める。DB にない大きな部分は `unassigned` として別の色にする。
近縁の構造から移すのは、配列の一致が 30% 以上、鎖の 60% 以上が並ぶときだけ。

外部に送るもの: 既定では PDB ID と、そこから分かる UniProt ID、CATH 番号だけ。**`--search` は配列を CATH と RCSB に送る**ので、未公開の配列では注意する。座標はどの場合も送らない。

### 座標からの計算の精度

Cβ 間の距離から残基の接触ネットワークを作り、接触が最も少ない所で 2 つに分けることを繰り返す。機能や配列は見ないので、結果は下書きとして扱う。
細かすぎる、粗すぎるときは `autocolor.py` の `--cut`（既定 1.4、小さいほど粗い）で変えるか、表を手で直す。

CATH の定義との一致（調整に使っていない 24 構造。ただし開発中に何度か結果を見ている）:

| | 残基の重なり | ドメイン数が一致 |
|---|---|---|
| 全体 (24) | 0.89 | 75% |
| 単一ドメイン (11) | 0.97 | 91% |
| 複数ドメイン (13) | 0.83 | 62% |

論文の塗り分けとの重なりは、Siwi (5GUH) が 0.77、Cas7-11 (7WAH) が 0.59。大きな複合体では細かく分けすぎる（Cas7-11 は 11 個）。

## ns の中身

### プリセット

| メニュー名 | 名前 | 用途 |
|---|---|---|
| NS pastel: overall | `NsPastelRendPreset` | 全体図。すべてに黒い輪郭線 |
| NS pastel: close-up | `NsPastelSiteRendPreset` | 拡大図。スティックだけ輪郭線、カートゥーンは半透明 |
| NS vivid: overall | `NsVividRendPreset` | 全体図。輪郭線なし |
| NS vivid: overall, base plates | `NsVividPlateRendPreset` | 同上。塩基を板で描く（IS621） |
| NS vivid: close-up | `NsVividSiteRendPreset` | 拡大図。輪郭線なし |
| NS vivid: surface | `NsVividSurfRendPreset` | タンパク質をサーフェスで描く |

close-up は、リガンドとイオンから 4 Å 以内の側鎖を自動でスティックにする。変えるときはそのレンダラーの Selection を編集する。

### 配色（Paint のパレット。`名前_番号` で色名としても使える）

| パレット | 色（番号順） |
|---|---|
| `nspastel` | 緑、橙、桃、青、水色、白、灰、赤 (RNA) |
| `nsvivid` | 空色、黄、橙、マゼンタ、青、赤、緑、薄灰 |
| `nscas` | 水色、黄、緑、桃、紫、淡褐、薄灰、濃灰、赤、青 |

論文図のドメインラベルの塗りに合わせた値。`nspastel_2`（橙）だけは、立体図での色味に合わせて `#FFDA8B` から `#FFD191` に変えてある。

### 個別に足すもの

- **輪郭線の太さ**: `EgLineNs`（全体図、0.1 Å）と `EgLineNsSite`（拡大図、0.04 Å）。太さは Å 単位なので、拡大するほど太く見える。
- **水素結合の破線**: `NsCyanAtomIntr`、`NsGreenAtomIntr`、金属配位は `NsGreyAtomIntr`。
  `analyze_interactions mol, resn SPM, 3.3, null, null, null, hb` のあと `set_renderer_styles mol/hb, NsCyanAtomIntr`
- **欠損ループの点線**: `create_renderer mol, disorder, dots` → `set mol/dots.target, figcartoon` → `set_renderer_styles mol/dots, NsDisorder DefaultHSCPaint`

## bk の中身

### プリセット

| メニュー名 | 名前 | 用途 |
|---|---|---|
| BK: overall | `BkRendPreset` | 全体図。リガンドの炭素は青緑 |
| BK: close-up | `BkSiteRendPreset` | 活性部位。カートゥーンを薄くし、リガンドは墨色、4 Å 以内の側鎖は青緑（Cα と Cβ は灰色） |
| BK: surface | `BkSurfRendPreset` | サーフェス。カートゥーンのレンダラーも空の選択で入っているので、バインダーの鎖を指定して使う |

シーン設定は `run /path/to/cuemol3_style_templates/bk/bk_scene.txt`（AO なし。ns とは違う）。

### 色の付け方

- `autofigure.py --look bk` は、タンパク質が 1 本ならグラデーション、2 本以上なら鎖ごとの色にする。ドメインで塗るときは `--by auto`。
- グラデーションは鎖の長さで変わるので、スタイルには入らない。`autocolor.py --by gradient` が 60 段に分けて塗る。
  ドメイン表の色の欄に `#FFC29C>#FF9CA3>#9494C4` のように `>` でつないで書けば、好きな色のグラデーションになる（どのテンプレートでも使える）。
- `--binder` は標的を砂色のサーフェス、バインダーを藤色のカートゥーンにする。`--hotspot` の残基は自動では選ばない。

### 配色

| パレット | 色（番号順、かっこ内は元の値） |
|---|---|
| `bkpastel` | 藤 (`#9494C4`)、桃 (`#FCD4AC`)、ピンク (`#FCACB4`)、淡青 (`#A8BCE0`)、青 (`#6C88C4`)、濃青 (`#5064AC`)、青緑 (`#4CB8AC`)、砂 (`#FCDCA8`)、橙 (`#F08828`)、金 (`#E8BC58`)、灰 (`#C8C8CD`)、薄灰 (`#E6E6EB`)、墨 (`#48484C`) |
| `bkpaper` | メロン (`#FFC6B2`)、青緑 (`#4FB9AF`)、薄青 (`#9596C6`)、青 (`#6686C5`)、濃青 (`#4B5FAA`)、薄紫 (`#E4B9CD`)、紫 (`#D59AB5`)、濃紫 (`#AF698C`)、淡青 (`#E6EBF5`)、淡紫 (`#F5E6EE`) |

CueMol は明るい色を圧縮して表示するため、元の値のままだと桃や砂が黄緑に寄る。明るい色だけ、表示したときに元の色味になる値に変えてある（例: 砂は `#FFCC98`）。

### 元の PyMOL 設定との違い

- 輪郭線の太さはピクセルではなく Å なので、大きな構造ほど細く見える。`EgLineBk`（0.08 Å）で調整する。
- 明るい面は PyMOL より少し暗く、陰影は少し強い。
- 移したのは単量体、バインダー、活性部位の 3 種類。抗体 CDR、軌跡、参照構造との重ね合わせは移していない。

## at の中身

### プリセット

| メニュー名 | 名前 | 用途 |
|---|---|---|
| AT: overall | `AtRendPreset` | 全体図。ヘリックスの内側は灰色、リガンドは炭素が白の球 |
| AT: close-up | `AtSiteRendPreset` | 拡大図。リボンは薄く内側は白。4 Å 以内の側鎖はリボンと同じ色のスティック、リガンドは白 |
| AT: cylinders | `AtCylinderRendPreset` | ヘリックスを円柱で描く。2 つの状態を重ねるときは、片方を `atmain_8`（白）か `atmain_9`（灰）で塗る |
| AT: condensed system | `AtCondensedRendPreset` | 膜に埋めた系全体。リボンは半透明（0.6）で内側は白、脂質などは細い球棒で淡く（0.55）、炭素は薄い灰色。注目する残基は別に `AtThickBallStick AtCPKColoring EgLineAtThick` で足す |
| AT: surface | `AtSurfRendPreset` | サーフェス（参考にした論文にはない。他のテンプレートに合わせて用意したもの） |

シーン設定は `run /path/to/cuemol3_style_templates/at/at_scene.txt`（AO なし）。

### 配色

`atmain`: 橙、ピンク、黄、赤、青、水色、緑、白、灰（番号順）。論文の図から読み取った色になるように調整した値。

膜タンパク質で、膜貫通部のヘリックスだけを橙、ループを白にするには、2 つの色を順に塗る（後から塗った方が優先される）:

```
# 例は 7N78 の残基番号
add_paint mol, "resid 416:482,916:1148", atmain_8, object
add_paint mol, "((resid 416:482,916:1148) and helix)", atmain_1, object
```

### 個別に足すもの

- **リガンドを細い球棒にする**: `create_renderer mol, ballstick, lig, "resn SPM & !elem H"` → `set_renderer_styles mol/lig, AtLigandBallStick AtLigandCPKColoring EgLineAtSite`。
  元の拡大図のスティックからは、Selection でリガンドを外しておく。
- **輪郭線の太さ**: `EgLineAt`（全体図、0.08 Å）、`EgLineAtSite`（拡大図、0.04 Å）、`EgLineAtThick`（condensed system の太いスティック、0.15 Å）。
- **condensed system の太いスティック**: `create_renderer mol, ballstick, thick, "((chain A and resid 65:68,74:78) and !elem H and !name N,C,O)"` →
  `set_renderer_styles mol/thick, AtThickBallStick AtCPKColoring EgLineAtThick`。
- **一部を半透明にする**: 1 つのレンダラーの透明度は一律なので、その範囲を別の `ribbon` レンダラーに分け、`AtRibbon DefaultHSCPaint EgLineAt` を付けて `alpha` を下げる。
- **水素結合の破線**: `AtAtomIntr`（黒）。
- **cryo-EM マップ**（`autofigure.py --map` を使えば以下は不要）:
  - 表面をドメインの色で塗る: マップの `isosurf` に `AtIsoSurf` を付け、`target` と `bndry_molname`（モデルから 3 Å で切る）に分子名を入れる。
    論文と同じく AO を入れる（`set aoEnabled, true`）。
    ```
    load_ccp4 /path/to/map.mrc, isosurf, null, em, iso, null, false
    set_renderer_styles em/iso, AtIsoSurf
    set em/iso.target, mol
    set em/iso.bndry_molname, mol
    set em/iso.region_mode, full
    set em/iso.level, 0.035
    ```
  - リガンドを囲むメッシュ: `contour` に `AtContour`（緑、線幅 2.5 ピクセル）を付け、`bndry_molname` と `bndry_sel` でリガンドから 2.5 Å に絞る。
    `level` は絶対値で入れる（EM マップでは `siglevel` が σ 単位にならないため）。網目が粗いときは、マップを細かい格子に補間してから読む。

## he の中身

### プリセット

| メニュー名 | 名前 | 用途 |
|---|---|---|
| HE: overall | `HeRendPreset` | 全体図。平たいリボン（断面は長方形、ヘリックスの内側も同じ色）、黒の輪郭線、リガンドは太いスティック。色はドメインごと（ドメインが 1 つのタンパク質は 1 色） |
| HE: close-up | `HeSiteRendPreset` | 拡大図。リボンは不透明。4 Å 以内の側鎖とリガンドは同じ太さのスティック（炭素は分子の色、N は青、O は赤で、結合を半分ずつ塗り分ける） |
| HE: surface | `HeSurfRendPreset` | サーフェス（参考にした論文にはない。他のテンプレートに合わせて用意したもの） |

シーン設定は `run /path/to/cuemol3_style_templates/he/he_scene.txt`（AO なし、平らな光）。

`autofigure.py --look he` は論文に合わせて次のようにする。
- 色はドメインごと（`hemain` の 1〜8）。元の論文のタンパク質が 1 色なのは、どれもドメインが 1 つだったため。鎖ごとに 1 色にするなら `--by chain`。全体図ではループを白にする。
  リガンドは太いスティック。リガンドと共有結合した残基（レチナールのリシンなど）も全体図にスティックで描く。
- 膜タンパク質（膜貫通ヘリックスが 3 本以上）では、論文の模式図に合わせて
  - `side.png` と `front.png` の左右に、膜の位置（中心から ±15 Å）を示す灰色のバーを描く（画像に直接描くので qsc には入らない）。
  - 膜の上から見た `top.png` を作り、膜貫通ヘリックスに TM1、TM2…と番号を付ける。見る向きは、膜の外へのはみ出しが少ない側から。
    番号はヘリックスの手前の端で、束の外側の、ほかの番号と重ならない位置に付ける。ヘリックスは mmCIF の `_struct_conf`（PDB の HELIX）から取り、
    折れたヘリックスは同じ向きに続くものだけをつなぐ。
  - 拡大図とポケットの図も、膜の法線を縦にしたまま（水平から 20° 以内で）見る。
- 拡大図は側鎖だけを近い順に 9 個まで描き、リガンドより手前にあるリボンを前後 4 残基ずつ除く。奥行きは描いた原子の範囲に絞るので、奥のリボンは白く霞む。
  水素結合は 3.5 Å まで。リガンドと側鎖の極性原子の 2 つ以上から 3.3 Å 以内にある水（リガンドに近い順に 6 個まで）を淡い色の小さい球で描き、その水素結合も破線で描く。
  リガンドの名前をリガンドの色で付ける（既定は残基名。`--ligand-name TUG-1375` で変える）。ハロゲンなどは明るい緑。
- **ポケットの図**（GPCR の論文の図 2b–c に倣う）: `pocket.png` は、リガンドに触れる鎖だけを拡大図と同じ向きで描き、リガンドは球、
  拡大図の範囲を点線の四角で示し、リガンドの名前を引き出し線で付ける。`pocket_site.png` は、それと点線の枠で囲んだ拡大図を点線でつないで並べる。
- **GPCR**: PDB ID で [GPCRdb](https://gpcrdb.org/) に問い合わせ（送るのは PDB ID だけ）、GPCR なら
  - 残基名に Ballesteros–Weinstein 番号を上付きで付ける（R255⁷·³⁵。細胞外ループは F168ᴱᶜᴸ²。CueMol のラベルは上付きの大文字 C を持たないので小文字になる）。
    番号は配列のアラインメントで対応させるので、BRIL などの融合や番号の付け直しがあっても付く。残基番号は座標ファイルのまま。
  - 細胞外側（TM1 の始まり）を上にする（`--flip` で逆さ）。
- **cryo-EM マップ**（`--map`）: `map.png` はマップの表面をモデルの色で塗り（モデルから 3 Å 以内）、モデルにない密度（40 Å³ より大きい塊）は灰色で描く
  （論文の図 1a、c）。`site.png` にはメッシュを入れず（論文の図 2c と同じ）、青紫のメッシュを入れたものを `site_map.png` に別に出す。
- 残基名は 1 文字表記（Y116）、Arial、普通の太さの黒、白い縁取り。ラベルどうしが重ならず、画像からはみ出さない原子に付ける。
- 2 つ目の altloc の原子は読み込まない（ラベルが二重になるのを防ぐ）。

### 配色

`hemain`: 1〜8 はタンパク質用（サーモン、空色、タン、濃い空色、橙、ピンク、紫、青緑）、9 はループの白、10〜12 はリガンド用（緑、黄、薄紫）。
同じタンパク質は図が変わっても同じ色にする、というのが元の論文の決まりなので、複数のタンパク質を並べるときは番号を固定して塗る。

```
add_paint mol, protein, hemain_1, object
add_paint mol, resn RET, hemain_10, object
add_paint mol, "(protein & !helix & !sheet)", hemain_9, object   # 全体図のループを白に（最後に塗る）
```

### 個別に足すもの

- **水**: `create_renderer mol, cpk, wat, "(resn HOH and ((resid 115,116 and elem O) around 3.3))"` → `set_renderer_styles mol/wat, HeSmallCPK HeWaterCPKColoring EgLineHeSite`（淡い色の小さい球）。
- **水素結合と距離**: `HeAtomIntr`（黒の破線）、`HeDistAtomIntr`（マゼンタの破線、距離の数字付き）。
- **cryo-EM マップ**: 表面は `HeIsoSurf`（モデルの色。`target` と `bndry_molname` にモデルの名前）、モデルにない密度は `HeRestIsoSurf`（灰色）、
  メッシュは `HeContour`（青紫）。使い方は at の `AtIsoSurf`、`AtContour` と同じ。
- **リガンドを球で**: `create_renderer mol, cpk, ball, "resn 9UJ"` → `set_renderer_styles mol/ball, HeCPK HeLigandCPKColoring EgLineHe`。
- **奥を霞ませる**: CueMol3 には霧の設定がないので、`set_view` のスラブを狭くする（拡大図の自動作図はそうしている）。

## シーンを人に渡すとき

スタイルは qsc に入らないので、そのまま渡すと相手の環境で見た目が崩れる。次のようにして埋め込む。

```
load_style_file /path/to/cuemol3_style_templates/ns/ns_style.xml   # 使ったテンプレートのもの
save_scene /path/to/figure.qsc, true
```

## テンプレートを増やすとき

1. `./recipe.py new <名前> --from <元のルック>` で、スタイル（`<名前>/<名前>_style.xml`）、シーン、レシピ（`recipes/<名前>.yaml`）を作る。
   スタイル、色、パレットの名前はすべて新しい名前に付け替わる（同じ名前は他のテンプレートとぶつかるため）。
2. スタイル、シーン、レシピを直す（どこを変えるかは [`docs/recipes.md`](docs/recipes.md)）。`./autofigure.py model.cif --look <名前>` ですぐ試せる。
3. メニューから使うなら `./install.sh` を実行して CueMol3 を再起動する。
4. 参考にした論文とライセンスを `REFERENCES.md` に足す。論文の PDF や図はコミットしない（`*.pdf` と `local/` は git の対象外）。
5. この README の表に 1 行足す。`./recipe.py table` の出力で `docs/recipes.md` の表を置き換える。

動作確認: CueMol3 3.0.10.586（ns 2026-12-20、bk、at、he 2026-12-21）
