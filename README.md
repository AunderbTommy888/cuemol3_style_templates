# cuemol3_style_templates

CueMol3 の表示スタイルのテンプレート集。1 フォルダー = 1 テンプレート。

| フォルダー | 内容 |
|---|---|
| [`ns/`](ns/) | 輪郭線ありの淡色系 (pastel) と、輪郭線なしの鮮やか系 (vivid) |
| [`bk/`](bk/) | つや消しの淡色、細い濃灰の輪郭線、影なし。N 末端→C 末端のグラデーション、バインダー設計の図 |

見本は [`ns/preview/`](ns/preview/)、[`bk/preview/`](bk/preview/)、[`examples/7N78/`](examples/7N78/)。
参考にした論文、使った構造とデータベース、それぞれのライセンスは [`REFERENCES.md`](REFERENCES.md)。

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
numpy と scipy が必要。

```
./autofigure.py model.cif                        # 淡色系の一式を ./model_fig/ に作る
./autofigure.py model.cif --look vivid --site ATP   # 鮮やか系。拡大図のリガンドを指定
./autofigure.py model.cif --domains model_fig/model_domains.tsv   # 表を直してから作り直す
./autofigure.py design.pdb --look bk          # bk。N 末端→C 末端のグラデーション
./autofigure.py design.pdb --look bk --binder B --hotspot "chain A and resid 45,48"   # バインダー設計の図
```

できるもの: 正面・側面・サーフェス・リガンド拡大図の PNG、編集できる qsc（スタイル埋め込み済み）、ドメイン表 `_domains.tsv`。
見本は [`examples/7N78/`](examples/7N78/)（`./autofigure.py 7N78.cif --flip`）。

- 上下が逆なら `--flip`。膜貫通ヘリックスが 3 本以上あれば、膜の法線を縦に合わせる。
- 脂質、界面活性剤、緩衝液成分は描かない（`--show-additives` で描く）。糖 (NAG など) もこの扱い。対象は `autocolor.py` の `ADDITIVE`。
- 拡大図は、リガンドから 4 Å 以内の残基、水素結合の破線、残基名を付ける（`--no-labels` で残基名なし、`--site-zoom` で倍率）。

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

## シーンを人に渡すとき

スタイルは qsc に入らないので、そのまま渡すと相手の環境で見た目が崩れる。次のようにして埋め込む。

```
load_style_file /path/to/cuemol3_style_templates/ns/ns_style.xml   # 使ったテンプレートのもの
save_scene /path/to/figure.qsc, true
```

## テンプレートを増やすとき

1. `<名前>/<名前>_style.xml` を作る（`ns/ns_style.xml` をコピーして直すのが早い）。
2. `<styles id="...">` と、スタイル、色、パレットの名前の頭（`Ns` / `ns`）をすべて新しい名前に変える。同じ名前は他のテンプレートとぶつかる。
3. 名前の末尾は対応するレンダラーに合わせる: `…Cartoon`、`…Nucl`、`…BallStick`、`…AtomIntr`、`EgLine…`、`…RendPreset`。
4. `./install.sh` を実行して CueMol3 を再起動する。
5. 参考にした論文とライセンスを `REFERENCES.md` に足す。論文の PDF や図はコミットしない（`*.pdf` と `local/` は git の対象外）。
6. `autofigure.py` の `LOOKS` と `autocolor.py` の `ROLES` に 1 行ずつ足すと、自動作図でも使える。
7. この README の表に 1 行足す。

動作確認: CueMol3 3.0.10.586（ns 2026-12-20、bk 2026-12-21）
