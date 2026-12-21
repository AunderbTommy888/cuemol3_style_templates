# レシピ: 各ルックの作り方と、自分の設定の作り方

`autofigure.py --look <名前>` の図は、次の 3 つで決まる。`./recipe.py show <名前>` で 3 つをまとめて表示できる。

| 層 | ファイル | 決めるもの | 読む人 |
|---|---|---|---|
| スタイル | `<フォルダー>/<フォルダー>_style.xml` | 色（パレット）、輪郭線の太さ、リボン・スティック・球の形、プリセット（どの部分をどのレンダラーで描くか） | CueMol3（起動時と `load_style_file`） |
| シーン | `<フォルダー>/<フォルダー>_scene.txt` | 背景、AO、明るさ、アンチエイリアス（スタイルに入らない設定） | CueMol3（`run`） |
| **レシピ** | `recipes/<名前>.yaml` | `autofigure.py` の図の組み方: どのプリセットを使うか、残基名ラベル、拡大図の残基の選び方、ポケット・マップ・膜の図、ドメイン名 | `autofigure.py`（`recipe.py` で読む） |

1 つのスタイルを複数のレシピで使える（`pastel` と `vivid` はどちらも `ns/`）。
レシピは PyYAML で読む（`pip install pyyaml`）。

## 各ルックのレシピ

`./recipe.py table` の出力（輪郭線と AO はスタイルとシーンから読む）。

| | `pastel` | `vivid` | `bk` | `at` | `he` |
|---|---|---|---|---|---|
| スタイル | `ns/` | `ns/` | `bk/` | `at/` | `he/` |
| パレット | `nspastel` | `nsvivid` | `bkpastel` | `atmain` | `hemain` |
| 全体図のプリセット | `NsPastelRendPreset` | `NsVividRendPreset` | `BkRendPreset` | `AtRendPreset` | `HeRendPreset` |
| 拡大図のプリセット | `NsPastelSiteRendPreset` | `NsVividSiteRendPreset` | `BkSiteRendPreset` | `AtSiteRendPreset` | `HeSiteRendPreset` |
| タンパク質のレンダラー | cartoon | cartoon | cartoon | ribbon | ribbon |
| 輪郭線（全体図 / 拡大図） | 0.1 Å / 0.04 Å | なし / なし | 0.08 Å / 0.025 Å | 0.08 Å / 0.04 Å | 0.08 Å / 0.06 Å |
| AO、明るさ | あり、1.1 | あり、1.1 | なし、1.0 | なし、1.0 | なし、1.0 |
| 既定の塗り分け | auto | auto | gradient (複数鎖: chain) | auto | auto |
| 残基名 | 3 文字、14 pt、太字 | 3 文字、14 pt、太字 | 3 文字、14 pt、太字 | 3 文字、14 pt、太字 | 1 文字、46 pt、普通 |
| 拡大図の残基 | 4 Å 以内すべて | 4 Å 以内すべて | 4 Å 以内すべて | 側鎖だけ 12 個まで | 側鎖だけ 9 個まで |
| 水素結合 | 3.5 Å | 3.5 Å | 3.5 Å | 3.3 Å | 3.5 Å |
| 手前のリボンを除く |  |  |  |  | ○ |
| 水 | ○ | ○ |  |  | ○ |
| リガンド名 | リガンドの色 | リガンドの色 |  | 黒 | リガンドの色 |
| 膜の図 (バー、top.png) |  |  |  |  | ○ |
| GPCR の番号 | ○ | ○ | ○ | ○ | ○ |
| ポケットの図 | 赤い丸 | 赤い丸 |  | 黒い四角 | 点線の四角、受容体だけ |
| ドメイン名 | ドメインの上、白、太字 | ドメインの上、白、太字 |  | 分子の外、黒、引き出し線 | 分子の外、ドメインの色 |
| マップ (`--map`) |  |  |  | ○ | ○、灰色の残り、メッシュは別画像 |
| condensed system |  |  |  | ○ |  |
| バインダー (`--binder`) |  |  | ○ |  |  |

元の論文と、どの設定がどの図に倣ったかは各 `recipes/*.yaml` のコメントと [`../REFERENCES.md`](../REFERENCES.md)。

## 自分の設定を作る

### 設定だけ変える（色や線はそのまま）

```
./recipe.py new big --from he --variant        # recipes/big.yaml を作る（base: he）
# recipes/big.yaml を編集: 書いたキーだけが he から変わる
./autofigure.py model.cif --look big
./recipe.py show big                           # 継承した値も含めた全体を確認
```

例: he のラベルを大きく、拡大図の残基を減らし、ドメイン名を黒に。

```yaml
description: he、ラベル大きめ
base: he
labels:
  size: 60
close_up:
  max_residues: 6
domain_labels:
  colour: "#000000"
```

レシピは `recipes/` の外にも置ける（`--look path/to/mine.yaml`）。`base:` の名前は `recipes/` の中のものを指し、パスならそのファイルからの相対パスで探す。
手元だけで使うものは `recipes/local/` に置くと git の対象にならない（`--look recipes/local/mine.yaml`）。

### 色や線も変える（新しいルック）

```
./recipe.py new mine --from he                 # mine/mine_style.xml、mine/mine_scene.txt、recipes/mine.yaml
```

- スタイルとシーンを `he` からコピーし、名前をすべて付け替える（`HeRibbon` → `MineRibbon`、`EgLineHe` → `EgLineMine`、`hemain_3` → `minemain_3`、メニュー名 `HE: overall` → `MINE: overall`）。
  元のテンプレートと同時に読み込んでもぶつからない。
- レシピは元のレシピのコメントごとコピーし、名前を付け替える。パレットの使い方（`palette_roles`）も書き込む。
- 名前は小文字の英字と数字（スタイル名の頭になる）。
- 元のルックで作ったドメイン表（`_domains.tsv`）を `--domains` で使うときは、色の名前も新しいパレットの名前に直す（`hemain_3` → `minemain_3`）。
  古い名前のままだと、ドメイン名の字の色が合わない。
- `autofigure.py` はスタイルを毎回読み込むので、そのまま `--look mine` で使える。CueMol3 のメニュー（New Renderer の Presets）に出すには `./install.sh` を実行して CueMol3 を再起動する。
- ほかの人に見せるなら、`REFERENCES.md` に倣った元と、ライセンスを書く（README の「テンプレートを増やすとき」）。

### どこを変えるか

| したいこと | 変える所 |
|---|---|
| 残基名ラベルの大きさ・太さ・字体 | レシピ `labels.size`、`labels.weight`、`labels.font` |
| 残基名を Y116 / Tyr116 に | レシピ `labels.one_letter` |
| 拡大図を側鎖だけにする / 4 Å 以内すべてにする | レシピ `close_up.side_chains_only`（true なら `close_up.ligand_style` も） |
| 拡大図の残基の数 | レシピ `close_up.max_residues`（側鎖だけのとき） |
| 水素結合の距離 | レシピ `close_up.hbond_cutoff` |
| 拡大図の奥を霞ませる / 霞ませない | レシピ `close_up.slab_pad`（小さいほど霞む） |
| 全体図の奥を霞ませない | レシピ `overall.depth`（bk は 2.5） |
| 拡大図の手前のリボンを除く | レシピ `close_up.cut_front` |
| 橋渡しの水を描く / 描かない | レシピ `close_up.waters`（スタイル名か null） |
| リガンドの名前の色 | レシピ `close_up.ligand_name`（`colour`、`"#000000"` など、null）。名前そのものは `--ligand-name` |
| ポケットの図の印と枠 | レシピ `pocket.mark`、`pocket.frame`、`pocket.join`。作らないなら `pocket: null` |
| ドメイン名の位置と色 | レシピ `domain_labels`。書かないなら `domain_labels: null`。名前そのものはドメイン表 |
| 膜のバーと top.png | レシピ `membrane_figures` |
| GPCRdb に問い合わせない | レシピ `gpcr_numbers: false` |
| 全体図のループを白くする、などの追加の塗り | レシピ `overall.extra`（CueMol のコマンド。分子名は `m`） |
| 既定の塗り分け（ドメイン / 鎖 / グラデーション） | レシピ `colouring.default_by`、`colouring.default_by_multichain` |
| パレットの色 | スタイル `<color id="minemain_3" value="#DEC785"/>` |
| どの色をどの順に使うか | レシピ `palette_roles`（タンパク質、核酸、リガンドの順に色の番号） |
| 輪郭線の太さ・色 | スタイル `EgLine…` の `eglinew`（Å。拡大するほど太く見える）、`egcolor` |
| 輪郭線をなくす | スタイルのプリセットの `style="…,EgLine…"` から `EgLine…` を外す（vivid がこれ） |
| リボンの幅・厚さ | スタイル `…Ribbon` / `…Cartoon` の `<helix>`、`<ribhelix>`、`<sheet>`、`<coil>` の `width` と `tuber`（縦横比） |
| スティックの太さ | スタイル `…BallStick` の `bondw`、`sphr` |
| どの部分をどのレンダラーで描くか | スタイルの `…RendPreset` の `<renderer type= sel= style=>` |
| AO、明るさ、背景 | シーン `set aoEnabled, …`、`set lightBrightness, …`、`set bgcolor, …` |

## レシピのキー

書かなかったキーは `base:` の値、`base:` がなければ下の既定値になる。知らないキーを書くとエラーで止まる（綴りの間違いに気付ける）。

> **YAML の注意:** `#` から後はコメントになるので、色は `"#FFFFFF"` のように引用符で囲む（囲まないと null になり、エラーで知らせる）。

| キー | 既定 | 意味 |
|---|---|---|
| `description` | `""` | 一行の説明（`recipe.py list` に出る） |
| `base` | null | 継承元のレシピの名前かパス |
| `folder` | （必須） | スタイルとシーンのフォルダー |
| `palette` | （必須） | ドメインを塗るパレット。`--palette` で一時的に変えられる |
| `palette_roles` | null | `{protein: [...], nucleic: [...], ligand: [...]}`: それぞれに使う色の番号を使う順に。null なら `autocolor.py` の `ROLES`、それにもなければ番号順 |
| `presets.overall` / `close_up` / `surface` | （必須） | 全体図（front、side、top、pocket、map）、拡大図（site）、サーフェスのプリセット |
| `renderers.chain` | `cartoon` | プリセットの中のタンパク質のレンダラーの種類（`cartoon` / `ribbon`） |
| `renderers.ligand` | `ballstick` | 全体図のリガンドのレンダラーの種類（`ballstick` / `cpk`） |
| `styles.hbond` | （必須） | 水素結合の破線のスタイル |
| `styles.disorder` | （必須） | 欠損ループの点線のスタイル |
| `styles.edge` | null | 点線に付ける輪郭線のスタイル（null: なし） |
| `colouring.default_by` | `auto` | `--by` を省いたときの塗り分け（`auto`、`coords`、`chain`、`pfam`、`gradient`） |
| `colouring.default_by_multichain` | null | タンパク質の鎖が 2 本以上のとき（と `--binder`）の塗り分け。null なら `default_by` |
| `overall.depth` | null | 全体図のスラブの深さの倍率（大きいほど奥が霞まない） |
| `overall.extra` | `[]` | 全体図とポケットの図だけに足す CueMol のコマンド |
| `overall.linked` | null | リガンドと共有結合した残基を全体図にもスティックで描くスタイル |
| `labels.size` | 14 | 残基名の大きさ（拡大図、top.png の TM 番号） |
| `labels.weight` | `bold` | `bold` / `normal` |
| `labels.font` | null | 字体（null: CueMol の既定） |
| `labels.one_letter` | false | true: Y116、false: Tyr116 |
| `labels.box` | null | ラベル 1 つの大きさ `[幅, 高さ]`（画像の幅に対する比、4 文字分）。null なら字の大きさから見積もる。ラベルが重なるときに測って入れる |
| `close_up.side_chains_only` | false | true: 側鎖がリガンドから 4 Å 以内の残基を近い順に `max_residues` 個まで、側鎖だけで描き、リガンドは `ligand_style` の別のレンダラー。false: 4 Å 以内の残基すべて（主鎖で触れるものは主鎖も） |
| `close_up.ligand_style` | null | 側鎖だけのときのリガンドのスタイル |
| `close_up.max_residues` | 12 | 側鎖だけのときの残基の数の上限 |
| `close_up.hbond_cutoff` | 3.5 | 水素結合の距離（Å） |
| `close_up.cut_front` | false | リガンドより手前のリボンを前後 4 残基ずつ除く |
| `close_up.slab_pad` | 3 | 拡大図の奥行き: 描いた原子の外に何 Å 足すか（側鎖だけのとき） |
| `close_up.waters` | null | リガンドと残基の極性原子の 2 つ以上から 3.3 Å 以内にある水（6 個まで）を描くスタイル |
| `close_up.ligand_name` | null | リガンドの名前を付けるか: `colour`（リガンドの色）、`"#000000"` などの色、null（付けない） |
| `gpcr_numbers` | true | GPCRdb に PDB ID を問い合わせ、GPCR なら Ballesteros–Weinstein 番号を付けて細胞外側を上にする |
| `membrane_figures` | false | 膜タンパク質で、膜の位置の灰色のバーと top.png を作る |
| `pocket` | null | ポケットの図（`pocket.png`、`pocket_site.png`）。null なら作らない。下の表 |
| `domain_labels` | null | 全体図のドメイン名。null なら書かない。下の表 |
| `map` | null | `--map` のスタイル。null なら `--map` を受け付けない。下の表 |
| `condensed` | null | 膜に埋めた系（同じ分子が 30 個以上）の `condensed.png`。下の表 |
| `binder` | null | `--binder` の色。null なら `--binder` を受け付けない。下の表 |

`pocket`（書かなかったキーはこの値）:

| キー | 既定 | 意味 |
|---|---|---|
| `balls` | null | リガンドを球で描くスタイル（null: 全体図のまま） |
| `receptor` | false | true: リガンドに触れる鎖だけを描く（`balls` が要る） |
| `mark` | `box` | 拡大図の場所の示し方: `dashed`（点線の四角）、`box`（黒い四角）、`circle`（リガンドを赤い丸で） |
| `join` | false | 印と拡大図を点線でつなぐ |
| `frame` | null | 拡大図の枠: `dashed`、`line`（細い灰色）、null |
| `name` | false | リガンドの名前を引き出し線で付ける |

`domain_labels`:

| キー | 既定 | 意味 |
|---|---|---|
| `place` | `outside` | `outside`（分子の外）、`inside`（ドメインの上） |
| `colour` | `"#000000"` | `domain`（ドメインの色。明るい色は暗くする）か色 |
| `line` | false | 引き出し線（`outside` のとき） |
| `bold` | false | 太字 |
| `on_map` | false | `map.png` にも書く |

ドメイン名はドメイン表の名前のうち 16 文字以内のもの（CATH の長い名前は書かないので、表を直して `--domains` で渡す）。

`map`: `surface`（マップの表面のスタイル、必須）、`mesh`（リガンドを囲むメッシュのスタイル、必須）、
`rest`（モデルにない密度を描くスタイル。null なら描かない）、`mesh_apart`（true: メッシュを `site.png` に入れず `site_map.png` に別に出す）。

`condensed`: `preset`（系全体のプリセット）、`sticks`（注目する残基の太いスティックのスタイル）。

`binder`: `binder`、`target`、`hotspot`（バインダー、標的、`--hotspot` の残基の色の名前。例 `bkpastel_1`）。

## recipe.py

```
./recipe.py list                     # ルックの一覧
./recipe.py show he                  # レシピの全体（継承を解いたもの）と、パレットの色、輪郭線、プリセットの中身、シーン
./recipe.py new mine --from he       # 新しいルック（スタイル、シーン、レシピ）
./recipe.py new big --from he --variant   # レシピだけ（base: he）
./recipe.py table                    # ルックの比較表（この文書の表）
```
