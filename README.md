# トーリック四次元小解消と Milnor ファイバーのミラー対称性

2026年12月23日 / 研究一式 v0.23

wrapped 深谷圏のミラー対称性を、二つの方向から調べる研究草稿です。一つは六本の射線の四次元トーリック Calabi–Yau 小解消、もう一つは $A_k$ 型 Milnor ファイバーから因子を除いた log Calabi–Yau 多様体です。八本の論文（日本語 LuaLaTeX）、研究ノート、有限検算からなります。

どの原稿も査読と独立検証を経ていません。何が証明済みで何が仮定付きかは、下の表と [研究方針](00_research_plan.md) に示します。

## 論文

### 六射線の四次元小解消

| 原稿 | 内容 | 状態 |
|---|---|---|
| [toric4-mirror](papers/toric4-mirror.tex)（24ページ） | 六項の円錐曲線束の wrapped 圏 ≃ 小解消の主開集合の perfect 圏 | 全体の証明あり。追加の仮定なし |
| [toric4-spheres](papers/toric4-spheres.tex)（37） | 整数モノドロミー、四球面の二系列、三項積と五項積 | 射空間の一致まで証明。四対象の同値は予想 |
| [toric4-points](papers/toric4-points.tex)（28） | 例外点の非実現、六つの完全四トーラス、局所制限 | toric4-mirror に依存。例外点の幾何的実現は未完成 |
| [toric4-filling](papers/toric4-filling.tex)（38） | 三因子の充填と三項のポテンシャル | 多項式模型は無条件。曲率の同定は相対圏の存在を仮定 |

### $A_k$ 型 Milnor ファイバー

| 原稿 | 内容 | 状態 |
|---|---|---|
| [ak-logcy](papers/ak-logcy.tex)（52） | log CY 開部分の分類、Newton 多面体の復元 | 三次元は二成分以上を分類 |
| [ak-pencil](papers/ak-pencil.tex)（46） | 既約因子の鉛筆、境界節点の平滑化、モノドロミー | 整数格子は無条件。圏の比較は相対構造の点検が残る |
| [ak-cocores](papers/ak-cocores.tex)（15） | 三次元の余芯は正実切断の錐。$K_0$ で見えない余芯（$a=1$）と管で検出される余芯（$a\ge2$）。固有対象の Euler 形式は交叉形式で、$A_2$ 型の幾何的ミラーはコンパクトな素因子をちょうど一つ持つ。$x\ne0$ で管は分数ブレーン | 証明あり（分数ブレーンは同変な管の構成を仮定） |
| [ak-a2-hms](papers/ak-a2-hms.tex)（79） | 三次元 $A_2$ の局所チャート、障害、充填核 | 全 HMS は未完成。多くは標識付き比較に依存 |

### どれから読むか

- 主結果を一つだけ読むなら **toric4-mirror**。第1節に証明の筋道があります。
- 短く読めるのは **ak-cocores**。
- 四次元の小解消のコンパクトな対象に興味があれば toric4-spheres、次に toric4-points。

一因子の充填と懸垂は [relative-wrapped-suspension](https://github.com/uedakazushi/relative-wrapped-suspension) が正本です。[標準対の論文](https://github.com/uedakazushi/relative-wrapped-suspension/blob/c2d210fe8e0ad874501203066b52f5412cae8dc5/papers/relative-wrapped-suspension.tex)の第4–6節を toric4-filling と ak-a2-hms で使います。特異値での同変深谷圏との比較は [二枝の予想](https://github.com/uedakazushi/relative-wrapped-suspension/blob/main/01_research_notes.md#相対懸垂と特異値での同変深谷圏) を参照してください。

## 構成

```
papers/            論文ごとの主ファイル
papers/sections/   節ごとの原稿
papers/common/     共通の前文と、論文間の参照番号（自動生成）
notes/             論文ごとの研究ノート。索引は 01_research_notes.md
scripts/           有限検算と、全体の検査
00_research_plan.md  到達点、未解決点、次の課題
```

## 組版と検算

TeX Live（LuaLaTeX、LuaTeX-ja）、Python 3、SymPy を使います。

```sh
sh scripts/check_all.sh          # 全論文の組版、相互参照、全検算
sh scripts/check_all.sh papers   # 組版と相互参照だけ
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/toric4-mirror.tex"   # 一本だけ
```

PDF は `build/` にできます（追跡しません）。VS Code では LaTeX Workshop の既定レシピが使えます。

他の論文の定理は `\cite[定理\xr{論文}{ラベル}]{…}` と書き、番号は `scripts/xref.py` が埋めます。定理を増減したら `check_all.sh` を実行してください。

`scripts/` の検算は、格子、Smith 標準形、指標、座標変換、不等式の代表値などを有限の範囲で確かめるものです。解析や圏論の証明を検証するものではありません。各スクリプトの冒頭に対象を書いています。

外部の懸垂論文は引用した版の番号を `papers/common/xref-data.tex` に保存してあるため、このリポジトリ単独で組版できます。引用版を変えるときは先に外部の主稿を組版し、文献の固定リンクを直してから `SUSPENSION_AUX=/path/to/relative-wrapped-suspension.aux sh scripts/check_all.sh` で外部の番号も再生成します。
