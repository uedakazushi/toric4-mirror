# 二つの射影平面を縮約する四次元小解消と二系列の消滅球面

2026年12月18日 / v0.2

[研究方針](00_research_plan.md) から再開する。[研究ノート](01_research_notes.md) と [日本語の主稿](papers/toric4-mirror.tex) を参照。主稿には [節ごとの原稿](papers/sections/) を読み込む。正本はこのリポジトリの main である。

一点で交わる二平面を縮約する小解消を、六項の Laurent 多項式から作る四次元の円錐曲線束と比較する。整数モノドロミー、核の圏の四対象生成、三項積と五項積、二系列の消滅球面、対数被覆上の交叉数を扱う。[定理10.1と系10.2](papers/sections/matching.tex) で、隣接対の Floer 次元多項式 $3+t$ を直接求め、四対象の全ての次数付き射空間を指標ごとに同定する。四対象の同値は予想である。

- [第7節](papers/sections/plane-products.tex) に B 側の非形式性と三項積・五項積による比較判定がある。
- [第9節](papers/sections/deck.tex) の被覆上の計算は、差 $n$ の同系列内の Floer 群の全次元に下界 $2n^2+2$ を与える。[第11節](papers/sections/circuit.tex) の一般の差に対する上界は条件付きである。
- [第12節](papers/sections/evaluation.tex) の二項積の同定は円板の切断に関する仮定を使う。[巡回模型の比較案](notes/cyclic.md) は研究ノートであり、証明の点検が残る。

## 再現

リポジトリ直下で LuaLaTeX、LuaTeX-ja、latexmk のある TeX Live と Python 3、SymPy を使う。外部データや認証は不要である。

```sh
latexmk -norc -r "$PWD/.latexmkrc" "$PWD/papers/toric4-mirror.tex"
python3 scripts/check.py
```

VS Code ではルートフォルダーを開き、LaTeX Workshop の既定レシピを使う。PDF と SyncTeX の出力先は `build/` である。PDF は追跡しない。

[検算](scripts/check.py) の対象は三次式、対数微分、反射と合同条件、扇、被覆交叉数の母関数の展開（第25項まで）、回路模型の座標変換（偶数 2, 4, 6, 8）、分岐射影と位相の因子、低次の積の重み制限である。これらは位相幾何、解析、圏論の証明を検証するものではない。
