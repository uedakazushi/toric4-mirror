# トーリック四次元小解消の wrapped ミラー対称性と二系列の消滅球面

2026年12月19日 / v0.5

[研究方針](00_research_plan.md) から再開する。[日本語の主稿](papers/toric4-mirror.tex) と [節ごとの原稿](papers/sections/) を参照。正本はこのリポジトリの main である。

## 主問題　六射線の toric CY4 の wrapped HMS

二平面を縮約する小解消 $Y$ の主開集合 $Y^\circ=Y\setminus V(w-1)$ と、六項の円錐曲線束 $W_{\mathrm i,\mathrm i}$ を比較する。**全圏の同値は仮定16.1の下での定理17.4である。** 通常の wrapped 理論での正則摂動・コンパクト性・符号付き貼り合わせの適用は検証中である。主稿は序論と第2節から第14節へ直接進める。

- [第14節](papers/sections/wrapped.tex) で五直線束の tilting 性、混合積の決定、Pomerleano による生成への帰着を示す。
- [第15節](papers/sections/wrapped-geometry.tex) で五つの位相、境界の面に沿う回転、二因子の同時円錐化を扱う。[第16節](papers/sections/wrapped-floer.tex) に有限段階の弦と作用、二因子への交点数、垂直回転の最大値原理、有限段階で必要な積と継続の等式 (16.3) がある。
- [第17節](papers/sections/wrapped-cap.tex) で二つの完備化を共通の外面まで延ばし、正の端の球内に閉じ込めた三角形の一つの係数を求める。壊れた曲線への拡張を通じて、非消滅と対角環の可換性を導く。[研究ノート](notes/wrapped.md) に解析上の課題、代替の判定と CCC 用の非完備扇の計算がある。

## 四球面と null category

[コンパクトな対象のノート](01_research_notes.md) を参照。全圏の抽象的な同値だけでは指定した四球面の像は決まらない。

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

[検算](scripts/check.py) の対象は五直線束の次数、五切断の25組の位相差、底の格子点を各座標 −2 から 2 まで動かした計3,125例の最大項、中心を移した原始形式の恒等式、125組の端の変位の加法性、辺の原始性・境界頂点の15面の不等式、三次式、対数微分、反射と合同条件、扇、被覆交叉数の母関数の展開（第25項まで）、回路模型の座標変換（偶数 2, 4, 6, 8）、分岐射影と位相の因子、低次の積の重み制限である。これらは位相幾何、解析、圏論の証明を検証するものではない。
