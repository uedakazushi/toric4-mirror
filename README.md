# トーリック四次元小解消の wrapped ミラー対称性と二系列の消滅球面

2026年12月19日 / v0.9

[研究方針](00_research_plan.md) から再開する。[日本語の主稿](papers/toric4-mirror.tex) と [節ごとの原稿](papers/sections/) を参照。正本はこのリポジトリの main である。

## 主結果　六射線の toric CY4 の wrapped HMS

二平面を縮約する小解消 $Y$ の高さの指標を $w$ とする。六項の円錐曲線束 $W_{A,B}$ について、通常の wrapped 圏の同値

$$
\operatorname{Perf}\mathcal W(W_{A,B})\simeq\operatorname{Perf}(Y\setminus V(w-1))
$$

の証明を [定理17.4、系17.5](papers/sections/wrapped-cap.tex) に記した。$A,B\in\mathbb C^*$、$AB\ne1$、$1+4A+4B+18AB-27A^2B^2\ne0$ とする。左辺では対数コンパクト化の完全構造と体積形式による次数を使う。基点 $(\mathrm i,\mathrm i)$ で五つの切断と五直線束を指定し、他の係数へは経路を選んで運ぶ。追加の解析的仮定は置いていない。未査読の研究草稿で、独立検証と新規性の調査は未完了である。

序論と第2節から第14節へ直接進める。

- [第14節](papers/sections/wrapped.tex) は tilting 束、混合積の決定、Pomerleano の生成判定。[第15節](papers/sections/wrapped-geometry.tex) は五位相、面に沿う回転、二因子の同時円錐化。
- [命題16.1](papers/sections/wrapped-analysis.tex) は有限段階の正則化・コンパクト性・符号付き貼り合わせと通常の積との照合。[式 (16.3)](papers/sections/wrapped-floer.tex) は垂直回転の積との両立、[命題16.6](papers/sections/wrapped-radii.tex) は異なる放射座標での継続と積。
- [第17節](papers/sections/wrapped-cap.tex) では正の端の一つの三角形を数えて混合積の非消滅と対角環の可換性を導く。[研究ノート](notes/wrapped.md) に文献の適用範囲と点検箇所、代替の非消滅判定、CCC に使える扇の計算がある。

## 対象の認識と変異

[第18節](papers/sections/yoneda-tests.tex) は四つの平面上の球面層を五切断との次数付き Hom の次元だけから認識する判定、および 1246 チャートと二平面交点の点層を指定する判定を証明する。さらに命題18.3で交点の点層を中央単純と二球面による拡大として一意に指定する。A 側の幾何対象の同定は未完成。非 splitting NCCR と束実現の代数的証明は別研究 NCCR repo 第7節に置き、応用時に引用する。これらは主結果の証明に不要。

[第19節](papers/sections/holonomy.tex) は A 側を主軸に、底の階数一局所系の捻りとトーリック作用の対応、例外ファイバー上の点対象の底への $H_1$ 写像の障害（定理19.2）、偏極を選んだ完全正則四トーラスと五切断との Floer 群（命題19.4）を示す。円周回転の混合積への拡張（補題19.5、解析の独立点検は残る）により、正則四トーラスの局所系族が稠密トーラスと一つの射線軌道からなる点領域を代数的にパラメーター化する（定理19.7）。射線の具体的な同定と例外平面上の点の幾何実現は未完成。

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

[検算](scripts/check.py) の対象は五直線束の次数、五切断の25組の位相差、底の格子点を各座標 −2 から 2 まで動かした計3,125例の最大項、中心を移した原始形式の恒等式、125組の端の変位の加法性、放射座標の比較に使う調和関数と閉一次形式の恒等式、辺の原始性・境界頂点の15面の不等式、三次式、対数微分、反射と合同条件、扇、被覆交叉数の母関数の展開（第25項まで）、回路模型の座標変換（偶数 2, 4, 6, 8）、分岐射影と位相の因子、低次の積の重み制限、Newton 多面体に六頂点以外の格子点がないこと（五つの基本単体を用いた有理数の厳密検算）である。これらは位相幾何、解析、圏論の証明を検証するものではない。

現行 v0.9 は第19節に局所系の捻り、点対象に対する障害と正則トーラス族を統合した。現行63頁の主稿を LuaLaTeX で複数回組版し、未解決参照・引用なし。scripts/check.py を再実行し、新たな格子点検算を含めて通過。回転と混合積の比較および既存の全 HMS の解析的な独立検証は未完了。
