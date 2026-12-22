# 正実切断と余芯：研究ノート

2026年12月23日。原稿は [ak-cocores.tex](../papers/ak-cocores.tex)。

## 決め手と点検箇所

- **分離ポテンシャル。** $|x|\ge2R$ で $b$ を含まないポテンシャルを選べるのは、$T=\log(W^\nu+|b|^2)-\nu\log W$ が $b=H/x$ の代入で $O(R^{-2})$ になるため。$|b|^2$ をそのまま切り落とすと $w$ が大きい所で多重劣調和性が壊れる。$x$ 側も $|x|^{2a}$ に替えておくと、外側の計算は全て $a=1$ に帰着する。
- **余芯は $\{v=-\bar u,\ f>0\}$。** 反正則対合の固定成分なので流れを積分しなくてよい。$x\ne0$ の開部分でも同じ部分多様体になり、大域と局所の比較に部分領域の構成は要らない。
- **横切る回数。** 式 (3.1) の明示式から、$C_j$ 上で $\operatorname{Im}Y$ と $\arg f$ は反対符号になる。$f>0$ に達する軌道は実のものだけ。[検算](../scripts/check_ak_cocores.py) は480本の軌道でこれを確認する。
- **独立に点検すべき順。** (1) 内側の臨界点の一様なコンパクト性（場合分けが多い）、(2) 付着球面と切断の一様な横断性（$\kappa\to0$ の極限）、(3) [GPS](https://arxiv.org/abs/1809.03427) Theorem 1.10 の適用。停止集合は滑らかな Legendre 球面。通過点での向きは正、$x\to0$ の端の負の回転は停止集合から離れている。(4) 付着の関手で linking disk が余芯に移ること。

## 何が残るか

$\mathcal W(X_a)$ を正実切断で割ったものは $a$ によらず $\mathcal W(X_{\lim})/\operatorname{thick}(L)$ になる。従って次の計算は全て $X_{\lim}=\{xb=H,\ uv\ne S\}$ で行えばよい。

1. $X_{\lim}$ の余芯の列挙。[因子除去の命題](../papers/sections/ak-a2-intermediate.tex) を $D_0=\{uv=S\}$ に使うと、$M$ の核の外の余芯は $D_0$ の臨界点に対応する。$D_0$ は $q$ 本の直線とトーラスからなる log CY 曲面で、HMS は既知。
2. 円周作用 $(x,b)\mapsto(e^{it}x,e^{-it}b)$。$r$ が $X_{\lim}$ で可逆になる理由であり、$X_{\lim}$ の圏は $\mathbb C[\ell^{\pm1}]$ 上の圏になる。$\ell$ の一般値と $\ell=$ 特殊値での振る舞いを、$F=\{uv\ne S\}$ 上の円錐曲線束の判別曲線 $E$ から読む。
3. $r$ と theta 元 $p_-$ の照合（[中心環](../papers/sections/ak-a2-section.tex)）。$p_+p_-=F_x$ の定数項が分かれば $\mathcal A/(r)$ が決まる。

## 隣接する四研究で何が使えるか

- [sl2-logcy v0.26 §4](https://github.com/uedakazushi/sl2-logcy/blob/f47b9dc052cc000ec7ca09ad499baa7b4d5fca96/papers/sections/family.tex) の $z'=z/d,r'=dr,P=-cd,c_{\rm SL}=s_0$ とすると $(z'-1)(r'+P)=(z-d)(r-c)$。$A_1$ の二列族が入る。[命題47.10・系47.11](https://github.com/uedakazushi/sl2-logcy/blob/f47b9dc052cc000ec7ca09ad499baa7b4d5fca96/papers/sections/local.tex) は lc place による退化で極限の片側に自由作用を持つ開部分を得る。ここでも $x,b$ の反対重みを使うが、極限全体を残して失ったハンドルを測る。$A_2$ のコンパクト三サイクルの交叉は階数二。開埋め込みなら交叉数は周囲の六次元多様体で計算できる。$\mathbb A^3$ と $\mathrm{SL}_2$ の $H_3$ はそれぞれ零と $\mathbb Z$ で歪交叉は零だから、両者への開埋め込みは存在しない。この議論からは圏の非同値は出ない。
- [a3-logcy v0.15 定理1.1](https://github.com/uedakazushi/a3-logcy/blob/187d96111996ba706f4a1eebd804a26a36717ffe/papers/a3-logcy.tex) の (3) の $P=-1$ で現れる座標積の補空間が $U_\kappa$ のミラー。使うのはこの例で、七型の完全性には依存しない。[a3-logcy-mirror v0.3 定理1.1](https://github.com/uedakazushi/a3-logcy-mirror/blob/968492467ba5a00fa3f3ea0c22ae9d8d8c826528/papers/a3-logcy-mirror.tex) は同じ局所 SYZ 型で三つの余芯を一つの同値の下で三軸層として認識する研究稿。今回の商は余次元一であり、三軸を一つずつ除く商とも異なる。定理1.2 の $SH^*$ による障害はそちらの内側の空間に対するもの。
- [sl2-logcy-mirror v0.11 §14](https://github.com/uedakazushi/sl2-logcy-mirror/blob/5eafa56422ba4c721b2024b7d3196b1c868b55b8/papers/sections/cocores.tex) の14余芯から8対象への生成、[§18](https://github.com/uedakazushi/sl2-logcy-mirror/blob/5eafa56422ba4c721b2024b7d3196b1c868b55b8/papers/sections/obstruction.tex) の合成の像イデアルによる誤標識の排除、[§19](https://github.com/uedakazushi/sl2-logcy-mirror/blob/5eafa56422ba4c721b2024b7d3196b1c868b55b8/papers/sections/seven.tex) の制限 Yoneda 加群による復元を順に試す。楕円型の八対象の結論は別空間の研究草稿。ここで $\mathcal P=\operatorname{thick}(K)$ とするなら、まず制限加群の有限性と双対性を確認し、一方が $\mathcal P$ にある両方向の射が保たれることを示す。さらに $G$ の自己射の比較が非正次数で同型、一次で単射、商での $G$ の正次数自己射が零という条件が必要。$A_2$ の球面があるため正次数消滅は自明でない。満たさなければ $K$ を経由する導来テンソル積と合成写像を含む Drinfeld 商の三角に戻る。

## 固有 Euler 形式を階数二に抑える案

[sl2-logcy-mirror §6](https://github.com/uedakazushi/sl2-logcy-mirror/blob/5eafa56422ba4c721b2024b7d3196b1c868b55b8/papers/sections/numerical.tex) の周期巡回ホモロジーを用いる方法を、次の形で試す。以下は証明計画である。幾何的基底と函手の検証が未了。

1. $A(x)=S+\kappa x^a$ として、除く曲面は $uv=A(x),\ x\beta=P(u)$ の二列模型である。実際 $\beta=u^3 b+((A(x)+cu)^3-(S+cu)^3)/x$ は正則で、逆は $u\ne0$ と $x\ne0$ 上で解ける。留数は符号を除き $d\log x\wedge d\log u$。$A(x)$ を $A(\lambda x)$ に替えた $\lambda=0$ の一列では、(N6) の構成による四つの matching sphere と一トーラスがある。$\lambda>0$ では $(x,\beta)\mapsto(\lambda x,\beta/\lambda)$ で元に戻る。逆に $P(u)$ を $P(\lambda u)$ に替えると他方の一列から $a-1$ 個の球面が得られる。各コンパクト核の完全 Moser 移送、正の重みを変えた後の整数標識、法円積 (N1) での次数付けを確認する。これで $a+4$ 個の法円積と二つの三球面の計 $a+6$ 個が $H_3$ の整数基底となることを狙う。
2. 基底が実現できれば、臨界余芯に対する Euler 評価は相対交叉であり、Poincaré–Lefschetz 双対と Lazarev の全射により $\operatorname{Tw}$ の $K_0$ を検出する。法円積はコンパクト交叉の根基にあるので自身の wrapped 電荷は零。一方、これを第一変数とする Euler 汎関数は余芯への評価で独立。固有対象からの汎関数は $\operatorname{RHom}(P,-)$ の周期巡回ホモロジーへの作用と Chern 指標を経由するので、その張る空間は偶部分の次元 $a+7$ 以下となるはずである。ここで次数零部分と周期化、完全圏への移行を確認する。法円積の $a+4$ 個は Calabi–Yau 双対性により固有対象への制限で零になる。従って固有 Euler 階数は高々3、歪対称性から高々2、二つの三球面から少なくとも2となる。負巡回ホモロジーのフィルトレーションの比較を使わない案である。
3. この上界が成立した場合、滑らかな三次元スキームから正規アファインへの射影双有理ミラーでは、固有素因子がちょうど一つになるはずである。相異なる固有素因子 $D_i$ を一般の十分豊富な断面で切り $C_i$ とする。各曲線は点に縮約される。射をコンパクト化して切断面上の Hodge 指数定理を使えば交叉行列 $(D_i\cdot C_j)$ は負定値。数値従属は正負の部分を分け、共通成分のない有効曲線同士の交叉が非負であることから排除する。$\chi(\mathcal O_{D_i},\mathcal O_{C_j})=-D_i\cdot C_j$ で曲線同士は零なので固有 Euler 階数は因子数の二倍以上。下限一は既存の小解消排除から従う。スタックや非可換解消にはこの計数を適用しない。
