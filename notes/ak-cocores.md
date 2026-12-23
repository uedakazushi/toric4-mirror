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

## 固有対象の Euler 形式（第7節）

- **決め手。** 固有対象 $P$ のホモロジー類 $\varphi_P\in H_3$ を、Lazarev の全射 $\mathcal L$ を通した $\chi(P,-)$ で定める。閉じた完全 Lagrangian $T$ との Floer 双対 $\chi(T,P)=-\chi(P,T)$ から、$T$ たちが $H_3\otimes\mathbb Q$ を張れば $[P]=\mathcal L(\iota\varphi_P)$、$\chi(P,Q)=\varphi_P\cdot\varphi_Q$。HP の比較も CY 構造も要らない。根基の類（法円の管）を完全 Lagrangian で実現することが本質的な入力。
- **点検箇所。** (1) 管 $S^2\times S^1$, $T^3$ の完全性と $\Omega_M/f$ での Maslov 数零（ak-a2-hms 補題 N1 の模型を $X_{\lim}$ の $D_0=S_q(P)$ に使う）。(2) Lazarev Ex.1.7 の符号規約。(3) 系の HRR で $c_1|_D=0$ を Serre 関手の内在性から出す部分。
- **一般の $a$（補題7.2）。** $D_\kappa\cap\{|x|\ge2R\}=\{uv=S+\kappa x^a\}$ の $x$ 方向の matching sphere $\Sigma_j$（隣り合う節点 $x_j,x_{j+1}$ を結ぶ円弧の上）の管 $T_j\cong S^2\times S^1$ が $H_3(X_a)/H_3(V_\kappa)\simeq\Z^{a-1}$ を張る。交叉は $D_\kappa$ への境界 $\ell_i$ で計算：$T_j\cdot L_i=\pm\delta_{i,j+1}$。余芯との交叉は三角から。管は固有対象の間では根基に入るので格子は $a$ によらない。
- **余芯の検出（系8.1）。** $a=1$ では余芯は数値的に見えないが、$a\ge2$ では $\chi(T_j,K_i)=\mp(\delta_{ij}-\delta_{i,j+1})$。$[K_j]$ は階数 $a-1$、$[L_i]$ は一次独立。
- **分数ブレーン（命題8.2）。** $U_a$ では $T_j\mapsto\mathcal O_{p_j}\otimes\chi^{j+1}$、$p_j$ は $\mu_a$ 固定軸 $z_0=z_2=0$（$\operatorname{Spec}\mathcal R^{\mu_a}$ の $A_{a-1}$ 軸）。証明は $L_i$ との交点が $\delta_{i,j+1}$ 個であることと一次元加群の議論。**点検箇所**：法円束の構成（ak-a2-hms 補題 N1）を $\sigma_{j+1}$ 同変に行えること、固定点が四つであること。整合性：$(\Lambda^*T_p)^{\mu_a}\simeq H^*(S^2\times S^1)$ が環として一致。隣の指標の Ext は次数1,2に各一（$a=2$ で各二）で、管が節点上の円で clean に交わることと合う。
- **次の計算。** $p_j$ の $z_1$ 座標（管の位置と正則円板）、$HF^*(T_j,T_{j+1})\ne0$ の確認（$p_j$ が一致する証拠）。SYZ 型 $T^3$（$x$ 円のトーラスの管）が $a$ 個の $T_j$ に分かれる描像を wall-crossing として書けるか。
- **局所模型（例7.5）。** 局所 $\mathbb F_1$ の $\mathcal O_E(-1)$ と $\mathcal O_D(-h)$ は、Ext が次数1,2の $A_2$ zigzag で、どちらも $R\Gamma=0$（$HW^*(L,Q)=0$ に対応）。$E$ を持つ有理曲面なら同様の対がある。ただし Betti 数（系7.4(3)：偶数部 $a+q+k$、奇数部 1）から、ミラーは局所曲面そのものではない。
- **ミラー側の帰結の読み方。** $k=2$ の滑らかな幾何的ミラーではコンパクトな素因子 $D$ がちょうど一つで、$\gcd\{D\cdot C\}=1$。局所 $\mathbb P^2$（値は $3$ の倍数）、$\mathbb P^1\times\mathbb P^1$、$\mathbb F_{2l}$ は不可、$dP_k$（$k\ge1$）と $\mathbb F_{2l+1}$ は可。[検算](../scripts/check_ak_cocores_proper.py)。二つの球面は $\mathcal O_D$ と $D\cdot C=\pm1$ の曲線 $C$ の層の捻りに対応するはずである。$A_2$ の zigzag 環（次数三）を $\operatorname{Ext}(\mathcal O_D,\mathcal O_C)$ 型の対で再現できるかが、ミラー候補の最初の試験になる。
- **スタック・非可換解消。** 系は適用しない。$U_{a,\kappa}$ のミラーは $\mu_a$ 商スタックなので、全体のミラーもスタックになる可能性が高い。その場合は、固有対象の格子が交代ユニモジュラ階数二であることを、スタックの固有台の層で試す。
