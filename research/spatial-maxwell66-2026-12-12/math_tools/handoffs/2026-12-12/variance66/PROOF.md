# 在同一层上分开高重合图和长尾

沿用 [SYMMETRY (255)–(260)](../variance65/SYMMETRY.md) 的两份对称投影，以及 [MARKS (261)–(265)](../variance65/MARKS.md) 的原磁条件化。空间是周期 \(4^3\)，群为基本表示的 \(SU(2)\)。时间一格的转移 \(D\) 作用在原空间磁测度 \(\pi\) 上，除去一个公共正标量。写
\[
 k(z)=\frac{\exp(\beta\operatorname{Re}z)}{2I_1(\beta)/\beta}
 =\sum_{n\ge0}(n+1)b_n(\beta)\chi_n(z),\qquad
 b_n(\beta)=I_{n+1}(\beta)/I_1(\beta),\quad t_\beta=b_1(\beta).
\]
在零点连续延拓。 \(D_{\mathbf n}\) 是每条电边取标签 \(n_e\) 的核，包含同一层的真 Gauss 积分。每一块半正定，\(D_{\mathbf0}=1\)。顶点积分非零时，(255)–(258) 给出无立即往返的有标号配对图 \(a\) 的算子上端，系数见下文。按固定标签集合取子和仍可用这一上端。

## 1　顶点折减吸收高边标签

对图记 \(n=\sum_e n_e,\ m_v=\sum_{e\ni v}n_e/2,\ d=n-|\{m_v>0\}|\)。令 \(s\) 为标号一的边数，\(r=n-s\)，\(E\) 为占用底边数。裸参数 \(0\le\beta\le b\)，令 \(t\ge t_b\) 是向上取整的端点。设
\[
 \gamma=2/3,\qquad
 u\ge\frac b{4t_b},\qquad
 e_0^2\ge \frac{1+b^2/24}{1+b^2/(6(8+b^2/10))},\qquad
 (3/4)u^2\le1 .
\]
\(e_0>1\) 用于标号折减。以 \(c(a)\) 记配对后的闭链数。取
\(w_a(t)=4^{c(a)}t^n/\prod_e n_e!\)，
\(F_a=\prod_\ell\operatorname{Re} x_\ell\)，其中 \(x_\ell\) 是沿闭链的四元数乘积。则
\[
 0\preceq D_{\mathbf n}\preceq
    \sum_{a:\mathbf n(a)=\mathbf n}
          w_a(t)(t_\beta/t)^n\gamma^d e_0^r\, F_a\otimes F_a .
 \tag{A1}
\]
零参数直接取极限。证明从 (258) 把每个非空顶点的因子写成
\[
  \frac1{(m+1)!}=2^{-m}\gamma^{m-1}\kappa(m),
  \qquad
  \kappa(1)=\kappa(2)=1,\qquad
  \kappa(m)\le(3/4)^{(m-2)_+}.
\]
相邻两阶 \(\kappa\) 之比为 \(3/(m+2)\)。边因子除去 \((2t_\beta)^k/k!\) 后，余项 \(C_k=(k+1)b_k k!/(2t_\beta)^k\) 满足 \(C_1=1,\ C_k\le u^{k-1}\)，由 (259) 的相邻比和 \(\beta/t_\beta\) 的单调性。另有
\[
 C_2=\frac32\frac{4+\beta I_3/I_2}{6+\beta I_4/I_3}
 \le\frac{1+\beta^2/24}{1+\beta^2/(6(8+b^2/10))}\le e_0^2 .
\]
用 \(I_3/I_2\le\beta/6\) 与 \(I_4/I_3\ge\beta/(8+\beta^2/10)\) 即可。每个非空顶点至少有两条相异底边且所有 \(n_e\le m_v\)，因同一底边内部不能配对。于是
\[
 \sum_{e\ni v}(n_e-2)_+\le2(m_v-2)_+,\qquad
 \sum_e(n_e-2)_+\le\sum_v(m_v-2)_+ .
\]
第一式在仅一条边超过二时用 \(n_e\le m_v\)，至少两条超过二时直接减四。把 \((3/4)^{k-2}\) 给每条 \(k\ge3\) 的边，便有 \(C_k(3/4)^{k-2}\le1\)。相乘即得 (A1)。程序使用 [mag.py](mag.py) 中的有理数。

## 2　完全由高标号组成的连通分量

把空图及占用支撑的每个连通分量中都有标号一的全部核之和记作 \(D_c\)。把没有标号一的全部核之和记作 \(D_0\)，两者均含常数核。按点态乘积 \(\circ\) 有
\[
 0\preceq D-D_c\preceq(D_0-1)\circ D_c,\qquad
 \|D-D_c\|_{\rm HS}\le\delta\|D\|_{\rm HS},
 \qquad \delta\ge\sup_x[D_0(x,x)-1].
 \tag{A2}
\]
给定原标签，各连通分量的顶点积分直接相乘。将所有不含标号一的分量取出，形成右侧展开中的一项，剩余的乘积项均半正定。第一步用谱单调，第二步用正核 Cauchy 逐点估计和 \(D_c\preceq D\)。此处允许 \(\pi\) 在不同分量上相关。

对 \(D_c-1\) 中的图，
\[
 E\le n-\lceil r/2\rceil,\qquad
 d\ge d_{\rm min}(n,r):=\max\{n-64,\lceil r/2\rceil+\mathbf1_{r>0}\}.
 \tag{A3}
\]
事实上各点占用度至少二。若所有分量的占用度处处为二，则每个分量是一圈，标号沿圈守恒。每一圈又有标号一，故 \(r=0\)。存在高标号时必有 \(E>\#\{m_v>0\}\)。在 \(n>78\) 丢掉这一额外的一单位，直接取 \(\rho=\gamma e_0^2<1\)，于是 \(\gamma^d e_0^r\le\rho^d\)。

## 3　单层内的两图正规化

令 \(P\) 为从 \(L^2(\pi)\) 去常数的投影。将 \(D_c-1\) 按 \(n\le78\) 与 \(n>78\) 分为 \(D_H,D_T\)，均半正定。对 \(D_H\) 要界的是
\[
 \|P D_H P\|_{\rm HS}^2
   =\sum_{\mathbf n,\mathbf m}
         {\rm Tr}(P D_{\mathbf n}P\,P D_{\mathbf m}P).
 \tag{A4}
\]
每一对真标签的被加数非负。可在不同标签对上分别使用以下两种上端。

* 先在两侧各用 (A1)。得到 (263) 的协方差平方乘两图权，相同中心绕数才有贡献。[COVER](COVER.md) 给出四着色、短图枚举和有限矩费用。
* 若共同底边特别多，只在一侧用 (A1)。另一侧保留原电核，按未共同使用的单次边数倾斜。[STARS](STARS.md) 用这一步给 (A2) 的 \(\delta\) 和 (A4) 的稀少情形共同定价。

上述比较只用 \({\rm Tr}(AB)\ge0\) 对两个半正定算子成立，故固定另一侧时可逐次放大。星积分的判别只依赖真标签，不依赖取了哪一组配对。两侧都用 (A1) 后才允许按配对轨道再分组。

尾部不与头部逐图相乘。用一次 (A1) 和 \(\|PF_a\|^2\le q\) 得
\[
 \|P D_T P\|_{\rm HS}
   \le (t_\beta/t)^4 q\sum_{n>78}\sum_{a:|a|=n}w_a(t)\rho^d.
 \tag{A5}
\]
\(q\) 是 [COVER](COVER.md) 中的单边条件二阶矩上端。右侧求和扩大到所有绕数、所有无立即往返图。至 \(126\) 步用 [删点两矩 (274)–(277)](../variance65/VISITS.md)，只需要正号配分。之后用 \(d\ge n-64\)，得
\[
 \rho^{-64}\left[\det(I-B(t\rho))^{-2}
       -\sum_{n\le126}\sum_{|a|=n} w_a(t\rho)\right].
\]
此处 \(B\) 是 (260) 的有向边矩阵且 \(5t\rho<1\)。在 \(t\) 本身处从未求未折减的无穷尾。头部所用的 \(t\) 级数全按形式幂求到有限阶。

## 4　首值与纯度

令 \(\lambda_0\) 为 \(D\) 的最大特征值，\(R^2=\sum_{j>0}(\lambda_j/\lambda_0)^2\)。原基本面单圈标签的核恰为 \(4t_\beta^4 F_p\otimes F_p\)，这是 (258) 无多重边、无排列损失的情形。取常数函数作试探，由 [VECTOR (298)](../variance65/VECTOR.md) 的全四边预测得
\[
 \lambda_0\ge1+768t_\beta^4(t_\beta-\epsilon)_+^2,
 \qquad
 \epsilon\ge\sqrt{V_4}.
\]
\(V_4\) 控制相对实际 \(t_\beta\) 的二次偏差。程序检查 \(V_4=x_4\)。记 \(\mu=1+768t^4(t-\epsilon)^2\)，其中 \(t>\epsilon\)。若 \(4>3072t^6\)，则 \(x^4/[1+768x^4(x-\epsilon)_+^2]^2\) 在 \([0,t]\) 递增，分母一次幂时也递增，直接求导即可。因此
\[
 \frac{(t_\beta/t)^4}{\lambda_0^j}\le\frac1{\mu^j},\qquad j=1,2 .
 \tag{A6}
\]
在 (A4) 中每项至少有一侧使用 (A1)，非空圈长至少四，故即使只展开一侧，仍保留了 (A6) 的四次幂。

记 \(H\) 为 (A4) 各上端去掉共同 \((t_\beta/t)^4\) 后之和，\(T\) 为 (A5) 同样去掉四次幂后的上端。由压缩交错及 (A2)，
\[
 R\le(\sqrt H+T)/\mu+\delta\sqrt{1+R^2}.
 \tag{A7}
\]
因为 \(\delta<1\)，左边减去最后一项严格递增。[check.py](check.py) 以整数和有理数核验 \(U=.1702\) 时的严格正余量。于是 \(R<U\)，普通纯度满足
\[
 \frac{Z(4)}{Z(2)^2}\ge(1+R^2)^{-2}>(1+U^2)^{-2}>.94448753 .
\]
这保留了原 Wilson 耦合和普通热迹。没有额外热层，闭走步数只记录同一层内的电边指标。

