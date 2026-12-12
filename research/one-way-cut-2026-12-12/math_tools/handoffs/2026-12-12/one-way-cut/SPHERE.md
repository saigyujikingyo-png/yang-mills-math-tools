# 基本 SU(2) 球面半步只报非树边

取普通有限 SU(2) Wilson，原电价 \(e^{\beta\langle x,y\rangle}\)，四元数球的 \(x,y\) 均为单位向量。电面用实际时间链接将右侧对齐。继 [ELECTRIC](ELECTRIC.md)，以下把每面共同标量 \(a_\beta=2I_1(\beta)/\beta\) 除掉。\(I_n\) 为第一类修正 Bessel。T 和全部热迹一同缩放，比不变。每条被读行仅需 \(2V+1\) 个离散符号，另有可选的拒绝步骤。正文在两个生产耦合用有理区间独立立证，推广见 [GROUPS](GROUPS.md)。

## 一　同一个真电面的低阶平方根

设 \(r_n=I_n(\beta)/I_1(\beta)\)，\(\chi_n(x,y)=U_{n-1}(\langle x,y\rangle)\)，此处 \(U_j\) 为第二类 Chebyshev 多项式。SU(2) 基本半迹给 \(\chi_n(x,y)=\operatorname{Tr}\rho_n(xy^{-1})\)。取
\[
 \begin{split}
 K(x,y)&= e^{\beta\langle x,y\rangle}/a_\beta
       =\sum_{n\ge1} n r_n\chi_n(x,y),\\
 F_J(x,z)&=\sum_{n=1}^{J+1}n\sqrt{r_n}\chi_n(x,z),\\
 K_J(x,y)&=\int F_J(x,z)F_J(y,z)\,dz
       =\sum_{n=1}^{J+1} n r_n\chi_n(x,y).                         \tag{35}
 \end{split}
\]
Haar 取概率测度。第一式将 \(\sin\theta\sin n\theta\) 积分，用 \(I_{n-1}-I_{n+1}=2nI_n/\beta\)。末式用字符正交。下文 \(F_\infty\) 用同一全和。两档的 \(F_J,F_\infty\) 在所用范围逐点严格正。**正算子平方根本身不能保证核逐点正**，故需要额外核验。

令 \(p=(1+x)/2\)，\(U_j(2p-1)\) 的 j 次 Bernstein 系数为
\[
 b_{j,i}=\frac{(-1)^{j-i}}{2\binom ji}\binom{2j+2}{2i+1}.
\]
可对 \(e^{i\theta}=(\sqrt p+i\sqrt{1-p})^2\) 作二项式展开。把全部系数提到 J 次再按 \(n\sqrt{r_n}\) 加权求和。对 \(I_n\) 的正级数至 110 项后的余项用首比的几何级数，平方根用有理整数根夹逼。[sphere.py](sphere.py) 对 \(J=11,12,13,14,15,19\) 核过两档的区间下端。用 \(|U_{n-1}|\le n\) 和首项比
\(I_{n+1}(\beta)/I_n(\beta)\le\beta/(2(n+1))\)
在 J=19 另付 \(\sum_{n\ge21} n^2\sqrt{r_n}\)。由 [SPHERE.txt](SPHERE.txt)，\(\beta=2.299188,2.510363\) 两档的 \(F_\infty\) 下端分别为 .012775823 和 .009243219。直接拿 J=11 去掉全尾，在第二档不能认证 \(F_\infty\)，所以统一用 J=19 付全尾。对 \(J=15\)，两档截断根本身分别至少 .012748282 和 .009190733。

## 二　每条边的正球表

把 \(S^3\) 表为
\[
        z=(\sqrt p\, e^{i\theta},\sqrt{1-p}\, e^{i\phi}).
\]
p 在 \([0,1]\) 上均匀，两个角独立均匀。令 \(q=J+1\)，p 用 \(d=\lceil(J+1)/2\rceil\) 点 Gauss–Legendre。角上同时取
\[
  (\theta,\phi)=\frac{2\pi}{q}(i+\ell/2,j+\ell/2),
      \quad i,j=0,\ldots,q-1,\quad\ell=0,1 .
\]
两角共用同一个移位位。表有 \(2dq^2\) 个节点，权均为正。任意实坐标次数至 \(2J\) 的多项式都积准。确实，能穿过角格的频率只能是 \(q(a,b)\) 且 \(a+b\) 偶，非零者一范数至少 \(2q>2J\)。零角频率的复单项式剩 \(p^u(1-p)^v,\ u+v\le J\)，Gauss 恰能积准。所以在 (35) 中 F 的乘积可按同一表正求和。\(J=15\) 给 \(4096=2^{12}\) 个节点，\(J=19\) 给 8000 个。

## 三　树上连续变量在标记里全部消去

连通空间图中事先固定一棵生成树和根。空间边总数 M，非树边数 \(m=M-V+1=2V+1\)，后一个等号用于三维周期立方。树边保留 \(K\)，其余用 \(K_J\)。对任一所读的原时间行 \(X,U,Y\)，置
\(x=X,\ y=Y^U\)。正边若沿树反向使用，下面的 z 也取逆。

1. 每根树边独立按
   \(F_\infty(x_e,z_e)F_\infty(y_e,z_e)\,dz_e/K(x_e,y_e)\)
   抽连续 z。另抽一只根 Haar。由树的根向外解 \(H_v z_e H_w^{-1}=1\)。
2. 每根非树边在条件于上述一组 H 后相互独立。节点 \(z_i\) 的概率为
\[
          \omega_i F_J(x_e^H,z_i)F_J(y_e^H,z_i)/K_J(x_e,y_e).
\]
   只报告这些非树索引。树 z、H、时间框架和抽样种子全不报告。
3. 记录正的局部权
\[
                   R(X,U,Y)=\prod_{e\notin{\cal T}}K_J(x_e,y_e)/K(x_e,y_e).
                                                                   \tag{36}
\]
   该权不作为字母。真实样本只须在两行各乘一次。若要等权的实际取样，见下文。

可实施性说明。\(F_\infty\) 的正上端用 \(\sum n^2\sqrt{r_n}\) 的几何尾给出，可以对 Haar 提议用拒绝取样。需精确判定时，将所有函数和独立比较币同时用逐级区间给出，几乎必然在有限精度分开。浮点程序只作诊断。

验证。把原价、抽样核及 R 相乘，树分母消去，非树分母亦消去。底变量 \((H_{\rm root},(z_e)_{e\in{\cal T}})\) 按树逐边变换到所有顶点 H，Haar 乘积不变。此时树因子为 \(F_\infty(x^H,1)F_\infty(y^H,1)\)。与原底时间键 \(dU\) 一起积分，\((H,HU)\) 独立 Haar。因此重标记后的一步为 \(T_J=A_JA_J^*\)，
\[
 A_J(X,i)=m_{\rm mag}(X)
   \left(\prod_{e\notin{\cal T}}\sqrt{\omega_{i_e}}\right)
 \int dH\prod_{e\in{\cal T}}F_\infty(X_e^H,1)
        \prod_{e\notin{\cal T}}F_J(X_e^H,z_{i_e}).                  \tag{37}
\]
这里 \(m_{\rm mag}\) 为原半磁权。作为未固定标记的整步，也可先把各非树边离散求和。由 (35) 得 \(K_J(X_e,Y_e^U)\)，不再依赖 H。再把树上连续变量逐一积分便是原 K。两种核对给相同的 \(T_J\)。**抽树 z 时若仅抽 Haar 而漏掉两个 \(F_\infty\)，(37) 的条件取样不成立。**

## 四　只改二行和四行

在原 \(2N\) 圆只改两条对径电层。令 \(\mathscr M_{ij}=E[R_1 R_2{\bf1}_{i,j}]\) 为用原布局抽样的加权联合表。其开方、质量与四迹为
\[
 \begin{split}
 B&=T^{(N-1)/2}T_JT^{(N-1)/2},\\
 C&=\sqrt{\mathscr M}\ \text{逐项}
       =A_J^*T^{N-1}A_J/\sqrt{Z_{2N}},\\
 \sigma&=\sum_{ij}\mathscr M_{ij}=\operatorname{Tr} B^2/Z_{2N},\\
 \operatorname{Tr} C^4&=\operatorname{Tr} B^4/Z_{2N}^2 .
 \end{split}                                                       \tag{38}
\]
因为 (37) 逐点非负，开根不用未知符号。\(N\) 取任意正整数，下面的两端热界要求相应圆至少四层。相邻处未换的磁面保留。没有把 \((A_J^*A_J)^N\) 当成真实间距算子。

在电边表示上 \(0\preceq T_J\preceq T\)，因每个截断去掉一组正乘子，底电边张量乘积后再作共同 Gauss 压缩和磁面共轭。故 \(B\preceq T^N\)，立刻有 \(\operatorname{Tr} C^4\le u\)。[热迹估计](CHARGE.md) 给每根非树边上端 \(b_J\)。对 \(N\ge2\)，若 \(\widehat C=\sqrt{\mathscr M/\sigma}\)，则
\[
 \boxed{\quad
     (1-2mb_J)_+^2\operatorname{Tr}\widehat C^4
       \le u\le \frac{\operatorname{Tr}\widehat C^4}{1-4mb_J}\quad}
                                                        \tag{39}
\]
右式需 \(4mb_J<1\)。不要求真纯度接近一。

## 五　如何获得归一的表

取 \(\delta_J=a_\beta e^\beta\sum_{n\ge J+2}n^2 r_n\)。逐点 \(|K_J/K-1|\le\delta_J\)。在真实原圆出样后以
\(R_1R_2/(1+\delta_J)^{2m}\)
接受整份对径样本，才以 (37) 的抽法产生标记。接受后的联合表就是 \(\mathscr M/\sigma\)，接受率至少 \((1-2mb_J)_+/(1+\delta_J)^{2m}\)。或用原权 (36) 再归一。以 \(m=3457,J=15\) 为例，两档分别高于 .99999939 和 .99999689。这里只是单次校正的接受率。链间平衡、稀有前缀、内场抽样和统计误差要另行审计。

若直接丢弃 (36) 而用未校正联合表的平方根 \(C_{\rm raw}\)，则只有较弱的逐点比较
\[
 u\ge\left(\frac{1-\delta_J}{1+\delta_J}\right)^{4m}
       \operatorname{Tr} C_{\rm raw}^4,\quad \delta_J<1.             \tag{40}
\]
这是由表元比和改四层的逐点比得到。不可把 (39) 中的热小量用于这张表。对称时空、指定真空、物理扩盒条件均未由 (39) 自动推得。
