# 保留点规轴星，再把一份原力移走

2026-12-17。TT9–19。沿 [TT1–8](WINDOW.md) 与 [RT115–124](../physical-return171/FORCE.md)。本页统一使用
\[
 \lambda=\beta^{-1/2},\qquad R=(\Delta+\lambda)^{-1},\qquad
 b=R f,\qquad K_j=D_j\Delta,\qquad U_{\bullet j}=-R K_j b .
\]
\(R\) 按配置逐点计算。即使扁平场，\(\Delta\) 也可能有核，因而全程保留正质量。\(K_j\) 含两个右架槽的联络交换项。对称矩阵 \(E=M-\Delta+GG^*\) 的一阶微分也按同一约定。

## 1　两次分部的恒等式

定义
\[
 \begin{gathered}
 C=(E-\lambda I)R,\qquad
 \mathcal A=C+C^\top+U,\\
 \zeta=\sum_j K_j R e_j,\qquad
 \sigma=\sum_j(D_j E)R e_j,\qquad
 {\rm div}\, C=\sum_j(D_j C)e_j=\sigma-C\zeta .
 \end{gathered}                                                  \tag{TT9}
\]
\(e_j\) 为各边方向正交基，末式用 \(D_jR=-R K_j R\)。这里的散度没有密度项。两个求和向量的**每行**只读固定邻域内的矩阵元 \(R_{lk}\)。这是 \(K_j,D_j E\) 的局部性，\(R_{lk}\) 本身仍读全场。

定义 \(\gamma\) 为下列逐场线性泛函的系数。对每根 \(e=(x,y)\)，以 \(A_e=\operatorname{Ad}U_e\)，点颜色基 \(z^a\) 取遍所有顶点、颜色，
\[
 \gamma_e\cdot v=
 \frac1{2\sqrt\beta}\sum_{a}
      [z_x^a+A_ez_y^a,v]\cdot(RG z^a)_e .                       \tag{TT10}
\]
仅一个轴的两个端点有贡献，每个点的 \(G z^a\) 支撑于该点的八边星。由 [WF6](../physical-forms162/README.md)，
\(\langle HG,P R G\rangle=\langle u,P\gamma\rangle\)
对每根边上三色相位相同的 \(P\) 成立，亦可逐行插入任意标量。括号为 \([a,v]=2a\times v\)。它源自沿无穷小点规旋转求导；仅以水平方向正交不能删除此项。

置 \(q=\gamma-\sigma+C\zeta-2b/\beta\)，\(P\) 为逐边定相位，\(\phi\) 任意光滑标量或与读数同列的测试函数，用双线性延拓配对。令 \(P\) 作用在输出边。则
\[
 \begin{aligned}
 2\langle \phi,f^\top P u\rangle
  ={}&\langle H_1u,\phi P b\rangle
  +\langle D\phi,P u-H^\top P b-C^\top P u\rangle\\
   &-\langle H,\phi P\mathcal A\rangle+\langle u,\phi P q\rangle\\
   &+\langle u,\phi P GG^* b\rangle
      -\langle u,\phi[M,P]b\rangle .
 \end{aligned}                                                    \tag{TT11}
\]
从 [RT143](../physical-return171/PHASE.md) 取消酉归一因子，替换 \(W\) 为 \(u\)。第二次分部是精确的
\[
 \langle u,\phi P C f\rangle
 =\langle H,\phi P C\rangle+
    \langle D\phi,C^\top P u\rangle+
    \langle u,\phi P(\sigma-C\zeta)\rangle .                    \tag{TT12}
\]
在原式这一整行带负号。另一次序 \(R(E-\lambda I)\) 早已乘 \(H\)，故两者**相加**。特别 \(C^\top P u\) 必须保留。\(P\) 在每个球上为标量，协变导数为零。末行第一项在 \(P=I\) 时由 \(G^*u=0\) 精确消失。

## 2　近端色旋转的误差

设 \(R^0\) 是无连接标量核，在各轴及颜色上乘恒等。对有限个给定相对偏移，用每点 \(x\) 为根只在固定小开盒内作树规。令 \(d_x\) 为该盒内所有非树边到一的弦距、以及所需有限个 \(R_{lk}-R^0_{lk}I\) 的范数之和，时间轴也在内。两指标的基点均在盒内。\(d_x\le C\)。下列上端同时适用两种读法。

* 逐点的原律均方，有 \(\sup_x\mathbb E d_x^2\le C\beta^{-2/3}\)。
* 在 [RT131–135](../physical-return171/LOCAL.md) 的大盒 \(\Lambda\) 上，若每盒及邻层有 \(\sum_p |1-U_p|^2\le C v/\beta\)，则逐场
\[
             v^{-1}\sum_{x\in\Lambda}d_x^2\le C\beta^{-2/3}.
 \tag{TT13}
\]
这里大盒边长约 \(L/\beta^4\)，点数与 \(v\asymp V/\beta^{16}\) 同阶，远大于任一固定 \(\beta\) 幂。树规只用来比较矩阵元，绝不对这个随场选择求导。

**核对 TT13。** \(R\) 的第 \(k\) 项展开是
\((8+\lambda)^{-1}(8/(8+\lambda))^k\) 乘简单随机游走到指定端点且带正交搬运的期望。标量游走 \(p_k\) 的上确界至多 \(C[(1+k)^{-2}+V^{-1}]\)。直接在格环 Fourier 上取 \(|\sum_\nu\cos(\theta_\nu)/4|^k\)，分别在零角和全 \(\pi\) 的邻域按高斯和，其余严格指数衰减。\(k>K=\lfloor\beta^{1/3}\rfloor\) 的总贡献至多 \(C(K^{-1}+1/(V\lambda))\)。

固定 \(1\le k\le K\) 的一条路径，并沿树闭合，设其提升的最大半径为 \(s\)。闭圈能用至多 \(C(1+k)(1+s)\) 张面填充。逐步把相邻两点的定序轴路接到根，移动的一步越过其后各轴的坐标段，用相邻字母对换，每个步子至多 \(C(1+s)\) 张面。消去中间轴路，端点只差固定树路。每次换路的色搬运差至多 \(C|1-U_p|\)，其余搬运均等距。对固定路径按起点平移后，原律均方根或大盒均方根均可用三角不等式上控为 \(C(1+k)(1+s)/\sqrt\beta\)。大盒时每张指定平移面用邻盒面平方和，允许路径重复经过同一张面。

对终点在固定偏移处的路径，未归一的
\(\mathbb E_{\rm walk}[(1+s){\bf1}_{\rm 到达}]\le C(1+k)^{-3/2}\)。
确实前半程的最大半径均值至多 \(C\sqrt{1+k}\)（四坐标平方鞅最大不等式），后半程到达概率至多 \(C(1+k)^{-2}\)。对末半程反向同算，终点距根有界。此处 \(K\ll L\)，无需处理绕圈。故短程误差求和至多 \(C\sqrt{K/\beta}\)，长程至多 \(C/K\)。局部非树边用固定面数即可。得到 TT13 和逐点版本。

在局部平坦架，取 \(R_{lk}=R^0_{lk}I\)。TT10 各色收缩是反对称矩阵的迹，恰为零。TT9 的 \(\zeta,\sigma\) 也都为零。确实，\(\sqrt\beta K_j,\sqrt\beta D_j E\) 是随所有局部颜色同时旋转的三槽张量。把一输入槽及导数槽用标量色矩阵收缩，余下向量必须被每个 \({\rm Ad}(SU(2))\) 固定，只能是零。联络项亦是这种张量。也可把三色全走遍，利用 \(\sum_c [e_c,e_c]=0\)。所有局部块的未缩放导数光滑有界，故
\[
       |\zeta_i|+|\sigma_i|+|\gamma_i|
                   \le C\beta^{-1/2}d_{x_i}.                    \tag{TT14}
\]
这里 \(x_i\) 是正边起点。这个抵消并不声称任意场的这些收缩恒为零。

## 3　低阶向量和分带矩阵

对一张按行编号的表 \(T\)，说其“均方至多 \(a\)”指下列两种情形之一，
\[
 V^{-1}\mathbb E|T|^2\le C a,\qquad
 v^{-1}\sum_{i\in\Lambda}|T_{i,\bullet}|^2\le C a
                    \quad\text{对每个大盒}.                      \tag{TT15}
\]
后一种在 RT131 的支撑上，并用 RT135 后对大面数和总面价的原截断。两种情形分别成立。下文矩阵列可以有全部空间、方向、颜色。由 RT119、132，有 \(b\) 均方至多一。TT14 使 \(\zeta,\sigma,\gamma\) 均方至多 \(\beta^{-5/3}\)。\(R\zeta\) 用 \(\|R\|_{\rm op}\le\sqrt\beta\)，均方至多 \(\beta^{-2/3}\)。在大盒上先将输入限到距离一盒以内，用 RT133 前的几何尾处理余下部分。逐行还有 \(|(R\zeta)_i|\le C\) 来自绝对行和。

在 \(\beta |1-U_p|^2\le A(1+\log\beta)\) 的邻域内，\(E\) 增加的均方因子至多 \(C(1+\log\beta)/\beta\)。例外行用上式的逐行常数和 RT135 后的 \(O(v/\beta^4)\) 个大面，或逐点 SH34。故
\[
         q\ \text{的均方至多 }       C\big(\beta^{-2}+(1+\log\beta)\beta^{-5/3}\big)
                 \le C'\beta^{-3/2},\qquad |q_i|\le C .          \tag{TT16}
\]

按 \(s=1,2,4,\ldots\) 分 \(s\le1+d(i,j)<2s\) 的带。记 \(\mathcal A_s\) 为只留该带的矩阵。则
\[
 \mathcal A_s\ \text{的均方至多 } C\beta^{-1}e^{-c s/\beta^{1/4}},
 \qquad
 |(\mathcal A_s)_{i,\bullet}|^2+|(\mathcal A_s)_{\bullet,i}|^2
                      \le C\beta e^{-c s/\beta^{1/4}}.          \tag{TT17}
\]
证明用
\[
 |R_{ij}|\le C(1+d(i,j))^{-2}\exp(-c\sqrt\lambda\, d(i,j)).
 \tag{TT18}
\]
标量热核积分同 RT137，保留 \(e^{-\lambda t}\)。对 \(t\ge d\) 将 \(\lambda t+c d^2/t\) 的一半用于 \(c'\sqrt\lambda\,d\)，对 \(t<d\) 用线性尾的一半，其余积分仍至多 \(C(1+d)^{-2}\)，常数模项 \(1/(V\lambda)\le C L^{-2}\)。带内 \(O(s^4)\) 行或列去掉空间核的四次衰减。对 \(C=(E-\lambda I)R\) 余行因子为 \(\lambda+\sum_{p\sim i}|1-U_p|\)，对 \(C^\top\) 余列因子相同，对 \(U\) 余列因子为 \(C\beta^{-1/2}|b|_{N_j}\)，\(N_j\) 固定邻域。按 RT132 和面平方和得 TT17。若带宽超过大盒边长，确定的 \(|b_j|\le C\beta\) 还能用一半指数吸收所有固定 \(\beta\) 幂。逐点版本按同样的行列求和，使用 RT119 或先对全格求和。

最后令 \(\mathcal A_{\rm bad}\) 只留至少一端 \(g=0\) 的项。再将 RT131 的截断收紧一次后，保持
\[
 \Pr(\Xi\ne1)\le e^{-cV/\beta^{24}},\quad 0\le\Xi\le1,\quad
 |D\Xi|\le {\rm poly}(V,\beta),\qquad
 \mathcal A_{\rm bad}\ \text{的均方至多 } C\beta^{-3}.
 \tag{TT19}
\]
确实 TT17 对全部带平方求和后，每行、每列至多 \(C\beta(1+\log\beta)\)。原律版本直接用 TT3 的逐边坏率。大盒版本把每个大盒及邻层坏小盒数限为 \(O(v/\beta^6)\)。若超过此阈值，有固定比例的外扩面集互不相交，按 TT3 对 \(a_A>a/2\) 求并，选择数的对数至多 \(C(v/\beta^6)\log\beta\)（按所需个数选子集），概率至多 \(e^{-cv/\beta^5}\)。用在 \(a/2\) 以下为零、\(a\) 以上为一的光滑计数，再将计数从阈值至两倍截断，乘各大盒与 RT131 的乘子。坏边共至多 \(C v/\beta^5\)，含近邻列的贡献按全列支付，远于一大盒的列用 TT18。计数导数只增多项式。这里限制的是每只大盒的坏边密度，即使 \(\beta\) 相对 \(\log L\) 增长很慢，也不需要全格无坏边。
