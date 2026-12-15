# 省去正归一因子后，连一张原空间片也会渐近分离

以下均为基本 \(SU(2)\) 的四维各向同性 Wilson 原作用。
时间圈至少四步，空间片三周期比有界，
\(L=\min_i L_i,\ V=\prod_i L_i,\ \beta\to\infty,\ L/\beta\to\infty\)。
可用题定的两只热圆。使用 [TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md)
的原面估计，第 4 节使用原律私边界 [COLOR (G69)–(G70)](../../2026-12-13/physical-gauge93/COLOR.md)。
不把任何半圆端点事先钉住。

## 1　结论

取 [PRICE (1)](PRICE.md) 的 \(D_s\)，置 \(D_\infty=0\)。
固定确定参数，允许随格改变。
\[
 \Lambda(X)=\sum_j a_j[D_{s_j}(X)-D_{h_j}(X)],\qquad
 a_j\ge0,\quad 0<s_j<h_j\le\infty,\quad
 \sum_j a_j\le C_0,\qquad
 \sum_j a_j[(6+s_j)^{-4}-(6+h_j)^{-4}]\ge c_0>0 .                 \tag{6}
\]
\(X\) 只取指定的一张空间片。允许固定有限重数，例如独立实玻色场
各一份取 \(a_j=1,\ h_j=\infty\)，只要至少一根极点位置有固定上端。
\(a_j\) 是行列式乘数，不能换成源的留数。
\(D_{s_j}-D_{h_j}\) 也覆盖 [BOSON §2](BOSON.md) 的合并协方差。
若以 \(\mu\) 表原圆，以
\(d\nu=e^{-\Lambda}d\mu/E_\mu e^{-\Lambda}\) 表重新归一化的改权，则
\[
 \boxed{\quad -\log\operatorname{Aff}(\mu_X,\nu_X)
       =-\log\operatorname{Aff}(\mu,\nu)\ \ge c V/\beta^2 .\quad}   \tag{7}
\]
常数可依赖 \(C_0,c_0\) 及形状，充分靠后成立。
等号因似然比只读 \(X\)，任一包含 \(X\) 的记录也有同一亲和度。
两向相对熵各至少为 (7) 的两倍，总变差趋一。
原裸对数轨道的任一固定物理形状满足所需增长。
此结论允许极点任意逼近零，证明只用一层原场。
第 5–6 节把结论推广到任意多交错极点、相反的改权符号及部分漏计。

这是**漏掉行列式对所选原测度造成的偏差**。
它不下控长、短两只未改权 Wilson 圆之间的 \(J_n\)，
也不排除在两个不同的变分作用中另有逐场抵消。
若行列式乘数消失、正负系数互抵、参数由本片自适应决定，
(6) 必须重核。真实 \(U(1)^3\) 伴随运输令 \(\Lambda=0\)，故 (7) 的群假设必要。

## 2　先给移位一个很小的下端

暂取 \(s_j\ge \sigma>0,\ \sigma V\to\infty\)。
写 \(F(u)=\log E_\mu e^{-u\Lambda}\)，
\(\mu_u=e^{-u\Lambda-F(u)}\mu\)，\(0\le u\le1\)。
由 (1) 的非负系数有 \(\Lambda\ge c_0 V A\)。
原单面矩及 \(\chi\le8(1-\Re g)\) 给 \(E_\mu A\le C/\beta\)。
由 [PRICE (2)](PRICE.md)，
\[
 \sup_{0\le u\le1} E_{\mu_u} A
      \le (c_0 V)^{-1} E_\mu\Lambda
      \le C\{\beta^{-3/4}+(1+\log V)/V\}=o(1).                     \tag{8}
\]
中间用了 \(dE_{\mu_u}\Lambda/du=-\operatorname{Var}_{\mu_u}\Lambda\)。
对本节只需右端趋零。单场 \(\Lambda\) 的均值本身不证明 (7)，
必须下控重新归一化后仍在的涨落。

记 \(D_i\) 为本片一根有向边的一个单位左乘速度导数，
共 \(N=9V\) 项，按单位四元数的圆度量，\(\Delta=\sum_iD_i^2\)。
以下两条是关键
\[
       \|\operatorname{Hess}\Lambda\|_{\rm op}\le C,\qquad
       \inf_{0\le u\le1}E_{\mu_u}\Delta\Lambda\ge c V.               \tag{9}
\]
第一条在全部背景上成立。第二条使用 (8)。

**一致 Hessian。** \(G_s=(H+sI)^{-1}\)。
惰性游走 \(B=I-H/12\) 给绝对逐块支配
\[
 G_s=(12+s)^{-1}\sum_{k\ge0}(12/(12+s))^k B^k,\qquad
 \sup_{x,y}\left\|G_s(x,y)-G_s^{(<r)}(x,y)\right\|
     \le C[(1+r)^{-1/2}+1/(sV)] .                                  \tag{10}
\]
自由 \(k\) 步最大点概率至多 \(C[(1+k)^{-3/2}+1/V]\)，
由 Fourier 乘子 \(1-\sum_i(1-\cos p_i)/6\) 逐轴高斯求和；
此处使用周期比。沿任意片上积测地线，速度为 \(v=(v_e)\)，有
\[
 2D_s''=\operatorname{Tr}(G_s H'')-
                  \|G_s^{1/2}H'G_s^{1/2}\|_{\rm HS}^2.
\]
\(H''\) 的每边只在邻近两块有 \(O(|v_e|^2)\) 的项，
由 (10) 付 \(C\sum_e|v_e|^2\)。
又 \(H'=d'^*d+d^*d'\)，\(\|dG_s^{1/2}\|_{\rm op}\le1\)，
故第二项至多 \(4\operatorname{Tr}(G_s d'^*d')\le C\sum_e|v_e|^2\)。
(6) 的总权重给第一条。这一估计未付 \(1/s^2\) 的算子范数。

**片上 Laplace 的平均。** 对每个 \(D_i^2D_s\)，
\(H',H''\) 支撑在一条边的两个端点，故 (10) 截到固定 \(r\)
的误差一致为 \(C[(1+r)^{-1/2}+1/(\sigma V)]\)。
先对同一根边的三个方向求和，使其在逐点规变下不变。
截断量只看固定邻域。邻域中选树，把所有树边置一，
每根其余边是有限个共轭面或逆面的乘积。
故截断量与恒等场值之差，逐边平均再取 \(\mu_u\) 期望，至多
\(C_r(E_{\mu_u} A)^{1/2}\)。只需在伴随矩阵上比较，
\((12+s)^{-1}\) 等系数对所有移位一致有界。
先令格加细再让 \(r\to\infty\)，得
\[
                V^{-1}E_{\mu_u}\Delta\Lambda
                  =V^{-1}\Delta\Lambda({\bf1})+o(1)
\]
对 \(u\) 一致。在恒等场，\(\Lambda-c_0VA\) 是达到零的非负函数，
故其 Laplace 非负。每面每入射边每方向的
\(\chi(e^{t i})=4\sin^2t\) 二阶导数是 8。
因此 \(V^{-1}\Delta\Lambda({\bf1})\ge 3\cdot4\cdot3\cdot8\,c_0\)。
得到 (9)。

## 3　两个分部积分给归一化后的严格损失

原面价之和为 \(S\)，写 \(\Phi=\beta S+u\Lambda\)。
只在本片微分。全作用的局部性和 (9) 给
\(\|\operatorname{Hess}\Phi\|_{\rm op}\le C\beta\)，
故 \(E_{\mu_u}|\nabla\Phi|^2=E_{\mu_u}\Delta\Phi\le C\beta V\)。
令 \(I=E_{\mu_u}|\nabla\Lambda|^2\)。由 (9) 与 Cauchy，
\[
          cV\le E_{\mu_u}\langle\nabla\Lambda,\nabla\Phi\rangle
                \le(C\beta VI)^{1/2},\qquad I\ge cV/\beta .         \tag{11}
\]
对 \(\mathcal L=\Delta-\nabla\Phi\cdot\nabla\) 有精确式
\[
 E_{\mu_u}(\mathcal L f)^2=
 E_{\mu_u}\sum_{ij}(D_jD_i f)^2+
 E_{\mu_u}\sum_{ij}(D_iD_j\Phi)(D_i f)(D_j f).
\]
从 \(-E\sum_i D_i f\,D_i\mathcal L f\) 展开。
\(\Delta\) 与各 \(D_i\) 对易，由每根上结构常数全反对称；
剩下含 \([D_i,D_j]f\) 的漂移项和 \(D_i f\) 收缩也为零。
顺序二导矩阵的对称部就是测地 Hessian，反对称部平方和
至多 \(C|\nabla f|^2\)。应用于 \(f=\Lambda\) 得
\(E_{\mu_u}(\mathcal L\Lambda)^2\le C V+C\beta I\)。
再由 \(I=-E_{\mu_u}[(\Lambda-E_{\mu_u}\Lambda)\mathcal L\Lambda]\)，有
\[
               F''(u)=\operatorname{Var}_{\mu_u}\Lambda
                    \ge \frac{I^2}{C V+C\beta I}\ge cV/\beta^2 .    \tag{12}
\]
对任意 \(0<b<1\)，
\(bF(1)-F(b)\ge c b(1-b)V/(2\beta^2)\)。
取 \(b=1/2\) 得有移位下端时的 (7)。

## 4　允许极点比任意格距幂都小

取 \(\sigma=(\beta^3 V)^{-1/2}\)。则 \(\sigma V\to\infty\)，
\(\beta\sigma=o(\beta^{-2})\)。把两列移位都提高到至少 \(\sigma\)，
相同移位之差置零，所得 \(\widehat\Lambda\) 仍满足 (6)，
右端 \(c_0\) 可减半。删掉与场无关的自由对数常数，原权可写成
\(e^{-\widehat\Lambda}R\)，且逐场
\[
       1\le R\le
       \exp\left\{\frac{C_0}{2}\sum_{\lambda\in\operatorname{spec}H}
                                  \log(1+\sigma/\lambda)\right\}.  \tag{13}
\]
因为 \(x\mapsto\log[(\lambda+\max(x,\sigma))/(\lambda+x)]\)
非负非增，有限端减无穷端只截有限端。下面给出
\[
                        \log E_\mu R^{3/2}=o(V/\beta^2).             \tag{14}
\]
它只需在**未改权**原圆上证明。由 Hölder，记
\(\widehat F(u)=\log E_\mu e^{-u\widehat\Lambda}\)，有
\[
 \log\operatorname{Aff}(\mu,\nu)
 \le\tfrac13\log E_\mu R^{3/2}
     +\tfrac23\widehat F(3/4)-\tfrac12\widehat F(1).
\]
分母用 \(R\ge1\)，再用 (12) 在 \(b=3/4\) 的强凸性，得到 (7)。

**(14) 的三维原律核查。** 依 [TAIL §1–3](../physical-holonomy99/TAIL.md)
的分盒办法，改用 [三维私边探针](../../2026-12-13/physical-gauge93/COLOR.md)。
取各边长介于 \(m=\lceil\sqrt\beta\rceil\) 和 \(2m\) 的小盒 \(B\)。
每点选固定个带柄磁面，每面一根私边，位置按固定模板。
\(s_x^*\in[0,1]\) 为共同最小旋转（与极点 \(s_j\) 无关）。
(G69) 给充分分离的任意 \(k\) 个点同时低于 \(t/\sqrt\beta\)
的概率至多 \((C t^\delta)^k\)，某 \(\delta>0\)。
(G70) 逐场给
\[
 H\succeq\bigoplus_B A_B,\qquad
 A_B=c_1(H^{\rm Neu}_{X,B}+\operatorname{diag}((s_x^*)^2)).
\]
这里保留的私边全部位于本片，没有先给定该片。
取 \(w_B=\min(1,\operatorname{med}_{x\in B}(\sqrt\beta s_x^*)/u_*)\)，
用下中位数和足够小的固定 \(u_*>0\)。
对 \(|v_x|\) 在盒中减去均值，区间望远镜给 Poincaré 常数 \(C m^2\)，
至少半盒点上 \(s_x^*\ge u_* w_B/\sqrt\beta\)，且
\(|\,|v_x|-|v_y|\,|\le |v_x-R_e v_y|\)。
故 \(\lambda_1(A_B)\ge a w_B^2,\ a=c/\beta\)。
每盒低于 \(a\) 的根至多常数 \(M\)，因为
\(e^{\beta a}\operatorname{Tr}e^{-\beta A_B}
 \le 3 e^{\beta a}\operatorname{Tr}e^{-c_1\beta H_{0,B}^{\rm Neu,scalar}}\le M\)。
第一步逐跳用正交运输支配，最后用自由逐轴根
\(2-2\cos(\pi j/L_i(B))\)，\(0\le j<L_i(B)\)。

由有序根比较，(13) 的对数至多
\(C V\beta\sigma+C\sum_B\log(1/w_B)\)。
对任意指定的一批盒及 \(t_B\ge1\)，事件 \(w_B<1/t_B\)
要求每盒至少半数小值，删去固定宽的边界后仍可选固定比例
\(c_2 |B|\) 的分离点，盒间也分离。对至多 \(2^{|B|}\) 种子集求并，
由小 \(u_*\) 得同时发生概率至多
\(\prod_B e^{-c_3|B|} t_B^{-c_3|B|}\)。
对固定 \(p>0\)，展开
\(\prod_B[1+(w_B^{-p}-1)]\)，各因子用
\(w_B^{-p}-1=\int_1^\infty p t^{p-1}{\bf1}_{w_B<1/t}dt\)，
得 \(E_\mu\prod_B w_B^{-p}\le\exp(C V e^{-c\beta^{3/2}})\)。
这也说明 \(H\) 几乎处处可逆。代回得到 (14)。
此处没有在 \(\mu_u\) 上假设私边独立，亦没有先对坏集乘任意无界权。


## 5　任意项数的合并场和相反符号

(6) 的 \(\sum_j a_j\le C_0\) 可放宽为
\[
                   0\le \Gamma(t)=\sum_j a_j{\bf1}_{s_j\le t<h_j}
                                    \le C_0 .
\]
其余条件不变。特别是 [BOSON (19)](BOSON.md) 在任意项数下均有
\(\Gamma\le1\)。再者，把 \(\nu\) 的权改为 \(e^{+\Lambda}\)，
两种总量条件都仍有 (7)。

先核对不交区间的费用。 (1) 中各项的移位函数单调非增，
因此截断后 \(0\le\Lambda\le C_0 D_\sigma\)，(8) 不变。
四阶下端的损失至多 \(C_0\int_0^\sigma 4(6+t)^{-5}dt\)，
(13) 也只需将 \(\int_0^\sigma \Gamma(t)/(\lambda+t)\,dt\)
按 \(C_0\) 上控。需重查的是 (9)，简单地逐移位取绝对值会多付项数。

对截断后的区间表，真实矩阵上对数和的标量导数为
\[
 W(x)=\int_\sigma^\infty\frac{\Gamma(t)}{(x+t)^2}\,dt
     =\sum_{k\ge0} b_k (1-x/12)^k,\qquad
 0\le b_k\le C_0\frac{12^k}{(12+\sigma)^{k+1}}.
\]
确实 \(b_k=\int_\sigma^\infty\Gamma(t)(k+1)12^k(12+t)^{-k-2}\,dt\)。
以 \(\lambda_i\) 为 \(H\) 的本征值，移到其本征基，则
\[
 2\Lambda''=\operatorname{Tr}(W(H)H'')+
       \sum_{i,j}W^{[1]}(\lambda_i,\lambda_j)|H'_{ij}|^2,\qquad
 0\le -W^{[1]}(x,y)\le\frac{C_0}{(x+\sigma)(y+\sigma)} .
\]
这里用连续延拓的一阶差商。后一界对积分逐项求差再以
\(\Gamma\le C_0\) 上控。故第 2 节的 Hessian 算子界仍成立。
对单边速度，第二项在原坐标写为
\[
           -\frac1{12}\sum_{j,k\ge0} b_{j+k+1}
                            \operatorname{Tr}(B^j H' B^k H').
\]
系数绝对值由两份 (10) 的乘积系数乘 \(C_0\) 支配。
每个 \(H'\) 只读同一根边的两个端点，
所以截到 \(j,k<r\) 仍只付 (10) 的尾常数倍。第一项同理。
原 (9) 到 (14) 于是成立。

再核对正号 \(e^{+\Lambda}\)。有下端 \(\sigma\) 时，
\(\Lambda\le C_0 D_\sigma\le CV\) 由 (2)，且正号配分相对原律至少为一。
由 [TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md)，
\(E_\mu e^{\beta V A/16}\le e^{C V}\)。
所以在正号插值上用 Jensen 有
\(\sup_{0\le u\le1}E_{\mu_u^+} A\le C/\beta\)。
用它代替 (8)，\(\Phi\) 改为 \(\beta S-u\Lambda\)，
其余证明不动。任意小移位时，删掉常数的权为
\(e^{\widehat\Lambda}/R\)，\(R\) 取 (13)，记
\(F_+(u)=\log E_\mu e^{u\widehat\Lambda}\)。
由 Hölder，
\[
 E_\mu e^{3\widehat\Lambda/4}
    \le(E_\mu[e^{\widehat\Lambda}/R])^{3/4}(E_\mu R^3)^{1/4}.
\]
分子直接删掉 \(R^{-1/2}\)，得到亲和度的对数至多
\(F_+(1/2)-\tfrac23 F_+(3/4)+\tfrac16\log E_\mu R^3\)。
用 (12) 在 \([0,3/4]\) 的强凸性及 (14) 同一证明的三次矩，即得 (7)。

## 6　要把漏计比例降到多小

在固定物理形状及对数裸轨道上，若权为 \(e^{\pm z\Lambda}\)，
\(z>0\) 确定，记 \(r=\min(z,1)\)。若
\(\liminf r\sqrt V/\beta>0\)，则 (7) 右端可取
\[
                            c r^2 V/\beta^2 .
\]
确实对数配分的凸性说明负对数亲和度随 \(z\ge0\) 非减，先降到 \(r\)。
取 \(\sigma=\sqrt{r/(\beta^3 V)}\)，仍有 \(\sigma V\to\infty\)，
且 \(\beta\sigma=o(r/\beta^2)\)。第 4 节的矩界给固定 \(p\) 下
\(\log E_\mu R^{pr}\le r\log E_\mu R^p
 \le C_p r V(\beta\sigma+e^{-c\beta^{3/2}})=o(r^2 V/\beta^2)\)。
而 (12) 用于参数段 \([0,r]\) 时强凸性亏量乘 \(r^2\)。
所以若希望单片漏计后亲和度仍趋一，
\(z=o(\beta/\sqrt V)\) 是必要条件。未证明这一速度充分。

