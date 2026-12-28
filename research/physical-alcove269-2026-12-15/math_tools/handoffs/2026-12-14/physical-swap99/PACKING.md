# 从一块局部报告到完整的普通热迹

给定 [POSTERIOR (10)](POSTERIOR.md) 的真圆，记 \(\lambda=\|\omega\|_\infty=1/K_s\)。在同一张片上取 \(k\ge2\) 个报告。它们可以是同一块的不同平移。每一对的真实联合律都满足 [TRANSVERSE (14)](TRANSVERSE.md)，以下 \(D\) 取这些预算的最大值。

## 1　成对条件态重叠

暂取一对报告 \(A,C\)。写
\[
 T(a,c)=\operatorname{tr}\sigma_a\sigma_c,\qquad
 B=E_{\pi_{AC}}\sqrt{T(a,c)} .
\]
\(T\) 是给定 \(a,c\) 后分别按**单侧**真条件律独立抽 \(x,y\) 时 \(r(x,y)^2\) 的均值，标号 \((a,c)\) 本身须取真联合律。则
\[
                     B^2\le e^D\lambda .                           \tag{17}
\]
确实，在 \(\pi_A,\pi_C\) 支撑上取 \(w_A=dQ_A/d\pi_A,\ w_C=dQ_C/d\pi_C\) 的绝对连续部分，均值至多一。联合支撑上 \(w_A w_C>0\) 几乎处处。Cauchy 与 (14) 依次给
\[
 B^2\le E_{\pi_{AC}}\sqrt{w_Aw_C}\ E_{\pi_{AC}}\frac{T}{\sqrt{w_Aw_C}}
   \le e^D\operatorname{tr} M_A M_C,\qquad
 M_A=E_{\pi_A}\sqrt{w_A}\sigma_a ,
\]
\(M_C\) 同理。对任一 Hilbert–Schmidt 测试 \(Y\)，
\[
 |\operatorname{tr}M_A Y|^2\le
 E_{\pi_A}|\operatorname{tr}\sigma_a Y|^2
 \le\operatorname{tr}\omega Y^\dagger Y\le\lambda\|Y\|_2^2 .
\]
故两矩阵的二范数均至多 \(\sqrt\lambda\)，证毕。这里未要求有界的真实边缘似然比。

## 2　只用一份局部谱预算

按递减顺序记 \(\sigma_a\) 的本征值为 \(\lambda_j(a)\)，令
\[
       M_n(A)=E_{\pi_A}\sum_{j=1}^n\lambda_j(a),\qquad
       \mu=\frac1k\sum_{i=1}^k M_n(A_i).
\]
若 \(\mu>1/k\)，则
\[
 \boxed{\displaystyle
      K_s\le \frac{4(k-1)^2 n^2\,e^D}{(\mu-1/k)^4}.}                 \tag{18}
\]
同样结论允许把 \(M_n\) 换成其任一下端。若 \(A_i\) 由平移互换，\(\mu\) 只需测一处。式 (18) 用的是**平均覆盖质量**，没有任何一份条件态被要求精确秩至多 \(n\)。

证明取 \(t>0\)，各条件态用投影 \(P_i=1_{[t,1]}(\sigma_{a_i})\)。按各自条件律积分，
\[
 E\langle f_X,P_i f_X\rangle=E\operatorname{tr}\sigma_{a_i}P_i
            \ge M_n(A_i)-nt .
\]
对每组报告值，\(\sum P_i\) 的范数至多 \(1+\sum_{i<j}\|P_iP_j\|\)。把直和到原空间的算子写成一排 \(P_i\)，反序乘积的对角块至多一，两处互为伴随的非对角块合成一项时范数是 \(\|P_iP_j\|\)。且
\[
 t\,\|P_iP_j\|\le t\,\|P_iP_j\|_2
 \le\sqrt{\operatorname{tr}\sigma_{a_i}\sigma_{a_j}} .
\]
后一步分别在两个正因子上作迹序比较，不要求条件态对易。故用 (17) 得
\(k(\mu-nt)\le1+\binom k2 e^{D/2}\sqrt\lambda/t\)。
取 \(t=(\mu-1/k)/(2n)\) 即为 (18)。

**阈值的反查。** 若 \(k\) 个报告相互独立，各自是均匀的 \(d\) 值，给全报告后在正交直和的第 \(i\) 栏放第 \(i\) 个标号的基向量，每栏振幅 \(k^{-1/2}\)，则各单侧条件态最大根至少 \(1/k\)，而全平均态最大根为 \(1/d\)。因为每栏对角块是 \(I/(kd)\)，两不同栏的交叉块是全一矩阵除以 \(kd^2\)。故仅凭 (17) 所用的一般系综几何，不能把 \(1/k\) 改成任意更小的常数。这是非负振幅的系综，未额外强加正自伴转移或 Wilson 结构。

## 3　有界的原场读数

给 \(A=a\)，从真条件律独立重抽 \(n\) 张完整片 \(X_1,\dots,X_n\)。令 \(P^{(n)}\) 为 \(f_{X_j}\) 张成空间的正交投影。再独立抽一张 \(X_0\)。记
\[
 G_{ij}=r(X_i,X_j),\quad v_i=r(X_i,X_0),\qquad
 W_n=v^\dagger G^+v,\qquad R_n(A)=E W_n .                          \tag{19}
\]
\(G^+\) 是正谱上的逆及零谱上零，允许样本重复。\(W_n\) 是 \(\|P^{(n)} f_{X_0}\|^2\)，介于零和一。需要严格有界的正则读数时可用 \(v^\dagger(G+\epsilon I)^{-1}v\)，它从下方单调逼近 \(W_n\)。每个 \(r\) 是原 Wilson 弧积分与两个对角积分几何平均的比。正态 Gram 的逆未被解释成逐点正核。此处按真积分定义 \(G,v\)，把有噪的估算矩阵直接代入不保证下端。

\[
 \boxed{\displaystyle
   M_l(A)-l/n\ \le\ R_n(A)\ \le\ M_n(A),\qquad
       R_1(A)=E_a\operatorname{tr}\sigma_a^2 .}                      \tag{20}
\]
右边为秩 \(n\) 投影的迹上端。对给定 \(a\) 的任一单位本征向量 \(e\)，本征值 \(x>0\)，记 \(Y=\sum_{j=1}^n |f_{X_j}\rangle\langle f_{X_j}|e\)。有
\(E\langle e,Y\rangle=nx,\ E\|Y\|^2=nx+n(n-1)x^2\)，因条件独立且向量归一。由 \(Y=P^{(n)}Y\)，得
\[
 E\|P^{(n)}e\|^2\ge nx/(1+(n-1)x).
\]
该本征值的未覆盖质量至多 \(x(1-x)/(1+(n-1)x)\le1/n\)。前 \(l\) 个求和再积 \(a\) 即得。整个过程只在一张片的**给定局部报告**下重抽，并未给定全部外部。每次 \(n\) 为正整数。

若只用 [POSTERIOR (13)](POSTERIOR.md) 的整数幂，可取
\[
          L'_n(A)=E_a\operatorname{tr}\sigma_a[I-(I-\sigma_a)^n].
\]
单点 \(1-(1-x)^n\le\min(1,nx)\)。因而给 \(t>0\)，\(\operatorname{tr}\sigma_a 1_{[t,1]}(\sigma_a)\) 的均值至少是 \(L'_n(A)-nt\)。这正是 (18) 的证明所需，所以 \(L'_n\) 也可直接当 \(\mu\) 使用，无需另证 \(L'_n\le M_n\)。它有交错系数，(19) 没有该项数值抵消。特别 \(n=1\) 的单个条件纯度可任选两种实现。

## 4　指定支撑相的入口

这里另用 [P6](../../2026-12-12/physical-thermal85/PRESSURE.md) 与 [第 61 轮真实低窗](../../2026-12-12/relative-pressure61/README.md) 的全部原提取、场词和支撑相前提。只改时间圆，保持原 \(R^3\)，取 \(s=C_0\log R+O(1)\)，\(C_0>0\)。对每个 \(R\) 先作原格细化，再沿原指定盒列。设可选任意大的原盒、每盒任意深的同列细化使
\[
 \log n\le R^{\alpha+o(1)},\quad
 -\log(\mu-1/k)\le R^{\beta+o(1)},\quad \mu>1/k,
 \qquad 0\le\alpha,\beta<3 .
\]
\(n\) 和 \(\mu\) 可以按格选，只需这两个上端在对应的细化上成立。

* 两块由半周平移互换，第一坐标宽度小于固定的半周比例，空隙均为 \(R\) 的固定正比例。此时 \(k=2\)，[横向预算 (16)](TRANSVERSE.md) 给 \(D=O(R\log R)\)。于是
\[
 \boxed{\quad
       \Delta_\xi\ge\frac{3-\max\{1,\alpha,\beta\}}{C_0}
       \quad\text{对每个指定支撑相}.\quad}                          \tag{21}
\]
只给一个 \(n=1\) 的条件纯度严格超过 \(1/2\) 且有固定余量，就得到 \(2/C_0\)。
* 更一般地，在三根轴上各放 \(l_R\) 个平移位置，\(l_R=R^{\gamma+o(1)},\ 0\le\gamma\le1\)，各轴格距 \(R/l_R\) 至少八个物理单位，\(l_R\ge2\)。小块每轴宽度至多该格距的三分之一。于是 \(k=l_R^3\)，每一对都能选一根不同坐标所在的轴，两个空隙都至少 \(R/(2l_R)\)，格距取整后仍留严格余量。每一对只需 \(\limsup_{\rm refine} D=O(R l_R\log R)\)，对每个固定 \(R\) 是有限多对。(21) 中的 1 改成 \(1+\gamma\)。例如若一块固定大小的报告有 \(R_1\ge R^{-\eta+o(1)}\)，\(0\le\eta<3\)，可依次取 \(\gamma>\eta/3\) 再降到 \(\eta/3\)，给 \((2-\eta/3)/C_0\)。报告若只有森林，条件态退回 \(\omega\)，不产生新的输入。

证明由 (18) 得 \(\log K_s\le D+2\log n+4\log[1/(\mu-1/k)]+O(\log(2k))\)。普通双圆价 \(-\log p\le2\log K_s\)。若某指定相在 \((0,g)\) 有谱，第 61 轮给**每个充分大盒、每盒所有充分细的格**的双圆价至少 \(c_g R^3 e^{-gs}\)，与上端比较即可。这个顺序允许在固定盒上选有利的细化子列，但不允许更换原作用或重选相。

若时间 \(s\) 先固定，宏观两块的 \(D/R^3\to0\)。设 \(u_s\) 为沿上述两层下极限的
\[
 R^{-3}\left\{2\log n+4\log[1/(\mu-1/2)]\right\}
\]
（失败读数按 \(+\infty\)）。同一传递给
\[
           \Delta_\xi\ge\limsup_{s\to\infty}\frac{-\log u_s}{s}.     \tag{22}
\]
固定 \(s\) 后才送盒，不在热迹的细化极限里改变长宽比。与此独立，若只考察一只固定物理形状，可把 (18) 右端与 \(m^\rho\) 比较，直接按 [ROOF (R1)](../../2026-12-13/physical-spectral92/ROOF.md) 判断。未证明原四维长圆的条件谱达到 (21) 或 (22) 所需的集中度。

## 5　所需局部秩有多大

对任意 \(l\)，\(M_l(A)\ge\sum_{i\le l}\lambda_i(\omega)\)，因为用固定的全局前 \(l\) 个本征向量测试即可。若同一空间在较短时 \(s'\) 已知普通上端 \(K_{s'}\le e^U\)，写 \(s=(1+\varepsilon)s'\)，则
\[
 \sum_{i>l}\lambda_i(\omega_s)\le
             e^{(1+\varepsilon)U}l^{-\varepsilon}.
\]
这是把每个 \(i>l\) 的首根归一短时权上控到 \(e^U/l\)，保留一次短时总和并用 \(K_s\ge1\)。因此取 \(l\ge (8e^{(1+\varepsilon)U})^{1/\varepsilon},\ n\ge 8l\)，(20) 给任意报告 \(R_n\ge3/4\)。在每个固定物理形状借用上游普通半长迹的**有限性**即可取得统一于格距的一组这样的数；当 \(U\) 较大，此保证的 \(\log n\) 仍与 \(U\) 同阶。用这条平凡上端倒推 (21) 不能减少体积幂。实际未付的输入是某块的显著较小 \(n\) 有足够成功率。

