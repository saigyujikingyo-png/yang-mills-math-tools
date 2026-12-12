# 真单边条件重抽及任意多边的混合重抽

普通四维周期 Wilson 原律 \(\mu_\beta\)，各周期至少四。记 \(S=\sum_p(1-\operatorname{Re}\operatorname{tr}U_p/q)\)，密度正比于 \(e^{-\beta S}\)。先取基本 \(SU(2)\)，以后注明一般群可用的部分。用半迹归一，全部原正边包括时间边。令
\[
    \Gamma_k(u)=\beta^{-k}\int|\nabla^k u|^2 d\mu_\beta,\qquad
    R_e u=E[u\mid U_{e^c}],\qquad D_e=I-R_e .
\]
\(\nabla^k\) 是原左导数的全部有序组，包括重复方向。每个 \(R_e\) 以真实的六钉律重抽，不作验收。先对光滑 \(u\) 计算，有限格的严格正光滑密度允许按所用 Sobolev 范数取闭包。

## 1　真实原律的上端与反方向

把边分成有界数目的颜色 \(C\)，同色任两边不共原面，令
\[
 R_C=\prod_{e\in C} R_e,\qquad
 {\cal B}_1(u)=\sum_e\|D_eu\|_2^2,\qquad
 {\cal B}_{\rm col}(u)=\sum_C\|(I-R_C)u\|_2^2 .
\]
给其余原边时同色边独立，故这里确实是同时条件更新。以下常数均不依赖颜色内的边数、格距、物理体积。对 \(\beta>0\)，
\[
 \boxed{\quad
 \frac{\Gamma_1(u)^2}{\Gamma_2(u)+C_1\Gamma_1(u)}
  \ \le\ {\cal B}_{\rm col}(u)
  \ \le\ {\cal B}_1(u)
  \ \le\ C_{\rm sph}\{36\Gamma_1(u)+4\Gamma_2(u)\}.
 \quad}                                                           \tag{609}
\]
首式按零分子时取零。两端都需要核查，尤其末式不是每个给定环境的 \(O(1/\beta)\) Poincaré。六钉相消时单边条件分布可恰为 Haar。

对上端，给任一 \(e\) 选一条与之恰共享一面的异边 \(l\)。设 \(G_l=\nabla_l S\)，不含 \(\beta\)。给定 \(e\) 外全部原场，\(x=U_e\) 的密度是 (605) 的球面倾斜。\(G_l\) 中只有一个面含 \(x\)，该面在 \(l\) 处的三个导数正是 \(x\) 经正交变换后的三个坐标，可能需取负号。因为固定四元数的左右乘、取逆均为实正交变换，三个单位虚轴乘 \(U_l\) 为正交组。于是 \(|G_l|^2=|Px-c|^2\) 有 (605) 所需的秩。逐边应用得
\[
            \|D_eu\|_2^2
             \le C_{\rm sph} E |G_l|^2|\nabla_e u|^2.              \tag{610}
\]
再对任意向量函数 \(b\) 在 \(l\) 上以原律分部积分。由 \(\Delta_l S=3\sum_{p\ni l}\operatorname{Re}U_p\le18\)，其中 \(\operatorname{Re}U_p\) 表四元数实部，
\[
 \begin{split}
 \beta E|G_l|^2|b|^2
   &= E(\Delta_l S)|b|^2
                  +2 E\langle G_l,\langle b,\nabla_l b\rangle\rangle,\\
 E|G_l|^2|b|^2
   &\le(36/\beta)E|b|^2+(4/\beta^2)E|\nabla_l b|^2 .
 \end{split}                                                       \tag{611}
\]
取 \(b=\nabla_e u\) 后求和。混合导数组以 \(e\) 为一端，相异的 \(e\) 不会重复同一个有序项。得 (609) 上端。中间式由对易正交投影的乘积得到。

对下端，可取一般紧矩阵群和任意不交坐标分组，只需每个分组使用全部分组变量的真实条件重抽。令
\[
          A_I=-\beta^{-1}\Delta_I+\nabla_I S\cdot\nabla_I
\]
为在原律上只动 \(I\) 坐标的正生成元。用内积 \(L^2(\mu_\beta)\)。有 \(R_I A_I=0\)，且
\[
      \|A_I u\|^2
          \le \beta^{-2}E|\nabla_I^2 u|^2
                       + C_1\beta^{-1}E|\nabla_I u|^2 .            \tag{612}
\]
确实左边等于 \(\beta^{-1}\sum_i\langle D_i^{\rm Lie}u,D_i^{\rm Lie} A_Iu\rangle\)，这里 \(D_i^{\rm Lie}\) 表 \(I\) 中的一个单位左导数。各单键 Casimir 与左导数交换。对易子
\[
 [D_i^{\rm Lie},A_I]u
     =\sum_{j\in I}(D_i^{\rm Lie}D_j^{\rm Lie} S)D_j^{\rm Lie}u
       +\sum_{j\in I}(D_j^{\rm Lie}S)[D_i^{\rm Lie},D_j^{\rm Lie}]u
\]
仅为一阶，系数矩阵的每行每列绝对和仅由群、表示和固定格子度数控制。同样的等式给反向界，二阶项与 \(\|A_Iu\|^2\) 的差的绝对值至多 \(C_1\beta^{-1} E|\nabla_Iu|^2\)。对各色求和，用
\[
       \Gamma_1(u)=\sum_C\langle (I-R_C)u,A_Cu\rangle
\]
和 Cauchy 得 (609) 首式。其证明无须单边条件等价于球面倾斜。

## 2　保持各阶重抽

把颜色加细到任两同色边的端点集图距至少六。固定每个 \(e\) 的同面异边 \(l(e)\)，可按当前测试选择。加细只需固定色数。取同色有限子集 \(A\)，\(m=|A|\ge1\)，写 \(D_A=\prod_{e\in A}D_e\)。在不同边上取一次左导数，按固定顺序排，全部方向保留，记为 \(\nabla_A\)。有
\[
 \boxed{\ 
 \|D_Au\|^2
   \le C_{\rm sph}^{m}
        \sum_{J\subset A}
          (36/\beta)^{m-|J|}(4/\beta^2)^{|J|}
                    E|\nabla_{l(J)}\nabla_A u|^2 .
 \ }                                                               \tag{613}
\]
给同色外边后，同色律是乘积。\(G_{l(e)}\) 只读一个同色坐标，故沿这些坐标依次用 (610)，其余同色条件积分和所取导数交换，得到 \(C_{\rm sph}^{m} E[\prod_{e\in A}|G_{l(e)}|^2|\nabla_A u|^2]\)。再用 (611)，不同的 \(l(e)\) 不共面，彼此不对对方的力求导。展开即得 (613)。这个证明允许其余所有原边相互依赖。

对同色用正交分解
\[
 u_A^C=\prod_{e\in A}D_e\prod_{e\in C\setminus A}R_e\,u,\qquad
 u_r^C=\sum_{|A|=r}u_A^C .
\]
直接数子集得
\[
 \sum_{A\subset C,\ |A|=m}\|D_Au\|^2
                    =\sum_{r\ge m}\binom rm\|u_r^C\|^2.             \tag{614}
\]
左端每项都是可以在同一真实原样本上实施的条件重抽。全阶估计见 [单层壳](SHELL.md) 及 [连续电缝](BRIDGE.md)。

## 3　和上轮验收更新的关系

若在单边条件下只在某个事件内重抽，事件外不动，则该更新亏量至多 \(\|D_eu\|^2\)，因为条件投影保留更多资料。同一结论对整色的任意保持色外原边的正交重抽成立。对任意支撑更大的盒更新，(609) 的左端可用不交盒分组的全部条件重抽，右端不自动随之推广。边际的分解只对同色不共面的原键适用。特别是 [上一轮的原盒及穿墙边](../bulk-five65/REFRESH.md) 不能当作条件乘积。

若使用上轮已证的切片 Poincaré，只在验收内重抽，则对任意光滑规范不变 \(u\) 及那里的固定色 \(s\) 盒族有
\[
       \sum_D\langle u,(I-Q_D)u\rangle
                                \le C s^2\Gamma_1(u).              \tag{615}
\]
给壳和内部 Haar 框架，(258)、(264) 的凸域 Poincaré 常数至多 \(Cs^2/\beta\)。沿切片对数的微分为正交投影和指数微分的复合，二范数至多一。对其余框架、外部及验收位积分，同色内各盒输入边不交，故无失效概率之和。这里可用原轮的 \(1\le s\le T\le\sqrt\beta\log(2+\beta)^{-6}\)，分组和复检沿用原轮。未验收处 (615) 不更新，(609) 覆盖全部原边，不需对付 \(\Pr(\mathrm{有坏盒})\)。
