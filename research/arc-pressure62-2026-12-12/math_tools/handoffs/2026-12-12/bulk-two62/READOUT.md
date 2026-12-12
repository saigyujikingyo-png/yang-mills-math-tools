# 许多步后的全轨道互信息仍有同阶上下端

设 \(r\ge1\) 满足 [TRAIN (335)](TRAIN.md)，沿用该页的实际核、输入 \(U=U_N\)、最后预测表 \(P\)、最终输出 \(W=U_{N-r}\)、\(n_r\) 及 \(K=J_r\)。令 \(g=\dim G>0\)。有
\[
 \boxed{\quad
 c\,\frac{\log^3 K}{K^2}
       \ \le\ \frac{I([U];[W])}{n_r^4}
       =\frac{I(U;[W])}{n_r^4}
       \ \le\ \frac{I(P;[W])}{n_r^4}
       \ \le\ C\,\frac{\log^3 K}{K^2}
                     +C\frac{\log(2+\beta)}{n_r^4}.
 \quad}                                                            \tag{343}
\]
最后一项在固定物理周期下可忽略，因 \(\beta\asymp\log(n_r T)\) 且 \(T\) 仅为 \(\beta\) 的至多固定幂。上下端用同一真实历史，对 \(r\) 一致。上下常数可依群、惩罚及固定轨迹。两步下端已有独立的 [CAPACITY](CAPACITY.md) 证明，仅需 (309) 的较弱算术界。此处借助 [CALENDAR](CALENDAR.md) 放宽步数，同时可把原场预测的目标函数换成线性量。

## 1　多步卷积的真实平滑度及协方差

取 [TRAIN (341)](TRAIN.md) 的同一原格锚、截断与 \(f_X\)，\(\sigma=(\sqrt\beta K)^{-1}\)。对距 \(X\) 至多 \(C_1K\) 的确定输出面和 \(1\le k\le C_2\log(2+K)\) 个任意正轴前差，有
\[
  \|f_X(p)\|_m\le C_m\sigma,\qquad
  \|\Delta_{i_1}\cdots\Delta_{i_k}f_X(p)\|_m
                    \le C_m\sigma(C\sqrt{k/K})^k .                  \tag{344}
\]
常数 \(m,C_1,C_2\) 可任意固定。证明按 (339) 仅留 \(\lfloor K/2\rfloor\) 个总长 \(T\) 的均匀卷积。其任意合法确定平移在 [LOOP (212)](../bulk-loop61/LOOP.md) 中有 \(M\le4T,\ D\le16 T^2\)，按 [LAST (240)](../bulk-loop61/LAST.md) 取 \(L=T,\ J=\lfloor K/2\rfloor\) 的纯 Fourier 证明，\(v\le C/K^2\)。此前的剩余费用满足
\[
    K\varepsilon_\beta T^2\le C K\ell^{-3/4}=o(1),\qquad
                   K\sqrt a\,T\le C K\ell^{-5/2}=o(1),
\]
这里 \(q=21/4,\ a=C_*\ell^3/\sqrt\beta\)。所以这些平移的 \(m\) 阶范数均至多 \(C_m\sigma\)。其余 \(K-\lfloor K/2\rfloor\) 次总长卷积按 [SMOOTH §1](../bulk-loop61/SMOOTH.md) 分成 \(k\) 组，每组付一次 \(T\) 格平移的总差 \(C\sqrt{k/K}\)。余偏移 \(\upsilon\) 是概率，取平均不增上端，得 (344)。

更一般地，对一组固定输出闭走线 \(\Gamma\) 取
\(j^\Gamma=\sum_z\omega_*(z)j_{\Gamma^T+z}\)，按 [LAST (238)](../bulk-loop61/LAST.md) 记带号面积为 \({\cal A}^\Gamma\)。则
\[
  K^2\langle j^\Gamma,G_0^\infty j^{\Gamma'}\rangle
       \longrightarrow\frac9{4\pi^2}
                 \sum_{i,j}{\cal A}_{ij}^\Gamma
                                 {\cal A}_{ij}^{\Gamma'}.            \tag{345}
\]
在该页 (240) 的 Fourier 证明中多出因子
\(|\widehat\upsilon(u/(T\sqrt K))|^2\le1\)，由 (339) 与
\(|1-\widehat\upsilon(u/(T\sqrt K))|\le C|u|/(L_r\sqrt K)\)
得同样极限。上面的原分部积分费用对固定走线仍为 \(o(1)\)，故与 [LOOP §2](../bulk-loop61/LOOP.md) 联用，所有固定阶条件混合矩收敛于 (345) 给出的中心高斯矩，条件取当地半宽 \(\lceil\sqrt\beta\rceil\) 盒外原场，收敛在任意固定 \(L^m\) 中成立。这里归一化的变量为
\(K\sqrt\beta\,\tau\sum_e j^\Gamma(e)A_e^{(0)}\)，亦可用
\(K\sqrt\beta\,\Pi(P_\Gamma-I)\)，后者用 [TRAIN (342)](TRAIN.md) 和条件 Jensen 替换。只对根相同的闭路直接作此向量比较。

## 2　上端所需量化的全部变化

由 (342)、(344)，真预测 \(P\) 各基本面弦距的二范数为 \(O(\sigma)\)。下面复用 [SMOOTH §3–4](../bulk-loop61/SMOOTH.md) 与 [DENSITY §2–4](../bulk-loop61/DENSITY.md) 的确定量化，说明所有进入该证明的量。

1. 取整数阶 \(k_0=\lceil C_3\log(2+K)\rceil\) 和胞边长 \(s_0=\lfloor c_3\sqrt{K k_0}\rfloor\)，\(C_3\) 足够大，\(c_3>0\) 足够小。由 (344) 的离散 Newton 展开，任一胞以同一根 \(X\) 的原场函数作插值。对每个面向，在覆盖固定倍胞长的区域，舍入后每面的均方根误差至多 \(C\sigma K^{-6}\)，所有系数合计熵至多 \(C k_0^4\log(2+K)\)。这里完整使用该页 (291)，对应参数由 \(J\) 换为 \(K\)。同一胞的全部系数可同时按依样本选取的 \(g_X\) 共轭。
2. 在真预测表 \(P\) 上沿宏胞坐标轴有序乘积，宏面弦距二范数按至多 \(C s_0^2\) 张基本面的填充不超过 \(C s_0^2 \sigma\)。由该页 (292)，\(m_0=\lfloor n_r/s_0\rfloor\) 时，储存宏残差及顶层绕圈键的总熵至多 \(C m_0^4\log(2+s_0)+C\log(2/\sigma)\)，宏键总均方误差至多 \(C m_0^4\sigma^2\)。每根宏键在原输出图上至多使用 \(C s_0^3\) 次。
3. 将胞内顶点按从 \(X\) 出发的 \(P\) 轴序路径积定规。每根输出边在扣去可能的跨胞宏键后都是基于 \(X\) 的真预测闭路，长 \(O(s_0)\)。其提升走线在胞旁的固定倍邻域，有 \(O(s_0^2)\) 张面填充。用 (342) 和第 1 项量化面表的单键误差为
\[
        \frac{C}{\sqrt\beta}
          \left[(s_0 K^2+s_0^2)\ell^{-4}+s_0/L_r\right]
                      +C s_0^2\sigma K^{-6}+O(\beta^{-\infty})
                                                        =o(\sigma).
\]
宏格旋转只需在编码前用于共轭面系数。虽然 (342) 在不同胞的成功事件分开证明，量化时每个胞的 \(f_X\) 都是同一原场上的确定函数，每个 \(P\) 都是同一预测表。
4. 合计格号的熵除以 \(n_r^4\) 为
\(O(k_0^4\log(2+K)/s_0^4)+O(\ell/n_r^4)\)，全表平均每边均方误差至多 \(C\sigma^2\)。给定 \(P\) 和所有先前抽样，末次惩罚噪声独立，价格参数是 \(\kappa_r=b_0\beta_{r-1}\asymp\beta\)。因此 [DENSITY (287)](../bulk-loop61/DENSITY.md) 的相对熵误差除 \(n_r^4\) 至多 \(C\kappa_r\sigma^2\le C/K^2\)。编码时可将输入取全部先前抽样与 \(P\)，因为给定 \(P\) 后它们不增加末次输出信息。即得 (343) 上端。由真核规范等变性，给定原轨道后最终轨道的条件律已定，故 (343) 左侧两个互信息相同。

## 3　下端的条件试验与同一原场

在 [SETUP §2](SETUP.md) 中换成当前的 \(T,K,n_r\)，\(S=T\lceil B K\rceil,\ h=T\lceil D\sqrt{K/\log K}\rceil,\ w=\lfloor K^{17/48}\rfloor\)。\(B\) 取固定充分大以容纳 (336) 的读取区。原墙、切片、中心、\(M\asymp n_r^4/K^4,\ q\asymp K^2\log^2K\) 以及 (311) 全部不变。原切片在此用 \(U_e=e^{A_e}\)，故 \(A\) 是**对数**坐标。在其代表中设
\[
      Z_i=K\sqrt\beta\,\sum_e j_i(e)A_e,\qquad
                  j_i=\text{平移至 }x_i
                    \text{ 的 }d^*[\omega_* *P_T *\gamma^\uparrow],
                                                                    \tag{346}
\]
其中 \(\gamma^\uparrow\) 来自 [DIRECTION §3](DIRECTION.md) 的 \(12\) 面概率。真观测量仍是 (316) 的 \(|{\cal Z}_i(W)|\)。对每盒有裕度的原输入均有
\[
   \Pr\{\max_{1\le i\le q}
          \big||{\cal Z}_i(W)|-|Z_i|\big|>K^{-1/32}\mid U\}=o(1).
                                                                    \tag{347}
\]
这是对给定原输入的一致上界，以下直接证明。

切片内原小角至多 \(\alpha=C\ell^3/\sqrt\beta\)。先固定一个受检中心，用 (336)–(340) 中保持该根的逐层规范。可以对不同中心各自估计概率后取并集。把末次噪声也按同一方案抽取和截断，失败概率为 \(Ce^{-c\ell^2}\)。在 (338) 末步把 \(z_r\) 加回，余项仍为 \(C K^2 T^2\alpha^2\)。原输入 \(\Pi(e^{A_e}-I)\) 和 \(A_e\) 差至多 \(C\alpha^2\)，在 (338) 传到输出至多 \(C T\alpha^2\)，计入同一余项。

对 (316) 的树闭路作一次展开，每根闭路长度为 \(O(w)\)，乘积余项至多 \(C w^2 T^2\alpha^2\)。\(B_w\) 与全部树增量构成的顶点梯度正交，故线性项剩下边自身。由
\(\sum_e|B_w(e)|/m_w^2\le C/w\) 和 (346)，在成功事件上
\[
 \begin{split}
   {\cal Z}_i(W)&= Z_i+N_{i,\rm mid}+N_{i,\rm end}+E_i,\\
  |E_i|&\le C K\sqrt\beta\,(K^2+w)T^2\alpha^2
                    \le C K^3\ell^{-2}=O(K^{-3}),\\
  \|N_{i,\rm mid}\|_m&\le C_m K/L_r,\qquad
  \|N_{i,\rm end}\|_m\le C_m K/m_w
                                  \le C_m K^{-1/16}.                \tag{348}
 \end{split}
\]
右侧噪声项按无条件截断对数在线性表达中定义，取矩是在给定原输入后，未再限制成功事件。前一项按 (340) 和三角不等式。末项是
\(K\sqrt\beta\,m_w^{-2}\sum_e B_w(e) z_{r,e}\)，用该页 (340) 前的独立和估计即可。余项用 (335)、\(K\le C\ell^{1/3}\)。若原输入改用切片代表，输出轨道及观测模的条件律不变。本式的向量等号在切片代表的坐标中成立。取固定偶数 \(m=128\)，按 Markov 及 \(q=O(K^2\log^2 K)\) 取并集即得 (347)。

## 4　对照律的密度上端

在 [CAPACITY (323)](CAPACITY.md) 中取相同 \(P_T,\gamma^\uparrow,\psi_0\)，仅替换方向中的奇偶修正
\[
 \psi=T^{-2}P_T*\gamma^\uparrow*\psi_0*
        \mathop{*}_{s=1}^r(\mu_{L_s}^{\uparrow T_{s-1}})^{*(J_s\bmod2)},
              \qquad H=d^*\psi .                                   \tag{349}
\]
修正因子的总支撑半宽至多 \(\tfrac12\sum_s T_s\le C T=o(h)\)，故紧支撑、差分、非退化方向的 (324) 保留。平坦响应矩阵 \(T^0_{ij}=K\langle j_i,H_j\rangle\) 具有 (325) 的两个界。确实其 Fourier 权中所有 \(\widehat\mu_{L_s}(T_{s-1}\theta)\) 的幂都为 \(J_s+(J_s\bmod2)\)，故非负。在该页错开零点的频率盒 \(\Theta\) 上，这些幂的乘积至少
\[
        \exp\left[-C\sum_s (J_s+1)T_s^2/h^2\right]
                           \ge \exp[-C'K T^2/h^2].
\]
最后一步由 (336)。其余因子和行和证明不变。

原切片沿 \(A=A^\perp+\sum_j H_j y_j/\sqrt\beta\) 分解。由 (346)，在给定 \(A^\perp\) 的整个凸域上此时导数恰为 \(T^0\otimes I_g\)。故 [CAPACITY (327)–(330)](CAPACITY.md) 的移动球心、带裕度子概率密度上端及模长球壳估计原样适用。特别是给定墙和任意指定的 \(q\) 个观测数后，在原条件律中本盒同时满足裕度、中心距离限制及逐项 \(K^{-1/32}\) 匹配的概率至多 \(K^{-c q}\)。这一步使用原条件密度曲率的**上端**支付每个有裕度点周围的整单位立方体，未对曾丢掉的切片或裕度事件作额外归一。

在联合律中，(311)、(329)、(347) 给每盒通过概率 \(1-o(1)\)，所以至少一半通过的事件概率趋一。把原场和输出轨道改成同边缘的独立对照后，给定原墙和整个输出轨道，原盒填写相互条件独立，故同一事件的对照概率至多
\[
                2^M K^{-c qM/2}
                    \le e^{-c' n_r^4\log^3 K/K^2}.
\]
相对熵投影到该事件给 (343) 下端。

本定理追踪的是随截止变化的短程图。即便取 (335) 的最大步数，\(n_r\) 仍按原周期的倒数格距量级再除以一个对数幂增长，结论没有把图上的可辨信息压缩到固定物理体积的方向数。
