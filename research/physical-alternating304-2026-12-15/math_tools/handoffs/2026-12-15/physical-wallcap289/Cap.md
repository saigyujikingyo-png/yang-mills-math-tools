# 一起圈定多个盒子的代价

本页式号 WC。沿 [WI1–4](Boxes.md) 的同一历史、几何、校正和两个真实热窗。沿 [AJ1–5](Joint.md) 用一对共同的作用测试。这里只要求两组数值，一组控制各盒面数，另一组控制整套几何的可选范围。后二者可相差任意增长倍数。

## 1　由几何直接检查的充分条件

写 \(L=\log k,\ \rho=\beta/L=O(1),\ \ell=1+\log\beta\)，\(R\asymp\sqrt{\beta/\ell}\) 为二幂。另记 \(H\ge1\)，可随格增长。给定几何常数 \(C_0\)。一套位置表 \(\mathcal F\) 指一批方盒及其所属的预置改层。盒可任意多，核心半边 \(n_i\ge1\)。同层四倍放大盒不交，异层循环全局间距 \(\ge40R+100\)。先给定至多 \(\exp(C_0HL)\) 套这样的表，允许不同表相交、共用部分方盒。每套内要求
\[
 \max_i n_i^4\le C_0 H L\ell/\rho,\qquad
 \sum_i n_i^2\min\{R^2,L/n_i^2,n_i^2/H\}\le C_0 H L .             \tag{WC1}
\]
\(H\) 相同，长度使用格单位。第二条的每项都 \(\le L\)，故 \(O(H)\) 盒自动满足。若每套的 \(\sum_i n_i^4\le C_0 H^2 L\)，第二条也自动满足。

方盒用逐坐标局部提升，四倍盒内核心外有空环。若 \(H\ge\sqrt{\beta/\ell}\)，WC2 直接给 \(E\le c/\beta\)，充分晚时用 [RB19](../physical-fourpath286/Bridge.md) 即可，允许完全忽略方盒。其余情形由 WC1 有 \(n_i^2\le C L\)，故不存在回绕问题。见[CR1 的尺度核对](Review.md)。

看完全体许可未动控制和 \(g\) 后，任选一套，要求校正后全部支撑位于所选核心内，且
\[
                 \boxed{\ \ell H^2 E\le c\ }.                    \tag{WC2}
\]
不限制转角、转轴如何依赖近处未动墙键。可以按任意子集置成恒等。对每个预给的 \(p>0\)，取 \(c>0\) 充分小，存在 \(\eta>0\)，在这些配对上有 [WI3](Boxes.md) 的两词替代，误差
\[
 C(k^{-1/12}+Rk^{-1/4}+k^{-p/2}+k^{-\eta}).                       \tag{WC3}
\]
常数独立于 \(H\)、\(k\)、表数和盒数。取候选表时限用 \(c_{\rm ctrl},g\)，即 IA2 中能在单端测度下先固定的变量。掩膜可另读实际接缝，但换元先由未掩膜表支配。若非负 Haar 收缩由 SKT6 规平均引入，保持该处关于上端点规的全部限制。

例如 \(H=1,\ \beta\asymp L,\ n_i=\lfloor L^\zeta\rfloor,\ 0<\zeta<1/4\)。一套可有 \(\lfloor L^{1-4\zeta}\rfloor\) 盒，且可看过近控再从 \(k^{C_0}\) 套中选择。令能量总和为 \(c/\ell\) 并平分时，AJ1 的充分条件左端为 \(c^{1/3}M^{2/3}\)，其中 \(M\) 是盒数。本页条件仍成立。例子比较的是两个充分条件。它不排除其它证明，也不宣称这种配对在物理窗中有固定正质量。

## 2　不用盒数去乘面价

先取小常数 \(\lambda>0\)，再取 \(c\) 充分小。置
\[
 D_i=\text{不超过 }\min\{R,\sqrt L/n_i,\lambda n_i/\sqrt H\}
     \text{ 的最大二幂}.                                         \tag{WC4}
\]
可以先取分数二幂。\(D_i<2^{16}\) 为浅盒，只在开核时改首墙。其余称深盒。对所有盒以 \(E_i\) 表四倍盒内的原能量，\(m_i=\sum\theta^2\)，空环给 \(m_i\le C n_i^2 E_i\)，且 \(\sum E_i\le E\)。没有能量即为恒等。则
\[
 \begin{split}
 \rho m_i/D_i^2 &\le C_\lambda H\ell E_i,\\
 U_0=\sum_{\rm 深}(\rho E_i+\mu_i+\rho m_i/D_i^2)
                 +\sum_{\rm 浅}\rho m_i&\le C_\lambda c/H,\qquad
 \sum_{\rm 深}\gamma_i^2\le C c/H^2 .                              \tag{WC5}
 \end{split}
\]
第一行的三个系数为 \(\rho n_i^2/R^2,\rho n_i^4/L,\rho H/\lambda^2\)。第二个由 WC1，首个用 \(n_i^2/L\le C\sqrt{H\ell/\beta}\le C'H\)。浅盒乘回 \(D_i^2\) 至多损失 \(2^{32}\)。深盒按 AJ2 的镜像 Fourier 证明取 \(\gamma_i=C'\sqrt{\ell E_i}\)，\(\mu_i\le C\rho n_i^2 E_i e^{-6\ell}\) 由 IA1 定义。这里 \(\rho n_i^2\le C\sqrt{H\beta\ell}\)，足以给第二行。\(C_\lambda\) 可随固定的 \(\lambda\) 改变。

每只深盒的 [IA3](Arcs.md) 检查区面数 \(\le C n_i^2D_i^2\le CL\)。每套总面数 \(\le C H L\)。在同层切向扩两格和跨层沿法向外扩时，覆盖重数一致有界。确实深盒半边至少 \(2^{16}\)，同层放大盒不交，异层时间间隔 \(\ge40R+100\)，故任一点只需检查固定半径的切向邻点和固定多个层。原普通圆下由 [GP6](../physical-fourpath286/Gaussian.md) 分有限组和 Hölder，任一这样总面数为 \(m_0\) 的预置清单满足
\[
 P\{\rho\sum |1-P_f|^2>v\}\le \exp(C m_0-c_* L v).                \tag{WC6}
\]
必要时把长宽相容性、周长偶性和同一裸作用按 GP6 一起取入，面数计重。先对全部单盒用 \(k^{O(1)}\) 并界，再对整套用 \(\exp(C_0HL)\) 并界。用 IA2 分别转回两端。除 \(O_p(k^{-p})\) 质量外，所选深盒两端总面价 \(\mathcal S_i\) 同时满足
\[
               \max_i\mathcal S_i\le C_p,\qquad
               \sum_i\mathcal S_i\le C_pH .                         \tag{WC7}
\]
独立补齐两端后不需要假定它们同一处内部面相等。原开槽的中点使用同样的两道上端，仅计该槽内各盒所需的面。先在整个普通圆上付概率，读数仍只查原槽内的面。WC10 事实上只用中点的第一道上端。

## 3　逐盒保留实际面价

略去浅盒。两端确定以后，写
\[
 \sigma_i=\mathcal S_i+\rho E_i+\mu_i+\rho m_i/D_i^2,\qquad
 b_i=\rho E_i+\mu_i+\sigma_i\gamma_i^2+\gamma_i\sqrt{\sigma_i W_i}.
\]
零 \(\sigma_i\) 的项跳过。这里 \(J_i,W_i\) 取 [IM5](Series.md) 的原权值。则
\[
\begin{split}
 W_i&\le C(J_i+\rho E_i+\mu_i+\sigma_i\gamma_i^2),\\
 |\rho(S_{1,i}'-S_{0,i}')-2J_i|
 &\le C\left(\sqrt{\sigma_i(b_i+\rho m_i/D_i^2)}
                         +(D_i/n_i)\sqrt{\sigma_i W_i}\right),\\
 \sup_{|z|\le1}|\rho S_{\tau,i}''(z)|
 &\le C(W_i+b_i+\rho m_i/D_i^2).                                  \tag{WC8}
\end{split}
\]
可在 IM5 逐式证明中将全部加权平方和除以 \(\sigma_i\) 后再乘回。这只是确定估计的归一。没有去改变物理作用或 \(\beta\)。具体说，IA7 的极小点不变，IA5、IA6、IA9–13 中的加权能量全带一次共同权。IA9 中与真实转角的差用 [AJ3](Joint.md) 之前的 \(\mu_i/\sigma_i\) 支付。IA11 的 Cauchy 项为 \(\gamma_i\sqrt{W_i/\sigma_i}\)，IA12 的双向误差和 IS11、IS12 的角尾估计按此归一正好给 \(C b_i/\sigma_i\)。在 IA11 以较低档望远镜至外档时只用 \(\mathcal S_i/\sigma_i\le1\)，IA7 的梯度二范与质量二范同阶缩放。内档和由 \(C J_i/\sigma_i\) 支付，吸收 \(\gamma_i\sqrt{W_i/\sigma_i}\) 的一半平方得首行。IS3 各项、RB17 的邻面二次式按同一次数缩放。IS7–13 一阶误差在归一后为
\(C[\sqrt{(b_i+\rho m_i/D_i^2)/\sigma_i}+(D_i/n_i)\sqrt{W_i/\sigma_i}]\)。
确定估计不用 \(\rho/\sigma_i=O(1)\)。IA3 的概率、IS16 的 Jacobian 和 IS17 的指数均保留物理权，不能一起缩放。

写 \(W=\sum_i W_i,\ J=\sum_i J_i\)。由 WC5、WC7，
\[
 \sum_i \sigma_i\le C_pH,\quad \max_i\sigma_i\le C_p,\quad
 \sum_i b_i\le C_{\lambda,p} c/H+C_p\sqrt c\,\sqrt W/H .
\]
最后一项用了 \(\sum_i\gamma_i^2\sigma_i\le C_p c/H^2\)。按 [AJ4](Joint.md) 合并互不干扰的各盒速度，用 Cauchy 合计 WC8，得
\[
 \begin{split}
 W&\le C_p J+C_{\lambda,p}c/H,\\
 |\rho(S_1'-S_0')-2J|&\le
 C_{\lambda,p}\sqrt c+C_p c^{1/4}W^{1/4}+C_p\lambda\sqrt W,\\
 \sup_{|z|\le1}|\rho S_\tau''(z)|&\le C_p W+C_{\lambda,p} c/H,\\
 \log|\det dF_z|&\ge -C|z|\sum_i \gamma_i n_i^2D_i^2
                        \ge -C|z| \sqrt c L .                     \tag{WC9}
 \end{split}
\]
末行先取 \(\max\gamma_i\le C\sqrt c/H\) 再用 WC1，不要求未加权的总体积为 \(O(L)\)。\(C_p\) 不依赖 \(\lambda\)。第二行保留 \(\lambda\) 的显式因子是为避免小常数互相依赖。取固定小阈 \(\xi>0\)，再取 \(\lambda\) 小，最后取 \(c\) 小。若 \(J\ge\xi\)，由 WC9 必有一端的作用导数绝对值乘 \(\rho\) 至少 \(J/2\)，且导数二阶上限乘 \(\rho\) 至多 \(C'_p J\)。两种符号分别以固定步长沿下降方向换元，按 IS15–17 和 AJ4–5 得 \(\nu\{J\ge\xi\}=O(k^{-\eta})\)。大导数是哪端、朝何方向不须预报。速度本身在固定 \(c_{\rm ctrl},g\) 后只使用该端。另一端只参与推导必有大导数，两个单端事件分别收费。

## 4　回到共同开槽

保留 \(J<\xi\) 时，深盒以 \(D_i'=D_i/256\) 取 [IW4–7](Slot.md) 的试场，浅盒只在根部乘 \(\exp(z\log g_i)\)。中点选全部候选深盒的共同面价好集，失败按 WC6 计算。记实际中点的第 \(i\) 盒面价为 \(\mathcal S_i^{\rm mid}\)。由 IW4–6、WC5，
\[
 L^{-1}\sup_{|z|\le1}|(\log b(M_z U))''|
 \le C\left[J+ U_0+\sum_i\gamma_i^2\mathcal S_i^{\rm mid}\right]
 \le C_p\xi+C_{\lambda,p}c .                                      \tag{WC10}
\]
这里 \(U_0\) 表 WC5 的数值。中点只需同时检查单盒最大值，因为 \(\sum_i\gamma_i^2\le Cc/H^2\)，无需同时检查每套的总和。纯法向截断项是 \(256^2\rho m_i/D_i^2\)，新根点差为 \(C\mu_i\)，各帽角来自真实 \(c_{\rm ctrl},g\)，故 \(\sum_{s\le4D_i'}\bar K_s\le C J_i\) 沿用**原值**。中点不用重新补两臂。Jacobian 仍有 WC9 的末行。先把 \(\xi\) 选得能使 IW8 的二阶损失小于 \(L/4\)，再按上节选两小常数，保证与两个 Jacobian 合计小于 \(L/2\)。IW9–10、SKT35 与 SKT4–5 给 WC3。原词截断仅在合计之后做一次，非负和不超过一。

WC2 与 AJ1 可逐配对择优，在同一横槽中只选一种构造。两套固定好集取交，仍按 IW9–10 用总次概率一次 Cauchy。此处 \(H\) 表描述预算，与热迹或概率核无关。

## 5　允许大量随机选址

现只假定选中的那一套满足 WC1，不预先限制候选数。补足 \(\Lambda\) 空值，以 \(P\Lambda\) 为基准。令 \(\mathcal R\) 是该圆的全部原面弦平方表，只须包括所有候选会用到的部分。设 \(\mathcal F\) 是给定控制和表值选出的几何，允许含无效空表。令
\[
 I_{\rm sel}=I_{P\Lambda}(\mathcal F;\mathcal R).
\]
每套有 WC1，故在两边缘的独立积下，WC7 的第二个界失效概率至多 \(\exp(-c_p HL)\)，\(C_p\) 可为此加大。二元 KL 和 IA2 给 WC3 的额外误差
\[
                  C\sqrt{\frac{I_{\rm sel}+\log 2}{c_p H L}}.     \tag{WC11}
\]
实际只对单端求和，每端分别用同一个 \(P\Lambda\)。中心翻号保持面弦平方且不改控制。两端的选址一致。判别事件用同一张真实面价表，未改成按盒独立的样本。若只能估计给定场的编码成本，也可按 \(-\log\) 参考码概率截断，在 \(P\Lambda\) 下付被舍弃的概率平方根。

理由是 WC7 第二条只用在通过 IA2 后的两端测试。中点不作数据依赖的开核删失。对全部单盒用共同的 \(k^{O(1)}\) 并界，定义 \(\Omega\) 为所有允许单盒的槽内面价小于 \(C_p\)。由 WC5 中的平方和，WC10 仍成立。于是 SKT35 保留原顺序。这个步骤避免在 SKT35 的算子范数里代入一张事后选出的表。

特别地，若 \(\ell E=o(1)\)、\(I_{\rm sel}=O(L)\)，且所选套满足 WC1 于某固定 \(H_0\)，取 \(H\to\infty\) 足够慢即得 \(o(1)\) 的两词替代。WC1 在增大 \(H\) 时单调变宽。可以取确定的截断包络，若只在 \(P\Lambda\) 概率下有 \(\ell E=o(1)\)，先按量化分位选择包络，舍弃部分由 IA2 付平方根。这里的 \(I_{\rm sel}\) 计几何和面价之间的互信息，既不计完整 \(g\) 与场的互信息，也不将一次筛查解释为整段真实物理时间的遗忘。

## 6　盒数、体积和信息的不同限制

取 \(H\) 为盒数时，每盒的独立位置数为 \(k^{O(1)}\)，故任意选择给 WC3。若每套 \(\sum_i n_i^4\le C_0 L\)，且仅在 \(k^{O(1)}\) 套间选择，则取 \(H=1\)，无需在 WC2 中再付盒数。也可取候选为一个更密的预置容器，允许表值在容器中任意稀疏。每个核心要与同套其它核心保有空环，\(c_{\rm ctrl}\) 仍不许读接缝本身。

若 \(\ell E\) 只有一个小的固定上端，\(I_{\rm sel}=O(L)\) 单独不给 WC11 消失。对任意增长盒数、逐盒在全格独立后选时，仍未从无条件总能量 \(c/\ell\) 推出 WC3。也没有去掉层距要求。
