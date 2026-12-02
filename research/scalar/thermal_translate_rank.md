# 用空间平移的态数检验物理质量隙

本篇给出单个局域探针的界、原热圆上的可和空间衰减，以及用两个长度的基本面积分读取热熵的方法。随后让多个探针的位置独立变化，可将下文的 \(b<3/2\) 推广到任意有限 \(b\)，并将式 (4) 的下界提高到无穷。[多探针的完整推导](thermal_multicluster_rank.md)

设 \(P\) 为原四维各向同性 \(SU(2)\) Wilson 立方体的物理边长，\(\ell>0\) 为参考长度，\(L=1+P/\ell\)。对于同一空间、同一裸作用的辅助时间圆 \(t=an\)，记
\[
 L_0(n)=\operatorname{Tr}_0 e^{-anH},\qquad
 u_0(n)=\frac{\operatorname{Tr}_0 e^{-2anH}}{L_0(n)^2},\qquad
 H=-a^{-1}\log(T/\lambda_0).
\]
每个 \(P\) 先沿原构造选定的格距提取，随后沿原体积提取令 \(P\to\infty\)。以下条件也可以在仍选出同一个极限的进一步子列上核验。

**对数时间圆的门槛。** 令 \(an\to t_P=C\ell\log L\)，其中 \(C>0\)。若某个 \(b<3/2\) 满足
\[
 \limsup_{P\to\infty}\limsup_{a\to0}
       \frac{\log L_0(n)}{\log L}\le b ,
 \qquad\text{则}\qquad
       \Delta_{\rm phase}\ge\frac{3-2b}{C\ell}.                       \tag{1}
\]
可把左边的 \(\log L_0(n)\) 换成可由两个正扭曲迹读取的 \(-\log u_0(n)\)，因为 \(u_0(n)\le1/L_0(n)\)。特别地，中性热纯度有任意正常数下界就给 \(3/(C\ell)\)。即便纯度下降，只要 \(-\log u_0(n)=o(\log L)\)，仍给同一阈值。结论针对原提取的局域场 Hilbert 空间，容许有限空间的最低若干能级持续变软。以前的短圆热纯度速率还可以给有限空间第一激发的下界。[中性正热迹](local_flux_purity.md) · [有限空间的纯度速率判据](opposite_slice_purity.md#用对数长度的时间圆启动迭代)

平移秩计数本身对规范群只用原立方体的正转移、可沿各轴反射的统一分离矩以及所选相的协变性。对具有同样构造的其他紧连通单群 \(G\)，在三个空间方向平均有限中心 \(\Gamma=Z(G)^3\) 仍给正的扭曲积分，于是 \(\operatorname{Tr}e^{-anH}\le|\Gamma| L_0(n)\)。常数不影响任何空间体积指数。中心平凡时 \(L_0\) 就是完整归一热迹。(1) 与下面的非平凡性推论在这些假设下逐群适用。[工作组评估的规范群和连续构造范围](https://github.com/yang-mills-group/YM)

## 原热圆上可放进多少个局域场词

取正时间小盒内由有限个严格时间分离的物理插入组成的一个词 \(F\)，也可取固定有限线性组合。在空间三个方向各作两次物理平移差，固定步长 \(h_0>0\)，在细格取 \(b_a\) 步使 \(a b_a\to h_0\)，得到
\[
 F^\nabla=\prod_{i=1}^3(1-\tau_{b_a e_i})^2F .
\]
它仍在固定物理时空盒内。以 \(B_x\) 表示其平移至 \(x\) 时在原时间方向的带核，带宽 \(d_B\) 给所有项相同的两端。对固定的正物理分离 \(\sigma\)，取 \(ah\to\sigma\)，定义 Hilbert–Schmidt 向量
\[
 V_x=Z_N^{-1/2}T^{h/2}B_xT^{(N-2d_B-h)/2},
       \qquad N=P/a,\quad Z_N=\operatorname{Tr}T^N .
\]
其 Gram 矩阵 \(G_{xy}\) 是原立方体中两份真实格点词的反射配对，一份共轭反射、一份向未来平移。取随 \(P\) 增长的空间平移网格，每轴在长 \(P/3\) 的区间内按固定正物理间距取点并取整，网格大小 \(M_P\asymp L^3\)。则
\[
 |G_{xy}|\le K_{F,\sigma,h_0}(1+|x-y|_{\rm phys}/\ell)^{-4},
 \qquad \|G\|_{\rm op}\le K'_{F,\sigma,h_0}.                         \tag{2}
\]
常数与体积和充分小的格距无关。下面的证明在原热圆上给这个界，无需预先知道长距聚类的速度或有限空间真空的权重。

取 \(|x-y|\) 最大的一轴作欧氏时间。沿另两轴的平移差展开为有限项，把原时间的反射与平移写入两个局域带词 \(A,B\)。按这条空间轴给两词补到相同带宽 \(d_s=O(a^{-1})\)。两空弧长 \(u,v\)，\(u+v=N-2d_s\)，当物理距离大于词宽的若干倍时，\(R=\min(u,v)\) 与 \(|x-y|_{\rm phys}/a\) 同阶。以 \(\lambda_k\) 表示这条轴上正转移的本征值，两词配对是 \(\sum_{kl}\lambda_l^u\lambda_k^v A_{kl} B_{lk}/Z_N\)。转移的规范投影零空间在正弧长处没有贡献。沿该轴两端的二阶差给每项的绝对值另乘
\[
       (2|\sinh(b_a z/2)|)^4,\qquad z=\log(\lambda_l/\lambda_k).
\]
置 \(v_*=\lfloor R/2\rfloor\)。当 \(R\ge 16b_a+4\)，上式至多为 \(K(b_a/R)^4(e^{v_* z}+e^{-v_* z})\)。确实 \(2|\sinh(b_a z/2)|\le b_a|z|e^{b_a|z|/2}\)，而 \(\sup_{r\ge0}r^4e^{-r/4}<\infty\)。两个指数分别把空弧改成 \(u\pm v_*,v\mp v_*\)。每一项取绝对值后，对矩阵元应用 Cauchy–Schwarz，剩下两份正反射 Gram 的几何平均。每份都形如
\[
       J_A(r)=Z_N^{-1}\sum_{kl}\lambda_l^r\lambda_k^{N-2d_s-r}|A_{kl}|^2
\]
或以 \(B^*\) 代替 \(A\)。每个 \(J\) 在空弧上对数凸，故当两弧均大于一个固定正物理间隔 \(ar_0\) 时，只需取 \(J(r_0)\)、\(J(N-2d_s-r_0)\) 两个端点的较大值。两者均是该词及其空间反射的一次固定分离配对，在相反方向补相同的缓冲即可。词的任意共同横向平移于此消去。原构造的逐配置反射和全周期分离矩给两端点一致的有限上界。较小空间距离直接用原时间上的 \(|G_{xy}|\le\sqrt{G_{xx}G_{yy}}\)，固定时间分离保证右端有界。对三维平移网格求行和，\(\sum_{r\ge1}r^2/(1+r)^4<\infty\)，证明 (2)。这里未使用重整化场在等点处的普通平方矩。[格点词在任意坐标反射下的实现](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L14-L17) · [原家族上任意固定分离处的矩界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)

## 把真实热端和中间态同时计数

写 \(N_{a,P}(E)=\operatorname{rank}{\bf1}_{[0,E]}(H)\)，计入所有中心通量。各扭曲的原 Wilson 积分为正，故 \(\operatorname{Tr}e^{-anH}\le8 L_0(n)\)。若 \(\log L_0(n)\le (b+o(1))\log L\)，对每个固定 \(E\) 就有
\[
 N_{a,P}(E)\le8L^{b+o(1)}e^{anE}.
\]
选 \(\eta_P=P^{-1/2}\)（采用固定物理单位），则 \(P\eta_P\gg\log L,\ t_P\eta_P=o(1)\)。在真正的 \(P\) 热圆上
\[
 \Pr_P(H>\eta_P)\le8L_0(n)\exp[-(P-an)\eta_P]\longrightarrow0 .
\]
若 \(an\) 按最近偶数取值，上式右边仍是同一个原空间和真空能量。渐近等式中出现的 \(o(1)\) 可在先后极限里以任意固定小余量处理。

在 Hilbert–Schmidt 空间用正交投影 \(Q V={\bf1}_{[0,E]}(H)V{\bf1}_{[0,\eta_P]}(H)\)。它秩至多 \(N_{a,P}(E)N_{a,P}(\eta_P)\)。\(Q\) 与移位的酉共轭对易，故 \(\|QV_x\|\) 对所有 \(x\) 相等。由 (2)，
\[
 \|QV_0\|_{\rm HS}^2
    =M_P^{-1}\sum_x\|QV_x\|_{\rm HS}^2
    \le\frac{K'}{M_P}N_{a,P}(E)N_{a,P}(\eta_P)
    \le O_F(L^{\,2b+C\ell E-3+o(1)}).                                \tag{3}
\]
第一项秩计数对应传播中的态，第二项对应发出场词的热态。只要 \(2b+C\ell E<3\)，整个低端到低端的局域配对便消失，包含趋零劈裂和相同能级的矩阵元。

若另有动量数据，可以只数实际出现的粗空间动量差。选原排程中某一固定粗级的物理步长，把 (2) 的平移网格取为三维完整周期子群 \(\Gamma_s\)（在每个细级都是整数步），环面距离取最短距离。此时 (2) 同样适用，各轴弧长在最远处约为半个周期。每个离散 Fourier 字符在归一单个向量 \(V_0\) 中的平方权均至多为 \(K'/|\Gamma_s|\)，这里的向量归一沿用 \(Z_N^{-1/2}\)。理由是 \(\left\||\Gamma_s|^{-1}\sum_xe^{-ikx}V_x\right\|^2\) 由 (2) 的行和除以 \(|\Gamma_s|\) 控制。投影 \(Q\) 只能减少每个字符的权重。如果热端与内态的动量差只落在 \(o(|\Gamma_s|)\) 个字符上，其局域贡献也消失，对每个字符内部的重数没有限制。[原排程与单动量投影](neutral_momentum_transfer.md)

热端 \(>\eta_P\) 的其余配对也消失。在双词两端各补固定正物理空带，利用同一个 \(P\) 圆上的四词 Cauchy–Schwarz 界，它们的总和至多为 \(\Pr_P(H>\eta_P)^{1/2}\) 乘一次分离的四词矩平方根。对其余项，热端 \(\le\eta_P\)，中间能量 \(>E\)，把物理空时距从 \(\sigma\) 增到 \(\sigma'\) 使每项至多乘 \(e^{-(E-\eta_P)a(h'-h)}\)。先对每个固定 \(0<\sigma<\sigma'\) 取原两次极限，即得滤波词的混合正谱配对满足 \(G(\sigma')\le e^{-E(\sigma'-\sigma)}G(\sigma)\)。逐相连续性和相测度的满支撑把正能空窗传到每个相。所用四份词在原始均匀 Wilson 家族上读取。[热端投影与分离四词的不等式](thermal_purity_transfer.md#只用同一物理立方体的分离场) · [混合表到指定相](phase_support.md)

空间平移差在非真空空间有稠密值域。其乘子为 \(\prod_i(1-e^{ih_0p_i})^2\)，零集落在可数张空间动量仿射平面。每个相的非零能动量联合谱对单张此类平面赋零投影。证明可对一小团 Lorentz 变换取 Haar 平均。对前锥中任意非零 \(p\)，\(\Lambda\mapsto{\rm spatial}(\Lambda p)\) 的微分满秩，因为三个无穷小 boost 在 \(\Lambda p\) 处的空间导数是 \((\Lambda p)^0 I_3\)。故任一空间零测集的原像在 Lorentz 群上局部为零测。谱协变和 Fubini 给该投影作用于 \(U(\Lambda)\psi\) 的范数平方的光滑群平均为零，强连续性把结论传到恒等元。结合正时间小盒场词的逐相稠密性，滤波词覆盖全部非真空空间。令 \(E\) 趋近 (1) 的右端便得结论，质量零光锥上的正能态也在这一论证的范围内。[谱锥及每个相的 Wightman 表示](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L63-L81) · [正时小盒词的稠密性](local_word_density.md)

## 原四维弱裸耦合上一个无条件的长时后果

同一证明也适用于 \(t_P=o(\ell\log L)\)，例如 \(t_P=\ell\sqrt{\log L}\)。在这些时间圆上，原指定相的非平凡性迫使
\[
 \liminf_{P\to\infty}\liminf_{a\to0}
       \frac{\log L_0(n)}{\log L}\ge\frac32,\qquad
 \liminf_{P\to\infty}\liminf_{a\to0}
       \frac{-\log u_0(n)}{\log L}\ge\frac32 .                        \tag{4}
\]
格距的下极限限于实现所选固定体积场表的细格子列。若 (4) 第一项失败，可再取仍保留所选场极限的体积和细格子列，使 \(\log L_0(n)/\log L\le3/2-\epsilon\)。这时 (3) 的 \(e^{t_P E}\) 对每个固定 \(E\) 都只贡献 \(L^{o(1)}\)。同一热端尾界使任意有限正能窗均无谱，矛盾于真实应力迹已有的非零连通短距两点。第二项由 \(u_0\le1/L_0\) 得到。因此即使时间以物理单位趋于无穷，只要其增长慢于对数空间尺度，中性热纯度仍至多为 \(L^{-3/2+o(1)}\)（按上面的先后极限解释）。此结论适用于原同时取连续极限的轨迹。[指定相应力迹的非平凡短距两点](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/TraceBridge.lean#L24-L40)

这个障碍也能在真正的两端墙上读到。记 \(\alpha_{SW}\) 为两端墙的联合律与积边缘的 Hellinger 亲和度 \(\int\sqrt{d\mu\,d\nu}\)，\(\alpha_{XZ}\) 是对应两张完整切片的亲和度。真空 Schmidt 权和双端独立重抽给
\[
 e^{-I(S;W)/2}\le\alpha_{SW}\le\alpha_{XZ}+o_P(1)
                            \le L_0(n)^{-1/2}+o_P(1).
\]
中间的误差只在固定 \(P\) 令 \(a\to0\) 时使用。两条薄带要能放进所选圆内，特别地可取 \(t_P=\ell\sqrt{\log L}\)。由 (4)，在这样的慢时间尺度，\(\liminf_P\liminf_a I(S;W)/\log L\ge3/2\)。若给定等先验概率来判断一次墙读数来自真配对还是两个独立边缘，最小误判率为 \((1-\mathrm{TV})/2\le\alpha_{SW}/2\)，从而至多 \(L^{-3/4+o(1)}\)。双链估计 \(1-\alpha_{SW}\le49 D_n\) 还给出 \(\liminf_P\liminf_a D_n\ge1/49\)，对任意确定读序成立。这里随体积增长的完整墙保留可辨认的共同信息。[切片的最大乘积重叠](opposite_slice_purity.md) · [双墙的实际概率与双链估计](neutral_wall_transfer.md#两侧都只逐块读取墙)

在 \(t=C\ell\log L\) 上，若两端墙亲和度的格距下极限至少为 \(L^{-b/2+o(1)}\)，便满足 (1) 的输入。若 \(\limsup_{a\to0}D_n\le d_*<1/49\) 沿所选体积成立，亲和度至少为 \(1-49d_*\)，即得 \(b=0\)。也可以直接证明完整墙互信息增长慢于 \((3/2-\epsilon)\log L\)。达到这些对数长圆上的上界仍是原理论的动力学问题。[整个墙成本的时间迭代](wall_entropy_iteration.md)

还可以从已构造的相中给出一个有物理单位的对照时间。取其应力迹的中心化正反射两点 \(G_i(\sigma)>0\)，固定 \(0<\sigma_1<\sigma_2\)，记 \(M_i=\log[G_i(\sigma_1)/G_i(\sigma_2)]/(\sigma_2-\sigma_1)\)。非平凡正能谱给 \(0<M_i<\infty\)，谱积分给 \(\Delta_i\le M_i\)。对 (1) 取逆否并允许进一步提取，得到
\[
 \liminf_P\liminf_a \frac{-\log u_0(n)}{\log L}
  \ \ge\ \liminf_P\liminf_a \frac{\log L_0(n)}{\log L}
  \ \ge\ \max\{0,(3-C\ell M_i)/2\}.
\]
例如选 \(t_P=M_i^{-1}\log L\)，右端为 1。这里使用已有相的两个有限距离读数，无需知道其真实质量隙。随后的多探针计数在这个具体时间尺度上排除了所有有限的熵增长系数。[原构造的应力迹与物理谱](phase_ir_transfer.md) · [多探针的逆向估计](thermal_multicluster_rank.md#真正在弱裸耦合的长时圆上排除了什么)

## 直接从原格的基本面读出待证上界

在耦合 \(v\)、同一个有限空间格上记 \(\bar p_n(v)\) 为中性扭曲平均路径律下全部 \(6nV_s\) 张基本面的半迹均值，接缝上的面计入其中心符号，\(V_s=(P/a)^3\)。沿积分改变 \(v\) 时固定两个圆的全部格点数。直接对正的 Wilson 积分求导给
\[
 -\log u_0(n)=12nV_s\int_0^\beta
                  \big[\bar p_n(v)-\bar p_{2n}(v)\big]\,dv .          \tag{5}
\]
在 \(v=0\) 两个归一 Haar 积分都为 1。每面加法常数及所有共同的每步归一化在此差中消去。因而在目标时间长度上，只需给 (5) 整个带符号积分一个小于 \((3/2-\epsilon)\log L\) 的上界。两圆之差的符号可以随中间耦合变动，证明不要求逐点非负。原四维 \(SU(2)\) 热压已有积分法数值研究，电通量投影也有有限格数值研究。这里的门槛还要求同一空间、低温、原先后极限里的误差控制。[Caselle、Nada 与 Panero 的四维热压计算](https://arxiv.org/abs/1505.01106) · [de Forcrand 与 von Smekal 的电通量投影](https://arxiv.org/abs/hep-lat/0107018)

自由相对论标量提供一个临界尺度的校验。质量 \(m>0\) 的三维周期盒上，\(t=C\ell\log L\) 时 \(\log\operatorname{Tr}e^{-tH}\sim P^3(m/(2\pi t))^{3/2}e^{-mt}\)。这是对低动量色散作 Laplace 估计，网格间隔 \(2\pi/P\) 小于 \(t^{-1/2}\)，其余 Bose 展开项再付 \(e^{-mt}\)。当 \(mC\ell=3\)，纯度误差在对数尺度上消失，(1) 恰给 \(m\)。再附加一个不与任何局域场耦合的二态自由度，其能量为 \(0,1/P\)，则有限盒最低激发趋零，短圆纯度趋于 \(1/2\)，由这些场重构的相仍有同一能隙 \(m\)。附带计算另以正空间转移检查有限圆混合差的界与 Gram 秩预算。[复算](thermal_translate_rank.py)
