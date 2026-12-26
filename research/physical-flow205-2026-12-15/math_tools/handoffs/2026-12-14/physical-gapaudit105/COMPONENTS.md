# 允许非连通时怎样保证每个中心类都有一个低根

沿 [GAP](GAP.md) 的 \(C,\Gamma,p,\mathcal F,\nu_G,m\)，写
\[
          \mathcal L=(Z(G)\cap G^\circ)^3 .
\]
设 \(\mathcal L\) 在 \(\mathcal F\to\Gamma^3/\Gamma\) 的每个非空纤维上传递。该有限条件特别涵盖
\[
      Z(G^\circ)\subset Z(G),\qquad
      G=G^\circ C,\qquad\text{或}\qquad \dim\mathfrak g=3
\]
中的任意一种。第二种蕴含第一种。第三种时，李括号在三维颜色正交基上是向量积乘常数，伴随像在 \(SO(3)\) 中且单位分支已满整个 \(SO(3)\)，故 \(G=G^\circ C\)。第一种蕴含传递性，是因为像共轭后可首先在 \(G\) 中同时共轭，使两代表逐个投影相同，各自的差属于 \(Z(G^\circ)\)。

对每个固定有理空间倍率，沿用本目录的原输入。若 \(m<\nu_G\) 且上述传递性成立，则有
\[
  \boxed{\quad
       e^{-C'\sqrt H}\le u E_{m+1}(u\mathbf a)\le
             u E_{\nu_G}(u\mathbf a)\le e^{-c'\sqrt H} .
        \quad}                                                     \tag{47}
\]
例如 \((SU(2)\times Q_8)/\langle(-1,-1)\rangle\) 上，\(m=22,\nu_G=92\)。故第 23 至第 92 根满足 (47)。\(m=\nu_G\) 时按 [COUNT](../physical-irfork105/COUNT.md)，整个最初的 \(\nu_G\) 根已在物理极限精确为零。

## 1　测量量与群作用

在 [EIGHT](EIGHT.md) 中把 (24) 读数改为以下有限向量。对 \(f\in\mathcal F\) 记其有限同时共轭轨道为 \(\mathscr O_f\)，置
\[
        \Phi_f(\mathbf h)
          =\prod_{z\in\mathscr O_f}\left(\sum_{i\le3}
                                          q(z_i^{-1}h_i)^2\right).
\]
它是光滑的同时共轭不变量，恰在该轨道上取零。各 \(f\) 的向量值互不相同，\(\mathcal L\) 只置换坐标。将这一读数在每个空间点的有序三轴圈上求值再按空间平均。相邻两个片的读数差仍至多 \(Cn^{-2}\sum q_f\)，沿时间根边同时搬运三个圈再逐面望远镜即可。高斯小图中的每条边系数仍由 \(Cn/S\) 控制，故 (39) 不变。若 \(N_*\) 出现而三条伴随圈都趋于一，则由紧性、近交换性及 \(C\) 有限，子列极限是某个 \(f\in\mathcal F\)，与小开球的补集矛盾。故 (38) 保持严格范数损失。于是 (37)、(34)–(36)、[ELECTRIC (45)](ELECTRIC.md) 全部成立，有限群作用现在取 \(\mathcal L\) 并按各自轨道置换。

## 2　一个固定标签只容一个极近的根

令 \(S_f=Q-\sum_{g\ne f}R_g=R_f+R_*\)。对任意 \(\eta>0\)，充分大的 \(H\) 后，\(S_f\) 在 \([1-e^{-\eta\sqrt H},1]\) 内至多有一根。这个断言不需要传递性。

反设有两根。若首根重数大于一，仍可取实正交本征向量，其中第一根向量非负，另一根向量可取同时有正负部。实际原核在相应读数事件下有严格正的积分核，因为末层噪声有严格正密度，\(S_f\) 至少保留一份非空开域。也可直接按 ALL §1 取 \(q=2\) 个球帽。令 \(\delta=e^{-\eta\sqrt H}\)。有两个支集不交的非负单位试函数 \(v_i\)，
\[
   \langle v_i,(I-S_f)v_i\rangle\le C\delta,\qquad
   \langle v_i,(I-Q^4)v_i\rangle\le 4 C\delta,\qquad
   \sum_{g\ne f}\langle v_i,R_gv_i\rangle\le C\delta.
\]
这里的原八段圆半圆 \(Q^4\) 对应 GAP 中的 \(K\)。每段加 \(v_i\) 为端权的开链，中央短弧与直接以 \(v_i\) 加权的短弧相差 \(O(\sqrt\delta)\) 总变差。因此短弧的开链次概率在其它标签上的质量至多 \(C\sqrt\delta\)。

在 [OPEN (59)](../physical-irfork105/OPEN.md) 的证明中，另把任一端观测落入其它标签的贡献用 Cauchy 估掉。乘 \(\sqrt{B_8}\) 后至多 \(C\sqrt{B_8}\,\delta^{1/4}=o(1)\)。取 \(0<\sigma\) 充分小，空间伴随角小于 \(\sigma\) 且不属其它标签的图内样本必须属于 \(f\)。确切地，在 \(C(Y)\le\epsilon\sqrt{K_0\ell}\) 和高斯多项式球内，(24) 的新向量各分量与图中心空间三元组的读数只差 \(O(\sigma)+o(1)\)，由 [GAP (14)](GAP.md) 及逐边展开。故两个试函数的 (15) 都能选到同一个 \(f\) 标签的图。于是 GAP (20) 中第二种步数成立，(21) 给 \(1-\langle v_i,Kv_i\rangle\) 两个上端中的较大者至少为 \(\exp[-C_0\sigma\sqrt H-o_\sigma(\sqrt H)]\)。取 \(C_0\sigma<\eta/2\) 即矛盾。这个证明只在常数选定后取极限。

此外 \(S_f\) 没有接近负一的根。若单位实向量 \(v\) 满足 \(\langle v,S_fv\rangle=-r<0\)，则 \(\langle |v|,S_f|v|\rangle\ge r\)。因 \(Q-S_f\) 逐核非负、\(Q\) 为正半定收缩，
\[
      0\le\langle v,Qv\rangle\le-r+\langle |v|,(Q-S_f)|v|\rangle
                                               \le 1-2r .
\]
故 \(r\le1/2\)。对 \(k=\lceil\sqrt H\rceil\)，\(S_f^{2k}\) 在 \([1-e^{-\eta\sqrt H},1]\) 也至多有一根。

## 3　利用原格 \(m\) 份有限商首根

在原格完整空间片上，用 [R86 COMPONENTS §1](../../2026-12-13/physical-confinement86/COMPONENTS.md) 的单片修补定义可提升的各有限商轨道投影 \(P_\alpha\)。它们支集互不相交，且因 \(\mathcal L\) 的投影为一而与全部 \(U_z,\ z\in\mathcal L\) 交换。对每个固定的 \(H\) 及每个正整数 \(l\)，沿物理极限
\[
        \liminf_{N\to\infty}
           \operatorname{Tr}(P_\alpha Q P_\alpha)^{2l}\ge c_\alpha>0 .
                                                                    \tag{48}
\]
常数不随 \(l\) 变。事实上在 R86 全环面好事件上，所有被读的原片都通过判定且同属空间轨道 \(\alpha\)，当且仅当四维修补的空间部分在该轨道。该好事件外误差对每个固定形状随 \(N\to\infty\) 消失。因 [COUNT (69)–(72)](../physical-irfork105/COUNT.md)，这些记录的原普通概率在极限中至少为 \((h_\Gamma|D_\alpha|)^{-1}\)。乘上 \(\operatorname{Tr}Q^{2l}\ge1\) 即可。若使用子列提取，只须在可数个整数时长上同时提取，或用 [R89 BRANCH](../../2026-12-13/physical-real89/BRANCH.md) 的唯一性。

令 \(M_\alpha=P_\alpha Q P_\alpha\)，则
\[
        \operatorname{Tr}M_\alpha^{2l}
                  \le \|M_\alpha\|^{2l-2}\operatorname{Tr}Q^2 .
\]
固定 \(H\) 时 \(\operatorname{Tr}Q^2\) 有限且对大 \(N\) 一致有界。先送 \(N\to\infty\)，再令 \(l\to\infty\)，得 \(\|M_\alpha\|\to1\)。其非负首向量可在 \(\mathcal L\) 下平均再归一化，仍为首向量且非零。这些 \(m\) 个向量正交，分别对 \(I-Q\) 有趋零的二次型。因 \(I-Q\) 正半定，其在所张空间上的压缩范数不超过这 \(m\) 项之和。因此对每个固定 \(H\)，在 \(\mathcal L\) 不变子空间中 \(Q^{2k}\) 至少有 \(m\) 根随 \(N\to\infty\) 趋于一。可把 \(N\) 取到足够大，使其误差小于指定的 \(e^{-c_1\sqrt H}\)。

## 4　轨道上的块比较

将 ELECTRIC (45) 两侧限于 \(\mathcal L\) 不变量，块行仍交织。故 \(\bigoplus_{f\in\mathcal F}S_f^{2k}\) 在该不变子空间中至少有 \(m\) 个热权不小于 \(1-3e^{-c_1\sqrt H}\)。在每个 \(\mathcal L\) 轨道内，不变向量由一个代表分量唯一确定，代表分量另受稳定子不变限制。取 \(\eta=c_1/2\)，由 §2，每个轨道至多能贡献一份这样的热权。若传递性成立，轨道数恰为 \(m\)，因而每个轨道必须贡献一份。由同轨酉等价，去掉不变限制后全部 \(\nu_G\) 个块都各有一个这样的根。再用 (45) 对全空间，按与 PRODUCTS §5 相同的极小极大原理与原格取限，即得 (47)。

若传递性不成立，这条证明仍给任意两个不同标签的 (34) 以及每个固定标签的极近根至多一重。缺少的是每个 \(\mathcal L\) 轨道的**相同精度**首根下端。例如 \(SU(3)\rtimes C_2\) 由复共轭作用时，\(\mathcal L\) 平凡而有限商同一像内有 14 个三元组共轭类。上述 \(m=1\) 的计数不能迫使 14 个轨道同时提供近一根。对小立方空间，[HIGH](HIGH.md) 与 [FRAMED](FRAMED.md) 另用后段的有序分支标架和对数局部性来处理这类外作用。[SEAMS](SEAMS.md)、[LONG (69)](LONG.md) 用原格各层共享的切口和长圆比较，在每个固定有理矩形上给出同阶上端。还可参照 [另一审计的有限分支比较](../physical-segaudit105/COMPONENTS.md) 的固定逆幂估计。
