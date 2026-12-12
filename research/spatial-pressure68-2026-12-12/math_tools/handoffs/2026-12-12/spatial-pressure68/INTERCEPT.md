# 把常值方向的熵从任意一条长轴的首值里扣掉

在 [ASPECT](ASPECT.md) 的固定 \(A\) 与限序下，\(\Delta\) 为四维周期标量正格 Laplace，\(\det'\) 略去唯一零模。定义
\[
 f_\beta=3a_G-\tfrac{3d}2\log\beta-dI_\infty+c_G^{(1)}/\beta,\qquad
 H_\beta=(d/2+\dim Z(\mathfrak g))\log\beta+u_G\log\log\beta ,
\]
\[
 \mathcal D=Nf_\beta-d(\log\det'\Delta-N I_\infty)
                                  +\tfrac d2\log N .
\]
\(u_G\) 是李代数中 \(\mathfrak{su}(2)\) 简单因子的个数。用 \(F=\log Z^{\rm raw}\)。以任一轴 \(x\) 作时间，真空归一热迹记为 \(S_x(l_x)=F-l_x\log\lambda_{0,x}\)。本页独立证明
\[
 \boxed{
 F=\mathcal D+H_\beta+O_G(\log(2A))+o_A(1),\qquad
 S_x(l_x)\ge H_\beta-O_G(\log(2A))-o_A(1).}                         \tag{B1}
\]
误差先固定 \(A\) 取格极限，两个 \(O_G\) 常数均不依 \(A\)。第二式是截距下端，涉及所有平坦图，包括在总配分里只占 \(o(1)\) 的图。仅从碰撞熵不能直接得到。

## 1　热核支配保留行列式的形状项

沿用 [ASPECT (A2)](ASPECT.md) 的 \(a,b,k\)。将 \(\Delta_b=G_b^*G_b\) 也定义在全部顶点上。完整协变热核取迹满足
\(\operatorname{Tr} e^{-s\Delta_b}\le d\operatorname{Tr}e^{-s\Delta}\)。
展开 \(e^{-8s}\exp[s(8I-\Delta_b)]\)，每一闭路的平行移动是正交矩阵，实迹至多 \(d\)。此式保留了所有绕圈。令 \(W\) 是除 \(k\) 个常值颜色以外的顶点空间，直接按特征值积分，
\[
 \log\det_W\Delta_b-d\log\det'\Delta
 =\int_0^\infty\!
 \left[(d-k)e^{-s}+d\operatorname{Tr}e^{-s\Delta}
                         -d-\operatorname{Tr}_W e^{-s\Delta_b}\right]\frac{ds}s .
\]
在 \(s\le m^2\)，低模 \(k\) 项之和至少 \(k-C s/m^2\)，故积分下端 \(-2(d-k)\log m-O(1)\)。在 \(m^2\le s\le (Am)^2\) 被积方括号至少 \(-d\)。再往后，以 (A3) 和非零角隙，\(\operatorname{Tr}_W e^{-s\Delta_b}\le C\exp[-c s/(Am)^2]\)，由四个平移整数格高斯和即得。因此
\[
      -\log\det_W\Delta_b\le
        -d\log\det'\Delta+2(d-k)\log m+C\log(2A).                \tag{B2}
\]

对平凡图 \(a_i=1\) 另取 \(|B_i|\le cA^{-C_0}\)。当 \(C_0\) 足够大时，
\[
 |\log\det_W\Delta_b-d\log\det'\Delta|
                            \le C+C_A N f_b^2\log(2m).             \tag{B3}
\]
确实[非交换移位](../current-audit67/DET.md)中的一至四阶导数和，截球半径改成 \(c/(Am)\)，由积分和四个网格 Fourier 误差得 \(C A^C m^j\)。五阶余项以 \(\sum_{p\ne0}\kappa^{-5}\le C(Am)^5\) 计。各阶均乘至少一次 \(m\max|b_i|\)，可由 \(C_0\) 吸收。非交换的四阶差留作式中末项。平凡图可把半径与高模截断半径另作选择，保证真实规范密度与辅助密度之比在 \(1/2,2\) 之间。下端只需 \(\beta Q(B)\) 有界的范围，故 \(m^2 f_b<\epsilon_A\) 在固定 \(A\) 时最终自动满足。

## 2　高低相乘

在每张图上用 [DET §1](../current-audit67/DET.md) 的算子比较。按 (A3)–(A4)，误差
\(O_A(N f_b/m+N f_b^2\log(2m))\)
可由 \(\beta N f_b^2/8+o_A(1)\) 吸收。这里用到 \(N/(\beta m^2)=o_A(1)\)。[MASS](../current-audit67/MASS.md) 的系数误差 \(O_A(m^{-2})\) 和 [TRIAL](TRIAL.md) 的对数余项 \(O_A(N/\beta^2)\) 在总量中也为 \(o_A(1)\)。这些高模估计向固定 \(A\) 的延伸用 (A3)–(A4)。具体地，大于 \(C_a/m\) 的频率沿用二进符号界，更小的块逐项计算，\(\kappa^{-j}\le C_A m^j\)，归一求和除以 \(N\ge m^4\)。[MASS](../current-audit67/MASS.md) 中背景一阶展开的余量在低块用原值、零阶及一阶项之和估计，所需同阶界成立。Taylor 到二阶以上若用中间参数，沿 [ASPECT §1](ASPECT.md) 中的直线估计。高模截断选 \(\epsilon'_A\) 后，\(\tau m\to0\) 保证高模试分布满足内含条件。这些误差均无需对 \(A\) 一致。

按 [LOW (F3)](../current-audit67/LOW.md) 计商体积。\(db\) 是常值数组的正交体积，改用 \(B_i=l_i b_i\) 有 \(N^{-k/2}db=N^{k/2}dB\)。由 (B2)，
\(m^{2(d-k)}N^{k/2}\le N^{d/2}\)。任意真实规范不变事件 \(\mathcal O\) 在此图内的未归一积分上端是
\[
   C A^C e^{\mathcal D}\beta^{3k/2}
       \int_{|B_i|\le d_a}
          e^{-c A^{-4}\beta Q(B)}
                         \mu_b(\mathcal O)\,dB,\qquad
             Q(B)=\sum_{i<j}|[B_i,B_j]|^2 .                        \tag{B4}
\]
系数用 \(N f_b^2\ge c A^{-4} Q(B)\)。\(\mu_b\) 为 (A2) 上的辅助高模条件律，出域的积分项取零。式中常数已吸收固定 \(A\) 下最终小于 1 的对数误差。按[零模积分的分层](../current-audit67/ZERO.md)，取 \(\mathcal O\) 为全空间时 \(\beta^{3k/2}\) 乘低模积分至多 \(C A^C e^{H_\beta}\)。可把其中的 \(\beta\) 换成 \(c A^{-4}\beta\) 直接看出，外面只多一项 \(C A^{6k}\)。由 (A5) 余下概率趋零，得 (B1) 的配分上端。

平凡图用 (B3) 和 [LOW §2](../current-audit67/LOW.md) 单射区作下端。离散 Sobolev 常数至多 \(C A^C\)，可将低模半径选成 \(c A^{-C_0}\)，另缩小高模半径。只积分 \(|B_i|\le c A^{-C_0}\)、\(\beta Q(B)\le c A^{-4}\) 的部分，使 \(\beta N f_b^2\le C\)。在单位球上 \(\beta Q(B)\le1\) 的体积乘 \(\beta^{3d/2}\) 至少 \(c e^{H_\beta}\)，见 [ZERO](../current-audit67/ZERO.md) 的下端构造。把所有 \(B\) 同比缩小 \(c A^{-C_0}\)，只损失 \(c'A^{-4d C_0}\)。因此 (B1) 的配分下端亦成立。


## 3　同一张空间片的读数

将第 \(x\) 轴留作时间。\(Y(t)\) 取[三根绕圈的共同根读数](../current-audit67/READ.md)，\(A_b\) 为另外三向 \(e^{l_i b_i} a_i\) 的同时共轭类。对任意固定 \(p\ge2\)，
\[
       \|d_Q(Y(t),A_b)\|_{L^p(\mu_b)}
                         \le C_p A^{C_p}(\tau+m^2 f_b).            \tag{B5}
\]
为说明常数，先对每条路径使用原 (K5)。总长度 \(O_A(m)\)，二阶余量 \(C_{A,p}\tau^2m=o_A(\tau)\)。零阶的根路交换至多 \(C A^2 m^2 f_b\)。根路一阶项取均值给同一个共轭，剩余误差
\(C_{A,p}(\tau\sqrt m\,m^2 f_b+\tau^2m)=o_A(m^2 f_b+\tau)\)，见原 (K6)。余下的绕圈一阶项是同一张片的线性式，每根边有至多 \(C\tau Am/W_s\) 的系数，\(W_s=N/l_x\) 为空间体积。由 (A4) 在片上压缩的协方差上端
\[
 \sup_{p_s}\, l_x^{-1}
     \sum_{p_x:\ (p_s,p_x)\ne0} C A^2 \kappa(p_s,p_x)^{-2}
                                             \le C A^C m .
\]
切片线性式有零均值，固定 \(p\) 的强凸矩估计连同 \(W_s\ge m^3\) 即得 (B5)。

从 (B4) 除以配分下端，在低模部分使用[空间共轭管体积](../current-audit67/TUBE.md)。因指数常数降至 \(c A^{-4}\)，其 \(\tau\) 变成 \(A^2\tau\)，管半径 \(\rho\ge\tau\) 可随之放大到 \(A^2\rho\)，所得费用只多 \(A^{6k}\)。在 (B4) 推导中先保留一半 \(e^{-c\beta N f_b^2}\)，再以另一半取得 (B4) 的低模上端。将 (B5) 的 \(m^2 f_b/\tau\) 次幂吸收进半份低模指数，只用 \(N\ge m^4\)。令 \(Y=Y(0),\,Y'=Y(l_x/2)\)，以 (A5) 中 \(D>2\gamma_G+10\)，\(\gamma_G=d/2+\dim Z(\mathfrak g)\)。对任意定点 \(Y_*\) 和 \(s\ge1\)，有
\[
 P\{d_Q(Y,Y_*)\le2s\tau,\ d_Q(Y,Y')>s\tau\}
  \le C_A\beta^{-D}+ C_p A^{C_p} e^{-H_\beta}s^{3d-p}.
\]
\(s=1\) 时可去掉第二个条件。证明按[热圆联合小球](../current-audit67/BUDGET.md) 中的 \(d_Q(A_b,Y_*)/\tau\) 分壳，取 \(p>3d+4\)。对每个二进 \(s\) 的非负核取行 Cauchy，再加范数，得
\[
 \big\|T_0^{l_x/2}/\sqrt{\operatorname{Tr}T_0^{l_x}}\big\|
                \le C A^C e^{-H_\beta/2}
                         +C_A\log(2+\beta)\,\beta^{-D/2}.
\]
核的点态平方正是两张原片的联合 Haar 密度。取负二倍对数即 (B1) 下端。这一步没有将非中心背景的小概率直接当作可忽略的算子范数。

