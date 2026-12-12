# 把每一个中心缝的 Fourier 系数分别取出

群和度量按 [ORBITS](ORBITS.md)。记 \(h=\beta^{-1/2},\ 4\le L_i\le L=\max_i L_i=h^{-o(1)},\ V=\prod_iL_i,\ \kappa=(h^2/V)^{1/3}\)。令 \(\mathcal Z=Z(G)^3,\ m=|\mathcal Z|\)。中心标签和特征标都用乘法。真实物理转移按 [TRANSFER (1002)](../small-flat71/TRANSFER.md) 后除以真空首值，记为 \(T\)，故真空首值一。特征 \(\chi\) 下首值为 \(e^{-d_\chi}\)，\(d_{\bf 1}=0\)，\(d_\chi=d_{\bar\chi}\)。对 \(\eta\ne1\)，定义
\[
 \begin{split}
 D_\eta&=\Big(\sum_i S_i(\eta_i)^2\Big)^{1/2},\qquad
 r_\eta=-\frac1m\sum_\chi\overline{\chi(\eta)}\,d_\chi,\qquad D_1=0,\\
 d_\chi&=\sum_{\eta\ne1}r_\eta(1-\operatorname{Re}\chi(\eta)).
 \end{split}                                                        \tag{M1}
\]
\(S_i(z)\) 为相应最短直路作用，\(S_i(1)=0\)。后式由 Fourier 反演，\(r_\eta=r_{\eta^{-1}}\) 实。此处不先假设混合方向的 \(r_\eta\) 非负。

原中心缝插入为 \(U_\eta\)。对整数 \(n\ge2\) 取真实概率
\[
 p_n(\eta)=
 \frac{\operatorname{Tr}(U_\eta T^n)}
      {\sum_{\zeta\in\mathcal Z}\operatorname{Tr}(U_\zeta T^n)} .
                                                                    \tag{M2}
\]
各分子是带末缝的非负积分。分母是 \(m\) 倍的平凡特征扇区迹，使用完整 Gauss 平均。置
\(n_0=\lceil h^{-7/4}\rceil,\ \epsilon=h^{3/50},\ \gamma=c L^{-4}\)，常数 \(c>0\) 以下可统一取小。
采用 [第 76 轮 SCHUR (19)–(20)](../spatial-flux76/SCHUR.md) 在井宽 \(h^{1/10}\) 的首返表 \(b_\eta\)。则每个非单位缝分别有
\[
 \boxed{\begin{split}
  0\le b_\eta&\le e^{-(D_\eta-C\epsilon)/h},\\
  |r_\eta-b_\eta|&\le e^{-(D_\eta+\gamma)/h},\\
  |p_n(\eta)-n b_\eta|&\le e^{-(D_\eta+\gamma)/h}
             \quad (n_0\le n\le h^{-C_1}).
 \end{split}}                                                       \tag{M3}
\]
\(C_1>7/4\) 任意预先固定。特别在 \(D_\eta\) 很大的缝上，不能用全局最小作用的二次余项代替这里逐缝的误差。

## 1　真正的严格三角余量

对任一单轴和非单位中心元 \(x,y\)，
\[
 S_i(x)+S_i(y)\ \ge\ S_i(xy)+c/L .
\]
由 [ORBITS (R1)–(R3)](ORBITS.md)，只需核对整数 \(q(x)+q(y)>q(xy)\)，其中 \(q(1)=0\)。先在单连通覆盖上验证。\(A_{N-1}\) 中标签 \(k,l\) 之和不超过 \(N\) 时差为 \(4kl\)，其余为 \(4(N-k)(N-l)\)。\(D_l\) 中非单位三元的两个可能数为 \(4(l-1),l(l-1)\)，后者有两份。两个向量类乘为单位，一个向量类与旋量类相乘给另一旋量类，两个旋量类相乘为单位或向量类。逐项均严格。其他类型的非零 \(q\) 相同。再为商群的 \(x,y\) 选最小提升，它们的积是一份 \(xy\) 的提升，故严格差至少保持一。最后 \(S_i(z)=q(z)J_i\) 中
\(J_i\ge c\sqrt V/L_i^{3/2}\ge c/L\)，且 \(S_i(z)\le C L^2\)，见 [第 76 轮 (C2)](../small-bridge76/CENTRE.md)。

对两个非单位三轴标签 \(\xi,\zeta\)，有
\[
              D_\xi+D_\zeta \ge D_{\xi\zeta}+10\gamma.              \tag{M4}
\]
若支撑不交，左侧与右侧欧氏合长之差至少为 \((2-\sqrt2)\min(D_\xi,D_\zeta)\)。若共用一轴，先把各轴长度向量逐项相加，再与乘积的长度向量比较。该轴至少省 \(c/L\)，故范数平方差至少为 \(c'/L^2\)。两份范数之和至多 \(CL^2\)。最后用欧氏三角不等式即可。取 \(c\) 足够小，任意非单位 \(D_\xi\ge10\gamma\)。同样有
\[
 D_\xi\ge S_i(z)+10\gamma
    \quad\text{若 }\xi_i=z\ne1\text{ 且还有其他非单位分量}.             \tag{M5}
\]

## 2　给首返块独立加复参数

这里详写所用 [SCHUR §1–2](../spatial-flux76/SCHUR.md) 的接口。令井并为 \(A\)，井外为 \(B\)，
\[
 R(t)=T_{AA}+T_{AB}(t-T_{BB})^{-1}T_{BA}.
\]
将各井按中心平移识别到单位井。得到非负核块 \(R_\xi(1)\)，平凡特征压缩 \(R[1]\,(t)=\sum_\xi R_\xi(t)\)，角色压缩 \(R[\chi]\,(t)=\sum_\xi\chi(\xi)R_\xi(t)\)。使用相反 Fourier 约定时全体改取逆，结论不变。令 \(v\) 为 \(R[1]\,(1)\) 的正归一首态，首值为一，余谱至多 \(1-c_0\kappa\)。取
\[
 D_*=1-\langle v,R[1]'(1)v\rangle\ge1,\qquad
 b_\xi=\langle v,R_\xi(1)v\rangle/D_*\quad(\xi\ne1).
\]
由于 \(\|T_{BB}\|\le1-c_0h^{1/5}/V\)，在 \(|t-1|\le h^2\) 的复圆盘内，未标记的逆算子及各固定阶导数范数至多 \(1/h\) 多项式。按正核几何级数，\(|R_\xi(t)f|\le R_\xi(1-h^2)|f|\)。由 (19) 可取固定 \(C_0\) 使
\[
             \|R_\xi(t)\|\le e^{-(D_\xi-C_0\epsilon)/h},
                        \qquad \xi\ne1 .                            \tag{M6}
\]
这里在真实井外间隔内取圆盘，整个实参考区间的 (19) 可用。尺度 \(L=h^{-o(1)}\) 最终满足该式所需 \(L\le h^{-1/50}\)。

给每个非单位 \(\xi\) 加一个独立复参数 \(w_\xi\)，设
\[
 R_w(t)=R[1]\,(t)+\sum_{\xi\ne1}w_\xi R_\xi(t),\qquad
 |w_\xi|\le \exp[(D_\xi-(C_0+1)\epsilon)/h] .
\]
由 (M6)，总扰动范数至多 \(m e^{-\epsilon/h}\)。取 \(Q=I-vv^*\)，令 \(Y=t-R_w(t)\)。在 \(|t-1|\le h^a\)，取固定 \(a>C_1+2\) 足够大，则 \(QYQ\) 在 \(Q\) 空间上可逆且逆范数 \(\le 2/(c_0\kappa)\)。标量 Schur 补
\[
 g(t,w)=\langle v,Yv\rangle-
     \langle v,YQ(QYQ)^{-1}QYv\rangle
 =D_*(t-1)+O\!\left(P(h^{-1})(|t-1|^2+e^{-\epsilon/h})\right)
\]
全纯，内积在第二变量线性。多项式来自上述逆界、未标记导数及 \(QYv,v^*YQ\) 在未扰动中心为零。可先定多项式再把 \(a\) 取大。Rouché 定理给盘内恰一根 \(t(w)\)，重数一。由局部隐函数和唯一性，它在整个多圆盘内全纯。\(t(0)=1,\ \partial_{w_\xi}t(0)=b_\xi\)。当 \(w_\xi=\chi(\xi)-1\) 时，真正的 \(e^{-d_\chi}\) 由消元满足此方程且在盘内，因 [TWIST (11)](../spatial-clock77/TWIST.md) 给出指数接近。故这条根正取到真实首值。

## 3　逐缝的级数余项

在同一多圆盘，\(-\log t(w)\) 与 \(t(w)^n,\ n\le h^{-C_1}\) 均有绝对上界二。线性项分别为 \(-\sum b_\xi w_\xi,\ n\sum b_\xi w_\xi\)。任一次数 \(k\ge2\) 的单项式 \(\prod_{j=1}^k w_{\xi_j}\) 的系数由 Cauchy 公式至多为
\[
                2\exp[-(\sum_jD_{\xi_j}-k(C_0+1)\epsilon)/h].
\]
代入 \(w_\xi=\chi(\xi)-1\) 后，在 \(\eta\) 上的 Fourier 系数只可能来自某个子集乘积 \(\prod_{j\in I}\xi_j=\eta\)。把选中的 \(|I|\) 个因子两两配对，先在每对上用 (M4)，其余用普通三角不等式。每个未选因子另付 \(10\gamma\)。于是
\[
       \sum_jD_{\xi_j}\ge D_\eta+
          10\gamma\big(\lfloor |I|/2\rfloor+k-|I|\big)
                          \ge D_\eta+10\gamma\lfloor k/2\rfloor .
\]
每阶单项式和子集数合计至多 \((2m)^k\)，而 \(\epsilon=o(\gamma)\)。故所有二次及以上的 Fourier 余项可由 \(e^{-(D_\eta+2\gamma)/h}\) 控制。这给出 (M3) 前两行。

由 [第 71 轮谱簇 (19)](../spatial-well71/SPECTRUM.md) 与二步 Hilbert–Schmidt 迹界，均匀于 \(n\ge n_0\)，
\[
 p_n(\eta)=\frac1m\sum_\chi \overline{\chi(\eta)}e^{-nd_\chi}
                             +O(e^{-c n\kappa}).                    \tag{M7}
\]
具体地各扇区非首值总贡献至多 \(e^{CV(1+|\log h|)}(1-c'\kappa)^{n-2}\)，平凡扇区首值为一。实核使共轭扇区等谱。由于 \(n_0\kappa=h^{-13/12+o(1)}\)，误差小于上段的各缝余项。对 \(t(w)^n\) 取同一 Fourier 估计即证 (M3) 最后一行。

