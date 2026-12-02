# 有质量自由场逐段取模的两个临界尺度

在四维自由实标量场取质量 \(m>0\)，空间边长和欧氏时间圆周均为 \(P\)，两个轴向移距 \(s>0\) 固定。令 \(d=P/s\) 为整数。以下用一个固定物理长度作单位，\(L=1+P\)。每个 \(P\) 先取连续场，再令 \(P\to\infty\)。时间段用实际等宽 \(t=P/J\)，\(J\) 可以是奇数。若先给名义厚度再等分，临界窗内的厚度改变量为 \(O(t^2/P)=o(1)\)。

在 \(t\sim3\log L/(2m)\) 附近，记
\[
 I=\frac{P^3 e^{-2mt}}{t^{5/2}},\qquad
 2mt=3\log L-\nu\log\log L+O(1).
\]
第二式中的 \(\nu\) 为固定实数，故 \(I\asymp(\log L)^{\nu-5/2}\)。若 \(B_\chi=|e^{-tH}\Pi_\chi|\) 是逐端片取模的字符核，\(K_0=e^{-tH}\Pi_0\) 是平凡字符的正核，令
\[
 A_\chi=\frac{\operatorname{Tr}B_\chi^J}{Z_0(P)},\quad
 A_{\min}=\frac{\operatorname{Tr}B_{\min}^J}{Z_0(P)},\quad
 B_{\min}(x,y)=\min_\chi B_\chi(x,y),\quad
 Z_0(P)=\operatorname{Tr}(e^{-PH}\Pi_0).
\]
特别地，\(A_{\min}\) 是在每段先取全字符最小值的同一正圈积分，可小于 \(\min_\chi A_\chi\)。两者的物理衰减指数采用 \(-P^{-1}\log\)。下表的“高动量标签”指 \(|1-\chi(e_x)|\) 有统一正下界，例如两个坐标都最接近 \(d/2\) 的字符。“固定标签”指标签的整数坐标随 \(P\) 保持不变，例如 \((1,1)\)。[各核在真实热圆上的定义](mixed_character_free_field.md) · [移位标量场的热迹](https://arxiv.org/abs/1110.3136)

| 次级系数 | 全字符物理指数 | 正积分本身 |
|---|---|---|
| \(\nu<5/2\) | 所有非平凡字符的指数下极限一致至少为 \(2m/3\) | 所有非平凡 \(A_\chi\to0\) |
| \(5/2<\nu<7/2\) | \(-P^{-1}\log A_{\min}\to0\)，故每个字符的指数一致趋零 | 固定标签 \(A_\chi\to1\)，高动量标签 \(A_\chi\to0\)，且 \(A_{\min}\to0\) |
| \(\nu>7/2\) | 全部趋零 | \(A_{\min}\to1\) |

下文也给出 \(\nu=5/2\) 时关于常数的充分界。两端点系数处的完整交叉函数仍待确定。

## 在单条真空弧上辨认位移

将转移对真空作基态变换，记真空概率为 \(\mu\)，真空波函数为常数 1。\(K_0(t)\,d\mu(x)d\mu(y)\) 是归一的**单弧**概率。先均匀抽 \(g\in G=(\mathbb Z/d)^2\)，两端按 \(T_t(x,U_g y)d\mu(x)d\mu(y)\) 抽取。给定端点时标签的后验为 \(\pi_g\)，各字符有 \(B_\chi/K_0=|\sum_g\chi(g)\pi_g|\)。把真实位移对齐后，得到无时间绕行的平稳 Ornstein–Uhlenbeck 两片，真空白化模式的边际方差为 1，跨片相关为 \(e^{-t\omega_p}\)，\(\omega_p=\sqrt{m^2+|p|^2}\)。这一步使用真空单弧，取到实际周期热圈的步骤在下节。[Hermite–Mehler 核](https://dlmf.nist.gov/18.18.E28)

固定 \(0<\alpha\le1\)，取 \(K=\lfloor\alpha d/\sqrt t\rfloor,\ q=2K+1,\ M=q^3\)。用 \(|h_i|\le K,\ p=2\pi h/P\) 的一个常数模及各正弦、余弦模。在真实标签对齐到 0 后，判别器最大化 \(M^{-1}X^{\mathsf T}U_gY\)。对错误标签记 \(r=\max_i\operatorname{dist}(g_i,0)\)，距离在长度 \(d\) 的循环上取。令 \(\delta_g=M^{-1}\operatorname{Tr}(I-U_g)\)，则
\[
 \delta_g\ge \tfrac13\min\{(qr/d)^2,\,1\}.
\]
若 \(qr/d\le1/2\)，达到 \(r\) 的轴有非负归一化 Dirichlet 和 \(D_r\)，且 \(1-D_r\ge(2/3)(q^2-1)(r/d)^2\)，由逐项 \(1-\cos u\ge2u^2/\pi^2\) 得出。另一轴的归一和至多为 1。若 \(qr/d\ge1/2\)，由 \(q\sin(\pi/(2q))\ge3/2\) 得 \(|D_r|\le2/3\)。这里 \(q\ge3\) 对充分大 \(P\) 成立。

最高频带能量满足 \(\omega_*\le m+6\pi^2\alpha^2/(m s^2t)\)。正确分数减去候选分数的均值至少为 \(e^{-t\omega_*}\delta_g\)。对两片协方差 \(\Sigma\) 有 \(\|\Sigma\|\le2\)。将分数差写为标准高斯二次型，其矩阵为
\[
 B=(2M)^{-1}\Sigma^{1/2}
 \begin{pmatrix}0&I-U_g\\ (I-U_g)^{\mathsf T}&0\end{pmatrix}\Sigma^{1/2},
 \quad \|B\|\le2/M,\quad \|B\|_2^2\le 4\delta_g/M .
\]
最后一界用 \(\|I-U_g\|_2^2=2M\delta_g\)。对角化后，高斯中心化负指数矩在 \(0\le v\le M/8\) 有对数上界 \(2v^2\|B\|_2^2\)。取 \(v=M e^{-t\omega_*}/16\)，得到
\[
 \Pr(S_g\ge S_0)\le e^{-M e^{-2t\omega_*}\delta_g/32}
                \le e^{-c_* I\min(r^2,t)},\qquad
 c_*=\frac{\alpha^5}{96s^3}\exp[-12\pi^2\alpha^2/(m s^2)] .         \tag{1}
\]
这是一个保守的显示常数。每个循环距离壳至多有 \(8r\) 个标签。故单弧的总误率满足
\[
 \epsilon\le 8\sum_{r\ge1}r e^{-c_* I r^2}+d^2e^{-c_* I t}.
 \tag{2}
\]
在 \(I\to\infty\) 时，近邻和远邻两项都趋零。给定端点时，最优判别的误率至多为上述判别器的误率，且同时 \(B_{\min}/K_0\ge 2\max_g\pi_g-1\)。因此 \(b_{\min}:=\langle1,B_{\min}1\rangle\ge1-2\epsilon\)。

若只需固定整数标签 \(k\)，可以用判别器的相位误差。对任何估计 \(\widehat g\)，有
\(1-\langle1,B_k1\rangle\le\mathbb E[1-\operatorname{Re}\chi_k(g-\widehat g)]\)。
近邻误判的代价至多 \(C|k|^2r^2/d^2\)。因而 (2) 中的近邻项可换成 \(C|k|^2d^{-2}\sum_{r\ge1}r^3e^{-c_*Ir^2}\)，远邻项至多再乘 2。对固定 \(k\)，\(I\to\infty\) 时得到 \(J(1-\langle1,B_k1\rangle)\to0\)。

## 奇偶热圆均可使用单弧矩阵元

对 \(B_\chi\) 或 \(B_{\min}\) 均有 \(0\le B(x,y)\le K_0(x,y)\) 的逐核比较。\(B\) 是实对称 Hilbert–Schmidt 核，可能有负本征值。令 \(b=\langle1,B1\rangle\)，最大本征值至少为 \(b\)。对于奇 \(J\)，全部负本征值仍有统一的绝对界 \(1/2\)。事实上，对实单位向量 \(f=f_+-f_-\)，由正核和谱意义下的 \(0\le K_0\le I\)，
\[
 -\langle f,Bf\rangle\le2\langle f_+,K_0 f_-\rangle
   =\tfrac12\big(\langle |f|,K_0|f|\rangle-\langle f,K_0 f\rangle\big)
   \le\tfrac12 .
\]
于是偶 \(J\) 有 \(\operatorname{Tr} B^J\ge b^J\)，奇 \(J\ge3\) 有
\[
 \operatorname{Tr} B^J\ge b^J-2^{-(J-2)}\|B\|_2^2
                     \ge b^J-2^{-(J-2)} Z(2t).                        \tag{3}
\]
这里 \(Z(u)=\operatorname{Tr}e^{-uH}\) 是普通玻色迹，\(\|B\|_2^2\le\|K_0\|_2^2=Z_0(2t)\le Z(2t)\)。在 \(t\sim3\log L/(2m)\) 的全部尺度，下面式 (4) 给 \(\log Z(2t)=O(tI)=P^{o(1)}=o(J)\)。对每个字符，取其在第一布里渊区的代表并设第三动量为零，即有一个能量至多 \(\sqrt{m^2+2\pi^2/s^2}\) 的单粒子态。因此 \(|\log Z_\chi(2t)|=o(J)\) 对所有字符一致。即使固定次级系数很大，\(J\asymp P/\log P\) 也压过这一余项。分母 \(1\le Z_0(P)\le Z(P)\to1\)。

若 \(I\to\infty\)，则 \(b_{\min}\to1\)。奇 \(J\) 的减项相对 \(b_{\min}^J\) 按 \(e^{-cJ}\) 消失。结合 \(0\le A_{\min}\le A_\chi\le1\)，得 \(-P^{-1}\log A_{\min}\to0\)。固定标签还有 \(b_k^J\to1\)，从而 \(A_k\to1\)。若 \(I/\log P\to\infty\)，(2) 本身给 \(J\epsilon\to0\)，故 \(A_{\min}\to1\)。

## 高动量标签仍能看见每段的微小损失

设 \(\mu_g(dx\,dy)=T_t(x,U_g y)d\mu(x)d\mu(y)\) 是给定位移的真空单弧律。相邻标签 \(g,g+e_x\) 的相对熵都等于
\[
 D=\sum_{p\in (2\pi/P)\mathbb Z^3}
     \frac{e^{-2t\omega_p}}{1-e^{-2t\omega_p}}\,[1-\cos(sp_x)].
\]
这可在每个实正弦、余弦对上对四维协方差矩阵直接求逆。两者行列式相同。每个模对给上式中两个共轭动量的和。有限模逼近时相对熵逐模相加且总和收敛。由此和普通占据数展开有精确的首项
\[
 \frac{\log Z(2t)}{t I}\ \longrightarrow\ c_m=
       \left(\frac{m}{4\pi}\right)^{3/2},\qquad
 \frac{D}{I}\ \longrightarrow\ k_{m,s}=\frac{m s^2}{4}\,c_m .        \tag{4}
\]
证明取 \(u=\sqrt t\,p\)，该变量下格点间距 \(2\pi\sqrt t/P\to0\)。主玻色项的被积函数趋于 \(e^{-|u|^2/m}\)，剩余占据周期的相对贡献为 \(O(e^{-2mt})\)。熵的额外因子 \(t[1-\cos(su_x/\sqrt t)]\to s^2u_x^2/2\)，其高斯平均为 \(ms^2/4\)。由 \(t(\sqrt{m^2+|u|^2/t}-m)\ge c\min(|u|^2/m,|u|)\) 对 \(t\ge1\) 一致，离散径向壳有可积指数支配，两个 Riemann 和都可取极限。

对单位圆上的 \(z_g=\chi(g)\)，将每个 \(g\) 同 \(g+e_x\) 的后验质量各分一半，再合并两者的公共部分，三角不等式给
\[
 1-\left|\sum_g z_g\pi_g\right|\ge
       (1-|1+\chi(e_x)|/2)\sum_g \min(\pi_g,\pi_{g+e_x}) .
\]
真空边缘下，右端的重叠均值是 \(\int\min(d\mu_0,d\mu_{e_x})\)。两个分布的 Hellinger 亲和度至少 \(e^{-D/2}\)，再用总变差的 Cauchy–Schwarz 上界，重叠即至少 \(e^{-D}/2\)。这些不等式可先在有限模式上立证再使模式穷尽。因此若 \(|1-\chi(e_x)|\) 有正下界，\(a_\chi=1-\langle1,B_\chi1\rangle\ge c e^{-D}\)。[Bretagnolle 与 Huber 的检验不等式](https://www.numdam.org/item/SPS_1978__12__342_0/)

还需把这个平均单弧损失送入整圈。\(K_0\) 在常数的正交补上范数至多 \(\rho=e^{-mt}\)，由自由场的真实真空隙给出。取非负单位 \(f\)，记 \(v=\operatorname{Var}_\mu f\)，\(\ell(x)=1-(B_\chi1)(x)\in[0,1]\)。逐点比较和对称次 Markov 核的平方差恒等式分别给
\[
 \langle f,(I-B_\chi)f\rangle\ge(1-\rho)v,\qquad
 \langle f,(I-B_\chi)f\rangle\ge\int\ell f^2\,d\mu .
\]
若 \(v\ge a_\chi/16\)，第一式给下界 \((1-\rho)a_\chi/16\)。否则 \(\|\sqrt\ell\, f\|_2\ge\sqrt{1-v}\sqrt{a_\chi}-\sqrt v\ge\sqrt{a_\chi/2}\)。对非负对称核，算子范数可在非负单位向量的 Rayleigh 商上取上确界。因此充分大 \(t\) 时，\(\|B_\chi\|\le1-a_\chi/32\)。由此得到
\[
 A_\chi\le (1-a_\chi/32)^{J-2} Z(2t)
         \le \exp[-c(J-2)e^{-D}+\log Z(2t)] .                        \tag{5}
\]
当 \(I=o(\log P)\) 时，\(Je^{-D}=P^{1-o(1)}\)，而 \(\log Z(2t)=O(tI)\)。所以高动量标签的 \(A_\chi\to0\)，也有 \(A_{\min}\to0\)。与 (3) 一起便证明表中的中间区域。此处同一真实热圆的正积分趋零，但它的物理指数也为零。

最后，对非平凡总字符，移走一个已占据的玻色模给
\(Z_\chi(2t)\le U(2t)Z(2t)\)，其中指定前两轴余类的最大单粒子热和 \(U(2t)\le C P e^{-2mt}\)。循环迹 Hölder 给 \(A_\chi\le Z_\chi(2t)^{J/2}\)。结合 (4)，当 \(\limsup I<\infty\) 时
\[
  \liminf\inf_{\chi\ne0}[-P^{-1}\log A_\chi]\ge
     \max\{0,\ 2m/3-\tfrac12 c_m\limsup I\}.                          \tag{6}
\]
另一方面，若 \(c_*\liminf I>\max(4,4m/3)\)，(2) 的近邻和至多 \(8e^{-4}/(1-e^{-4})^2<1/4\)，远邻项趋零。这使 \(b_{\min}\) 一致严格大于 \(1/2\)，(3) 即给 \(-P^{-1}\log A_{\min}\to0\)。这些条件给 \(\nu=5/2\) 时的两个常数区间。在 \(\nu=7/2\)，(4)–(5) 给 \(k_{m,s}\limsup I/\log P<1\) 时高动量 \(A_\chi\to0\)，而 (2) 给 \(c_*\liminf I/\log P>1\) 时 \(J\epsilon\to0\)，从而 \(A_{\min}\to1\)。[按固定动量移除单粒子的证明](mixed_paired_log_blocks.md)

固定 \(P\) 的最近邻空间与时间细化可沿各周期可容许的格距进行。各正物理时间的热核在白化的共同高斯空间以 Hilbert–Schmidt 范数收敛。逐点绝对值及固定个数的最小值在此时也收敛，固定 \(P\) 的有限段迹积随之收敛。以上判据接着扩大物理盒。反例和界使用自由标量转移，四维非阿贝尔真空尚需自身的低能输入。[先细化再扩盒的逐模控制](mixed_character_free_field.md#先细化再扩大物理盒) · [原格距与周期约定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L100)

## 独立复算

程序对四维高斯协方差直接求逆，在 \(d=16,25,96,101\) 枚举全部两轴余类。另有一个严格正转移的字符子空间，取模后实际有本征值 \(-0.09837572\)。对奇 \(J=3,5,7,9\) 逐项检查了 (3)。普通对称次核的 \(-1/2\) 常数可以取到，两个状态间各以 \(1/2\) 交替的次核有三次迹零，这也检验了奇段修正的必要性。

取 \(m=s=1\)，以 \(e^{2mt}t^{3/2}/P^3\) 缩放 \(\log Z(2t)\)，以 \(e^{2mt}t^{5/2}/P^3\) 缩放 \(D\)。在 \(P=32,t=3\) 得 \(0.02995889,0.01021300\)，在 \(P=64,t=8\) 得 \(0.02514941,0.00717384\)。每项用有限环面的完整频率壳尾界校核，两组四个量的截断误差均小于 \(2.1\times10^{-21}\)，另有浮点舍入。对此 Riemann 极限又用连续动量 Fourier 变换独立计算，在 \(t=256\) 时两个结果与 (4) 首常数之比分别为 \(1.003665,1.008077\)。运行 `python3 -B -m scalar.mixed_paired_log_window --output scalar/mixed_paired_log_window.json`。[复算程序](mixed_paired_log_window.py) · [完整数表](mixed_paired_log_window.json)
