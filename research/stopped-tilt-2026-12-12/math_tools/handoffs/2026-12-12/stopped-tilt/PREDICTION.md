# 一个以原场概率计费的三维充分条件

## 1　所需的物理输入

沿用[第 54 轮 §1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)的真实相支撑、低窗和有界代理。固定原物理周期 \(R\)，先细化，随后扩大 \(R\)。热迹 \(L(t)=\log\operatorname{Tr}T^{t/a}\) 用同一三维空间、裸参数和按最大特征值归一的完整转移。\(S_2(t)=2L(t)-L(2t)\)。

设某支撑相在 \((0,g)\) 有谱。按上游前提取 \(0<g_0<g\) 仍有低窗、实有界源 \(U_i\) 的 \(M\asymp R^3\) 个空间平移，均中心化，\(|U_i|\le1\)，支撑在固定开正时间带内。涨落和归一都在原混合律上计算。记
\[
 Q_s=E[(\Theta U_i)\tau_s U_i],\qquad Q_0\ge q_*>0,\qquad Q_4>Q_0e^{-4g_0}.
\]
只需原分离配对逐次传递。周期及格距都满足位置相容性。以下是一个**另需证明**的输入。

任给固定精度 \(\epsilon_0>0\)，在原正半圆内取
\(H_i=\sum_{\ell=1}^J c_\ell V_{i\ell}\)，各 \(V_{i\ell}\) 是 [KERNEL (3)](KERNEL.md) 的单片时间差，允许各自的支架、时长、起点和延拓。每种 \(\ell\) 内部的各位置链接集不交。这可以通过增大固定物理放置间距满足，前提是试词物理支架一致有界。\(J,\sum|c_\ell|\) 可依精度和源，但在格距和体积上一致有界。要求
\[
 \begin{split}
 e^2&=\frac1M\sum_i E[(\Theta (U_i-H_i))(U_i-H_i)],
       &\limsup_R\limsup_a e&\le\epsilon_0,\\
 &&\lim_{\lambda\downarrow0}\limsup_R\limsup_a
          \max_{\ell\le J} E\min(D_{\ell,\lambda},1)&=0.         \tag{5}
 \end{split}
\]
\(D_{\ell,\lambda}\) 是按该时差的真实格步累计的全路径费。也可用 \(\liminf_{\lambda\downarrow0}\) 同时取一条共同子列。先确定试词，再降低 \(\lambda\)。没有要求费的上确界或一阶矩一致有界。

例如，若
\[
 T_\ell=\frac1M\sum_{i,j}
  \big[d_{i\ell}(X_j)+d_{i\ell}(X_{j+1})\big]
\]
在同样的极限次序下依概率一致紧，则 (5) 第二行成立。对任意 \(K>0\)，右方的期望至多 \(\Pr(T_\ell>K)+\lambda K/9\)，先取 \(K\) 再选 \(\lambda\)。还可将例外项单独付 \(16/15\)，只要例外时空出现总数除以 \(M\) 依概率趋零。即使每步的例外概率趋零，也须核真实步数。第一行仍要含全部旧新交乘。取 \(H=0\) 或一族信号消失的低成本裸环不能达到任意精度。

## 2　为什么可用固定物理精度

在 \(N=R/a\) 层普通圆上 \(4\mid N\)。取固定大整数 \(A\ge4,\ p=A/a,\ n=N/4-p\)，简写对齐的格距。两端为 \((-u,N/2+v)\)，\(0\le u\le p,\ 0\le v\le n\)。以 \(\Pi\) 表示给定两张完整切片的条件期望。初始两端对跖，末端之间的源弧为 \(3N/4\)。由整片 Markov 性，
\[
 \frac1M\sum_i\|\Pi(U_i-H_i)\|^2\le e^2,\qquad
 1\ge D=\|\Pi U_i\|^2\ge q=q_*^2 e^{-2g_0A}.                    \tag{6}
\]
第一个不等式在起点取等。末端分母用补弧内的 \(\tau_{-A}\Theta U_i\)，给定端点后它和原词条件独立，故 \(\sqrt D\ge Q_A\)。对数凸性在整数物理步上给 \(Q_A\ge q_*e^{-g_0A}\)。[两条弧的核对](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt/PREDICTION.md)保留了真实热圆归一。

令 \(f_i=\Pi U_i/\sqrt D,\ Y_i=f_i+\tau G_i\)，其中 \(G_i\) 为独立标准实高斯。设
\(\nu=M^{-1}\sum_i E\operatorname{Var}(f_i\mid Y_{<i})\)。以零均值噪声为参照，信息量 \(I(\Omega;Y)\le M/(2\tau^2)\)。先把前缀扩大到全部 \(Y\)，再因 \(Y\) 条件于两端后独立于原路径而投影到两端，用 (6)、三角不等式和 [KERNEL (4)](KERNEL.md)，得
\[
 \boxed{\displaystyle
 \sqrt{D(1-\nu)}\le e+
 \sum_\ell |c_\ell|\left(
 \frac{(1/(2\tau^2)+\log(2)/M)/\lambda+E\min(D_{\ell,\lambda},1)}
      {1-\lambda^2/45}\right)^{1/2}.}                              \tag{7}
\]
这一上端与两端位置无关。可以按各组另选 \(\lambda\)。若要容许有界着色，应用 (4) 时每色各付一次信息量和 \(\log2\)，再按实际位置数加权。

先固定 \(\eta<1\) 充分接近一、\(\zeta>0\) 充分小、\(A\) 充分大，使
\[
               g\eta>\frac{g_0+\log(1/q_*)/A}{1-\zeta}.
\]
依次令 \(\epsilon_0\ll\sqrt{q(1-\eta)}\)，固定一套表，取足够小的固定 \(\lambda\)，再取足够大的固定 \(\tau\)。在 (5) 下，所有充分大的 \(R\) 上，格距充分细后，上述全部位置有 \(\nu\ge\eta\)。成本按真实场的概率计算，无须给任意非零密度的稀有相付统一上确界。

## 3　综合

用[两片二能级寄存器比较 (5)–(11)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)。起点改为对跖后，原核归一费用用 \(L_{N-d}=-L_d\) 在 \(N/2\le d\le3N/4\) 上望远镜求和，仍至多为 \(L(t)\)，\(0<t\le R/4\)。先在较长的 \(v\) 方向平均，无论向哪个端点移动，背景费用均按 \(1/n\) 计。

取 \(\varepsilon^2=e^{-gt},\ \Lambda=t/[a(1-\zeta)]\)，令
\(z_*=\varepsilon^2(q^{-1}+\tau^2)\)，
\(\mathcal I=e^{-2\varepsilon^2\tau^2}{\rm sinc}^2(2\varepsilon/\sqrt q)
\log[(1-z_*)/z_*]\)。对 \(t\) 充分大有
\[
 M\varepsilon^2\left[
 \mathcal I\eta-\frac{\Lambda}{2}\sec^2(2\varepsilon/\sqrt q)
       (1/p+1/n)\log(1/q)\right]
 \le(2+2\Lambda/n)L(t)+\log(1+2^M e^{-\Lambda\zeta}).
\]
方括号除以 \(t\) 的下端可取固定正数。先固定 \(R\) 再细化，最后一项消失。于是 (5) 给
\[
        \boxed{ S_2(t)\ge L(t)\ge c_g R^3 t e^{-gt} },
                           \qquad t_0\le t\le R/4.                \tag{8}
\]
\(t_0\) 可依赖源与固定布局。常数可依赖群。若对每个所需低窗都能如此逼近，且同一提取中 \(t_R\sim C\log R\) 满足
\[
 \liminf_R\liminf_a\frac{\log(1+S_2(t_R))}{\log R}
     \le\delta<3,\qquad
 \text{则所有所覆盖支撑相}\ \Delta_\xi\ge(3-\delta)/C.
\]
若某相违反，则取低窗上端 \(g\) 严格介于两者，(8) 的幂 \(3-Cg>\delta\)，矛盾。两项条件必须在同一原提取上成立。单个盒、固定裸时间表或一次模拟都不够。[整行动量版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d72a5580ae3df872cf0bd5697596c55e3fa62c4c/research/row-momentum-2026-12-12)在相同代理前提下对 \(\delta<2\) 不需 (5)。

**未付的两项。** 没有证明弱裸耦合时所有低窗都满足 (5)，也没有证明同一族的短圆热熵上端。若某误差布局只能在错误的圆周、体积或相上付费，不能代入 (7)。
