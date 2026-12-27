# 真实首值与热迹中的常值截距

四维普通 Wilson 格，群和作用按 [THIRD](../spatial-third69/THIRD.md)，保留原 Gauss 投影和全部中心扇区。每个几何面计一次，\(V\) 是空间格点数。\(F=\log Z^{\rm raw}\) 为原对数配分，\(S_x(l_x)=F-l_x\log\lambda_{0,x}\) 为按第 \(x\) 轴真实首值归一后的对数热迹。沿用 [ANALYTIC (17)](../spatial-third69/ANALYTIC.md) 定义的形状项，取 \(f_\beta^*\) 为 [THIRD (14)](../spatial-third69/THIRD.md) 的显式压力式。先对四条偶周期取 \(m\le l_i\le Am\)，\(m\) 二幂，\(K_-\le m\tau\le K_+\)，\(\tau=\beta^{-1/2}\)，\(0<K_-<K_+<\infty\)。

## 1　任一图的积分上端

写 \(d=\dim G,\ k=\dim\mathfrak h\)，\(N=\prod_i l_i\)，\(\Delta\) 是标量格 Laplace，略去唯一零模后取行列式。记
\[
  \mathcal D^*=N f_\beta^* -d(\log\det{}'\Delta-N I_\infty)
                                    +\tfrac d2\log N,\qquad
  H_\beta=(d/2+\dim Z(\mathfrak g))\log\beta+u_G\log\log\beta ,
\]
其中 \(u_G\) 是 \(\mathfrak{su}(2)\) 简单因子数。由 (17) 和 [标量乘积 (C11)–(C12)](../pressure-ghost68/VACUUM.md)
\[
              F=\mathcal D^*+H_\beta+C_G+o_A(1).                 \tag{17}
\]
这里以及下文取固定 \(A\) 后令 \(\beta\to\infty\)。目标是证明截距的**单独**下端 \(S_x(l_x)\ge H_\beta-C\log(2A)-o_A(1)\)。只从 (17) 不能排除小权重抬高首值。

用 [COVER](../bulk-ten70/COVER.md) 和 [ASPECT (987)–(990)](../bulk-ten70/ASPECT.md) 在原概率中取容许漏失 \(\beta^{-D}\)，有限平坦图名单独立于 \(A\)。每个图的常值参数 \(b_i=B_i/l_i\)，\(|B_i|\le d_a\)，\(q_b=m^2 f_b\to0\)，
\(f_b^2=\sum_{i<j}|I-P_{ij}(e^b)|^2\)。令 \(x\) 暂指 [LOW (1)](LOW.md) 中的白化低频输入。选 \(M\) 充分大，再按 [FP](../pressure-ghost70/FP.md) 和 [TAIL](TAIL.md) 选定 \(B\)，使真代表都含在
\(|x|\le m^{11/20},\ \|\tau R\eta'\|_8\le M\tau N^{1/8}\)
的内域。确实代表满足
\(m\|y_L\|_\infty\le C_{a,A,B}\tau\sqrt{m\log(2m)}\)，
而 \(\|D_b^{1/2}\|_{L}\le C_{a,A,B}/m\)，
故 \(|x|\le C_{a,A,B}\sqrt{m\log(2m)}\)。在整个放宽域，反向有
\(m\|y_L\|_\infty\le C_{a,A,B}\tau |x|\to0\)。图内换元保留实际完整规范方阵。此处只用面积公式得上端，允许不同的图重叠。

有两项涉及有限格上高模归一前的项，须先处理才可直接套用 [第 68 轮 (B4)](../spatial-pressure68/INTERCEPT.md) 的体积算法。

* [行列式 (929)](../bulk-nine69/DET.md) 的对数误差为
\(O_A(N\log(2m)(f_b/m^2+f_b^2))\)，至多 \(\beta N f_b^2/8+o_A(1)\)，因线性项配方后为 \(O_A(N\log^2(2m)/(\beta m^4))\)。任意固定 \(A\) 的版本只需 [ASPECT (A3)–(A4)](../spatial-pressure68/ASPECT.md) 及相同的分壳估计。低于 \(C_a/m\) 的 \(O_A(1)\) 个动量逐个计算，取 \(j\) 阶背景导数多付 \(O_A(m^j)\)，算术平均除以 \(N\)。在 (929) 的差异项里，\(\kappa^{-4}\) 的和仍至多 \(C_A N\log(2m)\)。导数中的一阶、二阶零移位积分与正方盒相同，分壳 Fourier 网格误差按最小边 \(m\) 支付。
* [INTEGRAL (9)](INTEGRAL.md) 已在**全部**白化空间中使用 \(c_{a,b,l}\)。[首修正 (950)](../bulk-nine69/COVARIANT.md) 的乘积误差
\(O_A(N\tau^2 m^{-3}\log^3(2m))=o_A(1)\)。
说明形状的调整。[EXPAND](../bulk-nine69/EXPAND.md) 中高于 \(C_a/m\) 的符号照用，以下低块的逆核以 \(C_A m^2\) 或 \(C_A m\) 上控，二阶展开也沿 (A3)–(A4) 的线段。低块总和除以 \(N\) 后给空间核 \(C_A m^{-2}\) 或 \(C_A m^{-3}\)，一次位置差再取 \(m^{-1}\)，与原周期距离上端同阶。最近提升和错位移的计数只用 \(m\le l_i\le Am\)。剩下的通用二次型由 [SLICE](../bulk-nine69/SLICE.md) 和 (949) 在平凡正方盒上已经识别为零，无须在长盒另取形状极限。

因此对于任何规范不变事件 \(\mathcal O\)，图内的未归一质量至多
\[
 C A^C e^{\mathcal D^*}\beta^{3k/2}
  \int_{|B_i|\le d_a}
       e^{-c\beta N f_b^2-c A^{-4}\beta Q(B)}\,\mu_b(\mathcal O)\,dB ,
 \qquad Q(B)=\sum_{i<j}|[B_i,B_j]|^2.                             \tag{18}
\]
将上式在原 \(q_b\) 范围外的被积函数取零。\(\mu_b\) 为 [READ](READ.md) 中包含低频、已归一的真实图内概率。常数 \(C\) 只依赖固定的群、表示、\(K_\pm\)。这里用协变热核支配 [INTERCEPT (B2)](../spatial-pressure68/INTERCEPT.md)，从 \(m^{2(d-k)}N^{k/2}\le N^{d/2}\) 得所需的 \(\log N\) 项。真常值列的相对误差 \(1+o_A(1)\) 由 (F1)–(F6) 控制。\(N f_b^2\ge c A^{-4}Q(B)\) 来自小角交换子和四个实际周期。其他依赖 \(A\) 的常数只乘趋零余项。

## 2　空间片压缩

令 \(Y,Y'\) 为沿第 \(x\) 轴相距 \(l_x/2\) 的两张片各自的三向读数。在 (18) 用 [READ (13)](READ.md) 和 (17) 的真配分下端。对任一固定中心 \(Y_*\)、\(s\ge1\) 有
\[
 \Pr\{d_Q(Y,Y_*)\le2s\tau,\ d_Q(Y,Y')>s\tau\}
       \le\beta^{-D}+C_p A^{C_p} e^{-H_\beta}s^{3d-p}.            \tag{19}
\]
\(s=1\) 时也容许去掉第二个事件。具体地，将 \(A_b\) 与 \(Y_*\) 的距离按 \(4s\tau\) 分为内球和二进壳。内球用任一片至 \(A_b\) 的 \(p\) 阶矩，\(s=1\) 可用概率一。壳 \(2^j4s\tau\) 则仅第一项已迫使读数偏离 \(A_b\) 至少 \(2^j2s\tau\)。用 (18) 的第一份指数吸收 \((q_b/\tau)^p\)，用第二份对 [TUBE](../current-audit67/TUBE.md) 的空间共轭管积分。将 \(\tau\) 及管半径同时乘 \(A^2\) 只花 \(A^{6k}\) 倍。管上端对半径倍数至多取 \(3d\) 次幂，对 \(p>3d\) 壳可和。有限图数不随 \(A\) 变化。

将非负核 \(T_{0,x}^{\,l_x/2}/\sqrt{\operatorname{Tr}T_{0,x}^{l_x}}\)
按 \(d_Q(Y,Y')\le 2\tau\) 及 \(s\tau<d_Q(Y,Y')\le2s\tau,\ s=2,4,\ldots\) 截断。核的平方恰为两张原片的联合密度。对每段的作用于单位输入的值先按行用 Cauchy，以实际输出范数平方积分，再交换输入和输出片。固定输入片的读数为 \(Y_*\)，(19) 即管住第二项积分，见 [BUDGET](../current-audit67/BUDGET.md)。取 \(p>3d+4,\ D>d+2\dim Z(\mathfrak g)+10\)，核范数按段相加给
\[
  e^{-S_x(l_x)/2}\le C A^C e^{-H_\beta/2}
                  +C\log(2+\beta)\beta^{-D/2}.
\]
取对数得到所需的截距下端。这样对漏失事件用的是原概率和 Hilbert–Schmidt 范数，没有以配分的相对误差代替对真空方向的控制。

## 3　首值与奇周期

改记尺度 \(b_*=\sqrt\beta\)。三空间周期 \(L=(L_i)\) 满足 \(A_s=L/b_*\) 在任一固定正紧集内。沿用 [VACUUM (C10)](../pressure-ghost68/VACUUM.md) 中的 \(\Lambda,\Psi\)，则
\[
 \boxed{\begin{aligned}
 \log\lambda_0(L)&=V f_\beta^*+\frac d{b_*}\Lambda(A_s)+o(b_*^{-1}),\\
 S(Kb_*;L)&=H_\beta+C_G+\Psi(K;A_s)+o(1).
 \end{aligned}}                                                   \tag{20}
\]
第二式的 \(K\) 可为给定正紧集内任一实数，各式误差在紧集上一致。

先取偶空间周期。在 (17) 取偶时间 \(n\sim Kb_*\)，\(K\) 充分大且先固定。\(m\) 为不超过最短空间周期的最大二幂，故 \(K_\pm\) 可以与 \(K\) 无关。沿任一 \(A_s\) 收敛子列，截距下端及 \(\Psi(K;A_s)=O(1+\log K)\) 给
\[
  \limsup b_*\big(\log\lambda_0(L)-V f_\beta^*\big)
      \le d\Lambda(\lim A_s)+C\,\log(2K)/K .
\]
另一侧 \(\log\lambda_0(L)\ge (F(2n;L)-F(n;L))/n\) 用同一 (17)，下极限误差为 \(O(1/K)\)。再令 \(K\to\infty\) 确定第一式。对奇空间周期，用 [ANALYTIC §2](../spatial-third69/ANALYTIC.md) 中 \(\log\lambda_0(L)/V\) 逐轴不增夹在相邻偶盒之间。归一后先减 \(f_\beta^*\) 再乘 \(b_*^4\)，两边的连续系数 \(d\Lambda(A_s)/\prod A_{s,i}\) 同极限。最后用 (17) 的实时间版本作差，即得第二式。

相同论证将 (20) 扩展到 \(1\ll b_*\le C\sqrt\beta\) 的任意尺度，保持 \(K,A_s\) 在固定正紧区间。在 \(b_*/\sqrt\beta\to0\) 的子列用 (C10)，\(b_*^4(f_\beta^*-f_\beta)\to0\)。余下子列从 (20) 用 \(\Lambda\) 的负一次齐次性和 \(\Psi\) 的联合零次齐次性改标即可。
