# 轴向和的临界半阶估计

取普通四维紧连通矩阵群 Wilson 原格，度量、价格、扭转平移和固定图按 [FOURIER](../variance62/FOURIER.md)。四个周期满足
\[
   m\le l_i\le A m,\qquad N=\prod_i l_i,\quad
   m\to\infty,\quad \tau=\beta^{-1/2},\qquad 0<K_-\le m\tau\le K_+<\infty .
                                                                     \tag{956}
\]
\(A,K_-,K_+\) 任意固定，记 \(\ell=\log(2m)\)。矩形周长和联合矩的原概率部分取偶周期。\(m\) 可以是任意整数，二进分解时取相邻二次幂。以下的 \(C_a\) 允许依固定图心 \(a=(a_i)_{i=1}^4\)、\(A\) 和群，出现 \(C_{a,K}\) 时也可依比例常数。每个 \(a_i\) 与其他三个对易。数组在整数格的提升上按 \(\operatorname{Ad}(a_i)\) 扭转。常值李代数为 \(\mathfrak h=\bigcap_i\ker(I-\operatorname{Ad}a_i)\)，相应顶点、边空间分别扣除 \(\mathfrak h,\mathfrak h^4\) 得 \(W,\mathcal E_+\)。记 \(\pi_0\) 为常值正交投影并读出**逐点常值**。取 \(b_i\in\mathfrak h,\ l_i|b_i|\le d_a\)，\(d_a\) 是充分小的角半径。记
\[
    G_b=(I-\operatorname{Ad}(e^{b_i})T_i)_i,\qquad
    \Lambda=(G_0^*G_0)^{1/2}\ \text{在 }W,\qquad
    H_b=(G_0^*G_b)^{-1}G_0^* .
\]
\(G_0^*\) 的输入为全边表，输出自然属于 \(W\)。\(H_b\) 在常值边表上为零。记 \(E=\mathcal E_+\cap\ker G_0^*\)。

## 1　顶点和边的两个范数

沿一根坐标轴取连续的正向整数段，\(1\le s\le L_*=\lceil 8Am\rceil\)，允许穿越周期缝，所有和在同一提升中计算。定义
\[
 \begin{split}
    [k]_{\alpha}
       &=\sup_{x,i,s}(m/s)^\alpha|k(x+s\hat i)-k(x)|,\qquad
                \|k\|_{\alpha}=\|k\|_\infty+[k]_\alpha ,\\
    \mathcal A_\alpha(z)
       &=\sup_{x,i,s}(m/s)^\alpha
                              \left|\sum_{j=0}^{s-1} z_i(x+j\hat i)\right|.
 \end{split}                                                       \tag{957}
\]
本页 \(1/2\le\alpha<1\) 固定，主要使用 \(\alpha=1/2\)。顶点 Hölder 范数以下标 \(\alpha\) 表示，通常的数组范数只用下标 \(p\ge1\)，不按体积归一时直接求和。线性变换值的表也可逐列使用这些范数。记 \(\ell_\alpha=\ell\) 若 \(\alpha=1/2\)，否则为一。直接有
\[
 \begin{gathered}
     \|z\|_\infty\le m^{-\alpha}\mathcal A_\alpha(z),\qquad
      m|\pi_0 z|\le C_A\mathcal A_\alpha(z),\qquad
       \mathcal A_\alpha(G_b k)\le C_a\|k\|_\alpha,\\
     \mathcal A_\alpha(fz)\le
                    C_{A,\alpha}\ell_\alpha\|f\|_\alpha\mathcal A_\alpha(z).
 \end{gathered}                                                       \tag{958}
\]
第二项逐轴先对整周期求和，再对所有旁向位置平均并投到 \(\mathfrak h\)。第三项把 \(G_0k\) 望远镜，余下至多 \(C s |b_i|\|k\|_\infty\)。末式对任一固定双线性乘法成立，要求 \(f\) 的取向沿该轴可用上式的 Hölder 差。亦允许在相邻端点取 \(f\)。证明在每个段上先以左端 \(f\) 乘该段的 \(z\) 和，再按两半递归。长度 \(t\) 的一次误差至多
\(C [f]_\alpha\mathcal A_\alpha(z)(t/m)^{2\alpha}\)，
因为右段左端的 \(f\) 与原左端相差 \(O((t/m)^\alpha)\)。第 \(j\) 层至多 \(2^j\) 段，每段长度至多 \(2s/2^j\)。故总和至多
\(C\ell_\alpha [f]_\alpha\mathcal A_\alpha(z)(s/m)^{2\alpha}\)。
这个估计也说明选择临界指数 \(1/2\) 时只付一次对数。

## 2　椭圆左逆

对固定图，有
\[
             \boxed{\qquad \|H_b z\|_\alpha\le C_{a,\alpha}
                                         \mathcal A_\alpha(z).\qquad} \tag{959}
\]
这里没有平方可和或小体积要求。先证核估计。在每个非零扭转频率 \(p\) 上写 \(d_i(p)=1-e^{ip_i}\)，\(\kappa^2=\sum_i |d_i|^2\)。若 \(p_i\ne0\)，则 \(|d_i(p)|\ge c_a/l_i\)。于是
\[
     \|G_0^*G_b(p)-\kappa^2 I\|
           \le C\sum_{i:p_i\ne0}|d_i(p)| |b_i|
           \le C_a' d_a \kappa^2 .
\]
此处 \(C_a'\) 可取与 \(A\) 无关，因非零角间距只依固定 \(a\)。取 \(C_a'd_a<1/2\)。在 \(\kappa>C_a''/m\) 各符号和动量导数按 [FOURIER §3](../variance62/FOURIER.md) 的一阶逆算子处理。较小频率块数 \(O_{a,A}(1)\)，每块 \(\|H_b(p)\|\le C_a/\kappa\)，逆 Fourier 后有 \(1/N\) 因子。因而核在最近提升内满足
\[
               |\nabla^j H_b(x)|\le C_a(1+|x|)^{-3-j},
                                     \qquad j=0,1,2.                 \tag{960}
\]
这里 \(\nabla^j\) 是任意 \(j\) 步格差，可多移固定步。具体地，先在高频与小频之间作光滑过渡，\(\kappa\asymp h\) 的高频核每个周期像上至多 \(C_{a,D} h^{3+j}(1+h|x|)^{-D}\)。按最近提升求和到 \(h\gtrsim 1/m\)，余下有限块贡献 \(O_a(m^{-3-j})\)。过缝处必须在同一个提升取差，不能截断周期像。相同估计也适用于 \(\Lambda^{-1}\) 延零常值模的核。

用基本周期平移得到以 \(x\) 为中心的提升求和，沿最近距离取平滑二进空间壳，半径 \(r=1,2,\ldots\) 取二次幂直到 \(C_A m\)。半径 \(\gtrsim m\) 的尾可并成一份周期光滑截断。输入与核沿同一提升使用，改变副本的颜色变化相消。在固定壳上，沿输入方向 \(i\) 分组，对每根轴线在与壳相交的长 \(O_A(r)\) 区间作部分求和。用区间内 \(z_i\) 的任一前缀和至多
\(C \mathcal A_\alpha(z)(r/m)^\alpha\)，核的上确界及总变差至多 \(C_a r^{-3}\)。轴线数至多 \(C_a r^3\)。故此壳对函数值的总贡献至多
\(C_a\mathcal A_\alpha(z)(r/m)^\alpha\)。
最后一壳若沿该轴整圈求和，可从任意一处打开为区间，同一界控制边端项。壳级数可和。

估计相隔 \(s\) 的两个顶点。若 \(s\ge m/8\) 只用上确界。其余把到两个顶点的距离在 \(O(s)\) 内的部分各自按上一步计，费用为 \(C_a(s/m)^\alpha\mathcal A_\alpha(z)\)。用原顶点为中心的相同光滑截断取较远各壳，两处核的差及其轴向总变差由 (960) 至多 \(C_a(s/r)r^{-3}\)。层费用多出 \(s/r\)，求和仍为 \(C_{a,\alpha}(s/m)^\alpha\mathcal A_\alpha(z)\)。在近区将一个顶点的截断移给另一个时，额外的截断导数仅在 \(r\asymp s\) 出现，计同一费用。由此得 (959)。

## 3　软 Fourier 坐标

在每个方向 \(i\)，对任何非零扭转频率按归一平均定义 \(\widehat z_i(p)\)，含颜色投影，\(\widehat z=N^{-1}\sum_x e^{-ipx}z(x)\)。对每个固定 \(B\)，
\[
       m\max_{\kappa(p)<B/m}|\widehat z(p)|
       +m\|\mathbf1_{0<\kappa<B/m}z\|_\infty
                                  \le C_{a,B}\mathcal A_\alpha(z).
                                                                     \tag{961}
\]
先在该轴的完整周期中用部分求和，指数因子的总变差至多 \(C_A B\)。再对旁向平均，得到第一项。频率数至多 \(C_{a,A,B}\)，故第二项成立。对 \(B\ge1\) 也可取多项式上端 \(C_a(1+B)^5\)，因为每轴的物理频率步长至少 \(2\pi/(A m)\)。这些估计只用格点轴和，可读任意真实扭转图上的低表。
