# 在十月原场上留下许多高频坐标

本页与 [REPAIR](REPAIR.md) 使用 [第 64 轮 (492)](../bulk-four64/DENSITY.md) 的**同一条**实际 Run。\(U=U_0\) 是四维原 Wilson 场，末格边长 \(n_r\)，\(W\) 是 \(r\ge1\) 步后的真实带噪输出，\(T=\prod_{j=1}^r L_j\le\sqrt\beta\,\ell^{-6}\)，\(K=J_r\to\infty,\ K\le C\ell^{1/3}\)。符号 \([W]\) 指全末格轨道。这里不先观测任何中间层。用一份只依 \(U\) 的连续侧信息 \(Z\) 作条件估计。它包含整份外部和低频补空间，本身可以很昂贵。本页的结果对即使免费给出它的估计者仍有下界。

## 1　几何与待保留方向

取任意整数 \(1\le w\le\sqrt K\)，令
\[
      n=wT,\qquad L=C_0 KT,\qquad
               a=C_*\ell^3/\sqrt\beta,\qquad \sigma=n/\sqrt\beta .
\]
\(C_0\) 是充分大的固定整数。原周期每轴长 \(T n_r\)，可在其中放置 \(\asymp(n_r/K)^4\) 个四维大盒，内边长 \(L\)，各轴起点可取在 \(T\) 倍数，彼此及周期切口都留出整盒量级的空白。每个盒中心的固定比例内层可放置
\(M\asymp (K/w)^4\) 个四维微盒，边长 \(n\)，微盒及固定格步加厚两两不交。所有下述微盒均在该中心内层，内层与大盒外壳的距离至少 \(L/4\)。取 \(C_0\) 时预留 [TRAIN (336)](../bulk-two62/TRAIN.md) 的局部传播范围的足够大固定倍数。

每个微盒取实标量一上链 \(v_i\)，支撑远离微盒壁，令
\[
 \|v_i\|_2=1,\quad d_0^*v_i=0,\quad
       \|v_i\|_\infty\le Cn^{-2},\qquad c/n\le\|d v_i\|_2\le C/n .
\]
用单位四方体内的紧支撑光滑函数作 \(12\) 面权，按空间坐标除以 \(n\) 取值，取面差的伴随后归一，与 [THERMAL §1](THERMAL.md) 相同。下端也可由 (258) 在微盒及散度自由直接给出。\(T\ge L_r\ge2^{K^2}\) 保证 \(n\) 足够大。各自面支撑不交。于是对它们张成的任一方向 \(Y\)，
\[
        Y\in\mathcal H,\qquad
          c n^{-2}\|Y\|_2^2\le\|Y\|_d^2
                                \le C n^{-2}\|Y\|_2^2.             \tag{568}
\]

先在一个大盒内将全部方向以零延拓到同边长 \(L\) 的临时周期格上，仅作 Fourier 计算。保留满足以下条件的线性组合空间 \(E\)
\[
      \widehat Y_i(\theta)=0\quad(1\le i\le4),\qquad
             |\theta|_\infty\le b_0/n,\quad
        \theta\in(2\pi/L)\mathbb Z^4\cap[-\pi,\pi)^4 .              \tag{569}
\]
\(b_0\) 是本页专用的小频率常数，与惩罚噪声系数无关。约束的实秩至多 \(C(1+b_0 L/n)^4\)。因 \(K/w\to\infty\)，预先选 \(b_0>0\) 充分小使秩至多 \(M/4\)。记 \(\Pi_E\) 为普通二范数正交投影。按迹，至少 \(M/2\) 个微盒有
\[
              \|\Pi_E v_i\|_2^2\ge1/2 .
\]
各盒只取这些指标组成测试表，全原格总数
\[
                            N\asymp n_r^4/w^4 .                    \tag{570}
\]
真实格未因临时 Fourier 格发生任何周期识别。

## 2　原条件律与可见的微盒振幅

先给所有大盒外的原边，包含固定外壳。每个大盒选确定小外框架，并从 (261) 取完整 \(\|A\|_\infty<a\) 横向切片。因为 \(La\ell^2\le C K/\ell=o(1)\)，原盒上 [LOG (205)](../bulk-loop61/LOG.md)、[DIRICHLET (260)–(264)](../bulk-loop61/DIRICHLET.md) 的条件均满足。具体 \(L\le C\sqrt\beta\,\ell^{-17/3}=o(\sqrt\beta\,\ell^{-21/4})\)，所以一次小规即可。每个给定大盒的边缘失败或缺少 \(\|A\|_\infty<a/1000\) 裕度的概率至多 \(Ce^{-c\ell^2}\)。

若切片存在就宣告成功，给出全部内部顶点框架及
\(A^\perp=(I-\Pi_E\otimes I_{\mathfrak g})A\)，保留
\(q=(\Pi_E\otimes I_{\mathfrak g})A\) 未给。失败盒直接给出全部原边。所有给定内容及成功位合称 \(Z\)。它是原边表的可测函数。在给定 \(Z\) 后，未给的 \(q_j\) 按大盒 \(j\) 相互独立，因为不同大盒没有共用原面，换元及选择逐盒实施。每一份成功条件律相对于 \(E\otimes\mathfrak g\) 上的 Lebesgue 测度正比于
\[
      1_{\{\|A^\perp+q\|_\infty<a\}}\exp[-\Phi(A^\perp+q)] .
\]
先选完整切片，再去掉裕度例外作概率估计。若按内场的裕度强行缩小支撑，后续密度估计中不可再使用原先的边缘余量。

由 (568)、(264)，整个凸域上有
\[
           c\sigma^{-2}I\preceq D_q^2\Phi\preceq C\sigma^{-2} I .
                                                                    \tag{571}
\]
[ENTROPY (265)](../bulk-loop61/ENTROPY.md) 的凸域对数 Sobolev 及其小参数和指数版本因而给 Poincaré 常数 \(C\sigma^2\)，且对任一实 Lipschitz 读数 \(H\)
\[
     E[\exp(H-E[H\mid Z])\mid Z]
                     \le \exp(C\sigma^2\operatorname{Lip}_q(H)^2).
\]
这是对给定 \(Z\) 时全体未给坐标的乘积使用。失败盒没有自由坐标。

对每个入选微盒，令 \(F_i\) 为仅由其内部原边得到的四维自由边界 Coulomb 小代表对数。定义实际规范不变标量
\[
                               R_i(U)=|v_i\cdot F_i| .
\]
如没有相应小代表取零。以下只在所属大盒成功时使用微分。依 [FRAME §1–2](FRAME.md) 的同一证明，把三维自由盒换成四维微盒，此时 (550) 中两核为 \(C U_3,C U_4\)，参见 [GAUGE (162)](../bulk-box60/GAUGE.md)。一致范数行和仍至多 \(Cn,C\ell\)，第一核的二到二范数至多 \(Cn\)。零均值框架方程是严格压缩，解与同半径固定倍内任一小解只差整体旋转。每盒使用由大盒 \(A\) 算出的零均值顶点对数作为一个计算代表，\(F_i\) 的标量模与原场计算相同。对任意微盒变化 \(X\)，
\[
        |D_X\{v_i\cdot(F_i-A)\}|\le C n a\ell\|X\|_{2,i}.         \tag{572}
\]
确实顶点速度满足 \(\|\xi\|_2\le Cn\|X\|_{2,i}\)，线性梯度 \(-d_0\xi\) 被 \(v_i\) 消去，余项用 (552) 前的 \(J,\mathcal B\) 上端。这里 \(\|X\|_{2,i}\) 只计该微盒内部边。

## 3　条件涨落与可选的有界表

在所属盒成功时令
\[
   m_i(Z)=E[v_i\cdot(F_i-A)\mid Z],\qquad
                      G_i=|v_i\cdot A+m_i(Z)|.
\]
上述两个向量用相同的四维计算代表。给定 \(Z\) 后，(571)、(572) 给
\[
             E[|R_i-G_i|^2\mid Z]\le C(na\ell)^2\sigma^2
                                           =o(\sigma^2).
\]
失败时可令 \(G_i=R_i\)。对任一可测 \(r(Z)\) 有
\[
              \Pr\{|R_i-r(Z)|\le z\sigma\}\le C z+o(1)
                                  \qquad (z>0\text{ 固定}).        \tag{573}
\]
为证，先对 \(G_i\) 用 [THERMAL (559)](THERMAL.md) 的密度上端。取单位实方向
\(Y=(\Pi_E v_i)/\|\Pi_E v_i\|_2\)，配任一单位颜色。以 \(q\) 的该投影为坐标，其余坐标固定。\(v_i\cdot A\) 的相应颜色按速度 \(\|\Pi_E v_i\|_2\ge1/\sqrt2\) 沿实轴移动，其余颜色及 \(m_i(Z)\) 不变。\(\|Y\|_\infty\le Cn^{-2}\) 因各微盒支撑不交。内场有裕度时该实坐标左右各 \(\sigma\) 仍在凸域内，因 \(\sigma n^{-2}\le1/\sqrt\beta\ll a\)。用 (571) 的 Hessian 上端在对称区间积分，归一密度至多 \(C/\sigma\)。按一个模最大的颜色和符号分组，球壳的实坐标长度至多 \(C z\sigma\)，故其概率至多 \(Cz\) 加本大盒的边缘例外。再用上面的均方和 Chebyshev，将球壳半径取为 \(2z\sigma\)，得到 (573)。没有对 \(Z\) 的全部可能值假设统一裕度概率。

取小的固定 \(z>0\)。在给定 \(Z\) 的两次独立重抽上用 (573)，再按 [THERMAL §4](THERMAL.md) 对频率 \(0\le \lambda\le 2/(z\sigma)\) 积分。因此每个微盒可确定选出
\[
   f_i(U)=\cos(\lambda_i R_i(U))\quad\text{或}\quad
        f_i(U)=\sin(\lambda_i R_i(U)),\qquad h_i=f_i-E[f_i\mid Z]
\]
使
\[
 \boxed{\qquad
       |f_i|\le1,\quad E h_i^2\ge c,\qquad
      E[\exp(\textstyle\sum_i u_i h_i)\mid Z]\le e^{C|u|^2}.
 \qquad}                                                          \tag{574}
\]
该选择在看到原样本之前完成。末上端由 (572) 给出每个 \(f_i\) 对其微盒的 Lipschitz 常数 \(C/\sigma\)。因微盒支撑不交，合成读数的常数至多 \(C|u|/\sigma\)，再用 (571) 即证。条件中心化的 \(h_i\) 可用 \(Z\) 计算，实际测试 \(f_i\) 本身只读微盒原轨道。这两类函数在后续估计中分别使用。
