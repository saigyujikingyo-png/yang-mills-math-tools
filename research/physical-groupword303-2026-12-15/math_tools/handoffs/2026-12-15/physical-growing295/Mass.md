# 全部后选位置的总角平方界

沿 [本轮口径](Reverse.md) 和 [AP3–4](../physical-wallcap289/Selection.md)。记 \(G=\rho m,\ m=\sum_i\theta_i^2,\ \rho=\beta/L\)，\(\theta_i\) 是逐层共同中心号校正后的角。以下的 \(E\) 是所有改层的下端能量，不含 \(\beta\)。对每个给定 \(p>0\)，在失效原墙概率 \(O_p(k^{-p})\) 的同一好集上，同时对 \(0<E\le c_p/\ell\) 有
\[
 \boxed{\qquad
 \frac{\mathcal A_R}{L}\le C_p E\,[1+\log_+(G/E)]^3 .
 \qquad}                                                       \tag{WR1}
\]
若 \(E=0\)，由 RB8 有 \(m=0\)；总右端定义为零。这个上端不使用两端补齐。特别在任意近处未动控制及任意允许层数下，取固定 \(D_0>0\)，在
\[
              E\le c_{p,D_0}/\ell,\qquad
              \rho m\le \exp(D_0\ell^{1/3})                    \tag{WR2}
\]
上有 [WI3](../physical-wallcap289/Boxes.md) 的两词结论。相对于 [AS3](../physical-wallcap289/Spectrum.md) 的总角条件，这里保留了 \(\rho\) 因子。当 \(\beta\asymp L\) 时两个总角条件给同一阶。WR1 控制实际过去墙费用，AS1 的逐谱条件仍可单用。

## 一档的标量不等式

在 [RB8](../physical-fourpath286/Interpolation.md) 的下端块 \(Q\) 上写 \(m_Q=\sum_{i\in Q}\theta_i^2\)，\(e_Q\) 为块内正边标量差平方和。角反三角和球面弧弦比较给 \(\sum e_Q\le CE\)，RB8 给 \(m\le C_p LE\)。考虑每层、每点上非负权 \(v_i\)，在每一块有
\[
       \sum_{i\in Q}v_i\le C_p b,\qquad
       \max_i v_i\le C\rho,\qquad b\ge1.
\]
则
\[
   \sum_i v_i\theta_i^2
   \le C_p b E[1+\log_+(G/E)].                                \tag{WR3}
\]
证明如下。按 RB9 的镜像延拓取周期频率 \(\nu\)，用归一化 Fourier 系数。令
\(t=\min(L,m/E)>0\)，\(a=\sqrt{L/t}\ge1\)，
\(N=\max(a,\sqrt{\rho L})\)。模长取最大模。低于 \(a\) 的频率包括零模，点值平方由频率个数和 Parseval 至多 \(C_p m_Q/t\)。在 \(a\le |\nu|\le N\) 上由 Cauchy、镜像梯度和 \(\sum |\nu|^{-2}\le C(1+\log(N/a))\)，点值平方至多 \(C_p e_Q(1+\log(N/a))\)。高于 \(N\) 的部分在块上未归一平方和至多 \(C_p L e_Q/N^2\)。频带空时取零。前两份付块权总和，最后一份付点权上端。由
\[
 m/t\le C_p E,\qquad \rho L/N^2\le1,\qquad
 2\log(N/a)=\log_+(\rho t)\le\log_+(G/E)
\]
求和即得。权和角可任意相关。

## 接回真墙

将 \(-r\) 时刻的切向段用墙时键搬回零片，分别与零片的直段比较。沿零片走 \(q\) 步产生的梯度平方和至多 \(Cq^2 E\)。用右端点替换直路，余误差的模至多 \(2\theta_h D^-_{r,q,d}(i)\)，其中 \(h=i+qe_d\)，\(D^-\) 为过去矩形弦距。因而
\[
 \mathcal A_s/L\le C\rho E+C\sum_h v_h\theta_h^2,\quad
 v_h=\frac{\rho}{s^2} E_{r,q}\sum_{d=y,z} D^-_{r,q,d}(h-qe_d)^2 .
\]
AP4 对每个整块及其 \(O(R)\) 扩块同时成立，故有 WR3 的块上端，\(b=1+\log s\)。点上端直接用 \(D^-\le2\)。另一方面整档直接以两端角之和给 \(\mathcal A_s/L\le C G/s^2\)。逐档相加还给出
\[
 \mathcal A_{s<S}/L\le C_p E[1+\log_+(G/E)]\,(1+\log S)^2 .
\]
用 WR3 计至 \(s\le\sqrt{G/E}\)，至多 \(C[1+\log_+(G/E)]\) 档，余档为二幂几何尾 \(O(E)\)。这就给 WR1。若不在第一档内，直接对全部档用尾部界即可。

给定墙门槛 \(\epsilon>0\)，在 WR2 上右端至多
\[
 C_p E\big(1+D_0^3\ell+\log_+^3(1/E)\big).
\]
先选小 \(c_{p,D_0}\)，末项随 \(E\downarrow0\) 趋零。因此在 WA3 外只余原墙例外，由 IA2 和 WA3 即得两窗结论。反向，若 \(E\le c_p/\ell\) 且 \(\mathcal A_R\ge \epsilon L\)，在同一好集上
\[
               G\ge E\exp(c_{p,\epsilon}E^{-1/3})
                         \ge \exp(c'_{p,\epsilon}\ell^{1/3}) .    \tag{WR4}
\]
末式只在充分晚格使用。也可用任意固定 \(D_0\) 作末指数常数，先将 \(E\ell\) 的门槛依它缩小。

## 同一个估计对协变谱的加强

下端 \(T=\nabla_V^*\nabla_V\) 作用在纯虚四元数场，记 \(P_\lambda\) 为谱投影，\(A_i\) 为校正后主对数，\(-1\) 任选可测主轴。设
\[
 a_\rho(\lambda)=\lambda[1+\log_+(\rho/\lambda)]^3,\qquad
 \mathcal W_\rho(A)=\sum_\lambda
       \min\{\rho,a_\rho(\lambda)\}\|P_\lambda A\|_2^2 .
\]
按 AS4 同一好下端没有零频。仅用真墙有
\[
                 \mathcal A_R/L\le C_p\mathcal W_\rho(A).          \tag{WR31}
\]
故 WA3 可在 \(E\le c_p/\ell\) 下只查 \(\mathcal W_\rho(A)\le c'_p\)。这里保留能量假设。相对 AS1 的权，发生变化的是 \(\rho\) 很小时对数内的比值。在同一好集上由 AS4 得 \(\rho/\lambda\le C_p\beta\)，故新权至多为 AS1 各谱权的常数倍。只比较权函数时，取 \(\rho=\beta^{-1},\lambda=\rho/\ell^2\)，新权为 \(O(\rho(1+\log\ell)^3/\ell^2)\)，AS1 权为 \(\asymp\rho\)。这里没有假定原圆上必有该本征值。

证明中将 WA1 的 \(g_i\) 全换成纯虚场 \(F_i\)，记所得一档二次型除 \(L\) 为 \(Q_s(F)\)。指数映射对弦距为一 Lipschitz 且与共轭等变，故 \(\mathcal A_R/L\le\sum_s Q_s(A)\)。置 \(e=\langle F,T F\rangle\)。对 \(|F_i|\) 作 WR3 的标量证明，边差平方和至多 \(e\)，AS4 恰给 \(\|F\|_2^2\le C_p L e\)。按 WR1 的单档比较有
\[
 Q_s(F)\le C_p\min\left\{
 \frac{\rho\|F\|_2^2}{s^2},
 (1+\log s)e[1+\log_+(\rho\|F\|_2^2/e)]\right\}.
\]
不需 \(F\) 小。设 \(H_n=8\cdot2^n\)，把所有 \(\lambda\ge\rho\) 合为一份，用第一界求和支付 \(C\rho\) 乘该份平方和。其余在
\(2^{-2H_n}\le\lambda/\rho<2^{-2H_{n-1}}\)
记作 \(F_n\)，从 \(n=0\) 起，取 \(H_{-1}=0\)。令 \(e_n=\langle F_n,T F_n\rangle\)。则
\(\sum_n H_n^3 e_n\le C\mathcal W_\rho(A)\)，因为 \((1+\log x)^3/x\) 在 \(x\ge1\) 有界。把档 \(s\) 按 \(H_{j-1}<\log_2s\le H_j\) 分组。固定一组由第二界得 \(n\ge j\) 贡献的二范
\[
 \Big(\sum_{s\ {\rm 属}\ j} Q_s(F_n)\Big)^{1/2}
    \le C_p H_j\sqrt{H_n e_n}
    = C_p 2^{j-n}\sqrt{H_n^3 e_n}.
\]
若 \(n<j\)，用第一界和 \(\rho\|F_n\|^2\le2^{2H_n}e_n\)，得上端 \(C2^{H_n-H_{j-1}}\sqrt{e_n}\)，至多 \(C2^{n-j}\sqrt{H_n^3 e_n}\)。各组内按 \(n\) 用二范三角，再按 \(j\) 用可和卷积核的二范界即得 WR31。这里只证明以墙价代入 WA3 的结论，未把协变频带当作任意非交换乘积。
