# 在端片算秩，在原分离位置付四词矩

[OUTPUT](OUTPUT.md) 的 $\Phi_\theta$ 还可在更靠近端片的位置求上端。这个变换只用于检验。分离四词矩 K、谱权和最终的原词几何全部保持在原 $\tau$。

## 1　单侧谱窗让时间移动无须付整个词的范数

取同一个自伴 $A_X$，$w\le\tau_0\le\tau<P/2$。$F^0$ 只把 F 的 $\tau$ 改为 $\tau_0$。允许在 $\tau_0=w$ 贴边。固定 $R>1$，$d=(\tau-\tau_0)/(2P)$，
$$
 c_R=\frac{R^3-1}{3(R+1)^3},\qquad
 \boxed{c_R\nu_\tau([0,E])\le
          R^{4d}\Phi_\theta(Q;F^0)+\frac{K_A(\tau)}{12\theta}.}        \tag{12}
$$
$Q\ge e^{PE}$。$\Phi_\theta$ 仍按原热权全谱做左右滤波。$K_A(\tau_0)$ 不出现。

**证明。** 在热权本征基，$F_{li}=(p_l/p_i)^d F^0_{li}$。对每个 s，在 $H_s(\tau)$ 左侧只取 $p_l\le Rs$，右侧只取 $p_i\ge s/R$，所得矩阵为 J。J 可由 $H_s(\tau_0)$ 左乘 $(\gamma/(Rs))^d$ 在保留行上的截断，右乘 $(s/(R\gamma))^d$ 在保留列上的截断，再乘 $R^{2d}$ 得到。两截断都是收缩，故
$$
 \sum_j\min(\theta,\sigma_j(J)^2)\le
 R^{4d}\sum_j\min(\theta,\sigma_j(H_s(\tau_0))^2).
$$
因为 J 还是原分离矩阵的行列压缩，$\int\operatorname{Tr}(JJ^*)^2\le K_A(\tau)/3$。对每个 $0\le E_l-E_i\le E$，有 $p_i/Q\le p_l\le p_i$。当 $p_i/R\le s\le R p_i$ 时该元一定被保留，其两边滤波权的平方乘积至少 $(1+s/p_i)^{-4}$。在该区间积分恰为 $p_i c_R$。最后用 [OUTPUT (1)](OUTPUT.md) 的平方截断不等式得到 (12)。证明中的截断只用于不等式，根本不要求从样本定位这两个谱投影。

对每个自伴标签，正能差 $\omega>0$ 的反向权与正向权之比为 $e^{-(P-2\tau)\omega}$。所以
$$
 \nu_\tau((-\infty,E])\le 2\nu_\tau([0,E])
     + e^{-(P-2\tau)E}\|F\|_{\rm HS}^2.                              \tag{13}
$$
零原子在左侧只计一次。对非自伴源需先配齐反向词，不能直接沿用 (13)。取 $R=1+P$，固定物理时距后 $c_R\to1/3$ 且 $R^{4d}\to1$。因此 (12) 和 (13) 与分离侧的 $\Phi_\theta$ 一样给出充分检验。若 $\tau$ 或词宽变化，还要核 $d\log R$ 及反向指数。此处没有在贴边位置使用分离矩上界。

## 2　真正的单片乘法词

$w=\tau_0=0$，$A_X$ 为片上实函数 $O_X$ 的乘法算子时，
$$
 H_s^0=[\sqrt{\pi_X}B_{s/Q}(G)\, O_X\, B_s(G)]_X,\qquad
 B_s(G)=G^2(G^2+sI)^{-1}.                                             \tag{14}
$$
这样只需原 N 圆的**无源**对径片表和片上词。不需要求带源桥的条件均值。一般正宽的重整化词只适用 (12)，不能径直按 (14) 处理。

取片上有界试词 $o_X$，记
$$
 A_o^2=\|\sum_X\pi_X |o_X|^2\|_\infty,\quad
 \epsilon_o^2=\sum_X\pi_X E_\rho|O_X-o_X|^2 .
$$
在 [CELLS](CELLS.md) 的同一有限分割上，$o_X$ 分片常数，$\widehat G=(\sqrt{d_{ab}})$ 取真实无源表或有误差预算的表，$\|G-\widehat G\|_{\rm HS}\le e_G$。以表和对角试词代入 (14) 得 $\widehat\Phi_\theta$。则沿**整个** s 轴
$$
 \boxed{\sqrt{\Phi_\theta(Q;F^0)}
  \le\sqrt{\widehat\Phi_\theta}+\epsilon_o+
       \frac{2}{\sqrt3}(\sqrt Q+1) A_o e_G .}                         \tag{15}
$$
这里给的是绝对误差，粗表不必准确。误差中的 $\sqrt Q$ 可能极大。

证明先固定正实数 x，计算
$$
 \int_0^\infty\left|\partial_x\frac{x^2}{x^2+s}\right|^2ds
       =4\int_0^\infty\frac{v^2}{(1+v)^4}dv=4/3.
$$
对两个实数沿线段积分用 Minkowski，在零点由连续性接上，负数同样成立。再在 G 和 $\widehat G$ 各自的本征基中取混合矩阵元，得到
$\int\|B_s(G)-B_s(\widehat G)\|_{\rm HS}^2ds\le(4/3)e_G^2$。
这是 HS 不等式，不需要不同谱函数的算子范数比较。先改试词，去掉左收缩，利用 $\int B_s(G)^2ds=\gamma$，其在整个 s 上的平方成本至多 $\epsilon_o^2$。再依次替换两个滤波器，未换的一侧是收缩，试词平方和按 $A_o^2$ 控制，左滤波器换元付 Q。最后 (2) 每个阈值的费用开根对 HS 差为 1-Lipschitz，因可复用同一候选有限秩矩阵。在 s 上再用 Minkowski 即得 (15)。

表积分可按单调左端点分段。空掉 $(0,\delta)$ 和 $(D,\infty)$ 时，上端分别为
$$
 A_o^2\sum_i\frac{\delta\hat p_i}{\hat p_i+\delta},
 \qquad A_o^2\sum_i\frac{\hat p_i^2}{\hat p_i+D},\quad
 \hat p_i=\lambda_i(\widehat G^2).
$$
若按真 G 估计这两端，则可用 $A_o^2(k\delta+\tau_k)$ 与 $A_o^2 U/D$，直接接[同圆条件重抽 (11)](POSTERIOR.md)。粗格的低秩表单独取极小值会低估真费用。没有 $e_G$ 和 $\epsilon_o$ 的上端，表内小量只用于诊断。

## 3　单独估计源误差时也无需逐个小 s 放大

对任意 $F_0$，在 G 不变时，
$$
 \left|\sqrt{\Phi_\theta(Q;F)}-\sqrt{\Phi_\theta(Q;F_0)}\right|
 \le \|F-F_0\|_{\rm HS}.
$$
去掉左收缩后 $\int D_s^2 ds$ 为正热权支撑投影。由此得到所示不等式。若 $F_0$ 由真实 G 乘一个给定的端片预测 $u_X(y,x)$ 组成，右侧平方恰为两独立半臂的中心化交乘，即 [CELLS (5)](CELLS.md) 第一项的平方。允许用成对的有符号观测，从同一原圆直接核对。此处没有把 G 的离散误差一并免除。
