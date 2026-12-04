# 给指定相单独选择保留行

[共同选择器 (10)](SELECTOR.md) 的全局保留质量可以改成一条指定邻域的线性目标。这一步只选一个固定局域表，不用让所选热子空间逼近纯相投影。

取原相空间开集 O，取相多项式 g，$c\ge\sup_{\xi\notin O}|g(\xi)|^2$。将 g 的每个单项式用间隔 R 的站内有限时间串表示，在正时间半轴与反射面也留 R，记为 $L_R$。反射平方 $C_R=(\Theta_t L_R)L_R$。各项用同一留白补到相同宽度。写
$$
 e_R=\int \big|f_{C_R}(\xi)-|g(\xi)|^2\big|\,d\nu(\xi).
$$
按 [原分离串的聚类和一致可积性](../phase-rank/DISINTEGRATE.md)，先取原两极限后 $e_R\to0$。只用一个有限 R 时须给出所需误差，或在外层另取 R 的下极限。

对有限格，将半圆上的 $L_R$ 连同空传播写成算子 A，故 $\Phi_J(C_R)=\operatorname{Tr}J A^*A/Z$。定义
$$
 Y_R=Z^{-1}\gamma^{-1/2}\mathcal E(A^*A)\gamma^{-1/2}.
$$
这里 Z 是配分，$\mathcal E$ 与 [SELECTOR](SELECTOR.md) 相同。则 $Y_R\ge0$，$\operatorname{Tr}\gamma Y_R=\Phi_1(C_R)$，任意允许的 J 均有 $\operatorname{Tr}\gamma J Y_R=\Phi_J(C_R)$。在每个热块上取正部。对 m 项低窗费用和 $L>0$ 有
$$
 \begin{split}
 B_{m,L}(R,c)&=\min_{\lambda\in\mathcal P_m}
    \operatorname{Tr}\gamma\left(Y_R-cI-L\sum_a\lambda_a Z_a\right)_+\\
 &=\max_J\{\Phi_J(C_R)-c\operatorname{Tr}\gamma J
                   -L\max_a\operatorname{Tr}\gamma J Z_a\}.          \tag{12}
 \end{split}
$$
$\mathcal P_m$ 是概率单纯形。逐块求正部时没有同时对角化 $Y_R$ 和 $Z_a$。有限块极小极大和迹尾控制同前。独立旁观系统在 $L_R$ 的每小词上空传播，故 $A'=A\otimes T_S^{P/2}$，$Y'_R=Y_R\otimes I$。这使整个邻域目标的数值保持不变。

**充分检验。** 设共同能窗 E 及放大层 j 固定，余项和各上端满足 [SELECTOR 第 4 节](SELECTOR.md)。若某一固定 R 有
$$
  \inf_{m,L}\limsup_P\limsup_{a\downarrow0} B_{m,L}(R,c)>e_R,        \tag{13}
$$
则 O 内存在 $\Delta\ge E/k$ 的原支撑相。这里 a 是格距。如缺少 $e_R$ 的数值上端，可用左边关于 R 的上极限严格正替代。只要沿递增 R 有统一正余量，必能先挑到某个有限 R。

**证明。** 固定 R 后 $\Phi_1(C_R)$ 沿原提取一致有界。式 (12) 的右最优 J 使每项费用至多 $\Phi_1(C_R)/L$。在 (13) 中取严格上方的共同余量，按原次序抽取，所有固定试验的低能差都被压下，故 $\nu_J$ 满足 (11)。同时
$$
 \int(|g|^2-c)d\nu_J
   \ \ge\ \lim[\Phi_J(C_R)-c\operatorname{Tr}\gamma J]-e_R>0 .
$$
关键是 $\nu_J\le\nu$，误差可按未选相测度统一支付。O 外被积函数非正，所以 $\nu_J(O)>0$。对指定点的任意小邻域可独立用不同 g、R 和子列，只需 $E/k$ 有共同正下端。以坏集的开性即传给指定点。无需假设不同邻域的最优选择器相同。同一邻域的各测试却必须共用 J。

**对照。** 相空间只有两个等权点，低窗费用 $\operatorname{diag}(0,1)$。全局目标对所有 $L\ge1$ 都保留一半。若取 $Y_R=\operatorname{diag}(0,1)$、$c=0$，目标恒为零。取 $Y_R=\operatorname{diag}(1,0)$ 才保留一半。另一个独立因素是压缩内的相干性，见 [SELECTOR 第 3 节](SELECTOR.md)。式 (13) 要求一个下端，任何单一混合的正部值只能给上端。这里没有证明真实 Wilson 极限的 (13)。
