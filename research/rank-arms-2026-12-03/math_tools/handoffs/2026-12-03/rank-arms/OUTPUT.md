# 用一个普通圆的两个半圆核，只计局域源实际打到的方向

## 窗口和两个普通核

在 [seed7-explore `4](../corner-team/seed7-explore.md) 的同一有限原格、同一宏布局和第 j 级最终词上讨论。物理周期 P，时间转移 $T^s=e^{-sH}$，只保留正热权支撑。令 $Z=\operatorname{Tr}T^P$，$\gamma=T^P/Z$，热权 $p_i$。$A_X$ 为宽 w 的带源算子，标签权 $\pi_X$，$\tau>w$，两侧分离且格步合法。取
$$
 G=T^{P/2}/\sqrt Z=\sqrt\gamma,\qquad
 F_X=\frac{\sqrt{\pi_X}}{\sqrt Z}\,
 T^{(\tau-w)/2} A_X T^{(P-\tau-w)/2}.
$$
F 表示以 X 分块的一行。将 $F_X|i\rangle=\sqrt{\pi_Xp_i}\,v_{iX}$，记 $C_i=\sum_X\pi_X|v_{iX}\rangle\langle v_{iX}|$。则
$$
 \nu_\tau(i,l)=p_i(C_i)_{ll},\quad
 \|F\|_{\rm HS}^2=\nu_\tau(\mathbb R),\quad
 K=\operatorname{Tr}\left(\sum_i\sqrt{p_i}C_i\right)^2=K_A(\tau).
$$
仅在热权为零的核空间延零。有效词、四词矩、实轴放大及支撑相传递继续按上游假设。这里只处理最终低能差读取。

## 连续阈值不需要选择简并基

给定 $Q=e^{PE}$，阈值 $s>0$，令
$$
 L_s=\frac{QG^2}{QG^2+sI},\quad D_s=\frac{G}{G^2+sI},\quad
 H_s=[L_s F_X D_s]_X,\qquad B_s=H_sH_s^* .
$$
D 在每个入端副本相同。两个逆只在有限 s 求，且 $\|D_s\|\le1/(2\sqrt s)$。定义
$$
 W_Q=\int_0^\infty \operatorname{Tr} B_s\,ds,\qquad
 \Phi_\theta(Q)=\int_0^\infty\sum_l\min\{\theta,\sigma_l(H_s)^2\}\,ds.
$$
对每个 $\theta>0$，
$$
 \boxed{\frac13\nu_\tau\{\omega\le E\}\le W_Q
 \le\Phi_\theta(Q)+\frac{K}{12\theta},\qquad 0\le\Phi_\theta(Q)\le W_Q.} \tag{1}
$$
包括负能差和零原子，先不做任何消去。

**证明。** 有
$B_s=L_s(\sum_i [p_i/(p_i+s)]^2 C_i)L_s$。
按矩阵元非负求和再换元 $s=p_i v$，
$$
 W_Q=\sum_{i,l}\nu_\tau(i,l)\,\psi(Qp_l/p_i),\qquad
 \psi(x)=\int_0^\infty\frac{1}{(1+v)^2}\left(\frac{x}{x+v}\right)^2dv .
$$
$\psi(1)=1/3$，函数单调，$\psi(x)=x\psi(1/x)$，故
$\min(1,x)/3\le\psi(x)\le\min(1,x)$。特别地对 $\delta>0$，
$$
 W_Q\le\nu_\tau\{\omega\le E+\delta\}+e^{-P\delta}\|F\|_{\rm HS}^2.
$$
开窗内部可以用更精确的下端 $\psi(e^{P\delta})\to1$ 读取 $\omega\le E-\delta$。对 $x\ne1$ 也可用 $\psi(x)=x(x^2-1-2x\log x)/(x-1)^3$。

压缩 $L_s$ 的两侧乘法不增 HS 范数。去掉两侧后，交叉项 $\operatorname{Tr}C_i C_k\ge0$。Cauchy 和
$\int_0^\infty[p_i/(p_i+s)]^4ds=p_i/3$
给
$$
 \int_0^\infty\operatorname{Tr} B_s^2\,ds\le K/3 .
$$
用 $(x-\theta)_+\le x^2/(4\theta)$ 得 (1)。可先截有限热谱再以正和与 HS 收敛过极限。无需交换不对易的 $L_s,C_i$。

## 可分层换词的费用

每个 s 的被积量恰为
$$
   \inf_{\text{有限秩 }D}\{\theta\,\operatorname{rank}D+
                                    \|H_s-D\|_{\rm HS}^2\}.            \tag{2}
$$
这由奇异值截断逐项取小得到。可为每层换空间，层与层不要求可交换。令 $r_s$ 是选定秩，$T_s$ 为剩余平方误差，另有不必挑 $\theta$ 的版本
$$
         W_Q\le\int T_s\,ds+\sqrt{(K/3)\int r_s\,ds}.                 \tag{3}
$$
因为前 $r_s$ 个平方奇异值之和至多 $\sqrt{r_s\operatorname{Tr}B_s^2}$。与共同 Y 的[原式 (17)](../corner-team/seed7-explore.md)相比，本式改为热权尺度上的实际带源矩阵，不必先对每个入端找子空间，也无需用完整热谱排列的坏端作误差。它没有证明每个输入都更便宜。

**如何接回原问题。** 对固定 j 和 $b<2j+1$，取 $\theta=P^{-b}$。依 [RANK 的实轴估计](../rank-shift/RANK.md)取 $b<\alpha<2j+1$，则 $K/\theta=O(P^{b-\alpha+o(1)})$。如对该级要求的每个固定基础词及好宏布局，先细化再扩盒有 $\Phi_\theta(e^{PE})\to0$，则同一上游谱传递给
$\Delta\ge E/4^{(j-1)(j+2)/2}$。用 (3) 时只需 $\int T_s\to0$ 且 $\int r_s\le P^{b+o(1)}$。固定宏表最后才放大，剥离导数和处理零原子的次序不变。只测一个裸磁词只能诊断该词。由 (1)，在这个 K 预算下 $\Phi_\theta$ 与软窗口本身只差小量。因此仅命名这个量不构成新的动力学输入，价值在可独立给出低秩试核及其误差。

## 旁观系统逐项消去

把源替换为 $A_X\otimes T_S^w$，旁观热权归一为 $q_a$。于是 $G'=G\otimes\sqrt{\gamma_S},F'_X=F_X\otimes\sqrt{\gamma_S}$。按旁观基排列直和，
$$
 H'_s=\bigoplus_{a:q_a>0} H_{s/q_a},\qquad
 \Phi'_\theta=\sum_a q_a\Phi_\theta=\Phi_\theta .                     \tag{4}
$$
W、K 及 (3) 的两个积分对照搬的方案也各自不变。这里 s 从零积分至无穷，不能用同一有限截断宣称精确不变。旁观系统即使有很大重数或非等权热谱也一样。该性质限于**真的因子分解和正确的空传播宽度**。忽略源与余场的弱相互作用、把旁观上的 $T_S^w$ 写成恒等或只保留总动量，都没有此保证。

例如两态活跃热权 $(9/10,1/10)$，$M=2,Q=4$，原坏端率零。附加热权 $(4/5,1/5)$ 后降序表为 $(.72,.18,.08,.02)$，第一项恰取等，坏端率 $.72$。同一局部源的 (4) 则完全不变。附加因子可用对称和反对称特征向量实现严格正的二态转移核。此例只针对全迹排序的敏感性。

[从同一热圆上控 (2) 的有限步骤](CELLS.md)保留两份真实半臂的同位置交乘。端片粗表本身可能看不见整个源。
