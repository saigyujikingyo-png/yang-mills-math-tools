# 从一次双倍圆的粗表恢复长圆热权

若短圆预测已好，可以只用同一次 2m 圆。关键是**先证明振幅近似**，再对奇异值作归一化降温。有限格不声称普通标签表的矩阵幂就是长圆标签的联合概率。

固定 [SHORT](SHORT.md) 的分组，令 $s=N/m\ge4$，可为实数。记 $D_{ab}=\Pr_{J_{2m}}(\alpha(X)=a,\alpha(Y)=b)$，$C_{ab}=\sqrt{D_{ab}}$。把 C 的奇异值降序写为 $\sigma_i$，不足处补零，定义
$$
     \tilde p_i=\sigma_i^s/\sum_j\sigma_j^s,\qquad
     p_i=\lambda_i^N/Z_N .
$$
s 用 $N/m$，因为开方表相应的振幅已传播 m 步。若 $\eta<1$ 是原式 (7) 的组均值误差，则
$$
 \boxed{\sum_i|p_i-\tilde p_i|
 \le\min\left(2,\frac{4s\, r^{1-1/s} u_m^{1/4}\sqrt{\eta}}{1-\eta}\right)
   =:\xi.}                                                            \tag{10}
$$
可用 (2) 的 $\eta$ 上端及 $u_m\le1$。任意带符号 r 维逼近的误差不能直接用于这里，必须控制同一组均值。

### 证明

令 $V e_a=1_a\sqrt{\rho_m/\pi_a}$，$\Pi=VV^*$，$H=T^m/Z_m$。组均值的定义给 $\operatorname{Tr}[(I-\Pi)H]=\eta$。$B=V^*HV$ 逐项非负，按块 Cauchy 有 $0\le B_{ab}\le D'_{ab}=\sqrt{u_m}\,C_{ab}$，且 $\|D'\|_2^2=\operatorname{Tr}H^2=u_m$。这里 2 为 Hilbert–Schmidt。故
$$
 \begin{split}
 \|H-VD'V^*\|_2^2
  &=2\sum_{ab}D'_{ab}(D'_{ab}-B_{ab})\\
  &\le2(u_m-\|B\|_2^2)
  \le4\operatorname{Tr}[(I-\Pi)H^2]
  \le4\sqrt{u_m}\,\eta .
 \end{split}
$$
倒数第二步把 H 按 $\Pi,I-\Pi$ 写成四块，两个非对角块范数相同。非负核用于逐项比较，不要求 C 半正定。

记 H 的本征值向量为 h，$D'$ 的奇异值向量为 d。奇异值平方距离至多矩阵差的平方范数，直接展开并对交叉迹用奇异值重排上界，迹类情形先有限秩逼近。故 $\|h-d\|_s\le\|h-d\|_2\le2u_m^{1/4}\sqrt{\eta}$。前 r 项质量至少 $1-\eta$，故 $\|h\|_s\ge r^{1/s-1}(1-\eta)$。归一向量的 s 范数距离至多 $2\|h-d\|_s/\|h\|_s$。两单位非负向量逐项取 s 次幂，沿线段积分导数并用 Hölder，所得 1 范数距离至多原 s 范数距离的 s 倍。即得 (10)。

### 给主线的两种接法

* 若 $r\sum_i\tilde p_i^2+2r\xi\le L^{b+o(1)}$，则 $r u_N$ 也满足同一上端，直接接原完整纯度条件。
* 更省的是假定 $\xi=o(1)$，对某个 $A=L^{b'}$，$0<b'<3k(1-\rho_*)$，有 $\sum_{\tilde p_i>A/(4r)}\tilde p_i=o(1)$。因为当 $p_i>A/(2r),\ \tilde p_i\le A/(4r)$ 时 $p_i\le2|p_i-\tilde p_i|$，其余重端只计一次，得 $s_A\le\sum_{\tilde p_i>A/(4r)}\tilde p_i+2\xi$。按 [LONG](LONG.md) 代回。

例如 $am/P$ 有固定正下界，$\log r=o(P)$，$\eta\le(1+e^{amE_0})^{-1}$，则 $r\xi\to0$。更一般只要 $\log r+\log s=o(am)$，$am\to\infty$，也可如此。短圆太短或组拟合昂贵时，(10) 可无信息。即使 $\xi$ 小，仍要付实际表上端与测量误差。若实测表与真表开方后的 Frobenius 误差至多 t，可在上面 $\|h-d\|_s$ 的预算加 $\sqrt{u_m}\,t$ 后再归一。所有统计事件需联合。

**失效诊断。** 单个粗组的 C 恒等于 $[1]$。非秩一正模型的真实长圆仍有多个非零热权。一般也不能从一张粗表单独认证 $\eta$，附加独立未观测的均匀 q 重因子使 C 完全不变、$u_m$ 除以 q。可对该因子加小正扰动让核逐项严格正，忽略它的粗表仍完全相同。[双倍圆精细对角](SHORT.md)或另证的短圆余量正是为排除此自由度。
