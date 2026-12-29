# 固定空间格距，任意增长时长的真 Wilson 矩形

## 1　对数率

沿用 [STATIC](STATIC.md)。固定从 \(x\) 到 \(y=x+z\) 的有限空间路 \(\gamma\)，
两端取同一路的两次空间读数，中间沿两根时间柱连接，记其归一半迹期望为 \(W_\ell(\gamma)\)。
若空间为直线，就是普通矩形。只要求 \(\beta\)、三个空间周期和 \(\ell\) 均趋无穷，
时间周期 \(n\ge\ell\)，或每盒先取时间真空。没有时空长宽比限制。则
\[
 \boxed{\qquad
       -\frac{\beta}{\ell}\log W_\ell(\gamma)\ \longrightarrow\
                  a_z=3\,[g_3-g(z)] . \qquad}                     \tag{35}
\]
两根时间柱各步都要不同于本柱的其它步。允许走满一整圆。

先由条件独立及 [STATIC (32)](STATIC.md) 的全圆矩估计。
该页只在 \(\ell\) 个时间位置施加指数权，其余位置不改，仍得
\[
 |W_\ell(\gamma)|\le E\prod_{j<\ell}\|M_j\|
          \le \exp[-\ell c_D/(2\beta)+C_D\ell\beta^{-3/2}] .         \tag{36}
\]
对任意固定盒 \(D\) 适用，故负对数率下极限至少 \(a_z\)。
同一证明还给格距趋无穷时的下极限 \(3g_3\)，前提是每条端路的运输矩阵为酉矩阵。
没有给增长格距的下侧环期望。

反向估计须处理两个端点的费用。对固定有限实流试函数 \(F\)，按 (34) 的构造，
记 \(W_k(F)=E\operatorname{Re}\langle F(X_0),\mathcal M_{0:k} F(X_k)\rangle\)，
矩阵内积取半迹归一。\(M_F\) 为标量函数乘 \(F\) 的算子。
按 [FRAME §1](../physical-holonomy99/FRAME.md) 同一转移积分，
\[
 W_k(F)=\frac{\operatorname{Tr}(T^{n-k}M_F^* T_c^k M_F)}
                        {\operatorname{Tr}T^n},\qquad 0\le k\le n .
\]
\(k=0,n\) 时零次幂取恒等，因 \(M_F\) 保持对应变换律，端点投影可省。
谱展开为非负权乘两根的幂，故 \(W_k(F)\) 非负、对数凸。
\(W_0(F)=E|F(X)|^2\to1\)。对 \(1\le k\le n\)，记
\[
 d_k(F)=\sqrt{2[W_0(F)-W_k(F)]}.
\]
这是两端 \(F\) 以真实时间柱对齐后在 \(L^2\) 的距离，故有三角不等式。
对数凸及 \(0\le W_1(F)\le W_0(F)\) 给
\(d_k(F)\le\sqrt k\,d_1(F)\)。[STATIC §3](STATIC.md) 的固定模板计算在
\(n\to\infty\) 的真圆上同样适用，故可按任意 \(\eta>0\) 固定一份有限流，
使 \(\limsup \beta d_1(F)^2/2\le a_z+\eta\)。
另有 \(\|X_\gamma-F(X)\|_{L^2}\le C_{F,\gamma}/\sqrt\beta\)，
因系数和为一，有限路相差的空间磁面数固定。于是对每个固定整数 \(k\ge1\)
\[
 \limsup\sqrt{\beta(1-W_k(\gamma))/k}
             \le\sqrt{a_z+\eta}+C'_{F,\gamma}/\sqrt k .
\]
此处同一序列 \(n\to\infty\)，只把测试时长 \(k\) 固定。
再用裸路径本身的对数凸性及 \(W_0(\gamma)=1\)，
当 \(\ell\ge k\) 时 \(W_\ell(\gamma)\ge W_k(\gamma)^{\ell/k}\)。
对固定 \(k\)，\(W_k(\gamma)\to1\)，故上式左侧平方也控制
\(\limsup[-\beta\log W_\ell(\gamma)/\ell]\)。
先放大 \(k\)，再令 \(\eta\downarrow0\)。这避免在极小环期望上直接支付绝对误差。

## 2　多步奇异值的匹配

现在加回 [README (1)](README.md) 的几何条件。
对固定 \(z\) 及 \(\ell/\beta\to\tau<\infty\)，令 \(b_z=3g_3+g(z)\)，
\(\mathcal M=M_0\cdots M_{\ell-1}\)。多步奇异值按递减顺序在 \(L^1\) 趋于
\[
                 e^{-a_z\tau},\ e^{-b_z\tau},\
                            e^{-b_z\tau},\ e^{-b_z\tau}.           \tag{37}
\]
证明如下。由 [CHARGE (27)](CHARGE.md) 及收缩，
单步最大、最小奇异值分别是
\(1-a_z/\beta+o_{L^1}(1/\beta)\) 和 \(1-b_z/\beta+o_{L^1}(1/\beta)\)。
逐乘望远镜给最大值的上端与最小值的下端，均为所列极限加 \(o_{L^1}(1)\)。
又 \(W_\ell(\gamma)\le E\|\mathcal M\|_{\rm op}\)，
由 (35) 最大值上端取等，故它在 \(L^1\) 趋该常数。若 \(\tau=0\)
可直接用最小值下端。行列式的模为各步模之积，
同一望远镜给 \(e^{-(a_z+3b_z)\tau}+o_{L^1}(1)\)，
因此剩下三个有统一正下端极限的奇异值也都须达到各自下端。
这里最后一句可对 \([0,1]^4\) 上任意弱极限逐点看乘积。
若 \(\tau=0\) 时 \(\ell\) 有界，毋须使用 (35)。

于是固定或变化的空间点对、\(\ell/\beta\to\tau<\infty\) 均有
\[
 \tfrac14\operatorname{Tr}\mathcal M\mathcal M^*
   =\tfrac14\big(e^{-2a_z\tau}+3e^{-2b_z\tau}\big)+o_{L^1}(1).
\]
变化点对按有界位移的常值子列及发散位移的 [CHARGE (28)](CHARGE.md) 得到。
这一结论依赖真环下界，单看每步奇异值无法保证多步上端取得。
(35) 固定了空间格距，故空间的物理宽度随加细趋零，依然没有给出宏观禁闭。
