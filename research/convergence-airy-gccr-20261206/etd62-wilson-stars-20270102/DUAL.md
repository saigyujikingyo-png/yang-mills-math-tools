# DU · 两端片分别取完整规范轨道，均值谱尾仍可发散

**PROVED-DRAFT，真实有限格。** 续 [OB](ORBIT.md)。现在令 $\mathcal O=(\mathcal O_x,\mathcal O_y)$ 为两片**独立**顶点规范群的轨道对，$\Gamma=\operatorname{Cov}(E[Y|z,\mathcal O]|z)$，这正是 [SP3](../etd61-wilson-response-20270102/SPACE.md) 的较小矩阵。令 $A_\Gamma=\Pi(\Gamma-J_z/2)\Pi$。对每个固定 $0<a<b<1$、固定 $K\ge0$，当 $a\beta\le t\le b\beta$ 且 $\beta$ 充分大时，
$$
 E\operatorname{Tr}(tA_\Gamma-KI)_+^2\gtrsim_{a,b} m t^{-10}e^{-12t}. \tag{DU}
$$
也可取 $A_\Gamma=\Gamma$。故 $L=4h$、$\beta\to\infty$、$\limsup\beta/\log h\le B$、$4Bc<1$ 时，这种单侧余量的 EX2 型积分仍发散。此结论不覆盖临界等号，不对真实 D 给下界。

## DU1 · 先去掉整个时间面权

沿 [NS1](../etd60-wilson-cubes-20270102/NOISE.md) 和 OB1，记
$$
 P(x,y)=p(x,y)e^{-\beta x\cdot y},\quad
 H=\frac{(\Delta_{x_e}+\Delta_{y_e})P}{2\beta P},\quad
 k=\beta-t,\quad F=x_e\cdot y_e .
$$
P 是去掉整道切口耦合的端片密度，余弧非空并保留 Gauss 投影，故 P 及 H 在两端分别规范不变。OB1 的力矩控制适用，只需对两根键分别忽略已删掉的时间面。给定端片后余弧不变。用 OB2 同一管区 $z_e=(R+\lambda)w$，写 $U=R+\lambda,\ X=w\cdot x_e,\ X'=w\cdot y_e$。把 Laplacian 移到 $\exp(k x\cdot y+z\cdot Y)$ 上。由 $\langle\nabla_{x_e} F,\nabla X\rangle=X'-FX$ 得
$$
 h_\lambda=E[H|z]=
 E\left[\frac{U^2}{\beta}(1-(X^2+X'^2)/2)
 +\frac{k^2}{\beta}(1-F^2)
 -\frac{3k}{\beta} F
 +\frac{kU}{\beta}(1-F)(X+X')
 -\frac{3U}{2\beta}(X+X')\ \middle|\ z\right]. \tag{1}
$$
两个 Laplacian 同时用，交叉项才带 $1-F$。尤其第二项非负，下界时可以丢掉。按 OB1 的同一微分得
$$
 |\partial_\lambda h_\lambda|^2\le E[H^2|z]\ r_e^\top\Gamma r_e .
$$

## DU2 · 让抵消源先大、径向补偿再大

取 OB2 的 $W_*,D_S,\eta,\nu$。不同之处为 $R=\rho\sqrt\beta$ 中的 $\rho$ 要选为**大**的固定常数。先固定小 $\delta>0$，再取 $\rho$，再取 $M$，最后令 $\beta$ 足够大。以下 $o(1)$ 均先按 $\beta\to\infty$，对 t 一致。对固定 $\rho,M$，OB2 的 (2) 仍成立。把共同星旋转参数 $\eta$ 沿 $n=w\bar x_e$ 分解为 $p_\parallel n+\eta_\perp$。有
$$
 |p_\parallel-2\lambda|\le C\delta+C(R+M)W_*^2/\beta,\qquad
 |\eta_\perp|\le C\delta+C(\rho+M/\sqrt\beta)W_* . \tag{2}
$$
第一步比 OB2 多一阶，因为 $x_e,y_e$ 及来自 f 的 $x_f,y_f$ 经所用单位四元数变换对齐后，均为距 n 至多 $CW_*/\sqrt\beta$ 的单位向量，各自与 n 的内积误差恰为距离平方的一半。每个固定 $\rho,M$ 下，按 OB2 中分母至少 1 的估计，任意定阶 $W_*$ 后验矩及 $H^2$ 后验均值对 $\nu$ 的积分一致有界，常数可依赖 $\rho,M$。因而 (1) 的最后两项对 $\nu$ 积分为 $o(1)$，$|X-X'|$ 也如此。

在 $\lambda=0$ 处，先删去 $p_\parallel n$。对给定代表的球面旋转，X 为沿 n 的单位分量。与指数轴垂直的三个等价分量各有二阶矩至多 $1/3$。加回平行源改变二阶矩至多 $|p_\parallel|$，由球面协方差微分。因此取 $C\delta<1/12$，有
$$
 \int h_0 d\nu\ge \rho^2/2-3-o(1).
$$

在 $\lambda=M$ 处，关键是控制第二项且上界**不依赖已选的 $\rho$**。令 $L_*=\beta(1-F)\le W_*^2/2$，$D_H$ 如 OB2。由 (2) 和 $|\eta|\le2M+|p_\parallel-2M|+|\eta_\perp|^2/(4M)$，
$$
 e^{-|p_\parallel-2M|}\le
 \frac{D_H(|\eta|)}{D_H(2M)}
 \le e^{C\delta+C\delta^2/M+
 C[(R+M)/\beta+(\rho+M/\sqrt\beta)^2/M]W_*^2}.
$$
其中 $D_H$ 单调且对数 Lipschitz 常数为 1。取 $M\gg1+\rho^2$ 使 $W_*^2$ 系数足够小，再增大截止。由 OB2 的子高斯矩及 NR1 的 Hölder 余量，乘 $e^{tD_S}(1+W_*^2)$ 后右界的先验均值仅以 $a,b$ 控制。左界给出，以 $D_H(2M)$ 归一的条件分母在 $\nu$ 下除去 $o(1)$ 的集合后至少为 $e^{-C\delta}/2$，因为 $E[(R+M)W_*^2/\beta]=o(1)$。例外集可用前述固定 $\rho,M$ 的四阶后验矩和 Cauchy 消去。故
$$
 \int E[W_*^2|z]d\nu\le C_{a,b}+o(1)\quad(\lambda=M).
$$
于是 $k^2(1-F^2)/\beta\le2L_*$ 的积分有同类上界。对球面旋转 q，$|q-n|^2=2(1-q\cdot n)$。在 $p_\parallel\ge M$ 上，
$$
 E[1-X^2\mid\text{代表},z]
 \le 2(1-E[q]\cdot n)\le 3/M+|\eta_\perp|^2/M^2
$$
由 GS2 的球面均值界。$p_\parallel<M$ 的后验平均概率为 $o(1)$。所以
$$
 \int h_M d\nu\le C_{a,b}
 +\rho^2\big(3/M+C_{a,b}(1+\rho^2)/M^2\big)+o(1).
$$
系数与 $\rho$ 无关后，可先选 $\rho$ 足够大、再选 M 足够大使 $\int(h_0-h_M)d\nu\ge\rho^2/4$。

## DU3 · 结论的适用范围

照 OB3 沿管积分导数，使用固定 $\rho,M$ 的二阶力矩界和同一径向 Ward 校正，得 (DU)。管内真实读数密度下界的常数允许随 $\rho,M$ 很小。观察 $D\preceq\Gamma$ 不能反推 D 具有这些方向。反过来，$D\preceq\Gamma$ 允许用 $\Gamma$ 作响应上界时，必须保留方向或额外小权。特别不能把 (DU) 直接宣称为 EX1 的新微分估计。

[dual.py](dual.py) 检验双片积分恒等式及纵向误差阶。
