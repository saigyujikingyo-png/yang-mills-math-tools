# OB · 给定全部共同规范轨道后，轨道均值的谱尾也有障碍

**PROVED-DRAFT，真实有限格。** [GS](GAUGE.md) 只在同色星上平均。现让所有顶点共同作用于端片对 $(x,y)$，记此轨道为 $\mathcal G$。定义
$$
 \Gamma_c=\operatorname{Cov}(E[Y|z,\mathcal G]|z),\quad
 A_c=\Pi(\Gamma_c-J_z/2)\Pi .
$$
沿用 [NR](NEAR.md)、[SP3](../etd61-wilson-response-20270102/SPACE.md) 的同一场、记号及任一 Ward 校正。对任意固定 $0<a<b<1$、固定 $K\ge0$，在 $a\beta\le t\le b\beta$，$\beta$ 充分大时，
$$
 \boxed{ E\operatorname{Tr}(tA_c-KI)_+^2\ \gtrsim_{a,b}\ m t^{-10}e^{-12t}.} \tag{OB}
$$
$A_c=\Gamma_c$ 也成立。因而 $L=4h$、$\beta\to\infty$、$\limsup\beta/\log h\le B$ 时，在 $4Bc<1$ 的区间起点 c，连这项候选谱积分也发散。这里需要严格不等号。**轨道定义至关重要**，若 x 与 y 可分别独立规范变换，其轨道信息更少，本结论不直接适用。更没有从 $D\preceq\Gamma_c$ 推出对远端均方响应的下界。

## OB1 · 用可测的轨道函数测试条件均值

[NR3](NEAR.md) 的下界来自给定轨道后的旋转噪声，不能直接用于 $\Gamma_c$。参照[紧流形上的 Laplace–Beltrami 方法](https://arxiv.org/abs/0902.0333)，在未乘线性源的端片密度上用一次球面分部积分。令
$$
 p_t^0(x,y)=p(x,y)e^{-t\|Y\|^2/2},\qquad
 H_e=\frac{\Delta_{x_e}p_t^0}{\beta p_t^0},
$$
其中 p 是同一圆上端片的先验密度，积分用 Haar，$\Delta$ 取负谱号。端片的共同标架使 $p_t^0$ 在所有顶点的共同变换下不变，且固定单键球面 Laplacian 与左右乘法对易。故 $H_e$ 对 $\mathcal G$ 可测。取 $z_e=(R+\lambda)w$，其中 $|w|=1$，其余源固定。自伴性及 $\Delta X=-3X$、$|\nabla X|^2=1-X^2$，$X=w\cdot x_e$，给
$$
 h_\lambda=E[H_e|z]
 =\frac{(R+\lambda)^2}{\beta}(1-E[X^2|z])
 -\frac{3(R+\lambda)}{\beta}E[X|z].
$$
另一方面，按源微分后有
$$
 |\partial_\lambda h_\lambda|^2
 =|\operatorname{Cov}(H_e,w\cdot Y_e|z)|^2
 \le E[H_e^2|z]\ r_e^\top\Gamma_c r_e. \tag{1}
$$
$r_e$ 在 e 取 w，其他位置为零。有限格上各密度光滑严格正，微分与积分可换序。

**力的二阶矩。** 在原 Wilson 圆上把本切口时间键定为单位，再保留全体其余键。此换元保留乘积 Haar，积分余弧给 p。将 $e^{-t\|Y\|^2/2}$ 并入，时间面耦合变为 $\beta-t$。积分前的对数密度仅有六项含 $x_e$，每项为 $a_p f_p$ 加常数，$0\le a_p\le\beta$，$f_p$ 为实半迹。故 $H_e$ 是给定端片后一个全场量 $H_e^*$ 的均值，且
$$
 |H_e^*|\le18+12\beta\sum_{p\ni e}(1-f_p).
$$
确实对数 Laplacian 至多 $18\beta$，对数梯度平方至多 $6\beta^2\sum(1-f_p^2)$。给定端片后余弧条件律未变。由 [NR1](NEAR.md) 单面矩，$H_e^*$ 在**原始先验**下任一定阶矩一致有界。

## OB2 · 两根几乎相消的源

仍用 NR3 的星 S，出边 e、f 及外部两边 r、s 确定的 $\widehat U$。设 $R=\rho\sqrt\beta$，$\rho>0$ 为稍后固定的小常数，$0\le\lambda\le M$。在 Lebesgue 读数空间取如下管状区域：
$$
 |w-1|\le1/R,\qquad z_e=(R+\lambda)w,\qquad
 z_f=-Rw\widehat U+\omega_f,\qquad z_l=\omega_l\ (l\in S\setminus\{e,f\}),\quad |\omega|\le\delta.
$$
$\omega$ 为五根键合成的 20 维向量。$M,\delta>0$ 固定。以星外读数的真实边缘、w 在球冠上的均匀律及 $\omega$ 在小球上的均匀律组成概率测度 $\nu$，再乘 $d\lambda$。因 $d z_e=(R+\lambda)^3 d\lambda\,d\sigma(w)$，球冠面积为 $\asymp R^{-3}$，平移其余源不改变 Jacobian，管内体积因子上下均有与截止无关的正常数。

对真实场和外读数，将各星边转向为从中心出发。令
$$
 W_*=\sqrt\beta\bigg(
 \sum_{l=e,f,r,s}|Y_l-2x_l|+|x_e x_r-x_f x_s|
 +\sum_{l=r,s}|z_l/t-Y_l|\bigg).
$$
由单面亏损矩和高斯尾，$E e^{\epsilon W_*^2}=O(1)$ 对某固定 $\epsilon>0$ 成立，使用有限次 Hölder 即可。定义 $D_S=\sum_{l\in S}(1-x_l\cdot y_l)$。由 NR1 的六面联合矩及 $t\le b\beta$，对每个固定 C，
$$
 E[(1+|H_e^*|^2+W_*)e^{tD_S+C W_*}]=O_{a,b,C}(1) . \tag{2}
$$
先给 $e^{tD_S}$ 一个略大于一、严格小于 $1/b$ 的阶数即可。

给定外部读数，在真实先验的条件律中再对星中心作共同 Haar 旋转 q。写 $Y_l,x_l$ 为轮换前的代表。星上的源指数是 $q\cdot\eta$，$X=q\cdot(w\bar x_e)$，并且
$$
 |\eta-2\lambda w\bar x_e|
 \le C(\rho+M/\sqrt\beta)W_*+C\delta . \tag{3}
$$
这来自 $|\widehat U-\bar x_e x_f|\le C W_*/\sqrt\beta$，归一化读数与单位键的距离可用未归一读数与该键两倍的距离控制。星内 $e,f$ 的主项互消。这里即使 $W_*$ 大也用同一个全局不等式。

由 [NR2](NEAR.md) 的条件密度，给定星外读数后，星内读数密度为
$$
 (2\pi t)^{-12} e^{-12t-|z_S|^2/(2t)}
 E[e^{tD_S}D_H(|\eta|)\mid z_{S^c}].
$$
管内 $|z_S|^2/t$ 有界且 $D_H\ge1$，故真实读数律在管内支配 $c_0 t^{-12}e^{-12t}\,d\nu d\lambda$。利用条件 Jensen、(2)–(3)，
$$
 \int E[H_e^2|z]d\nu\le C_M ,\qquad
 \int |E[X^2|z]-F(2\lambda)|d\nu
 \le C_M(\rho+M/\sqrt\beta+\delta), \tag{4}
$$
其中 $F(u)=D_H''(u)/D_H(u)$。为核实第二个界，按每个代表对 q 取条件矩。球面指数族中单位分量平方均值对参数向量的方向导数为与单位分量的协方差，绝对值至多 1。参数取 $2\lambda w\bar x_e$ 时恰为 F。由 (3) 控制误差，给代表乘 $e^{tD_S}D_H(|\eta|)$，分母至少 1，分子由 (2) 积分。第一个界也可直接用未轮换场，$|\sum_{l\in S} z_l\cdot Y_l|\le|\eta|$。两式对 $\rho,\delta\in(0,1]$ 一致。没有假定外部给定后亏损矩逐点一致。

## OB3 · 同一根径向源的变化迫使轨道均值波动

$F(0)=1/4$，$F(u)\to1$，后者由球冠外的指数衰减。先取 M 使 $F(2M)>7/8$，再取固定小 $\rho,\delta$，最后令 $\beta$ 足够大。由 (4)，在同一个 $\nu$ 上，$\lambda=0,M$ 两个均值与各自 F 相差至多 $1/16$。从 OB1 公式和 $R=\rho\sqrt\beta$ 得
$$
 \int (h_0-h_M)\,d\nu\ge\rho^2/4.
$$
注意 $\nu$ 不随 $\lambda$ 变化，且 w 不变。沿管积分 (1) 并用 Cauchy，得
$$
 \int_0^M\!\int r_e^\top\Gamma_c r_e\,d\nu d\lambda
 \ge\rho^4/(16MC_M)>0.
$$
$r_e$ 是水平方向，按 NR4 有 $r_e^\top J_z r_e\le3/R^2$，该校正随截止趋零。对测度 $d\nu d\lambda/M$ 作 Jensen 并用管内真实密度下界，得单键费用至少为常数乘 $t^{-10}e^{-12t}$。对各键的正交径向方向先逐样本取谱 Jensen，再求和得 (OB)。不同管不必同时发生。

**限制。** 在两个端片分别旋转时，$p_t^0$ 中 $(\beta-t)x\cdot y$ 的残余权不再不变，故 OB1 的测试函数不能无条件用于独立双轨道。对共同轨道求均值也不是把 EX1 的 C 直接换成 $\Gamma_c$ 的理由。此处排查一种可能的高谱尾假设。[orbit.py](orbit.py) 检验球面分部积分、近抵消源和条件导数。
