# 只回拉一格的晚时余项

## 1　对象与新结论

普通四维各向同性纯 SU(2) Wilson，固定有限正 β。采用上游 [BLOCK §1](../propagated-cut/BLOCK.md) 的时间规、原切片 Markov 性、正自伴收缩 P 和局部条件律。空间立方周期至少四的时间真空，或另已建立同样性质的平移不变态。先固定一个这样的态。以下不把不同体积的收敛速度取上确界。

记 F 为同起点 xz、yz 两面的七条空间边，$v=\operatorname{sgn}(P_{xz}-P_{yz})$，$v_j=v(X_j)$，$\|v\|=1$。用实内积，复系数按共轭内积。写
\[
 c_j=(v,P^jv)=\int x^j\,d\mu,\quad D_j=c_jc_{j+2}-c_{j+1}^2,
 \quad \rho_n=c_{2n+1}/c_{2n},\quad w=P^n(P-\rho_n)v .
\]
要求 μ 在 $(0,1]$ 上至少有两个不同支撑点，即 $D_1>0$。这是谱部分唯一的非退化要求。两档可由上游 [INNOVATION](../propagated-cut/INNOVATION.md) 的 $Pv,P^2v$ 非共线取得。$w$ 是 $P^{n+1}v$ 对 $P^nv$ 的正交余项，**分母始终为**
\[
 W=\|w\|^2 = D_{2n}/c_{2n}.
\]
给定除第 0、1 片各 F 之外的全场为 $\mathcal B$，其条件期望为 K。固定过去和中央 F 外部为 $\mathcal R$，故 $\mathcal R\subset\mathcal B$。定义 $V_{\mathcal A}(w)=E|w(X_0)-E[w(X_0)|\mathcal A]|^2$。

**推论一。** 对这一个固定谱测度，
\[
 \lim_{n\to\infty}(V_{\mathcal B}(w)/W)^{1/n}
 =\lim_{n\to\infty}(V_{\mathcal R}(w)/W)^{1/n}=1.                 \tag{1}
\]
只放开中央七边、连未来都给定也成立。给旧信息再加中央 v 仍成立，证明见 [CUT](CUT.md)。这是平均损失的指数率。它允许份额趋零，不给逐外场下端。对 $P^nv$ 本身在 $\mu\{1\}=0$ 时也成立。固定宽度的晚移表见 [WINDOW](WINDOW.md)。

## 2　给未来留足真传播

$n\ge2$。令
\[
 Y=[P^{n-2}(P-\rho_n)v](X_2),\quad u=v_1,\quad
 \ell=G-u,\quad G\in L^2(X_{j\le0}).
\]
Y 可由给定信息 $\mathcal B$ 读出，且 $E[Y|X_{j\le0}]=w(X_0)$。于是
\[
 a=E[\ell w]=L+E[(K\ell)Y],\qquad
 E[((I-K)\ell)w]=L+E[(K\ell)(Y-w)],\qquad
 L=E[u(Y-w)].                                                     \tag{2}
\]
第一式用 $E[Gw]=E[GY]$，再把 $E[\ell Y]$ 投到外部。不能直接令 $E[uw]=E[uY]$。$\|Y-w\|^2=\|Y\|^2-W$。令 $S=E|\ell|^2$，若 $\|K\ell\|\le\epsilon$，则
\[
 \sqrt{V_{\mathcal B}(w)}\,\sqrt S
 \ \ge\ |L|-\epsilon\sqrt{\|Y\|^2-W}.                            \tag{3}
\]
对任意原场试词另有可读下端 $[|a|-\sqrt{U W}]_+^2/S$，$U\ge\|K\ell\|^2$。取 $S>0$。校正和扫描见 [SCAN](SCAN.md)。

全部量可按原源时距写成
\[
 \|Y\|^2=c_{2n-2}-2\rho_nc_{2n-3}+\rho_n^2c_{2n-4},\quad
 L=-A_n,\quad A_n=\rho_n(c_{n-1}-c_{n+1})-(c_n-c_{n+2}).
\]
对 $x>y>0$，括号 $x^{n+1}(1-y^2)-y^{n+1}(1-x^2)$ 严格正，且至少 $x^{n-1}(x^2-y^2)$，至多 $x^{n+1}$。直接交换变量得
\[
 A_nc_{2n}=\tfrac12\int (xy)^{n-1}(x-y)
 [x^{n+1}(1-y^2)-y^{n+1}(1-x^2)]\,d\mu(x)d\mu(y)>0.              \tag{4}
\]
因此净响应为负，编码正行时可取 $-\ell$。相同分母的迟滞成本有
\[
 1\le \|Y\|/\sqrt W\le \sqrt{D_{2n-4}/D_{2n}}.
\]
这是两列 Gram $G_n\preceq G_{n-2}$ 白化后两个本征值均不超过 1，最小值至少为行列式比。右侧随 n 非增，因为 $D_i=\tfrac12\int(xy)^i(x-y)^2d\mu^2$ 是正矩。

## 3　相对精度只需次指数

写 $B=\sup\operatorname{supp}\mu$，$B_*=\sup\{xy:x>y>0$ 为支撑点$\}$。$D_j^{1/j}\to B_*$，$c_{2n}^{1/n}\to B^2$。式 (4) 的上、下端都是固定非负权乘 $(x^2y)^{n-1}$，在每个正的严格分离点对附近有正质量。故
\[
 (A_nc_{2n})^{1/n}\longrightarrow\sup_{x>y>0} x^2y=BB_*,
 \qquad A_n^{1/n},\,W^{1/(2n)}\longrightarrow B_*/B.              \tag{5}
\]
这里上确界只在支撑点上取。孤立顶时先取 x 为顶，非孤立时两点可共同逼近顶。$B_*/B$ 在孤立顶时可能严格小于 B。

取 $\epsilon=A_n/(4\|Y\|)$。由 (2) 中的 $L$ 及 Cauchy 有 $0<\epsilon\le1/4$，且 $\log(1/\epsilon)=o(n)$。下一节给 $\|K\ell\|_\infty\le\epsilon,\log(1+\|\ell\|_\infty)=o(n)$。式 (3) 的右端至少 $3A_n/4$，从而 (1) 成立。即使用 [SCAN](SCAN.md) 的有限扫描使 $\sqrt U\le2\epsilon$，可读净响应也至少 $A_n/4$。取普通幂时 $Y=P^{n-2}v(X_2)$，$L=c_{n-1}-c_{n+1}>0$，无 1 原子时 $L^{1/n}\to B$，证明相同。若有 1 原子还需去掉它。

最后固定 $\mathcal R$，以仅含过去电面与本片磁面的归一 Haar 密度为共同参照。给出未来时，中央七边相对该参照的密度在 $[e^{-14\beta},e^{14\beta}]$。不读未来时是这些密度的混合。两者比至少 $e^{-28\beta}$。取对全部常数的平方误差下确界即可将 $\mathcal R$ 的期望损失乘此因子传给只释放中央七边的条件方差。外场含 v 时改在指定符号半域重新归一，仍可用同一比较。

## 4　一次七边回拉的有限排程

给定 $\mathcal B$，令 $x=X_0^F,y=X_1^F$。实际联合律为
\[
 p_-(x)p_+(y)e^{\beta\sum x_e\cdot y_e}\,dx\,dy/Z_{\mathcal B}.
\]
两端各自归一，$p_-$ 只读过去与中央外部。各端的未归一对数绝对值至多 $35\beta$，故 $e^{-70\beta}\le p_\pm\le e^{70\beta}$，$Z_{\mathcal B}\ge e^{-7\beta}$。用中间未归一电核的乘积 Haar 积分算子 $\mathcal K$。设
\[
 H(y)=v(y)(\mathcal K p_-)(y),\qquad
 G(x)=\frac{(\mathcal K^{-1}\Pi_{4d}H)(x)}{p_-(x)} .
\]
$\Pi_{4d}$ 保留各边球谐次数**之和**至多 $4d$。求逆只发生在此有限空间。$p_-$ 的归一常数在 G 中相消。过去词要读第 −1 片和第 0 片相邻磁面。G 取中央条件像后可能不局域。

积分 x 后，$K\ell=\int p_+(\Pi_{4d}H-H)/Z_{\mathcal B}$。将 $p_+$ 的分子按指数次数 d 截断，分母不动。每项总次数至多 $4d$，故被正交消去，其余项上确界至多 $e^{70\beta}(35\beta)^{d+1}/(d+1)!$。又 $\|H\|_2\le e^{7\beta}$，从而
\[
 \|K\ell\|_\infty\le e^{84\beta}\frac{(35\beta)^{d+1}}{(d+1)!}.
\]
按上游 [BLOCK (4)](../propagated-cut/BLOCK.md)，单边 j 次谐波的未归一乘子至少为 $(\beta/2)^j/(j+1)!$。利用总次数及单边 j 次维数 $(j+1)^2$，
\[
 \|G\|_\infty\le e^{77\beta}(4d+1)^{21/2}
        \max(1,2(4d+1)/\beta)^{4d}.                                 \tag{6}
\]
确切地说，$(j+1)!\le(4d+1)^j$，全部表的点值平方和至多 $(4d+1)^{21}$。取达到精度的最小非负 d，固定 β、$\epsilon\downarrow0$ 时 $\log(1+\|G\|_\infty)\le(4+o(1))\log(1/\epsilon)$，由阶乘对数即得。常数在生产点非常大。这里控制数学试词的范数和支架，未计算全部系数，也未证明所需独立样本数为次指数。
