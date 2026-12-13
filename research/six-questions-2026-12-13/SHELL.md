# 原剪切的一条六次幂低窗上端

## 1　结论与同一归一

用第 86 轮 [READER §2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/READER.md) 的原同点 $J_{11}-J_{22}$ 物理二点，保留正自旋二、标量、光锥全部壳。$t_i\in[l,u]$ 每行两两不同，$l>0$。令
$$
 A=2\sum_i t_i,\quad G_{ij}=C(t_i+t_j),\quad
 D_n=\inf_{\mathbf1^*c=1}d(c),\quad d(c)=\frac{c^*G c}{C(2l)},\qquad
 \Omega_b=\frac{\int_{[0,b]} e^{-2lE}\,d\omega(E)}{C(2l)} .
$$
固定 $b>0$，记
$$
 d_0=201/200,\quad
 H(v)_{ij}=\frac1{120}\int_v^\infty E^5e^{-(t_i+t_j)E}\,dE,\quad
 K(v)=\mathbf1^*H(v)^{-1}\mathbf1,\quad
 \sigma=\frac{K(0)b^6}{720}.
$$
逆表只用已知时间点。置 $N=4059/1250$，若 $2lb\ge1/6$ 则可换为 $281/100$。则有
$$
 \boxed{\quad \Omega_b\le\frac{N b^6 K(d_0 b)}{720}D_n
                    \le\frac{N b^6 K(d_0 b)}{720}d(c).\quad}             \tag{S1}
$$
在 $d_0^6\sigma<1$ 时还可用
$$
 \Omega_b\le\frac{N\sigma}{1-d_0^6\sigma}D_n .
 \qquad
 \boxed{\quad A b\le1\ \Longrightarrow\
                 \Omega_b\le\frac{(Ab)^6}{221}D_n
                           \le\frac{(Ab)^6}{221}d(c).\quad}              \tag{S2}
$$
只需左式时，核验 $K(0)$ 是有理问题，只要时间点有理。右式对任意正实节点成立。这里的六次幂是低窗能量的积分次幂。没有把密度除以 $E^5$ 当作非降。后者对自旋二壳一般为假。

## 2　逐壳比较

令 $\lambda$ 为质量平方，$v=\lambda/E^2$。角平均时自旋二项为 $4+8x/3+16x^2/45$，$x=1/v-1$。乘 $\sqrt{E^2-\lambda}_+$，约去一个随 $\lambda$ 变化的正常数，得到 $E^5 h_2(v)$。另两种项同样写为 $E^5$ 乘以下因子
$$
 \begin{split}
 h_2(v)&=\sqrt{1-v}(1+11v/2+19v^2/4),\\
 h_0(v)&=(1-v)^{5/2},\qquad h_{\rm light}=1 .
 \end{split}                                                           \tag{S3}
$$
有质量壳一律在 $v>1$ 取零。壳权可能无限，只在正缓冲配对内以 Tonelli 积分，不取未缓冲总质量。

当 $\lambda>b^2$ 时分子为零。否则写 $y=\lambda/b^2$。在 $E\ge d_0 b$ 上自旋二因子至少一，因为 $h_2'(v)$ 的符号为 $40+10v-95v^2$ 的符号，$h_2(0)=1$ 且 $h_2((200/201)^2)>1$。所以对任意 $p(E)=\sum_i c_i e^{-t_i E}$，$\sum_i c_i=1$，
$$
    \int_0^\infty E^5 h_2(v)|p(E)|^2dE
       \ge120\,c^*H(d_0 b)c\ge120/K(d_0 b).
$$
分子至多 $b^6 N/6$，由第 3 节。对标量壳 $h_0(v)$ 本身随 $E$ 非降，将它按 $\mathbf1_{E\ge r}$ 的正混合处理。每个 $r\le b$ 的层分子至多 $b^6/6$，分母至少 $120/K(b)$。光锥即 $r=0$ 的一层。$K(b)\le K(d_0 b)$，故所有壳可用 (S1) 同一系数。先对每个给定的 $c$ 合并，最后才取下确界。

由 [EDGE §1](EDGE.md) 的点值法，$H(v)\succeq(1-K(0)v^6/720)H(0)$。故 $K(d_0 b)\le K(0)/(1-d_0^6\sigma)$ 在分母正时成立。$K(0)\le A^6$ 只需将 $G_1\succeq\mathbf1\mathbf1^*/A$ 作六次逐元 Schur 乘积。当 $A b\le1$ 时，用
$221(4059/1250)<720-(201/200)^6$ 得 (S2)。证明此处无需一般实指数的外部插值。

## 3　一个变量的真实最大值

以 $z=\sqrt{1-y}$，对 $k=0,1,2$ 记
$$
 B_k=6\int_{\sqrt y}^1 x^{5+k}h_2(y/x^2)\,dx
     =6(I_{4+k}+11y I_{2+k}/2+19y^2 I_k/4),\quad
 I_j=\int_{\sqrt y}^1 x^j\sqrt{x^2-y}\,dx .
$$
积分分部得
$$
 I_0=(z-y\operatorname{atanh}z)/2,\quad I_1=z^3/3,\quad
 I_j=(z^3+(j-1)y I_{j-2})/(j+2)\quad (j\ge2).
$$
在 $z=1$ 取连续值。所需的数是 $6\int_{\sqrt y}^1 e^{-2lb x}x^5 h_2(y/x^2)dx$，先去掉指数给 $B_0$。当 $2lb\ge1/6$ 用 $e^{-x/6}\le1-x/6+x^2/72$，给 $B_0-B_1/6+B_2/72$。后一式中 $B_1$ 没有反双曲函数项。

[shell.py](shell.py) 用 $\sum_{j=0}^{16}z^{2j+1}/(2j+1)$ 下控 $\operatorname{atanh}z$，乘 $y=1-z^2$ 后余项至多 $z^{35}/35$。所得两个多项式上端以 Bernstein 基和二等分验证，在整个闭区间分别严格小于 $4059/1250$ 与 $281/100$。第一项取 $z=187/250$ 用下端有 $B_0>3.24707375$。因此 3.2472 这个统一常数的相对损失很小。

**能否继续降低。** 固定时间节点，允许任意单独自旋二壳。在 $b\downarrow0$ 取 $\lambda=b^2(1-z^2)$，$0<z<1$ 固定。分子相对于 $b^6/6$ 趋 $B_0(z)$。除去共同壳因子的分母矩阵趋 $120H(0)$，由支配收敛及 $H(0)$ 正定，赋值范数亦收敛。故 $\sup_\omega\Omega_b/(D_n\sigma)$ 在此正壳类中趋 $\max_z B_0(z)$，位于 $(3.24707375,3.2472)$。未证明某个真实规范群的壳能逼近此最坏情况。

## 4　有限例与大表

运行 **python3 -B shell.py --layer layer-example.json**。用原例 $t=(1,3/2,2),\ l=1,\ b=1/12$。若真实 $d(c)\le1/200$，则
$$
     K(0)\in(23489.80950,23489.80951),\qquad
               \Omega_b<1.535110\cdot10^{-7}.
$$
另用 [EDGE](EDGE.md) 的非整数次约束得 $1.612198\cdot10^{-6}$。二者应取小。上面的假设仍需原场支付。对任意有理时刻，$H(v)$ 剥去两边对角指数后只剩有理矩阵，程序用精确有理逆及定向指数区间。另 24 组核验见 [shell-table.json](shell-table.json)。

接 [HANKEL (H3)](HANKEL.md)，沿稠密时间节点 $b=u/A,\ u$ 固定，$\sigma\to u^6/(720)^2$。这个断言只说参考表，不需要 Wilson 原谱密度近阈为正则变化。若 $u=1$，(S2) 第一式中的系数充分晚小于 $6.27\cdot10^{-6}$。它限制低窗所占比例，绝不意味着某一正宽窗完全消失。固定 $b$ 的频带则用 (S1)，要使其给零权仍需相应无界行的真实指数上端。
