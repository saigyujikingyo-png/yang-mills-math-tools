# 第 86 轮 Müntz 指数的核对与有限低窗

## 1　哪个阈值能读到

沿用 [READER (49)–(50)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/READER.md) 和 [MUNTZ (52)–(58)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/MUNTZ.md)。设实节点 $0<l\le t_i\le u$ 每行两两不同，可以随 $n$ 重选，$S=\sum_i t_i$，$A=2S$，$W=\sqrt A$。    

$$
 C(t)=\int e^{-tE}d\omega(E),\qquad m=\inf\operatorname{supp}\omega,\quad
 G_{ij}=C(t_i+t_j),\qquad
 D_n=\inf_{\sum c_i=1}\frac{c^*G c}{C(2l)} .                              \tag{M1}
$$

以下在第 86 轮同一点真实 $J_{11}-J_{22}$ 曲线上使用。支撑相传递仍依赖该稿所列的应力匹配、平移荷与局域性。$[m/2,m]$ 夹住的是全部支撑相谱隙的下确界。逐相可用 $\Delta_\xi\ge m/2$。只据混合表不能把 $\Delta_\xi\le m$ 分发给每一相。

**核查结论。** (57) 的 32 和 (58) 的 64 在原归一下正确。两项可向前拓展。给每个有限 $n$，无需已知 $m$，仅用一份归一反射平方即可上控同源任意低窗。另见 [KERNEL](KERNEL.md) 的精确首项以及 [RATIONAL](RATIONAL.md) 的显式试词。这里全是逐个物理布局匹配之后的陈述。

## 2　常数 32 的独立核验

令 $\mathcal V_n=\operatorname{span}\{e^{-t_i E}\}$。在 $L^2(0,\infty;dE)$ 用顺序正交基 $f_j$。其 Laplace 变换为

$$
 F_j(z)=\frac{\sqrt{2t_j}}{z+t_j}\prod_{i<j}\frac{z-t_i}{z+t_i},
 \qquad K_n(x)=\sum_j |f_j(x)|^2 .
$$

在 $t_i$ 上的零点、$-t_j$ 处留数乘 $F_j(t_j)$ 分别给正交性与单位范数。对任意 $v\in\mathcal V_n$，$|v(x)|^2\le K_n(x)\|v\|_2^2$，可以取等。右移在半线上收缩，故 $K_n(x)\le K_n(0)=A$ 对 $x\ge0$ 成立。

写 $A_j=2\sum_{i\le j}t_i$。由取留数的同一生成函数

$$
 \frac{f_j(-r)}{\sqrt{2t_j}}=\sum_{k\ge0} c_{jk} r^k/k!,\quad
 \sum c_{jk} z^k=\frac{\prod_{i<j}(1+t_i z)/(1-t_i z)}{1-t_j z}.
$$

右端系数均非负，逐项受 $1/(1-A_j z)$ 控制。对数系数也非负，一次项为 $A_j-t_j$。取 $k=\lfloor\sqrt{r(A_n-t_n)}\rfloor$ 给末行下端。取 $z=\sqrt r/(\sqrt{A_j}+u\sqrt r)$，利用 $\log\sum c_{jk}z^k\le A_j z/(1-u z)$，得

$$
 f_j(-r)\le\sqrt{2t_j}\min\{\exp(A_j r),\exp(2\sqrt{A_j r}+u r)\},
 \quad
 \log K_n(-r)=4\sqrt{Ar}+O_{r,l,u}(\log(n+1))                             \tag{M2}
$$

对各固定 $r>0$ 成立。后一式的倍数 4 含一次取平方。$r=0$ 恰为 $\log A$。在 $E\ge r>m$ 上有 $d\omega(E)\ge c_r dE$ 时，(M1) 倒数至多 $C(2l)K_n(-r)/c_r$。反向把所有 $t_i$ 减 $\varepsilon\in(0,l)$，用新空间单位向量 $v$ 达到 $K_n^\varepsilon(-m)$。$p(E)=e^{-\varepsilon E}v(E-m)$ 落在原空间，分母积分至多 $(A-2n\varepsilon)C(2\varepsilon)$。以 $r\downarrow m,\ \varepsilon\downarrow0$ 收尾，零阈时用单个系数给 $D_n\le1$。得到

$$
             \lim_n\frac{\log^2(1/D_n)}{32 S}=m .                        \tag{M3}
$$

因为 $(4\sqrt{A m})^2=32 S m$，$D_n\le e^{-c\sqrt S}$ 在无界子列上才给 $m\ge c^2/32$。整个推导不要求节点间距下端。单行 (55) 用的是 $f_n$，增长指数为 $2\sqrt{2S(b-m)_+}$，相应常数为 8，不能和 (M3) 互换。取 $C(t)=1/t$ 时 $D_n=l/S$，可逐阶核对零阈分支。

## 3　一个有限平方就可排除大份额的低窗

假设 $d\omega(E)=\rho(E)dE$，$\rho$ 非负、非降、取右连续版本。允许任意多次跃升，允许从零起。设

$$
 \Omega_b=\int_0^b e^{-2l E}d\omega(E)/C(2l),\quad
 d(c)= c^*G c/C(2l),\quad \sum c_i=1 .
$$

则对每个 $b>0$ 有

$$
 \boxed{\quad\Omega_b\le D_n\, U_n(b)\le d(c)\,U_n(b),\qquad
 U_n(b)=\max_{0\le r\le b} K_n(-r)\int_r^b e^{-2l E}dE .\quad}          \tag{M4}
$$

这是对全部非降密度的最佳常数。事实上把 $\rho$ 表成高度层 $\mathbf1_{E\ge r}$ 的正混合，含原点的初值。对每个 $r$，在该层上 $\int_r^\infty |p|^2dE\ge1/K_n(-r)$，由对 $p(r+\cdot)$ 在 $-r$ 点使用再生核即得。先逐层再积分。若只取最大点的那一层，$p$ 取其极小向量，则同时取等。最佳性说的是这个密度类，不要求每层都存在为真实应力。

$K_n(-r)$ 单调增加，另一因子单调减少。因此在 $[r_0,r_1]$ 上取核的右端与积分的左端给上端，任一同点代入给下端。可用 $K_n(-r)=v^* H^{-1}v,\ v_i=e^{t_i r},\ H_{ij}=1/(t_i+t_j)$。这里求逆的是已知的 Cauchy 表。以原场测得的 $G$ 只须验证给定 $c$ 的一行。简单版本是 $U_n(b)\le A b\,\exp(4\sqrt{Ab}+2ub)$。把 (M4) 代回原曲线还给

$$
  C(2l+h)/C(2l)\le e^{-b h}+
                  (1-e^{-b h})\min(1,U_n(b)d(c)),\qquad h\ge0 .           \tag{M5}
$$

下端已知的正权也可反向否决过小的声称 $d(c)$。没有多次独立使用同一个共同分母。

## 4　剪切源的强化

[READER §2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/READER.md) 还允许 $\rho(E)/E^{15/4}$ 非降。对自旋二壳作球平均，$\mathbb E\,n^\top A_0^2n=2/3,\ \mathbb E(n^\top A_0 n)^2=4/15$，这里 $A_0=\operatorname{diag}(-1,1,0)$。以 $u_0=E^2/\lambda-1>0$，忽略常正因子，密度为 $\sqrt{u_0}P(u_0)$，$P(u_0)=45+30u_0+4u_0^2$。其对数斜率减 $15/4$，乘 $4u_0P(u_0)$ 等于

$$
 (20u_0+58)(u_0-17/10)^2+22u_0/5+619/50>0 .                           \tag{M6}
$$

标量壳斜率至少为 5，光锥项为 5，各自延零再混合即可。这里用到真实张量分解，只有 (50) 无法推出 (M6)。因而 $C(t)t^{19/4}$ 非增，按 $x=tE$ 换元可见。

取 $a=19/4$。将密度按 $E^{a-1}\mathbf1_{E\ge r}$ 分层。令 $L=\int_r^\infty|p(E)|^2dE$，则 $\sup_{E\ge r}|p(E)|^2\le AL$。在总质量和点值上界下，把质量塞在最左长 $1/A$ 的区间能使递增权积分最小，故

$$
 \int_r^\infty E^{a-1}|p|^2 dE
 \ge L A^{1-a}\frac{(1+Ar)^a-(Ar)^a}{a}, \qquad L\ge1/K_n(-r).
$$

令 $x=A b,\ y=A r$。对应 (M4) 的层比值至多
$(x^a-y^a)\exp(2y)/[(1+y)^a-y^a]$。若 $0\le y\le1$，分母至少 $(1+y)^4-y^4\ge e^{2y}$，后一步用 $e^{2y}\le1+2y+(e^2-3)y^2$。遂

$$
 \boxed{\quad 2Sb\le1\quad\Longrightarrow\quad
     \Omega_b\le (2Sb)^{19/4}D_n\le(2Sb)^{19/4}d(c).\quad}                \tag{M7}
$$

为给所有 $b$ 有理上端，也可以用整数 $a=4$，在 (M4) 的两处平积分分别改成三次幂权。将 $H$ 换成
$H_{ij}(r)=\int_r^\infty E^3e^{-(t_i+t_j)E}dE$，再用 $\mathbf1^*H(r)^{-1}\mathbf1$。两端函数仍各自单调。程序 [muntz.py](muntz.py) 同时提供 $a=1,4$ 两种包围和 (M7)。

## 5　有限矩阵的附加约束

若候选 $m\ge b$，取 $h\ge0$ 和冻结系数 $c\ne0$，即便 $\sum c_i=0$，也有

$$
 \frac{c^*G(h)c}{c^*G(0)c}
 \le\frac{c^*H(h,b)c}{c^*H(0,b)c},\qquad
 H_{ij}(h,b)=e^{-b y}\left(\frac{b^3}{y}+\frac{3b^2}{y^2}
                         +\frac{6b}{y^3}+\frac6{y^4}\right),
 \quad y=t_i+t_j+h .                                                   \tag{M8}
$$

这里 $G_{ij}(h)=C(y)$。在 $E^3|p(E)|^2\mathbf1_{E\ge b}dE$ 上，$e^{-hE}$ 递减而 $\rho(E)/E^3$ 非降，用反向 Chebyshev 即得。任何一个严格反号的给定方向均排除该 $b$。反之，固定 $h>0$，所有相互嵌套且在正紧区间内有内聚点的稠密时间前缀若满足 (M8)，则必 $m\ge b$。因为右边至多 $e^{-bh}$，左边在所有有限和上取上确界等于 $e^{-hm}$。后者由 Laplace 变换的解析唯一性和每个正缓冲可积得到。用 $H$ 的最大广义本征值代替每方向右端，可改为一条仿射矩阵目标。比较式对原格的逐行极限使用，未给原 Wilson 在全部行的统一符号。

当同一相或同一混合下的源改成任意能量密度非降的读者，仍保留 (M4) 及取 $a=1$ 的版本。有限 $\Omega_b$ 上端、固定盒工作事件、物理正谱阈和指定相在使用时应各自列明。
