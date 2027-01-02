# KT · 先积分远端，再用非负的剩余信息加权

**PROVED-DRAFT。** 沿用 [NS1–2](../etd60-wilson-cubes-20270102/NOISE.md)、[SC1–4](../etd60-wilson-cubes-20270102/SCORE.md) 的同一只真实周期 Wilson 场。对端点和向内收缩带改进 [HB2](../etd60-wilson-cubes-20270102/BAND.md) 的逐点界。有限格不等式无低温限制，渐近速率需要热迹输入。这里所有对数为自然对数。

## KT1 · 改变噪声能量的测度

写 $X=(x,y),\ Y=x+y,\ U_t=\sqrt tY+G$，$G\sim N(0,I_n)$ 独立于 $(X,W)$，$W$ 是远端满强度记录，$n=4m,\ m=3L^3$。定义
$$
 K_t=D_{\rm KL}(p(W|X)\Vert p(W|U_t)),\quad D_t=E K_t,\qquad
 M(t)=E\|E[Y|U_t,W]-E[Y|U_t]\|^2=m g(t).
$$
$K_t$ 在给定 $X,U_t$ 时已对 W 积分。因条件独立，$D_t=I(X;W)-I(U_t;W)$。由 [I–MMSE](https://arxiv.org/abs/cs/0412108) 得 $-2D'_t=M(t)$。在固定 $O=Y+G/\sqrt t$ 处，对高斯条件密度的对数求导得 $(n-\|G\|^2)/(2t)$。$K_t$ 内预测密度的对数导数先对 $W|O$ 平均为零。有限格上信号有界，正 t 的紧邻域内可用高斯尾支配。因此
$$
 t M(t)=E[(\|G\|^2-n)K_t]. \tag{KT}
$$
SC1 的信息密度有正负两部分，直接 Cauchy 会丢掉小均值。这里 $K_t\ge0$。取 $D_t>0$，令 $\widetilde P$ 对原律 P 的密度为 $K_t/D_t$。相对熵 $B=D_{\rm KL}(\widetilde P\Vert P)\le\log(EK_t^2/D_t^2)$，由 Jensen。采用 [Dechant–Sasa 的熵响应界](https://arxiv.org/abs/1804.08250) 和 [Hsu–Kakade–Zhang 的二次型估计](https://www.cs.columbia.edu/~djhsu/papers/quadratic-ecp.pdf#page=1) 的思路。此处只需直接积分。对 $0<z<1/2$，
$$
 \log E e^{z(\|G\|^2-n)}=n[-z-\tfrac12\log(1-2z)]\le nz^2/(1-2z).
$$
把原律按此指数归一倾斜，对新律取 $\widetilde P$ 的非负相对熵，得 $tM(t)/D_t\le B/z+nz/(1-2z)$。代入 $z=\sqrt B/(\sqrt n+2\sqrt B)$，
$$
 tM(t)\le 2D_t(\sqrt{nB}+B).
$$
$B=0$ 时取极限，$D_t=0$ 时直接由 (KT) 得零。若只知 $D_t\le d,\ EK_t^2\le C,\ d>0$，取 $\bar b=\log(e^2+C/d^2)$，有
$$
 \boxed{t m g(t)\le 2d(\sqrt{n\bar b}+\bar b).} \tag{KT1}
$$
这是将二阶矩上界放宽为 $C+e^2d^2$，再用 $x\log((C+e^2d^2)/x^2)$ 及 $x\sqrt{\log((C+e^2d^2)/x^2)}$ 在 $(0,d]$ 单调递增。

令 $F(s)=\log\operatorname{Tr}(T/\lambda_0)^s,\ \Delta=F(h-1)-F(h),\ \eta=e^{2\Delta/5}-1$。NS1–2 给 $D_\beta\le2\Delta,\ E e^{J_\beta/5}\le1+\eta$，其中 $J_t=\log[p(W|X)/p(W|U_t)]$。由条件 Jensen，$E e^{K_\beta/5}\le1+\eta$，故可取 $C=50\eta$。若 $m\asymp h^3,\ \Delta\le C_0/h$，用 $d=2C_0/h$ （常数取正），便有
$$
 \boxed{\beta g(\beta)=O(h^{-5/2}\sqrt{\log h}).}
$$
SC3 同条件给 $O(h^{-2})$。距 $O(1/m)$ 仍差 $O(\sqrt{h\log h})$。由 SC4，同裸参数 $C_s=O(1)$、$h/s$ 固定大于 1、$1\le L/s=O(1)$ 即给所需 $\Delta$。

## KT2 · 按实数阶优化收缩带

将 $U_t$ 乘以 $\sqrt{\beta/t}$，所得 u 给定 X 的均值为 $\sqrt\beta Y$，方差为 $r I_n,\ r=\beta/t$。记该律为 $P_r$，预测为 $p_r(W|u)$。令
$$
 J_*=\log\frac{p(W|X)}{p_1(W|u)},\quad
 Z=\log\frac{p_r(W|u)}{p_1(W|u)},\quad
 \mathcal K=E_r[J_*|X,u].
$$
有 $J_t=J_*-Z$，$\mathcal K$ 作为 $(X,u)$ 函数与 r 无关，$E_1 e^{\mathcal K/5}\le1+\eta$。对任意实数 $q>1,\ 1\le r<q$，由条件高斯直接积分，
$$
 N_q(r)=\|dP_r/dP_1\|_{q/(q-1)}
 =r^{-n/(2q)}\left(1-\frac{r-1}{q-1}\right)^{-n(q-1)/(2q)} .
$$
令 $A_q=\sup_{x>0}x^q/(e^{x/5}-1)$，$B_q=\sup_{x>0}x^{2q}/(e^{x/5}-1-x/5)$，两者有限。Hölder 及 $E_r Z\ge0$ 给
$$
 D_t\le E_r\mathcal K\le d=N_q(r)(A_q\eta)^{1/q}.
$$
KT1 中还需**真实预测**的二阶矩。由 $E_r e^{-Z}=1$ 得 $E_r(Z^-)^2\le2E_rZ\le2d$。条件 Jensen 与 NS2 给
$$
 EK_t^2\le E_r(J_t^+)^2\le2E_r(J_*^+)^2+4d
 \le2N_q(r)(B_q\eta)^{1/q}+4d .
$$
最后一项用 $E_1J_*\ge0$。这给 KT1 的显式输入。若 $\eta=0$，直接用零均值结论。

设同上 $\Delta=O(1/h),\ m\asymp h^3$。对固定 $0<c<4$，全带 $1\le r\le1+\sqrt{c\log h/n}$ 上，Taylor 余项 $O_q(n(r-1)^3)=o(1)$，故 $\log N_q(r)\le c\log h/[4(q-1)]+o(1)$。取 $q=(1-\sqrt c/2)^{-1}$，最大化 $1/q-c/[4(q-1)]$，记最大值 $\zeta=(1-\sqrt c/2)^2$。对 d 和二阶矩分别使用常数乘 $h^{-\zeta}$，得
$$
 \boxed{\sup_{\rm band} t g(t)=O_c\left(h^{-\zeta}\sqrt{\log h/m}\right),\qquad
 m\int_t^\beta g(s)\,ds\le2D_t=O_c(h^{-\zeta}).}
$$
逐点估计中原有的半指数损失消失，$c$ 不能取 4。固定比例的中段不能用此换方差论证覆盖。

## KT3 · 中段何时也能使用小均值

取 $0<u\le1/2,\ H_u=F((1-u)h)-(1-u)F(h)$，$\ell_t=\log[p(W|U_t)/p(W)]$。将两个左观测用同一 X 耦合，$J_t=J_\beta+\ell_\beta-\ell_t$。SC2、NS2 和 $E e^{-\ell_t}=1$ 给出，令 $\alpha=(5+1/u+1)^{-1}$，
$$
 E e^{\alpha K_t}\le E e^{\alpha J_t}
 \le \exp\{\alpha(2\Delta+H_u/u)\}.
$$
依次用条件 Jensen、权 $5\alpha,\alpha/u,\alpha$ 的 Hölder 即可，无需三个量独立。若 $H_u,\Delta$ 对某固定 u 一致有界，则所有 $0<t\le\beta$ 上二阶矩有共同常数。当 $0<D_t\le1$ 时可在 KT1 中取 $d=D_t$，从而
$$
 t M(t)\lesssim D_t\left(\sqrt{m\log(e/D_t)}+\log(e/D_t)\right).
$$
这将任何足够强的剩余信息估计转成同步逐点控制。[PK](SPIKE.md) 说明一般正传递下不能预设中段小均值。[SP3](SPACE.md) 给另一种只用本切口的充分条件。

[tilt.py](tilt.py) 检查高斯求积下的符号、导数、非负倾斜、换方差与实数阶优化。
