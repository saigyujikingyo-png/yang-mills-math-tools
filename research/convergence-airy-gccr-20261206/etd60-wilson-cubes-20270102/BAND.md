# HB · 高端边带的宽度和逐点界

**PROVED-DRAFT。** 结合 [NS1–2](NOISE.md) 和 [SC1](SCORE.md)，仍是整片同步观测。NS2 的二阶换测度在 $n(r-1)^2$ 接近 $2\log h$ 时失效。回到 [Rényi 乘积测度的例 3](https://arxiv.org/pdf/1206.2459#page=16)，改用接近一阶的似然矩，并控制变化后的条件信息密度。以下只在整只盒上改变噪声方差，不对物理律重加权。

## HB1 · 高阶矩与稀有历史

令 $n=4m,\ r=\beta/t\ge1$，把左观测放大到 $\sqrt\beta Y+\sqrt r G$。记原满强度律为 $\mathbb P$，改变噪声后的律为 $\mathbb P_r$，记
$$
 J_*=\log[p(v|x,y)/p_1(v|u)],\qquad \eta=e^{2\Delta/5}-1.
$$
u 始终指放大后的观测，$p_1$ 是固定满强度预测器，v 是远端 W。由 NS2 和 $E_1 J_*\ge0$，
$$
 E_1(J_*^+)^k\le5^k k!\,\eta,\qquad k\in\mathbb N,\ k\ge2.
$$
这是 $e^z-1-z\ge(z_+)^k/k!$ 的直接应用。取整数 $q\ge2$，$p=q/(q-1)$，$1\le r<q$，由独立高斯平方积分
$$
 N_q(r)=\|d\mathbb P_r/d\mathbb P\|_p
 =r^{-n/(2q)}\left(1-\frac{r-1}{q-1}\right)^{-n/(2p)} .
$$
似然比在含原始信号的增广观测空间上计算，不把生成所用的标准噪声另作一个已观测量。令 $B_k=N_q(r)[5^{kq}(kq)!\eta]^{1/q}$，$k=1,2$。由 Hölder，
$$
 D_t+E_r D_{\rm KL}(p_r(v|u)\Vert p_1(v|u))=E_rJ_*
 \le E_r J_*^+\le B_1,\qquad E_r(J_*^+)^2\le B_2.
$$
于是 $L(t)\le2B_1$，这里 L 是 NS 的上端积分。

## HB2 · 同一整段逐点控制

写 $J_r=\log[p(v|x,y)/p_r(v|u)]$，$Z=\log[p_r(v|u)/p_1(v|u)]$。有 $J_r=J_*-Z$。对任意对数似然比 A 在分子律下，$E(A^-)^2\le2EA$，因为 $e^{-A}-1+A\ge(A^-)^2/2$。于是
$$
 E_r J_r^2\le2B_2+4E_r Z+2D_t\le2B_2+4B_1 .
$$
SC1 中减去 $\log[p(v|x,y)/p(v)]$ 后只余 $-J_r$，故
$$
 \boxed{t g(t)\le\sqrt{8(2B_2+4B_1)/m}.}
$$
固定 $0<c<4$，$r_*=1+\sqrt{c\log h/n}$。设 $\Delta=O(1/h)$，$n\asymp h^3$。固定 $q>4/(4-c)$，$q\ge2$，令 $\zeta=1/q-c/[4(q-1)]>0$。对所有 $1\le r\le r_*$，由 $\log N_q=n(r-1)^2/[4(q-1)]+O_q(n(r-1)^3)$ 得
$$
 L(\beta/r_*)=O_q(h^{-\zeta}),\qquad
 \sup_{\beta/r_*\le t\le\beta} t g(t)=O_q(h^{-\zeta/2}/\sqrt m).
$$
常数也依赖 c 及热迹输入。端点直接用 SC3 更紧。该带宽随加细在相对尺度上收缩，未涉及固定比例中段。4 是该方法的可达上限，未宣称 Wilson 的临界值。

[band.py](band.py) 核对不同阶数的似然矩、非对称信号换测度、真实预测器和旧预测器的 KL 分解。
