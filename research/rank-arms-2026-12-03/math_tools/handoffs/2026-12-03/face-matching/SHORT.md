# 一张双倍圆对角表夹逼短圆预测

## 原式 (7) 的条件次序

与[原文](../face-library/LIBRARY.md)相同。普通周期，固定同一空间、裸参数和正时间转移 T。m 偶，$Z_j=\operatorname{Tr}T^j$，$u_m=Z_{2m}/Z_m^2$。记 $J_m$ 为 m 圆的两相对片律，$\rho_m$ 为单片边缘。$f_x$ 是给定第一片 x 后第二片密度的正平方根。则

$$
 A(x,x')=\langle f_x,f_{x'}\rangle,\quad 0\le A\le1,\quad
 H=T^m/Z_m,\quad H(x,x')=\sqrt{\rho_m(x)\rho_m(x')}A(x,x').
$$

取分组 $a=\alpha(x)$，概率为 $\pi_a$，空组删去。先按 $\pi$ 抽一次 a，再独立抽两份 $\rho_m(dx\mid a)$。因此同组对的联合权是 $\rho_m(dx)\rho_m(dx')1_{\alpha(x)=\alpha(x')}/\pi_{\alpha(x)}$。独立抽两张后拒绝不同组会按 $\pi_a^2$ 计费。取最少 r 个方向中的最优尾量时只需分组数至多 r。随机分组可给 x 增添独立随机数，按同一标记核作等距嵌入，条件分布用贝叶斯后验，两个端点的随机数须独立。

在该联合权下 $\eta=\mathbb E(1-A)$。给两条件律按同一顺序读第二片的地址。前缀密度为 $p_i,q_i$，下一块的亲和度亏量为 $h_i$，则
$\int\sqrt{p_iq_i}-\int\sqrt{p_{i+1}q_{i+1}}=\int\sqrt{p_iq_i}\,h_i$。逐行相加恢复原式 (7)。未读场在每个模型各自完成。算术平均放宽可上控，观测同一配置的固定后缀则改变该式。本页另给不必模拟同组后验的夹逼。

## 长度 2m 的普通圆

以原组别读 2m 圆的相对端片标签，写
$$
 d_a=\Pr_{J_{2m}}\{\alpha(X)=\alpha(Y)=a\},\quad
 B_\alpha=\sum_a\sqrt{d_a},\qquad S_\alpha=\sqrt{u_m}B_\alpha .
$$
用 H 的核值**逐点平方**，有
$$
 u_mJ_{2m}(x,x')=|H(x,x')|^2=\rho_m(x)\rho_m(x') A(x,x')^2.
$$
故 $u_m d_a=\pi_a^2 \mathbb E_{a,a} A^2$。由均方根、$A^2\le A$ 与最后一次加权 Cauchy 可得

$$
 \boxed{1-S_\alpha\le\eta\le
          1-u_m\sum_a d_a/\pi_a\le1-S_\alpha^2\le2(1-S_\alpha).}       \tag{1}
$$

特别地，$u_m\le B_\alpha^{-2}$。短圆的准入只要 $u_m B_\alpha^2\ge1/(1+e^{-amE_0})$。若反向上端使 $1-S_\alpha$ 高于门槛，只否定这组条件均值，不能否定同秩的所有基底。共用 r 个均匀标签时 $B_\alpha^2=r\Pr_{J_{2m}}(\text{同标签})$。无需假定各片标签均匀，只须 2m 圆的所有同标签概率相等。

**锐性。** 单组时取有两个等权分量的对角转移，$\mathbb E A=\mathbb E A^2=1/2$，上端取等。改为 $d$ 个等权状态，令 H 的对角为 $1/d$、非对角为 $b/d$，$0<b<1$。取 $T=H^{1/m}$，可逐项验证为严格正核。此时 $1-\eta=b+(1-b)/d$，$S=\sqrt{b^2+(1-b^2)/d}$，$d\to\infty$ 时下端逼近等号。上端相对 $1-S$ 的系数 2 也不能统一降低，取对角热权 $(1-\varepsilon,\varepsilon)$ 单组后令 $\varepsilon\downarrow0$。可用正小扰动替代零元。

## 逐级细分与纯度

令 $\mathcal C$ 细化 $\alpha$。对每个细格 c，$R_c$ 为函数乘以该格指示。由 $H\ge0$，
$$
 \|R_c H R_d\|_{\rm HS}^2
 =\operatorname{Tr}(H^{1/2}R_cH^{1/2}\,H^{1/2}R_dH^{1/2})
 \le\|R_cHR_c\|_{\rm HS}\|R_dHR_d\|_{\rm HS}.
$$
同一粗格内求和开方，得 $B_\alpha\le B_{\mathcal C}\le u_m^{-1/2}$。若有限划分逐级生成完整切片信息，切片平均平方根的鞅在 $L^2$ 收敛，$\eta_{\mathcal C}\to0$，由 (1) 得 $B_{\mathcal C}\uparrow u_m^{-1/2}$。极限不假定预选谱截断。

[原 Wilson 有限分辨率](PREFIX.md)给 $e^{-\Gamma/16}\le S_{\mathcal C}\le1$，$\Gamma$ 为细格内逐弦对数振幅上界的平方和。因此只在 2m 圆测两层标签就有
$$
 \boxed{\frac{e^{-\Gamma/8}}{B_{\mathcal C}^2}\le u_m\le
 \frac1{B_{\mathcal C}^2},\qquad
 1-\frac{B_\alpha}{B_{\mathcal C}}\le\eta_\alpha\le
 1-e^{-\Gamma/8}\frac{B_\alpha^2}{B_{\mathcal C}^2}.}                 \tag{2}
$$
没有 $\pi_a$，没有显式 r 损失。两层表须在同一空间、耦合、同一 2m 圆上，细分只作校准，预测维数仍按粗组数计。若只证明下端，任意细分即可，不需 $\Gamma$。全表对角稀有且开方有偏，有限频数的逐格开方和并非无偏估计。

**单次分裂。** 一父格拆成左右，记条件于两端同落父格后的 $2\times2$ 概率为 $D$，则此项的倍率为 $\sqrt{D_{00}}+\sqrt{D_{11}}\in[1,\sqrt2]$。整层倍率按父格的 $\sqrt{d_a}/B_\alpha$ 加权，非按 $d_a$ 加权。若这些条件分裂可依次控制，则 $\log(B_{\mathcal C}/B_\alpha)$ 是各层加权平均倍率之对数的和。给定 $y=amE_0$，若
$$
             2\log(B_{\mathcal C}/B_\alpha)+\Gamma/8
                            \le\log(1+e^{-y}),                        \tag{3}
$$
即可准入。它把短圆要求化为对角细分的剩余增益，极细格的标签数不计入 r。真实增长族的增益仍未付。
