# 把长圆热熵换成原圆上两片互信息的变化

记号沿 [DRIFT](DRIFT.md)。此页限于真实正整数格步，\(I_b=I(X_0;X_b)\)。互信息和相对熵用自然对数。完整片取原 Haar 参照，所有给定都在同一 \(R\) 圆上。使用未经真空归一的核，令
\[
 \pi(x)=e^{-F(R)}K_R(x,x),\quad
 h_b=E_{p_b}\log[K_b/\sqrt{\pi\pi'}],\quad e_\ell(b)=h_b-h_{b+\ell}.
\]
于是 \(g_b=h_b-h_{R-b}\)，\(I_b=h_b+h_{R-b}-F(R)\)。

## 一、四张片的精确费用

固定 \(0<b<v<R-\ell\)。从起片 \(-\ell\) 顺序经过 \(0,b,v\)。相邻四核的乘积除以原配分就是联合密度。直接除以条件独立密度得
\[
 C_\ell(b,v):=I(X_0;X_b\mid X_{-\ell},X_v)
       =e_\ell(b)-e_\ell(v)\ge0.                                   \tag{7}
\]
所以 \(h\) 在离散内点凸，\(I_b\) 也凸并关于 \(R/2\) 对称。写 \(B_\ell(b)=I_b-I_{b+\ell}\)，它在 \(b+\ell\le R/2\) 时非负，且总是随 \(b\) 不增。用 \(K_\ell\) 代替 (1) 的中央一步，定义
\[
 D_\ell(b)=D(\omega_{b,\ell}\Vert\omega_{b,\ell}^*)
     =g_b-g_{b+\ell}+F(R+2\ell)-F(R).
\]
若 \(2b+2\ell\le R\)，则由两边的相对熵和凸性，
\[
 \begin{split}
 0\le D_\ell(b)&\le F(2b)+F(2R-2b-2\ell)+F(R+2\ell)-3F(R)\\
               &\le J_R(2b).                                       \tag{8}
 \end{split}
\]
上式第一行可再减 \(D(p_b\Vert r_b)+D(p_{b+\ell}\Vert r_{R-b-\ell})\)。第二行只用从 \(R\) 出发的 \(2\ell\) 长割线增量不超过以 \(2R-2b\) 结束的同长增量。

两份 \(2e_\ell(s)=D_\ell(s)+B_\ell(s)+F(R)-F(R+2\ell)\) 相减给
\[
 \boxed{\quad 2C_\ell(b,v)=
    D_\ell(b)-D_\ell(v)+B_\ell(b)-B_\ell(v).\quad}                  \tag{9}
\]
特别，若 \(v+\ell\le R/2\)，就有 \(2C_\ell(b,v)\le J_R(2b)+B_\ell(b)\)。这与只给 \(X_{-\ell}\) 的三片信息有区别。完整条件关系不允许在未给定起片和固定远片前先删去任意旧信息。

## 二、只收同一时间步的有符号差

令 \(s=\max(1,a\lceil t/(2a)\rceil)\)，原单位 \(1/a\) 是整数。取 \(u\in[.46R,.47R]\) 任意格点，定义
\[
             W_s=(I_s-I_{s+1})-(I_u-I_{u+1})\ge0 .                \tag{10}
\]
上端可用 \(I_s-I_{s+1}\)，也可保留完整有符号差。代入[主稿第 61 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md)的布局。以下限于 \(1\le t\le K\log R\) 和充分大 \(R\)。

* 近片一步链固定远片 \(X_v\)，\(v\in[R/3,5R/12]\)。移动全链从 \(-s-1\) 到 \(-s\)，同一标签在正侧。中间分隔片取 0。链式法则和给定两片的路径独立使标记信息和至多 \(C_1(s,v+s)\)。因 \(v+s\le u\)，(9) 给
\[
           2\sum I_x\le J_R(2s)+W_s .                              \tag{11}
\]
* 远片链固定 \(-\sigma\)，沿反向到 \(v_0=\min\mathcal V-a\)，从 \(v_1=\max\mathcal V\) 出发，\(\ell=v_1-v_0\)。取距终点 \(b=R/4\) 的分隔片，位于标签与 \(v_0\) 之间。固定片相对终点的距离 \(v'=v_0+\sigma\)，故 \(v'+\ell=v_1+\sigma<u\)。标签信息和至多 \(C_\ell(R/4,v')\)。将 \(B_\ell(R/4)-B_\ell(v')\) 展成 \(\ell/a\) 个一步差。每个早差不超过单位区间 \([s,s+1]\) 的每一个一步差，每个晚差不小于 \([u,u+1]\) 的每一个一步差。单位区间含 \(1/a\) 步，所以
\[
           2\sum I_y\le J_R(R/2)+\ell W_s.                          \tag{12}
\]
这些链的观测是固定的正臂词，可以加同一份与原场独立的噪声。给中间片的方向相反。远片和在取根后乘 \(O(1/R)\)，故两链均可由 \(J_R(t)+W_s\) 支付。若坚持只用 \(J_R\)，(9) 的最后两项仍须另证。本包 [RED.md](RED.md) 给出严格正转移的反例。

## 三、只要求压力弯曲有界的细化余项

[第 60 轮 SHIFT (12)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0c26ff6fc7dff707052efdf9824770f916f913f3/research/dual-innovation60-2026-12-12/math_tools/handoffs/2026-12-12/dual-innovation60/SHIFT.md)对原无标记核及带插入核使用固定盒导数包络。这里若只有 \(J_R(t)\le B_R\)，不应用居中后一步核的算子范数。改用插入带的反射平方。用 (4) 的居中 \(L\)，\(C\) 为以同一率归一的真实宽 \(w\) 带的插入，\(|C|\le L_w\) 逐点。取真实长 \(d\) 和一侧固定空距 \(r\)，
\[
 B_\lambda=L_{r+\lambda} C L_{d-r-w},\qquad
 \|B_{\pm\epsilon}\|_{\rm HS}^2
     \le e^{F_c(2d\pm2\epsilon)}\le e^{B_R} Z_c .                   \tag{13}
\]
\(\epsilon\) 取原格对齐的固定正长度或其相邻格点，始终给插入两侧留正空距。所有 \(d\) 在 \([R/4,3R/4]\) 内，\(t\le K\log R\) 使两端均在 (4) 的居中区间。另一端作导数时交换角色。(13) 第一不等式使用真实格点的逐点绝对值。任一内部实数 \(|\lambda|\le\epsilon/2\)，展开为带插入矩阵元的平方和，求三阶以内导数的范数。只在求导端付 \(|E|^{2j}\)，用两侧指数矩控制，得同阶常数。零特征空间由空距消掉。无需算子中心化后能量非负。由一维 Sobolev 再接 SHIFT (12) 的格点平方根换比，得原余项 \(o_R(1)\)。同一个物理长度上所有实有界乘积词都适用。该替换不会把指示探针的有界性变成无界四阶矩假设。

## 四、接回物理下界

取第 61 轮 [INPUT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/12959a8a2ab786aa3da67be61be92c4e877ad190/research/relative-pressure61-2026-12-12/math_tools/handoffs/2026-12-12/relative-pressure61/INPUT.md) 的低谱代理。固定原轨迹，先细化再增大空间及时间边长 \(R\)。若某支撑相在 \((0,g)\) 有权，取严格窗内 \(g_1<g\) 的有界时间差代理，时距 \(s\) 上 \(M\asymp R^3\) 个锚点。沿所选体积与每盒任意细格共同假定斜环对数差满足
\[
   \Gamma\le G_R,\qquad \log(1+G_R)=o(R/\log R).                   \tag{14}
\]
这项额外量词必须写出。它不随意从 \(J\) 或 \(W\) 推出。固定 \(R\) 先把原细格取到主稿 SLIT、MIRROR 允许的程度。

用 (6)、(11)–(13) 分别支付漂移、两次信息和与固定盒余项，主稿 MIRROR (13) 支付 \(O(M(1+t)^3)\) 的两序交叉。由原 SHIFT (15)、LABEL (20)–(24) 得
\[
    M c\, e^{-g_1s}
       \le C\sqrt{M(1+t)^3[J_R(t)+W_s]}+o_R(1).                    \tag{15}
\]
故原提取中 \(t\sim C_0\log R\) 时，若 \(J_R(t)+W_s\le R^{\delta+o(1)}\) 且 \(\delta<3\)，则各支撑相
\[
                           \Delta_\xi\ge(3-\delta)/C_0.              \tag{16}
\]
取盒内任意细格时，可能失败的分支有共同有限的 \(B_R\)，且每个固定盒的左端下界为正，足以吸收余项。没有要求不同盒的收敛速度相同。先固定 \(t\) 再取物理大体积的版本只要求 \(\log(1+G_R)=o(R)\)，理由是此时所需条宽固定。与第 61 轮不同，(16) 代替了长圆的绝对热熵项，代价是相对信息差与弱形状条件。没有证明这两项在真实弱裸耦合轨道上的增长上端。
