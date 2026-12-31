# 同一份储备的可交换多参数换元

2026-12-17，ZR17–28。沿 [ZR1](CURRENT.md)、[RT8–15](../physical-return171/FLOW.md)。原场 \(U,Z\) 独立同参。全页只在**一份** \(Z\) 的时间边上工作。所有坐标 \(x\) 用同一张 \(4\)-格粗胞表，\(M=M_0=V/256\)。下面构造能给定任意小二范向量 \(p\) 的换元，在对偶证明里以同名边对接入 (29)。

## 1　校准向量和总量

每胞取起点 \(4x,4x+\hat1\) 的两根正时间边，给定它们之外的全部场为 \(O\)。用 RT8 的 \(L_x,\psi_x\) 和 \(d_x={\rm div}_\rho L_x\)，故
\[
 L_xY=\psi_x,\quad E(\psi_x\mid O)=1,\quad E(d_x\mid O)=0,\quad
 Q_Z=\sum_x\psi_x,\quad R=Q_Z^{-1}\sum_x L_x .
 \tag{ZR17}
\]
\(R\) 只在 \(Q_Z\ge M/2\) 使用。不同胞的两根条件独立，速度场只动第一根，且彼此对易。条件分母 \(c_x\) 按双根求均值，\(L_x\) 的缩放系数、\(\psi_x,d_x\) 及任意固定阶活跃边缩放导数都有统一逐场上端。外部指定导数按 RT9 有任意固定阶一致矩。\(Q_Z<3M/4\) 条件概率至多 \(e^{-cM}\)。令 \(\chi\) 为 RT10 的归一密度，支撑在 \(Q_Z\ge2M/3\)，\(0\le\chi\le2\)。

定义 \(F_t^x\) 为 \(L_x\) 的流，\(F_v=\prod_x F_{v_x}^x\)。给 \(|p|_{\ell^2}\le \alpha\sqrt M\)，\(\alpha>0\) 固定充分小，令
\[
 \Lambda_p Z=F_{p+\lambda\mathbf1} Z,\qquad
 \sum_x\int_0^{p_x+\lambda}\psi_x(F_t^x Z)\,dt=\sum_x p_x.
 \tag{ZR18}
\]
在 \(Q_Z\ge 3M/5\) 上有唯一近零根 \(|\lambda|\le C|p|/\sqrt M\)，且
\(Q_{\Lambda_p Z}\ge M/2\)。因 \(\psi_x\) 及 \(L_x\psi_x\) 有界，\(\lambda=0\) 时误差至多 \(C\sqrt M|p|\)，在上述区间导数
\(Q_{F_{p+\lambda\mathbf1} Z}\ge Q_Z-C(\sqrt M|p|+M|\lambda|)\)。先定根界常数再缩小 \(\alpha\)。同法在从 \(\chi\) 支撑出发进行固定多次小位移时，连所有中间点都保持 \(Q\ge 3M/5\)，可预先缩小 \(\alpha\)。

对始终在这些支撑上的合成，局部唯一性与加法给
\[
 \Lambda_p\Lambda_v=\Lambda_{p+v},\qquad
 R_b=\partial_t|_{t=0}\Lambda_{tb}
        =\sum_x b_x L_x+\left(\sum_x(1-\psi_x)b_x\right) R,
 \qquad R_bY=\sum_x b_x .
 \tag{ZR19}
\]
第一式因每个合成都是胞时长 \(p+v\) 加同一数，且总增量相加。\(R_{\mathbf1/M}=R\)，所以标量流是 \(\Phi_s=\Lambda_{s\mathbf1/M}\)，且推前 \(R_b\) 仍为 \(R_b\)。没有把单胞的 \(L_x/\psi_x\) 当作处处良定。

## 2　密度和一致矩

置 \(\phi_p\,d\rho=(\Lambda_{-p})_\#(\chi\,d\rho)\)。对给定输出 \(Z\)，逆到 \(\Lambda_p Z\)，有
\[
 \phi_p(Z)=\chi(\Lambda_p Z)\,\frac{Q_Z}{Q_{\Lambda_p Z}}
 \exp\!\left[\sum_x\int_0^{p_x+\lambda} d_x(F_t^x Z)\,dt\right],
 \qquad \partial_b\phi_p={\rm div}_\rho(\phi_p R_b).
 \tag{ZR20}
\]
只在 \(Q_Z>3M/5\) 读右端，在其余处为零。缩小 \(\alpha\) 后，非零支撑的闭包距该分界有固定比例富余。固定 \(\lambda\) 的雅可比给指数。随场的 \(\lambda\) 在输出微分上只加秩一项，行列式乘 \(1+(\sum L_x)\lambda\)。在输入先沿 \(\sum L_x\) 走时长 \(t\)，终点沿同一方向走时长 \(t+\lambda(F_{t\mathbf1}Z)-\lambda(Z)\)。总增量固定给 \(Q_{\Lambda_p Z}[1+(\sum L_x)\lambda]=Q_Z\)。最后等式由 ZR19 及逆向推前求导。特别有 \(\int \phi_p=1\)，且 \(\int b(Z)\phi_p(Z)d\rho(Z)\) 对仅读空间边的 \(b\) 恒定。

固定任意阶 \(d\)、矩阶 \(u<\infty\)。令 \(\bar e=M^{-1/2}\mathbf1\)。有
\[
 \boxed{\quad
 \|D_Z^I\partial_{\bar e}^j\phi_p\|_{u,Z}\le C_{d,u}e^{C_{d,u}|p|^2},
                   \qquad |I|+j\le d .
 \quad} \tag{ZR21}
\]
\(I\) 是任意指定字，允许空字。此式不对全部 \(I\) 求和。

逐项核对。给 \(O\) 后，
\[
 \left|\sum_x\int_0^{p_x+\lambda}d_x(F_t^xZ)dt
       -\sum_xp_xd_x-\lambda\sum_xd_x\right|\le C|p|^2 .
 \tag{ZR22}
\]
条件独立、有界、中心给 \(\sum p_xd_x\) 与 \(M^{-1/2}\sum d_x\) 的双向次高斯界，后者乘 \(\sqrt M|\lambda|\le C|p|\)。故指数任意固定次幂的积分至多 \(C e^{C|p|^2}\)。对固定 \(\lambda\) 和单胞函数，给定 \(O\) 后活跃球流的各阶变分方程只有有界系数。外部导数只击中本胞固定邻域和 \(c_x\)，用 RT9 的外部矩，任意固定次导数在 \(|t|\le |p|+C\) 的上确界有 \(C e^{C|p|}\) 的固定矩范数上端。具体可按阶移去变分方程中最高阶线性项，再积分较低阶的有限乘积。常数允许依阶。

为看清全局因子，令 \(a=p+\ell\bar e\)，把 ZR18 的公共增量写为 \(v=\ell/\sqrt M+\lambda(a)\)。对 \(\ell\) 的首次求导给 \(v'=\sqrt M/Q_{F_{p+v\mathbf1}Z}\)。每次固定 \(v\) 的非空场导数只打中有界多个胞，再除以 \(Q\)。固定 \(v\) 的纯 \(v\)-导数和至多 \(C_dM\)，混合的场导数和按上一段至多 \(C e^{C|p|}\) 的固定矩。因此在 \(\ell=0\) 逐阶有
\[
 |\partial_\ell^j v|\le C_j M^{-j/2}\ (j\ge1),\qquad
 \|D_Z^I\partial_\ell^j v\|_{u,Z}\le C e^{C|p|} M^{-1-j/2}
                    \quad(I\ne\varnothing).
 \tag{ZR23}
\]
这些式在所用 \(Q\) 区域取范数。递推时每一因子含场导数即至少多一份 \(M^{-1}\)，若显式分子已含场导数，则由有限邻域先省去 \(M\)。指数求导有场导数时直接用 ZR23。纯 \(\ell\) 一阶时用
\[
 \left|\sum_x d_x(F_{p_x+\lambda}^x Z)\right|
 \le |\sum_xd_x|+ C\sqrt M |p|,
 \tag{ZR24}
\]
乘 \(v'=O(M^{-1/2})\)。更高次的纯 \(\ell\) 导数合计直接有界。对 \(Q/M,\chi\) 同算更易。与 ZR22 用 Hölder 即得 ZR21。

## 3　从逐胞位移回到原投影

取 [RT24](../physical-return171/RETURN.md) 的局部速度 \(R_x^*\) 表示其记号 \(R_{1,x}\)，此处上标星只为和 ZR19 区分，非取伴随。下文写 \(B_x=R_x^*\)，\(B^0=M^{-1}\sum B_x\)。\(B_xY=1\)，只用储备时间边。令
\[
 \Delta=\nabla_{\rm lat}^*\nabla_{\rm lat},\qquad
 K_*=\nabla_{\rm lat}\Delta^\dagger,\qquad
 {\mathscr G}(a)=|K_*a|^2
       =\sum_{\theta\ne0}\omega_\theta^{-1}|\widehat a(\theta)|^2 .
 \tag{ZR25}
\]
\(\omega_\theta=4\sum_\nu\sin^2(\theta_\nu/2)\) 用粗格动量。这里 \(\mathscr G\) 逐场取值。\(K_*\) 每列、每行平方和都有统一上端，由 RT26。零项另外处理。

对确定向量 \(b\in\mathbb R^M\)，有
\[
 R_b-\sum_x b_x B_x
 =\sum_x b_x(L_x-\psi_x B_x)
 +\sum_x d_x'(B_x-B^0)
 -\left(\sum_x d_x'\right)(R-B^0),\qquad
 d'_x=(\psi_x-1)b_x .
 \tag{ZR26}
\]
右边三类均保持总作用。第一项只在本胞附近，第二项用 \(K_*d'\) 分成相邻 \(B_x-B_{x+\hat\nu}\)。第三项用 RT25 在 \(N=1\) 的同一分解，局部系数含 \(1/Q_Z\)。用 [DK5–9](../physical-dirac170/DUAL.md) 的**同一份内**字展开与 RT27。乘 \(\phi_p\) 后三类末投影伴随的二范平方和至多
\[
                         C e^{C|p|^2}\sum_x |b_x|^2 .
 \tag{ZR27}
\]
另有 \(\phi_p(R-B^0)\) 单独末字费用 \(\le C e^{C|p|^2}/M\)。这里及下文末字费用指与 \(w\) 配对时，平方后再乘 [SH5](../physical-shell169/DUAL.md) 中 \(\langle w,Gw\rangle\) 的系数。求和前每根末投影只读固定邻项，Cauchy 常数固定。

具体地，局部速度和小分母按 RT29 及 DK8 选足够大的固定邻域，字长 \(O(1+b_{\rm box})\)，所需逆矩次数乘固定倍仍小于候选面数及私边数。第一项的每个固定字用 ZR21、Hölder 后付 \(C e^{C|p|^2}|b_x|^2\)。第二项对任意所需阶 \(u\ge2\)，
\[
 \sum_{e}\|D_Z^{I(e)}(K_*d')_e\|_{u,Z}^2\le C_u\sum_x |b_x|^2 ,
 \qquad
 \|D_Z^I\sum_x d'_x\|_{u,Z}^2\le C_u\sum_x |b_x|^2 .
 \tag{ZR28}
\]
空字先给 \(O\)，用独立有界中心与 \(\sum_{e}|K_*(e,x)|^2\le C\)。非空字每个固定项只击中固定多个 \(x\)，以相同的 \(\sum_x |K_*(e,x)b_x|^2\) 上控。第三项中 RT25 的 \(G=K_*\psi\) 行按 RT26，\(1/Q_Z\) 及指定导数按 \(C/M\) 的固定矩。共有 \(O(M)\) 行，先按 \(M^{-2}\) 收费后求和即得所列 \(M^{-1}\)。局部项 \(L_x-\psi_x B_x\) 的字只用储备不共面时间边，正如 RT29 第三行。以上不对被测 \(U\) 求任何导数。故 \(p,b\) 也可以在**给定 \(U\) 后**取定，再对参数作任意有符号积分，费用开根后用三角。若让 \(b\) 本身依赖 \(Z\)，ZR28 无此保证。
