# 对多份共用校准的复核和逐面的界

JX71–81。这里单独核 [SF1–15](../physical-shift174/FAMILY.md) 及 [SF32–45](../physical-shift174/BLOCKS.md)。不把其确定性 \(X_t\) 与 [JX1–17](BRIDGE.md) 的随机 \(U_t\) 混用。结论分开陈述。

* 在原投影、原局部字、距离矩及 ZR 平滑输入下，**SF4 的共同校准和两个 \(1/N\) 系数通过核对**。下文给独立计数及对一次全储备导数的补充。
* 原 SF33 的引证有缺口。[JC9](../physical-current174/INPUT.md) 的乘子是六面合力 \(f_i=D_iY\)，其源头 [SH12](../physical-shell169/DUAL.md) 的分部也只产生合力。它没有给单面 \(D_iY_p\) 的同式。下文直接证明所需低频投影版本，覆盖 SF42–45 的尺度。对一般小尺度保留修正因子，没有据此否定 SF33 本身。

## 1　只准一次总量校准

令 \(N=n-1\) 为其余伙伴数，\(n\) 偶，\(M=V/256,\ {\cal B}=NM\)。每轮按 [RT1–3](../physical-return171/MATCH.md) 均匀重新配对。给被测份的速度 \(A\)、胞量 \(p\) 及零和 \(d\)，令 \((Ep)_{r,x}=p_x/N\)。写 \(\Pi_0\) 为去常值，\(c_l=l\sqrt{\mathcal B}\)，则
\[
 |Ep|^2=|p|^2/N,\qquad
 E p=E\Pi_0p+z_l\mathbf1/\sqrt{\mathcal B},\qquad
 z_l=(Y-c_l)/\sqrt{\mathcal B}
 \quad\big(\textstyle\sum p_x=Y-c_l\big).
 \tag{JX71}
\]
每个 \(Z_r\) 上的校准局部场 \(L_{r,x}\) 及 \(\psi_{r,x},d_{r,x}^{\,0}=\mathrm{div}_\rho L_{r,x}\) 同 [RT8–9](../physical-return171/FLOW.md)。给所有相应双根块以外的场后，全部块条件独立。记 \(Q_Z=\sum\psi_\lambda,\ R=\sum L_\lambda/Q_Z\)，仅在 \(Q_Z\gtrsim{\cal B}\) 的富余支撑读。给 \(|v|\le c\sqrt{\cal B}\)，位移参数是 \(v+\zeta\mathbf1\)，只解一只满足总增量 \(\sum v_\lambda\) 的 \(\zeta\)。因 \(\partial_\zeta\) 给输出 \(Q_Z\)，有 \(|\zeta|\le C |v|/\sqrt{\cal B}\)。[ZR18–24](../physical-zero173/RESERVE.md) 的秩一雅可比等于输入输出 \(Q\) 比，额外对数为
\[
 \sum_\lambda v_\lambda d_\lambda^0+
 \sqrt{\cal B}\zeta\,\frac{\sum_\lambda d_\lambda^0}{\sqrt{\cal B}}+
                         O(|v|^2).
 \tag{JX72}
\]
给外部后两项中的中心和都可用有界次高斯估计，第二项不需要 \(\zeta\) 独立。故密度 \(\phi_v\) 的每只固定矩、每个指定根字及所需 \(\partial_{\bar e}^j\) 组合上端为 \(C e^{C |v|^2}\)。本式在 \(v=Ep\) 时给 \(e^{C|p|^2/N}\)。若逐份归一化后照乘每份常数，不能得到该结果。

**SF7 的全指标。** 对单根 \(i\)，令 \(T_i=\sum_{\lambda\sim i}|v_\lambda|+(1+|v|)/\sqrt{\mathcal B}\)，邻域固定，故 \(\sum_i T_i^2\le C(1+|v|^2)\)。隐导数在固定上限时，求和的显式 \(D_i\) 只打到相邻有限项，每项带该胞真实时长。再除以 \(Q\) 有
\[
 \|D_i\zeta\|_p\le C_p e^{C_p |v|}T_i/{\cal B},\qquad
 \|D_i\partial_{\bar e}^j u\|_p
       \le C_{j,p}e^{C_{j,p}|v|}{\cal B}^{-1-j/2}\quad(j\ge1),
 \tag{JX73}
\]
\(u\) 为加参数方向后公共的总时长。后式直接对 \(\partial_{\bar e} u=\sqrt{\mathcal B}/Q_{\rm out}\) 反复求导。打上限的总和至多 \(C{\cal B}\)，故每个根的对数导数及有限个混合参数导数仍有 \(C e^{C|v|} T_i\) 的固定矩上端。截断归一密度本身可为零，对它直接求导，不能除以它。与 JX72 的指数矩 Hölder 再作平方和得 SF7。换位子 ZR52 每一输出行均可将这些根的 Hilbert 直和置于参数上确界 ZR63 以前。

## 2　真实配对的因子

令 \(B_{r,x}\) 为 RT24 局部单位作用速度，\(B_r^0\) 为按胞平均，\(B^0\) 为全体平均。记 \(a_x=\sum_{i:x(i)=x}f_i A_i,\ \bar a=M^{-1}\sum_x a_x\)。把 SF14 的四项依次相加，局部的 \(a_x B_{r,x}\)、\(d_x B_{r,x}\) 全消，余下
\[
         A\cdot D_U-\left(\sum_x a_x\right)R-R_{Ed}.
 \tag{JX74}
\]
因 \(\sum d_x=0\)，它杀死原总作用。固定 \(b\in\mathbb R^{\mathcal B}\) 时，\(d'_\lambda=(\psi_\lambda-1)b_\lambda,\ s_r=\sum_x d'_{r,x}\)，有
\[
 \sum_\lambda d'_\lambda(B_\lambda-B^0)
 =\sum_\lambda d'_\lambda(B_\lambda-B_r^0)
       +N^{-1}\sum_{r<l}(s_r-s_l)(B_r^0-B_l^0).
 \tag{JX75}
\]
右边按 \(B_r^0\) 收系数即 \(s_r-\sum_l s_l/N\)。与 \(\sum b_\lambda(L_\lambda-\psi_\lambda B_\lambda)-(\sum d'_\lambda)(R-B^0)\) 相加即 \(R_b-\sum b_\lambda B_\lambda\)。

对 \(N\ge3\)，从指定对费用到 RT3 必乘逆入选概率 \(N\)，并须有 RT28 的一次总散度。局部字只在被分配的两份求导，行重叠固定。按 JX73、RT26、ZR28，每份的 \(K_*d'_r\) 行高矩平方和及一次全导数的同一平方和至多 \(C|b_r|^2\)，因为 \(\sum_e|K_*(e,x)|^2\le C\) 且一个导数只击中固定多个 \(x\)。\(\sum d'_\lambda\) 的固定矩用全部条件独立中心和收为 \(C|b|\)。下表摘去共同 \(C e^{C|v|^2}\)，一个无序对合并至多两个方向。

| 项 | 指定对前的因子 | 恢复平方及逆入选概率后合计 |
| --- | --- | --- |
| 被测份至一名储备 | \(1/N\) | \(N\cdot N/N^2=1\) |
| 份内，固定 \(r\) 的速度系数 \(b_r\) | \(1/(N-1)\) | \(N\sum_r \lvert b_r\rvert^2/(N-1)\) |
| JX75 的份间差 | \(1/(NM)\) | \(N(N-1)M\lvert b\rvert^2/(NM)^2\le \lvert b\rvert^2/M\) |
| RT25 的 \(R-B^0\) 份内项 | \(1/(\mathcal B(N-1))\) | \(N^2(N-1)M/[\mathcal B(N-1)]^2\le 2/\mathcal B\) |
| RT25 的 \(R-B^0\) 份间项 | \(1/(\mathcal B N)\) | \(N\binom N2 M/(\mathcal B N)^2\le 1/(2\mathcal B)\) |
| SF14 的显式邻流 | \(1/[N(N-1)]\) | \(N^2(N-1)/[N(N-1)]^2=1/(N-1)\le 2/N\) |

各份间未除去 \(M\) 的项有 \(M\) 个单位速度行。\(R-B^0\) 与 \(\sum a\) 同用时再用 \(|\sum a|^2\le M\sum |a|^2\)。\(R_{Ed}\) 的余差用 \(|Ed|^2=|d|^2/N\)。在带储备密度的混合中先给定积分参数才有此处 \(b\) 的确定性，在开平方之后按 ZR67 积分。显式邻流 ZR68 的第二行只用 \(K_*\nabla^*\) 的收缩，第一行用 ZR52 的整项。两者都只对储备伙伴求导。对 \(N=1\) 单独用 ZR65 的原末字，不能代入 \(1/(N-1)\)。

平滑和补总量的次序使 \(R_{Ed}\) 在补量后不变，\(\sum a\) 取平滑后的被测速度。[ZR57–64](../physical-zero173/LIFT.md) 的源按层给出 \(E I(\varphi)\) 至 \(C e^{-c\mathcal B}\sqrt{E A_N}\)，因 \(Z_1\) 的空间号恒定，逐层源积分为零。\(Y/\mathcal B\) 截断保留统一一阶上端，\(\dot r\) 只在 \(|r|^2\gtrsim{\cal B}\) 时另需 \(m\)，可被指数余量吸收。上述计数分别支付末字和 RT28 的指定对散度，上得
\[
 |E I(\varphi)|\le C\big(\sqrt{D_m^{[n]}(Jb)}
                      +e^{-c{\cal B}}\big)\sqrt{E A_N}.
 \tag{JX76}
\]
按 [ZR73](../physical-zero173/FREQUENCY.md) 逐线乘 \(I/A_N\) 并在可数试验中取极值，得 SF4。SF4 是利用真实随机重配核的下端，不能把此 \(N\) 收益转给固定双份。

## 3　修补 SF33 所需的低频投影

本节沿 SF32–36。令 \(P_r\) 为保留粗格 \(\omega\le r^{-2}\) 含零的投影，\(1\le r\le L\)。\(W\) 为 SF2 单份确定性流的速度，\(\|W\|_2^2\le C,\ |W|^2\le C m\)。将面力 \(D_iY_p\cdot W_i\) 按 SF32 的四个接收胞沿固定短路发送，精确有 \(a-d=\nabla^*F\)。任一输出行涉及有界多面根，系数有界。这里先只使用
\[
 |D_iY_p|^2\le 2Y_p,\qquad Y_p=\beta(1-\operatorname{Re}P_p).
 \tag{JX77}
\]
不能由 JC9 直接改成 \(E\sum_{i,p\ni i}Y_p|W_i|^2\le C\)。例如 [JC104 后](../physical-current174/EARLY.md) 的 \(01\) 匀强场逐根合力为零，两相邻单面导数为 \(\pm\sqrt\beta\)。它是逐场反查，未否定另有平均估计的可能。

分粗环面为各边介于 \(c r\) 与 \(Cr\) 的方块 \(B\)，大 \(r\) 时允许整环面一块。对任意 \(P_rg=g\)，
\[
               \sum_B r^4\sup_{x\in B}|g_x|^2\le C\|g\|_{\ell^2}^2 .
 \tag{JX78}
\]
在长度 \(s\) 的一维段上，固定任意点，用任一起点的值及差分望远镜，平均起点给 \(2s^{-1}\sum|g|^2+2s\sum|\nabla g|^2\) 的平方上端。四轴迭代，分块后右边为
\(C\sum_{I\subset\{1,2,3,4\}}r^{2|I|}\|\prod_{i\in I}\nabla_i g\|^2\)，按 Fourier 支撑即 JX78。对固定宽邻域扩大块只多常数次重叠。定义 \(D(B)\) 为上述扩张块涉及的全部正面，令
\[
 Z_r=\max_B r^{-4}\sum_{p\in D(B)}Y_p,\qquad
            |P_r F|^2+|P_r d|^2\le C Z_r |W|^2 .
 \tag{JX79}
\]
确实将 \(F\) 或 \(d\) 与带内单位试验配对，先按 \(W_i\) Cauchy，另一因子平方按 JX77 和有限重叠不超过 \(C\sum_B\sup_B|g|^2\sum_{p\in D(B)}Y_p\)。这一步用的是带内试验，不要求原 \(W\) 带限。

由 [SH34](../physical-shell169/SHELL.md) 对全部指定不同面，\(\Pr(Z_r>t)\le CV e^{-ct r^4}\) 于 \(t\ge C\)。在 \(t_0=C(1+\log(2+mV)/r^4)\) 以下用 \(\|W\|_2^2\)，超过部分按 \(|W|^2\le Cm\) 积尾。另有逐场 \(Z_r\le C\beta\)。故
\[
 E(|P_rF|^2+|P_r d|^2)\le C(1+\zeta_r),\qquad
      \zeta_r=\min\{\beta,\ \log(2+mV)/r^4\}.
 \tag{JX80}
\]
所需星号、整条流线均值仍只多常数，见 [ZR5](../physical-zero173/CURRENT.md) 及 [ZR74](../physical-zero173/FREQUENCY.md)。

SF36 中 \(K_* P_r\nabla^*F=K_*\nabla^*P_r F\)，算子收缩，故 SF35 的可证版本为
\[
 1-\Gamma_m^{(N+1)}\ge
   \frac{c(\delta-Ce^{-c M})_+^2}{1+(G_r+\zeta_r)/N}
                    e^{-C R^2/N}-Ce^{-cNM},\qquad
                       v_r\le C(1+\zeta_r).
 \tag{JX81}
\]
\(G_r\le Cr^2\) 只用合力 JC9，保持不变。SF38 对小 \(r\) 需相应在伙伴数中加 \(\zeta_r\)。在 SF41 的范围，\(r^4\gtrsim\log(2+m)\) 且 \(m\gg L^2\)，所以 \(\zeta_r\le C\)。SF44 所列范围更强。由此 SF42–45 所用空间及 \(v_r\) 费用均恢复原级，无须全带 SF33。此前 DA、TT 等输入仍以引文的前提为条件。此核查只新建本稿，未改动第 174 轮原文。

