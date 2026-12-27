# 固定输出时的积分与原保和核

2026-12-17，ES34–48。用 [ES1–16](FRAME.md) 的联合律和 [ES17–33](SPIN.md) 的前缀。以下费用都对同一条从起点到当前时刻的映射求一次。设
\[
 \vartheta_{X_0}(g,l)=\kappa_{X_0}(g_W)\prod_C q_C^{l_C}(X_0,g).
\]
所有标签 \(l\) 的求和与 \(dg\) 的积分联用。网的平移和粗盒符号另按概率平均。

## 1　先固定未补能的输出

给定本片段的前缀、时间、图及符号，取任意固定输出 \(Y\)，写 \(X_0=A_t^{-1}Y\)。令 \(B\) 是 \(\mathcal B\) 内的壁点（包括两提升），必要时多取固定两层，满足 ES19。所有变动的壁边两端在 \(B\)。在 \(W\setminus B\) 的每个壁点，全体入射壁边同换或同不换。壁边的映射只读本组壁边和壁规，包括当前一步的 RT59。若一张 RT59 图涉及同组的两对，它们两处都是同类壁边。

固定 \(g_B\)，在其余壁点取任一固定延拓 \(\bar g=(\bar a,\bar b)\)。令 \(\bar X\) 为对应的反向输入，只关注壁边。变化自由壁规时，未换点取 \(v_1=v_2=1\)，全换点取
\[
     v_1=a^{-1}b\bar b^{-1}\bar a,\qquad
     v_2=b^{-1}a\bar a^{-1}\bar b .                                 \tag{ES34}
\]
在 \(B\) 取二者为一。逐边检查得 \(X_0=(v_1,v_2)\cdot\bar X\) 在壁边上成立。因而
\[
 \kappa_{X_0}(g_W)=\kappa_{\bar X}(a v_1,b v_2).
\]
分母也相同，因为可对全部试验壁规右乘 \(v\) 换元。自由点未换时参数不变，全换时参数变为 \((b\bar b^{-1}\bar a,a\bar a^{-1}\bar b)\)，是逐点保积 Haar 的换元。于是 ES4 给
\[
     \int dg_W\,\kappa_{A_t^{-1}Y}(g_W)
       \le (C\beta^9)^{|B|}
       \le \exp[C (d/r+d/\beta^3)\log\beta\,L^3]\le e^{C D_0}.     \tag{ES35}
\]
先给 \(g_B\) 积自由变量，这时右侧只需 \(\bar X\) 的 \(B\) 边缘密度上界，\(\bar X\) 本身可依赖 \(g_B\)。估计对所有固定的变动盒分支一致。不在全带的所有顶点逐点收条件上界。

令 \(\chi\) 为 ES15 和 ES24 的光滑截断乘积，再乘 [RT60](../physical-return171/SWAP.md) 的 \(\chi_Q\)。以 \(\pi_*\) 表示本片段的祖先选择概率和当前 RT59 的图权。对任何预定固定阶原场导数，成立
\[
 \sum_l\int dg\
   \left|D_{X_0}^j\{\chi\,\pi_*\,\vartheta_{X_0}(g,l)\}
                           \big|_{X_0=A_t^{-1}Y}\right|
                  \le e^{C_j D_0}.                                \tag{ES36}
\]
这里可以逐个指定导数取绝对值，也可以对指定阶的全体坐标求和。按固定离散前缀看这个式子，若当前点并无该分支的小片段，就略过该项。

证明先作 Leibniz 展开。壁规密度导数按 ES4 后的估计保留密度，截断和图权导数至多 \(e^{C_j(1+\log L)^2}\)。求过导数的盒因子至多 \(j\) 只，在其原支撑闭包上取 ES8 的粗上端。每个这样的盒无须再估密度，分支计数至多二，点规积分至多一。剩余盒仍在所有原截断及支撑的闭包内，故可用 ES31 的去掉固定多盒版本。固定壁规后，所有变动盒非壁边只读本盒规和壁规，ES30 对每盒积分至多一。对这些盒的标签求和付 ES33。对其余盒，片段的变换无关其标签，按 ES32 求和积分恰为一。最后积分壁规用 ES35。先前去掉的导数及项数 \(e^{C_j r^4\log\beta+C_j(1+\log L)^2}\) 均可吸收。这里没有把全格的分支数 \(2^{O(V/r^4)}\) 放在外面。

## 2　补能流与条件密度的上确界

仍用 RT60 的两份时间边流 \(R,\Phi_s\) 和力余量 \(Q\)。对固定片段（全空间延拓也算在内），有
\[
 \begin{split}
 |Q(A_t X_0)-Q(X_0)|&\le C d L^3,\\
 |\ell_t(Y)|\le C\beta d L^3,\qquad
       \ell_t(Y)&=P(Y)-P(A_t^{-1}Y),\qquad |R\ell_t|\le C\sqrt\beta\,d/L .
 \end{split}                                                       \tag{ES37}
\]
实际星点规不变，带外两份的相应星要么全换、要么同不换。全空间延拓只在带内增加可能的变动，每项至多读固定多根，包括相隔半周期的伙伴。\(R\) 每根原球速度至多 \(C/(V\sqrt\beta)\)，故末式成立。充分晚时小于 \(1/2\)。

由 [RT61–63](../physical-return171/SWAP.md) 的证明，
\[
 F_t X_0=\Phi_{-\ell_t(Y)}Y,\qquad Y=A_t X_0
\]
是全域微分同胚，在 \(\chi_Q\) 支撑的邻域内精确保 \(P\)。此处只要 \(\beta d L^3=o(V)\)。反向输入为
\[
        X_0=A_t^{-1}\Phi_s Z,\qquad s=\ell_t(\Phi_s Z),
                 \qquad |s|\le S_0=C\beta d L^3 .                 \tag{ES38}
\]
在有效支撑上，ES27 给 \(|s|\le C D_0\)。对 \(\mu\) 的雅可比为
\[
 J_\mu F_t(X_0)=J_{\rm Haar} A_t(X_0)\,(1-R\ell_t(Y))
              \exp\left(\int_0^{-\ell_t(Y)}
                       \operatorname{div}_{\rm Haar}R(\Phi_v Y)\,dv\right).
                                                                      \tag{ES39}
\]
RT63 的行和估计把一次变分放在 \(C e^{C\beta d/L}\) 内，任意预定高阶仍为多项式。ES22、27 和 \(|\operatorname{div}_{\rm Haar}R|\le C\) 给 ES39 及其倒数的上端 \(e^{CD_0}\)。其对数求预定阶导数只有多项式费用（第一项按各边组求和）。支持邻域中两端 \(P\) 一致，导数不需额外 Wilson 指数。端点的补能时间只由该端点和同一起始 \(P\) 决定，故各段仍首尾相接。

**不能直接把 ES38 的 \(s\) 当作固定数。** 令 \(h_j\) 是 ES36 中原场导数未取绝对值的任一项，\(b(s)=h_j(A_t^{-1}\Phi_s Z,g,l)\)。用
\[
 \sup_{|s|\le S_0}|b(s)|\le |b(0)|+\int_{-S_0}^{S_0}|b'(s)|\,ds . \tag{ES40}
\]
右边每个固定 \(s\) 的输出 \(Y=\Phi_s Z\) 对 \(g,l\) 都相同。\(b'\) 只多一次原场导数及多项式大小的速度。ES36 对 \(j,j+1\) 直接给
\[
  \sum_l\int dg\ \sup_{|s|\le S_0}
         |h_j(A_t^{-1}\Phi_s Z,g,l)|\le e^{C'_jD_0}.              \tag{ES41}
\]
保留光滑截断求一次导数，避免对可取零的接受密度取对数或把输出限制提前丢掉。式中上确界仅给原权的导数取。\(1/J_\mu F_t\)、试验函数及其拉回导数在实际解上另估。

## 3　准确交换两份

主路径终点为 ES21 后的点规交换。完全交换使 \(\ell=0\)。令 \(k=a^{-1}b\)，在该终点后沿 [RT85](../physical-return171/SMOOTH.md) 的有限图逐点撤规，当前映射有形状
\[
                     Y=(u\cdot U_2,u^{-1}\cdot U_1).
\]
非当前点 \(u=k\) 或 \(1\)，当前点以固定局部对数走向 \(1\)。全程保积 Haar 和 \(P\)。反向输入规变后是
\((a u\cdot Y_2,b u^{-1}\cdot Y_1)\)。故 ES3、8 的密度等于在 \(Y\) 上用规
\[
             (h_1,h_2)=(b u^{-1},a u)                             \tag{ES42}
\]
所得的密度。此处置换的是两份全部场，分支按四块合并，所以第零分支也相同。非当前点 \(h\) 等于 \((a,b)\) 或 \((b,a)\)，逐点保 Haar。若当前点在盒内，去掉它所在盒因子，付 ES8 的粗上端。若在壁上，去掉所有邻接盒因子，并用 ES4 在给定其余壁点时约去当前点的条件密度。去掉的盒只有固定多只，余下按每盒归一再积其余壁规。导数另去固定多盒，和 ES36 同理。因此撤规的所有片段也有 ES41 所需的上端。最后的端点为严格交换 \(\sigma X_0=(U_2,U_1)\)。

## 4　回到原保和投影

记 \(G\) 为 [SH5](../physical-shell169/DUAL.md) 的真实单根角向和指定色同名对保和亏投影之和。对光滑 \(w\) 及逐场范数至多一的有限列 \(f\)，采用 [RT86](../physical-return171/SMOOTH.md) 的试验，\(f\) 在 \(|DP|\le\delta_0\) 为零，在其余处的指定有限阶总能壳切向导数至多 \((V\beta/\delta_0)^{C_j}\)。则
\[
 \left|E\left[\chi\,\langle f(X_0),w(X_0)-w(\sigma X_0)\rangle\right]\right|
       \le e^{C D_0}(V\beta/\delta_0)^C \sqrt{\langle w,Gw\rangle}.
                                                                      \tag{ES43}
\]
期望包括起点 \(\mu\) 和本稿的辅助律。沿各路径分段望远镜，按祖先概率与当前图平均。在 \(Z=F_t X_0\) 换元后，单段向量系数为
\[
 z_i(Z)=\sum_l\int dg
       \left[\frac{\chi\pi_*\vartheta_{X_0}(g,l)\,f(X_0)
                         \,\dot F_{t,i}(X_0)}{J_\mu F_t(X_0)}\right]_{X_0=F_t^{-1}Z}.
                                                                      \tag{ES44}
\]
\(\dot F_{t,i}\) 在原缩放右架表示。每段有 \(\sum_i(D_iP)z_i=0\)。按 [RT67](../physical-return171/SWAP.md) 将其分成局部异份力场和邻近的能量速度之差。所用 [RT27、29](../physical-return171/RETURN.md) 的分部字长固定，路径共用次数仅多项式。每次分部的基本场都切于总作用，\(F_t^{-1}\) 在实际支撑的开邻域保总作用，故作用在 \(f\) 上只需切向导数。其余系数导数由 ES37–41 控制。每个预定阶的分部和逆力矩遂至多付 \(e^{C D_0}(V\beta/\delta_0)^C\)，前缀总数、撤规段数及图数可吸收。这里没有把 \(\iota\) 当作原核允许的配对，跨半周期仅出现在向量系数的读数中，分部仍按原相邻力场进行。由有界型稠密，ES43 右边可取任意 \(L^2\) 的 \(w\)。

设 \(\eta_\beta\) 为单份 ES2 失败概率，\(\omega_\beta=\eta_\beta+K^{-1}\)。ES5、9、15、24 及 RT60 给 \(E(1-\chi)\le C\omega_\beta\)。取 \(\delta_0=e^{-D_0}\)，沿 [RT87–95](../physical-return171/SMOOTH.md) 的保测基本流作壳内平滑，RT90、92 对应的误差为 \(CV\sqrt{\langle w,Gw\rangle}\) 和 \(Ce^{-cD_0}\|w\|\)。去掉 \(\chi\) 的误差按首末两边缘为 \(\mu\) 作 Cauchy。再按 SH5 先对 \(P_{\diamond,C}(K_{\rm orig}\otimes K_{\rm orig})w\) 用式子，得固定色原核 \(T\) 的
\[
  \boxed{\quad \|w-w\circ\sigma\|_{L^1(\mu)}
       \le e^{C D_0}\sqrt{\langle w,(I-T)w\rangle}
                         +C\sqrt{\omega_\beta}\|w\| .\quad}       \tag{ES45}
\]
\(K_{\rm orig}\) 是 [式 (29)](../physical-stride168/INPUT.md) 的单份更新。对 \(\mathcal H=H_{0,1}+H_{0,2}\) 也有 ES45 将 \(I-T\) 换成 \(\mathcal H\) 的版本，直接对 ES44 及 \(Dw\) 作 Cauchy，无需分部，因而 \(f\) 可以是任意逐场有界列。先对光滑 \(w\) 做，再按型范数稠密。

按 RT94 的三次换位及配对平均，再取 \(w=(I+mH)^{-1}v\) 并用 RT95，得每个偶数 \(n\ge2\)、原同名固定色或各对独立抽色、逐场有界有限列 \(\sigma_{12}v=-v\) 的
\[
 \boxed{\quad \langle v,T_n^m v\rangle
       \le C\left(\omega_\beta+e^{C D_0}/m\right)\|v\|_\infty^2 .\quad}
                                                                      \tag{ES46}
\]
此处 \(H\) 是 RT1 的配对平均亏损和，\(m\ge1\) 为整数。常数与列数及 \(n\) 无关。原 \(T=T_2\) 无额外重排。对两份扩散 \(e^{-m\mathcal H}\) 以 \(H=\mathcal H\) 在 ES45 的扩散版直接取同样预解，使用 \(e^{-x}\le (1+x)^{-1}\) 即得 ES46 右边。

在 [普通 S1](../physical-spectra116/RECORDS.md) 的原同史无界支上，对整张 \(Jh\) 与 \(h(U_1)\wedge h(U_2)\)，\(h=e_A\)，由 RT71 的非负列归一和 \(p_j\asymp1/M_{\rm lab}\) 得
\[
 \sup_{n\ {\rm 偶},\ m\ge \exp(C'D_0)}
    \big(\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle\big)=o(1),
 \quad
          m_A\le\left\lceil \exp(C'D_0)\right\rceil .             \tag{ES47}
\]
后一式用扩散下 \(Jh\) 留存等于 \(2(1-\sum_jp_j^2-p(m))\)，故在右边时间 \(p(m)\to1\)。这里用热秩 \(X\to\infty\) 导出的原标签数发散。没有用 \(m_A\) 处的实际保和损失替代扩散失配。

## 5　可变幂

以上为便于复算取了 ES1。一般取 \(r,d,\epsilon,K\) 的幂为 \(a,b,-v,k\)，\(p\in(4/3,3/2)\)，目标 \(D_0=\beta^{-\gamma}L^3\)。充分条件为
\[
 k>0,\quad b-k>\gamma,\quad a-b>\gamma,\quad
       v-b-k>\gamma,\qquad p(1+2b)+6a+3v<3/2 .                    \tag{ES48}
\]
前四项用于 ES19、27、29、35，末项用于 ES16。也可让第二、第四个不等式取等，ES1 用的正是等号。取 \(p\downarrow4/3,\ k\downarrow0\)，\(b\downarrow\gamma,\ a,v\downarrow2\gamma\)，最后一项左边趋到 \(4/3+62\gamma/3\)。所以每个固定 \(0<\gamma<1/124\) 都有 ES46–47，常数依赖所选幂。没有取得端点，也没有给出体积无关的壳谱估计。
