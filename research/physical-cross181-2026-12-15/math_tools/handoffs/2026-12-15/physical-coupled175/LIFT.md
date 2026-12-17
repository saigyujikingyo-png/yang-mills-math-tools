# 在同一真实时长上回到固定两份

JX29–44。沿 [JX1–17](BRIDGE.md) 和 [JX18–28](WORK.md)。以下的 \(F\) 是短的被测场换元，和条件概率 \(F_{l,t}\) 区分。两端的路径时刻始终是 \(0,m_A\)。

## 1　结论

固定 \(P,D_0\) 和 \(0<\epsilon\le1\)。有固定 \(A>0,\ s>0,\ \eta>0\)，对所有充分晚的格取
\[
 \begin{split}
 \mathcal I_A &= \int e^{A b^2}\,d\nu(b)
     =\sum_l E_\rho\mathbf1_\Omega e^{A(r-l)^2} B_l ,\\
 \mathcal P_{A,\epsilon}
  &=\sum_l E_\rho\mathbf1_\Omega e^{A(r-l)^2}
              \sum_{0<\omega_\theta\le\epsilon^2}
                    \frac{|\widehat C_l^{\,a_L}(\theta)|^2}{\omega_\theta},
       \qquad a_L=L^{-2}.
 \end{split}
 \tag{JX29}
\]
第一项由 JX10 的条件方差和当前校正总作用构成，第二项为 JX21 有向作用差的条件协方差。二者都只用单份原辅助扩散。常数可依赖 \(P,D_0\)，可对上述所有 \(\epsilon\) 共同取值。则
\[
 \boxed{\quad
 1-\Gamma_{m_A}\ \ge\
 \frac{c [S_D-C/\sqrt X]_+^2}
      {(1+\epsilon^{-2})(1+\mathcal I_A)+\mathcal P_{A,\epsilon}}
                  -C e^{-c V} .
 \quad}
 \tag{JX30}
\]
\(P=1\) 时可将分子内 \(C/\sqrt X\) 换为 \(C/X\)。本式未假定 [JC8](../physical-current174/INPUT.md) 的距离矩对桥流成立，桥流一般并非精确梯度。下文直接将 JX13 的全体有限阶导数送入局部字。

## 2　第一份的变时长换元

对 \(P=1\) 直接取 \(F=I,\ j_F=1\)，除下述作用支撑截断外不作换元。对其他允许的 \(P\)，取 [JC36–41](../physical-current174/MOVE.md) 的单射。将其支撑界 \(A_0\) 与本稿 \(\Omega\) 的 \(A_0\) 同取，若需扩大 \(\Omega\) 可先定支撑再扩大 \(\Omega\)。记 \(\chi\) 为光滑截断，\({\rm supp}\chi\subset\Omega\)，\(\rho(\chi\ne1)\le C e^{-cV}\)，\(P=1\) 时只取 \(Y/V\) 的类似截断。对预定足够大 \(K_0\) 有
\[
 \begin{split}
 y(FU)&=r(U)+\eta z(U),\quad
 j_F(U)\ge c_{P,K_0}\exp(K_0\eta^2 z(U)^2),\quad
 \|dF\|_{\rm op}+\|(dF)^{-1}\|_{\rm op}\le C_{P,K_0},\\
 \rho\{\chi\ne1\}&\le C_{P,K_0} e^{-c_{P,K_0}V},\qquad
 \|D\chi\|_\infty\le C_{P,K_0}.
 \end{split}
 \tag{JX31}
\]
\(j_F\) 相对 \(\rho\)，取行列式绝对值。\(F=\Psi_{-\tau(U)}\)，其中 \(\Psi\) 为 JX19 的 \(B\) 流，满足
\[
 \int_0^{\tau} c(\Psi_{-v}U)\,dv=\alpha z(U),\quad
 \alpha=1-\eta,\qquad |\tau|\le C_P|z|,\quad
 1-D_B\tau=\frac{c(U)-\alpha D_B z(U)}{c(FU)} .
 \tag{JX32}
\]
可取 \(\eta\) 任意充分小且避开 \(c_0-\alpha v_0=0\)，其中 \(v_0=1152\langle(1-P(2\lambda))^2\rangle_{\rm B}\)。先取 \(\eta\) 再缩支撑中 \(c,D_B z\) 容许的误差和 \(|z|/\sqrt M\) 阈值。于相应扩大流段 \(c>c_0/2\)，JX32 最后一项绝对值有正下界。JC40 的有向积分即给 JX31 指数下端。固定时长流和逆流的微分由 \(\|DB\|_{\rm op}\le C_P/\sqrt M\) 有界，变时长是秩一修正，JX32 及秩一求逆给逆算子上端。允许变向换元。没有使用随格增长的多项式次数。

**高阶导数。** 对任意固定有限 \(d_*\) 和 \(1\le j\le d_*\)，在支撑上有
\[
 |D^j\chi|+|D^j\log j_F|+|D^j(dF)|+
     |D^j((dF)^{-1})|\ \le C(1+|z|)^b .
 \tag{JX33}
\]
最后一项表示先把微分矩阵逐点求逆再在原场求导，\(b\) 为固定次数。用缩放右不变架，**所有非空导数**按 Hilbert–Schmidt 范数。只有未微分的 \(dF,(dF)^{-1}\) 用算子范数。

核对如下。由固定多项式及 [JC17](../physical-current174/FILTER.md) 的局部表达，每个 \(k\ge1\) 的 \(D^k B\) 每行仅有固定个非零槽，各至多 \(C_k/\sqrt M\)。\(D^kz,D^ky\) 在 \(k\ge2\) 同样，\(k=1\) 在扩大段用 JC15 的 \(\ell^2\) 界。故这些全导数有一致上端。\(c,D_B z\) 的高阶导数按乘积规则同理，JC15 还给 \(|Dc|\le C/\sqrt M\)。截断可全用 \(Y/V,(c-c_0),(D_Bz-v_0),z/\sqrt M\) 的固定光滑函数。

对固定时长 \(v\) 的流写 \(M_v=d\Psi_v\)。右标架的变分方程为 \(\dot M_v=L_B(\Psi_v)M_v\)，其中 \(L_B\) 是分量导数 \(D B\) 加同球交换子，交换子每槽有 \(\beta^{-1/2}\) 系数。因 \(B_i=O(\sqrt{\beta/M})\)，
\(\|L_B\|_{\rm op}\le C/\sqrt M\)，\(|D^k L_B|_{\rm HS}\le C_k\) 对 \(k\ge0\) 成立。于是 \(|v|\le C\sqrt M\) 上 \(\|M_v\|_{\rm op}\le C\)。微分一次，非齐次项为 \(D L_B\) 与两个 \(M_v\) 的缩并，全张量范数有界。逐阶微分时，除 \(L_B D^k M_v\) 外，每项都含 \(L_B\) 的正阶导数及低阶变分。未微分的矩阵逐槽用算子范数，其余缩并用 Hilbert–Schmidt 范数，积分后得 \(|D^k M_v|\le C_k(1+|v|)^{b_k}\) 于 \(k\ge1\)。含至少一次时间导数也由方程给相同型上端，因 \(|B|\) 在段上有界。

对 JX32 首式隐微分，分母 \(c(FU)>c_0/2\)。固定上限时每项至多多一个段长，上限导数只用上述混合变分，故 \(|D^k\tau|\le C(1+|z|)^b\) 对 \(k\ge1\) 成立。代入 \(dF=M_{-\tau}-B(FU)\otimes D\tau\)，再对逆矩阵求导。最后 \(\log j_F=\int_0^\tau z(\Psi_{-v}U)\,dv+\log|1-D_B\tau|\)，段上 \(|z(\Psi_{-v}U)|\le C|z(U)|\)。同法给 JX33。这样避免把单位矩阵的全平方和误加到一阶估计。

## 3　第二份的真实校准和各层合并

写 \(U'=FU,\ y'=Y(U')/\sqrt M\)。令 \(\theta_l=\theta((y'-l)/\sqrt M)\)，其中光滑 \(\theta\) 在 \([-b_0,b_0]\) 为一，支撑在 \((-2b_0,2b_0)\)，\(b_0>0\) 很小。定义
\[
 A_l(U')=\theta_l(U')\frac{\chi(U)}{j_F(U)}dF\,W_l(U),\quad
 Q_l'=\sqrt m\,\delta A_l
 =\frac{\theta_l}{j_F}(\chi q_l-\sqrt m\,D\chi\cdot W_l)
    -\sqrt m\,D\theta_l\cdot\frac{\chi}{j_F}dF W_l .
 \tag{JX34}
\]
像外延零。等式由推前的弱分部或直接配光滑试验，特别没有另加曲率散度。\(Q_l'\) 每层积分为零。

使用 [RT8–18](../physical-return171/FLOW.md)、[RT23–30](../physical-return171/RETURN.md) 的 \(N=1\) 储备。其位移参数为 \(Y(U')-l\sqrt M\)，储备只改第二份时间边。记推前密度为 \(\phi_l\)，第二份单位总作用速度为 \(R^0_{\rm cal}\)（RT10）。在支撑上 \(s'=Y(U')-l\sqrt M\) 满足 \(|s'|\le2b_0M,\ Y(U')\le (A_*+2b_0)M\)。由 RT12，
\[
 \begin{split}
 \mathcal V_l &=\phi_l\left[A_l\cdot D_{U'}
                    -\left(\sum_x a_x(A_l)\right)R^0_{\rm cal}\right],\\
 \int \mathcal V_l w\,d\rho^2 &=m^{-1/2}\langle \phi_l Q_l',w\rangle ,
 \qquad
 \mathcal V_l(Y(U')+Y(Z))=0 .
 \end{split}
 \tag{JX35}
\]
为免符号混淆，\(R^0_{\rm cal}\) 对应 RT23 的 \(R\)，并非 RT24 的 \(R^0\)。\(Z\) 始终只有一份，且初始同参独立。校准只在试验位置使用。

给定足够大且固定的 \(d_*,a_*>0\)，后者记输出权指数，设
\[
 \mathcal N=\sum_l E_{\rho(U')} e^{a_*(y'-l)^2}
    \left[|Q_l'|^2+\sum_{j=0}^{d_*}|D^j A_l|^2+|K_*a(A_l)|^2\right].
 \tag{JX36}
\]
则
\[
 \left\|\sum_l \phi_l Q_l'\right\|^2\le C\mathcal N,\qquad
 \left|\int\sum_l \mathcal V_l w\,d\rho^2\right|^2
                  \le C\mathcal N\,\langle w,Gw\rangle .
 \tag{JX37}
\]
第一式先按 \(\sum_l e^{-(y'-l)^2}\le C\) 再用 RT14。第二式将 JX35 按 RT24 分成被测根与本胞单位作用速度、相邻胞间的速度差及均值补偿。分别用 RT29、RT27 和 RT30。跨份用同名预定整色和共面延长，同份速度差也可用 [DK5–9](../physical-dirac170/DUAL.md) 的同份展开。每个实际末字只遇固定个邻近项，先对**已分部的伴随系数**用上述层 Cauchy，故每层多付 \(e^{(y'-l)^2}\)。没有把权移过真实投影。被测根的局部力乘子在 \(2a_* b_0\) 足够小时按 RT30 前的加权 SH12 处理。未求导的空间项保持 JX36 末项，另有
\[
 \sum_l E e^{a_*(y'-l)^2}|a(A_l)|^2
      \le C\sum_l E e^{a_*(y'-l)^2} (|A_l|^2+|D A_l|^2).
 \tag{JX38}
\]
上式只用六面合力 \(f_i\)。在每行选择同一固定大的局部邻域和矩阶之后，总费用恰为 JX36。对任意 Hilbert 列可逐列平方合计。

## 4　所有导数和源项

取 \(K_0>4(a_*+2)\)，且 \(K_0\) 有固定富余。JX31 给任意固定 \(b\ge0\)
\[
 \mathbf1_{\operatorname{supp}\chi}\,
 \frac{(1+|z|)^b e^{(a_*+1)(y'-l)^2}}{j_F}
    \le C_{P,b}\mathbf1_\Omega e^{2(a_*+1)(r-l)^2}.
 \tag{JX39}
\]
\(P=1\) 同样。设 \(A\ge2(a_*+1)\)。在 JX36 除最后一项外有上端 \(C(1+\mathcal I_A)\)。逐项说明。

* 将 \(U'\) 换回 \(U\)，平方积分恰留一次 \(j_F^{-1}\)。JX33 和链式法则把 \(D^j A_l\) 的其余因子上控为固定 \(z\) 多项式乘 \(\sum_{k\le j}|D^kW_l|\)。在 \(Y(U')\le (A_*+2b_0)M\) 上 \(\theta_l\) 各阶全导数有界，架导数与相应协变导数由同球有界联络互控。每个未微分的 \(dF^{\pm1}\) 逐槽用算子范数。用 JX39 和 JX13 即得。
* 源第一项的 \(q_l\) 用 JX16。含 \(D\theta_l\) 项只在 \(|y'-l|\ge b_0\sqrt M\) 上出现，JX39 多留的一个输出指数抵消 \(m=e^{o(V)}\)，该项的加权平方至多 \(Ce^{-cV}\mathcal I_A\)。含 \(D\chi\) 项直接在输出用 \(e^{4a_* b_0^2 M}\)，由 \(D\chi\) 支撑概率 \(Ce^{-c_1 V}\)、\(j_F\ge c\)、JX13 的粗上端及窗数 \(O(\sqrt M)\) 知，缩小 \(b_0\) 使 \(4a_*b_0^2 M<c_1 V/2\)，便只需 \(Ce^{-cV}\)。此处没有用大指数去乘误差未知的坏集。
* 储备密度对第一份积分恒一，对第二份空间号的积分与 \(s'\) 无关，故 \(\langle Jh,\sum_l\phi_l Q_l'\rangle=\sum_l\langle h,Q_l'\rangle\)。将源主项移回 \(U\)，舍弃 \(1-\chi\) 只损 \(Ce^{-cV}\)。\(1-\theta_l\) 的损失由 JX16 及 \(\rho(|z|\ge b_0\sqrt M/2)\le Ce^{-cV}\) 控制，因为 \(y'-l=r-l+\eta z\)。利用 JX9 的 \(\sum_l |q_l|\le2n_D\)，更换 \(h(FU)\) 为 \(h(U)\) 时损失至多 \(C/\sqrt X\)。确实先在两处以 \(P_s h\) 代替 \(h\)，用 \(j_F\ge c\)、\(\|(I-P_s)h\|\le\sqrt{p_h(1)}\)。中间差按 [JC44–45](../physical-current174/MOVE.md) 在扩大段用 \(\|DP_s h\|\le C_s\sqrt{p_h(1)}\)，并对列平方求和。\(P=1\) 无此损失。两种截断导数按上一项和层 Cauchy。于是
\[
 \left|\left\langle Jh,\sum_l\phi_l Q_l'\right\rangle-S_D\right|
 \le C/\sqrt X+C e^{-cV}\sqrt{1+\mathcal I_A}.
 \tag{JX40}
\]

## 5　为什么空间表只需实际短段的有向作用差

JX38 给 \(\omega>\epsilon^2\) 的 JX36 末项上端 \(C\epsilon^{-2}\mathcal I_A\)。低频部分只需将
\(a'(dF W_l)\) 按 JX20 比较，撇号表示用输出 \(U'\) 的原力。逐场在支撑上有
\[
 |a'(dF W_l)-C_l|
       \le C_P\frac{\beta |z|}{\sqrt M}|W_l| .
 \tag{JX41}
\]
对 \(P=1\) 差为零。其余情形在右架中 \(\|M_{-\tau}-I\|_{\rm op}\le C|\tau|/\sqrt M\) 由 JX33 的变分方程。因 \(D f\) 有界邻接、\(B_i=O(\sqrt{\beta/M})\)，各根 \(f_i(FU)-f_i(U)\) 至多 \(C\sqrt{\beta/M}\,|\tau|\)。故固定时长部分的费用为 \(O(\sqrt{\beta/M}|\tau|\,|W_l|)\)。变时长部分精确等于 \(-a'(B(FU))D_{W_l}\tau\)，而
\[
 c(FU)D_{W_l}\tau
 =\alpha D_{W_l}z+\big(D y(FU)M_{-\tau}-D y(U)\big)W_l .
 \tag{JX42}
\]
最后的差在算子范数下至多 \(C|\tau|/\sqrt M\)，由 JC15 的 Hessian 上端及固定时长变分得。段上 \(|a(B)|\le C_P\beta,\ \|D(a(B))\|_{\rm op}\le C_P\sqrt{\beta/M}\)，后一式逐胞用 \(D f\) 的有限邻接与 \(D B\) 的局部行界。再用 \(|Dc|\le C_P/\sqrt M\) 及 \(c>c_0/2\) 将比值 \(a'(B(FU))/c(FU)\) 换为 \(d(U)\)，只损 \(C_P\beta|\tau|/\sqrt M\)。段上 \(|Dz|\le C_P\)，故 JX41。这里省去变时长项会多出一只未经控制的空间表。

因 \(K_*\) 的范数为 \(O(L)\)，JX41 的平方余项在 JX39 下至多 \(C(\beta/L)^2\mathcal I_A\)。同一逐场权乘 JX22 只损 \(C\beta^3\mathcal I_A/L^2\)。故
\[
 \mathcal N\le C\big[(1+\epsilon^{-2})(1+\mathcal I_A)+\mathcal P_{A,\epsilon}\big].
 \tag{JX43}
\]
本证中先固定 RT27–30 的字、逆矩和所需输出指数 \(a_*\)，再取 \(K_0,\eta,\chi\)，缩小 \(b_0\)。固定 \(A\ge2(a_*+1)\) 后才为 JX16 缩小 \(s\)，最后按 JX22 取充分晚的格。这些依赖都不涉及 \(\epsilon\)，也不要求控制随格增长的滤波。在 \(P=1\) 档没有 JX41 的变时长误差。

最后代入 \(Jh-w,w\) 两项，用 JX35、37、40 及 JX3 得
\[
 S_D-C/\sqrt X
 \le C\left(\sqrt{1-\Gamma_m}+e^{-cV}\right)
                    \sqrt{(1+\epsilon^{-2})(1+\mathcal I_A)+\mathcal P_{A,\epsilon}}.
 \tag{JX44}
\]
平方即 JX30。全部连续运动、切层和条件分支都用于证明。末投影核从未增添按整份重抽或仅保双份总作用的步骤。

