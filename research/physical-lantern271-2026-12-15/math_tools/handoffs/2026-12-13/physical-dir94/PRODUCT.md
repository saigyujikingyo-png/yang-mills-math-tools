# 把零端剔除后仍保留任意固定的乘积幂

本页把 [RANK (D101)](RANK.md) 与同轮 [POWER (13)、(20)、(24)](../physical-speed94/POWER.md) 合起来。核心困难是标量热流能量极小时，固定正时的普通热范数不能区分极慢正根和零端。这里在一次短热流后另作一次**任意长**的配置热流，只在短热流上用局部性。偶数次乘积还要处理整体变号。

## 1　主结论

固定正整数 \(p\) 与 \(\lambda>0\)，沿 [RANK §1](RANK.md) 的记号和相同的原提取。若某支撑相在 \((0,\lambda/\sqrt p)\) 有非零谱，则存在 \(c>0\)，对所有充分大原盒、每个预定的完整四维整数动量 \(k_R\ne0\)、任意 \(\eta>0\)，有
\[
 \boxed{\quad
 \lim_{\delta\downarrow0}\liminf_a
     \max\left\{\frac{n((\delta,\lambda^2])}{cR^{4p}},\
                   e^{-cR} n^{(4)}_{k_R}([0,\eta])\right\}\ge1 .
 \quad}                                                           \tag{D112}
\]
常数可以依赖 \(p,\lambda\) 和低窗见证。外层极限只在**固定盒**上取。第一项内上端不变，下切口只在其后才趋零。第二项的可见性与相对曲率转移仍为 (D102)–(D103)。第一项上端按原标量扩散计，允许排除所有在固定盒细化中消失到严格零端的根。

例如在同一无界盒列及各盒任意深的共同细化上，若对某个有限 \(b\ge0\) 有
\[
 \begin{split}
   \lim_{\delta\downarrow0}\limsup_a n((\delta,\lambda^2])&=O(R^b),\\
   \log(1+\liminf_a n^{(4)}_{k_R}([0,\eta_R]))&=o_R(R),
                     \qquad k_R\ne0,\quad\eta_R>0,
 \end{split}                                                       \tag{D113}
\]
则
\[
          \boxed{\qquad
            \inf_\xi\Delta_\xi
                  \ge \lambda/\sqrt{\lfloor b/4\rfloor+1}.
                   \qquad}                                        \tag{D114}
\]
取 \(p=\lfloor b/4\rfloor+1\) 即可。与 [POWER (14)](../physical-speed94/POWER.md) 相比，这里不把正中间谱的多项式计数施加在任意接近零的全部慢模上，只另验一个完整四维动量。即使相对曲率的近 \(-1\) 方向极多，若全是其它动量的零端，也不满足第二支。

## 2　给原低窗源加上四轴差

选 \(g_1<\lambda_0<\lambda_1<\lambda/\sqrt p\)，其中 \(g_1\) 是正窗上端。由 [ORBIT §2](ORBIT.md) 取平滑实原词 \(f_0\)。物理支架固定、幅度至多一、各轴单格平移幅差至多 \(C a\)，
\(\|{\bf1}_{[0,\lambda_1^2]}(Y)f_0\|^2\ge b_0>0\)。
令 \(P\ge8,\ P>2(p+1)\) 为固定整数。取
\[
          v=\prod_{i=0}^3\left(\frac{1-\tau_{e_i}}2\right)^P f_0 .
\]
此处步长为一个物理单位。仍有
\[
                      \|{\bf1}_{[0,\lambda_1^2]}(Y)v\|^2\ge b_1>0 . \tag{D115}
\]
为证，用四个物理**整数**平移的有限群 \((\mathbb Z/R)^4\)。由 (D82) 行和，\(f_0\) 在每个子群字符上的二范数平方至多 \(C/R^4\)，这是将其自相关作归一 Fourier 和。\(Y\) 的投影与平移对易，仍有同一上端。删掉某一坐标编号到 \(0\bmod R\) 距离小于 \(\varepsilon R\) 的全部字符，费用至多 \(C'(\varepsilon+1/R)\)。取固定小 \(\varepsilon\) 可留至少 \(b_0/2\) 的平方质量，其余字符的差分乘子模至少 \(\sin(\pi\varepsilon)^{4P}\)。这就证明 (D115)。这组子群字符只在选择原词时使用，(D112) 第二项仍是全细格的指定字符。

固定 \(R\)，按任意细化子列抽 \(v\) 的 \(Y\) 谱测度极限 \(\nu\)。若 \(\nu((0,\lambda_1^2])\le\epsilon\)，其中 \(\epsilon\) 为足够小的固定正数，则 [RANK §2–4](RANK.md) 给第二支。具体地直接用 \(u=v\) 作 (D106)–(D107)，无需再作 (D99) 之前的大步差。由 (D115) 零质量至少为 \(b_1-\epsilon\)。四根轴上已有至少八阶差，所以 (D100) 可只展开其中八阶，(D110) 取 \(B=1\)，其余因子仍为有界固定宽度。于是 (D108)–(D111) 及其后分组证明全部适用。

## 3　如何在任意长的热流中去掉零端

以下处理 \(\nu((0,\lambda_1^2])>\epsilon\)。记 \(P_t=e^{-tY}\)，与上节的差分阶数 \(P\) 区别。取 \(M=R^4\) 个整数平移，记 \(v_x=\tau_x v\)。对 \(m=p\) 或 \(p+1\) 和全部 \(M^m\) 个有序位置表 \(I=(x_1,\ldots,x_m)\)，包括重复位置，令
\[
       V_I=\prod_{x\in I}v_x,\qquad
       a_x=P_{T/2}v_x,\qquad W_I=\prod_{x\in I}a_x .
\]
这里 \(T\) 为稍后取大的固定常数，独立于 \(R\)。[POWER (20)、(24)](../physical-speed94/POWER.md) 给
\[
 \|\operatorname{Gram}(V_I)\|_{\rm HS}^2\le C_m R^{4m},\qquad
 M^{-m}\sum_I\|P_{T/2}V_I-W_I\|_2=o_R(1).                         \tag{D116}
\]
本页所用 \(v\) 在每根轴的差阶数 \(P>2m\)，正好满足其 (18)–(20) 的孤立插入证明。对第二式，将任意两支架距离小于 \(\sqrt R\) 的 \(O_m(R^{-2})\) 比例位置表按幅界处理，其余用 (24) 的 \(L^1\) 上端和共同幅界转 \(L^2\)。所有 \(o_R(1)\) 在本页指上限可在固定盒充分细后取到，再扩盒消失。

对 \(S>0\)，令
\[
 B_m(T,S)=M^{-m}\sum_I
   \langle V_I,e^{-TY}(1-e^{-SY})V_I\rangle .
\]
有两个不同的下端。

**任意 \(S\)，奇数 \(m\)。** 取原平衡场 \(\omega\) 和按配置热流 \(P_S\) 从它抽出的 \(\omega'\)，两者有相同边缘。令
\[
  Z=M^{-1}\sum_x a_x(\omega)^2,\quad Z'=M^{-1}\sum_x a_x(\omega')^2,
   \quad L=M^{-1}\sum_x a_x(\omega)a_x(\omega'),\quad U=(Z+Z')/2 .
\]
由 (D116) 和 \(1-P_S\) 的收缩，误差不依赖 \(S\)，
\[
 \begin{split}
 B_m(T,S)
    &=E[(Z^m+Z'^m)/2-L^m]+o_R(1)\\
    &\ge 2^{1-m} E[(U-L)^m]+o_R(1)\\
    &\ge 2^{1-m}
         \left[\langle v,e^{-TY}(1-e^{-SY})v\rangle\right]^m+o_R(1).
 \end{split}                                                       \tag{D117}
\]
第一行只是在两份场上将所有有序位置表求和。点态 \(|L|\le U\)，且
\((Z^m+Z'^m)/2\ge U^m\)。\(L\ge0\) 时 \(U^m-L^m\ge(U-L)^m\)，\(L<0\) 时奇数性和凸性给 \(U^m+|L|^m\ge2^{1-m}(U+|L|)^m\)。最后用 Jensen 和平移不变性。这里 \(S\) 可以按已固定的盒与所选谱测度再取，完全不需要在这一长时间上验证热流的局部性。

**固定 \(S\)，任意整数 \(m\ge1\)。** 同时给 \(T\) 和 \(T+S\) 用 (D116)，写
\(Z_* =M^{-1}\sum_x (P_{S/2}a_x)^2\)。逐点 \(0\le Z_*\le P_{S/2} Z\)。故
\[
 \begin{split}
   B_m(T,S)&=E[Z^m-Z_*^m]+o_R(1)\\
     &\ge E[(P_{S/2}Z)^m-Z_*^m]+o_R(1)\\
     &\ge \left[\langle v,e^{-TY}(1-e^{-SY})v\rangle\right]^m
                                                      +o_R(1).
 \end{split}                                                       \tag{D118}
\]
第二行用热流 Markov 性、Jensen 和平衡，末行用非负数的幂差及 Jensen。这里才要求 \(S\) 是与 \(R\) 无关的固定数。

## 4　处理整体变号，恢复任意正整数次幂

选固定 \(0<\lambda_2<\min(\lambda_1,\lambda/\sqrt{p+1})\)。以下两种情形覆盖全部 \(\nu((0,\lambda_1^2])>\epsilon\)。

* 若 \(\nu((0,\lambda_2^2])>\epsilon/2\)，取 \(m\in\{p,p+1\}\) 中的奇数。令 \(T\) 为固定大数。固定盒上再取足够大的有限 \(S\)，使
\(\int_{(0,\lambda_2^2]}(1-e^{-Sx})d\nu(x)\ge\epsilon/4\)。该 \(S\) 不要求在各盒统一。由连续谱乘子通过细化极限，用 (D117) 得
\[
                 \liminf_a B_m(T,S)
           \ge 2^{1-m}(\epsilon/4)^m e^{-Tm\lambda_2^2}-o_R(1).
\]
* 其余情形有 \(\nu((\lambda_2^2,\lambda_1^2])>\epsilon/2\)。取 \(m=p\)，固定
\(S=\log(2)/\lambda_2^2\)，(D118) 给
\[
                 \liminf_a B_m(T,S)
                \ge(\epsilon/4)^m e^{-Tm\lambda_1^2}-o_R(1).
\]

两情形均有 \(m\lambda_i^2<\lambda^2\)。分别预选 \(T\) 使 \(e^{-T\lambda^2}\) 小于相应正项的四分之一，然后取大盒，使 (D116) 的误差也小于四分之一。这个选取在第一种情形无需预知 \(S\)。因此在两种情况中，对任何本固定盒上 \(\delta_a\to0\)，充分细时
\[
     M^{-m}\sum_I
       \|{\bf1}_{(\delta_a,\lambda^2]}(Y)V_I\|^2\ge c_4>0 .        \tag{D119}
\]
确实上端以上的乘子至多 \(e^{-T\lambda^2}\)，下切口内至多 \(S\delta_a\)，上两个单词下端的常数和 \(T\) 均对盒长统一。\(S\delta_a\) 仅在原盒中先取细格。由 (D116) 的 Gram 平方和，投影后 Gram 的 Hilbert–Schmidt 范数平方仍至多 \(C_m M^m\)。迹平方除以这个上端，秩至少 \(c_5 M^m\ge c_5 R^{4p}\)。

最后反设 (D112) 在某个大盒失败，便可选共同细化子列与 \(\delta_a\downarrow0\)，两项同时偏小。抽 \(\nu\)。小正中间谱时第 2 节给指数重数矛盾，其余情形 (D119) 给第一项矛盾。常数统一取小者即可。这个论证没有让极慢正根在固定正热时间内自动离开零端，也没有把偶数次乘积的整体变号当作可见方差。
