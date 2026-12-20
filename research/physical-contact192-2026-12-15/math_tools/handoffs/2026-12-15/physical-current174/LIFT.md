# 以滤波后作用作单份检验，回到固定双份

2026-12-17，JC46–64。沿 [JC1–10](INPUT.md)、[JC11–28](FILTER.md)、[JC29–45](MOVE.md) 和上轮 [ZR53–69](../physical-zero173/LIFT.md)、[ZR70–76](../physical-zero173/FREQUENCY.md)。本页把换元放在**被测份短时平滑之前**。这样不对 \(F\) 的高阶导数、最优曲线参数或起点选择作分部。

## 1　定理

固定一只 JC11–12 允许的滤波。对每条 JC5 的原流线，取整数 \(l,\ |l|\le A_* \sqrt M\)，绝对连续 \(p(t)\in\mathbb R^M\)，平方可积粗格邻边流 \(J_t\)，满足
\[
 \sum_x p_x(t)=R(X_t)-l\sqrt M,\qquad
 \dot p(t)/\sqrt m=A(t)-\nabla_{\rm lat}^*J_t,\quad
                  A(t)=a^P(W)(X_t).
 \tag{JC46}
\]
\(A_*\) 取足够大的固定常数。可对所有固定 \(P\) 用同一个 \(A_*\)，见 [JC79](VALUES.md) 前的中心估计。总量等式与微分等式相容，因为 \(dR(X_t)/dt=\sqrt m\sum_x A_x(t)\)。有固定 \(C_*>0\) 及只读单份和符号的 \(\nu_P\ge1+|a^P(W)|^2\)，\(E_\rho \nu_P\le C_P\)，使下列量有效。对 \(\varphi\in H^1_0(0,1)\) 取
\[
 \begin{split}
 \mathcal A_P(p,J,\varphi)&=\int_0^1e^{C_*|p|^2}
      \big(|\dot\varphi|^2+|\varphi|^2(\nu_P(X_t)+|J_t|^2)\big)dt,\\
 \Xi_P&=\sup_{l,p,J,\varphi}\frac{|I_\gamma(\varphi)|^2}{\mathcal A_P(p,J,\varphi)},\\
 C_P(\gamma)&=\inf_{l,p,J}\int_0^1 e^{C_*|p|^2}
                                      (\nu_P(X_t)+|J_t|^2)dt .
 \end{split}                                                       \tag{JC47}
\]
分母零取商零。\(C_P(\gamma)\) 以带自变量区分于常数。信号和星号律沿用 JC7。则
\[
 \boxed{\quad
  1-\Gamma_m+C_P/X+C_P e^{-c_P V}
    \ \ge\ c_P E_{\sigma,U}\Xi_P
    \ \ge\ c'_P E_*[1/C_P(\gamma)] .
 \quad}                                                           \tag{JC48}
\]
对每个**固定** \(P\)，真实损失趋零必使 \(C_P(\gamma)\) 在同一星号律下依概率趋向无穷，且所有时间试验的最优商 \(\Xi_P\) 在联合原律下依概率趋零。若用 JC51 的换元信号代替原信号，则可以去掉 \(C_P/X\)。

给出一只明确的权。取上轮 [ZR50–52](../physical-zero173/MARK.md) 的 \(\nu\) 和本轮 JC36 的 \(F\)，\(K\) 的选择顺序见下。记 \(\mathfrak E=a(W)(FU)-a^P(W)(U)\)，\(E_F=dF\,W-W(FU)\)。令
\[
 \begin{split}
 \nu_P(U)={}&1+|W|^2+|a^P(W)|^2+m|D_W\chi|^2\\
 &+\mathbf1_{\operatorname{supp}\chi}\left[
          \nu(FU)+L^2|E_F|^2+\mathscr G(\mathfrak E)\right].
 \end{split}                                                       \tag{JC49}
\]
括号外的 \(W,a^P(W)\) 在 \(U\) 上。JC8、9、16 给第三项一范有界，JC2、8、37 给第四项期望至多 \(C m^2 e^{-cV}\)。JC36 的单射及 \(j_F\ge c\) 可把 \(\nu(FU)\) 积分上控为 \(C E_\rho\nu\)，末两项用 JC45。无测量 \(\nu_P\) 的判据见[端点版](VALUES.md)。

## 2　流线分部的改动

写 \(\Pi=I-\bar e\bar e^\top,\ r=\Pi p,\ B_t=\dot p/\sqrt m,\ z_l(U')=y(U')-l\)。沿原线在 \(U=X_t,\ U'=F(U)\) 处有
\[
 \dot r=\sqrt m\,\Pi B_t,\qquad
 z_l(U')=\bar e\cdot p+\eta z(U),\qquad
 |B_t|^2\le C(|a^P(W)|^2+|J_t|^2).
 \tag{JC50}
\]
与上轮的差别在第二式。它确保对任何预定固定 \(D_0>0\)，在 JC36 选 \(K\ge2D_0\) 即有
\[
 \frac{e^{D_0(|r|^2+z_l(U')^2)}}{j_F(U)}
             \le C e^{2D_0|p|^2}.
\]
换元之前只对 \(r\) 作暂存位移，统一补总量时才用 \(z_l(U')\)。定义
\[
 I_\gamma^F(\varphi)
   =\int_0^1 j_t(\varphi q(X_t)-\dot\varphi)\,
                      \chi(X_t)b_*(F X_t)\,dt .                    \tag{JC51}
\]
支撑外乘积取零。由 JC37、45 后的信号估计和 JC6，
\[
 |I_\gamma^F(\varphi)-I_\gamma(\varphi)|^2
     \le C\mathcal A_P\,D_\gamma,\quad
 D_\gamma=\int_0^1|(\chi\,b_*\circ F-b_*)(X_t)|^2\,dt,\quad
 E D_\gamma\le C_P/X+C_P e^{-cV}.
 \tag{JC52}
\]
最后的期望包括符号。特别 \(E I_\gamma^F(\xi)\ge1/8-o(1)\)，以它的平方改权仍有统一密度上端。

为完整说明与原抬升的衔接，先列使用的储备工具。第二份 \(Z\) 独立同参，始终只有这一份。[ZR17–28](../physical-zero173/RESERVE.md) 在每胞两根时间边的条件律上构造可交换局部换元 \(\Lambda_q\)。其作用增量为 \(\sum q_x\)，\(\mathcal R_x\) 是 \(\Lambda_{t e_x}\) 的速度，\(\mathcal R^0=M^{-1}\sum\mathcal R_x,\ \Phi_a=\Lambda_{(a/M)\mathbf1}\)。以储备固定密度沿 \(\Lambda_{-r}\) 推前得 \(\phi_r\)，质量一，对空间边读数的积分与 \(r\) 无关。对 \(|r|\le 6\alpha_1\sqrt M\) 及所有需用的指定储备字 \(I\)、固定阶 \(d\) 和固定矩 \(p_0\) 有
\[
 \partial_{r_x}\phi_r=\operatorname{div}_{\rho,Z}(\phi_r\mathcal R_x),
 \quad
 \|D_Z^I\partial_{\bar e}^d\phi_r\|_{p_0,Z}\le C e^{C|r|^2}.
 \tag{JC53}
\]
\(\alpha_1\) 取上轮足够小的常数。当地每胞单位作用速度记 \(L_x^{\rm loc}\)，即 ZR26 的 \(B_x\)，只动储备时间边。\(L^0=M^{-1}\sum L_x^{\rm loc}\)。对给定参数 \(r,b'\)，\(\phi_r(\sum b'_x\mathcal R_x-\sum b'_x L_x^{\rm loc})\) 的末字平方费用至多 \(C e^{C|r|^2}|b'|^2\)，\(\phi_r(\mathcal R^0-L^0)\) 至多 \(C e^{C|r|^2}/M\)。这里“末字平方费用”指各许可基本方向的复合在系数上分部后，留给 JC4 的 \(\langle w,Gw\rangle\) 的平方系数。用 [RT27–30](../physical-return171/RETURN.md)、[DK5–9](../physical-dirac170/DUAL.md) 的同一份内展开，每个末投影只合并有界多个相邻项。储备参数可以在给定第一份后取定，不能将依赖 \(Z\) 的参数直接当常数。

用上轮的 \(\theta(r)\) 在 \(|r|\le\alpha_1\sqrt M\) 为一，\(\ge2\alpha_1\sqrt M\) 为零，梯度至多 \(C/\sqrt M\)。\(\tau_l(U')\) 对 \(|z_l(U')|\) 用同样阈值。对每个符号，允许各起点选 JC46 及 \(\varphi\)。以下 \(\int_l\) 是在 \(U\) 处以 \(X_{-t}U\) 为起点、所选号为 \(l\) 的时刻积分。对 \(U'=F(U)\) 置
\[
 \begin{split}
 \zeta_l&=\frac{\chi}{j_F}\int_l\varphi\theta\,\phi_r,\qquad
 A_l=\zeta_l\,dF\,W,\\
 d_l&=\frac{\chi}{j_F}\int_l\varphi\theta\,\phi_r\,\Pi B_t,\\
 e_l&=\frac1{j_F}\int_l
       \big[\chi((\varphi q-\dot\varphi)\theta-\varphi\dot\theta)
                         -\dot\chi\varphi\theta\big]\phi_r .
 \end{split}                                                       \tag{JC54}
\]
右侧用 \(U\) 及同一时刻的轨道量，\(\dot\chi=\sqrt m D_W\chi\)。支撑像外取零。对任意光滑双份试验 \(w\)，
\[
 \int\left[\langle A_l,D_{U'}w\rangle-
                   \sum_x d_{l,x}\mathcal R_x w\right]d\rho^2
                         =m^{-1/2}\langle e_l,w\rangle .           \tag{JC55}
\]
沿一条原线微分 \(\int w(FX_t,Z)\phi_{r(t)}(Z)d\rho(Z)\)，乘 \(j_t\chi(X_t)\varphi(t)\theta(r(t))\) 后在 \(t\) 分部。JC53 给储备项负号，\(j_t'=-q j_t\)。再用 JC6，最后把 \(U\) 换到 \(F(U)\)，恰好出现一次 \(1/j_F\)。只在光滑截断支撑的开邻域使用 \(F\)，两端 \(\varphi=0\)。没有微分选取的起点、\(l\) 或最优解对场的依赖。

## 3　短热流、补总量和末字

对 JC55 的第一份施 \(P_s,\ s=s_*\)，\(A_l'=P_s^{(1)}A_l,\ d_l'=P_s d_l,\ e_l'=P_s e_l\)。试验再换为
\(\tau_l w(U',\Phi_{-(Y(U')-l\sqrt M)}Z)\)，在 \(Z\) 对有符号密度的相应推前记 \(\mathcal P_l\)。置
\[
 \begin{split}
 \widehat A_l&=\tau_l\mathcal P_l A_l',\qquad
 \widehat d_l=\tau_l\mathcal P_l d_l',\\
 V_l w&=\widehat A_l\cdot D_{U'}w
       -\sum_x\widehat d_{l,x}\mathcal R_x w
       -\Big(\sum_x a_x(\widehat A_l)\Big)\mathcal R^0 w,\\
 G_l&=\tau_l\mathcal P_l e_l'-\sqrt m\,\mathcal P_l(D\tau_l\cdot A_l').
 \end{split}                                                       \tag{JC56}
\]
由可交换性和 \(\sum_xd_{l,x}=0\)，\(\int V_l w=m^{-1/2}\langle G_l,w\rangle\)，且 \(V_l(Y(U')+Y(Z))=0\)。末项使用平滑后系数和原 \(f(U')\)。沿 [ZR66](../physical-zero173/LIFT.md) 的逐行分解，略去帽和 \(l\)，记 \(a=a(A),\ \bar a=M^{-1}\sum a_x\)，
\[
 V_l=\sum_i A_i(D_i-f_iL^{\rm loc}_{x(i)})
      +\sum_x(a_x-d_x-\bar a)L_x^{\rm loc}
      +M\bar a(L^0-\mathcal R^0)
      -\sum_xd_x(\mathcal R_x-L_x^{\rm loc}).
 \tag{JC57}
\]
第一项以原同名整色为起点，按 [SH7–8](../physical-shell169/DUAL.md) 共面延长的跨份字分部。第二项的系数用 \(K_*(a-d)\) 在相邻胞间展开，第三、四项用 JC53 后的规则。这三类字只在 \(Z\) 内求导。故进入 \(G\) 的每个真实末投影仍为一根角向或一对同名色边保和投影。没有从总作用守恒直接跳到原核。

记 \(A_0'=E_U\mathcal A_P\)，先对一个符号固定。以下给出本轮需要的全部常数控制
\[
 \begin{split}
 \|{\textstyle\sum_l}G_l\|^2&\le C_P A_0',\\
 \left|\langle Jb,\textstyle\sum_l G_l\rangle-
                          E_U I_\gamma^F(\varphi)\right|
                       &\le C_P e^{-c_P V}\sqrt{A_0'},\\
 \left|\int\textstyle\sum_l V_l w\,d\rho^2\right|^2
                       &\le C_P A_0'\langle w,Gw\rangle .
 \end{split}                                                       \tag{JC58}
\]
为核对这些界，先回忆 [ZR61–64](../physical-zero173/LIFT.md) 的次序。把每个输入密度 \(\phi_r\) 换为 \(\tau_2(\ell/\sqrt M)\phi_{r+\ell\bar e}\)，\(\tau_2\) 在补量支撑上为一，稍外为零。保持 \(\ell\) 固定作热流，**输出处**才取 \(\ell=z_l(U')\)。每个指定储备字和固定阶 \(\partial_\ell\) 在 \(e^{-D\ell^2/2}d\ell\,d\rho_Z\) 的二范平方，连同末字所需的统一四矩乘子，按 JC53 至多 \(C e^{C|r|^2}\)，\(D\) 足够大。代入用一维
\(\sup_\ell e^{-D\ell^2}|F_0(\ell)|^2\le C_D\int e^{-D\ell^2/2}(|F_0|^2+|F'_0|^2)d\ell\)。
于是输出每层加 \(e^{z_l^2}\) 后只需按固定倍高斯权对热流估计，再以 \(\sum_l e^{-z_l^2}\le C\) 合并。用 [ZR29](../physical-zero173/WEIGHT.md) 将权移回输入。这里用的截断 \(y\) 在补量支撑上等于原 \(y\)，在输入距 \(l\) 的绝对值只会减小。所需导数都在热流以后作，\(U'\) 处不需要 \(F^{-1}\) 的任何导数。

具体地，在换元像上任一被积项先平方并按时间 Cauchy，再积分 \(d\rho(U')\)，因 \(d\rho(U')=j_F\,d\rho(U)\) 恰好留下 \(1/j_F\)。所有输入的 \(e^{D_0(|r|^2+z_l(U')^2)}/j_F\) 用 JC50 支付。故第一项的末字费用只需
\[
 C_P E_U\int_0^1 e^{C|p|^2}|\varphi|^2|dF\,W(X_t)|^2dt\le C_P A_0'
 \tag{JC59}
\]
（\(dF\) 也在 \(X_t\)，只在支撑内使用）。\(d_l\) 系数的费用由 JC53 按**给定 \(U'\)** 的热流与时间混合，改付同式中的 \(|B_t|^2\)。第三项每个局部行得到 \(C/M\) 级系数，\(|\sum f_i A_i|^2\le C M\sum |f_i A_i|^2\) 及 \(O(M)\) 行刚好抵消，热流后指定力乘子按 [ZR62](../physical-zero173/LIFT.md) 的加权 JC9 处理。

对源 \(G_l\)，JC59 的入端改收 \(|\dot\varphi|^2+|\varphi|^2(1+m|D_W\chi|^2+|\dot\theta|^2)\)。\(|\dot\theta|^2\le C m|B_t|^2/M\) 仅在 \(|r|\ge\alpha_1\sqrt M\) 用，留一份输入指数便吸收 \(m\)。\(D\tau_l\) 项在输出 \(|z_l|\ge\alpha_1\sqrt M\)，同样留一份输出指数。移去这两种截断和相应导数时在源配对上都只损 \(C e^{-cV}\sqrt{A_0'}\)。\(\dot\chi\) 项只在源配对时略去，由 \(E m|D_W\chi|^2\le C e^{-cV}\) 及 Cauchy 即得同样界。储备时间边的换元对 \(b(Z)\) 给固定均值，乘 \(\langle 1,G_l\rangle=0\)。\(b(U')\) 与首项配对，把 \(P_s\) 移到 \(b\)，去截断后按 JC54 和 JC6 正是 \(E I_\gamma^F(\varphi)\)。至此得 JC58 的前两式。

## 4　换位子的两项新误差

只剩 JC57 的第二项。按 JC54，给定 \(U'=F(U)\)，在 \(\ell\) 代入以前仍用 \(\zeta_l\) 表示已换密度的标记。未用输出截断时，\(K_*(a-d)\) 恰为
\[
 \begin{split}
 &K_*\{a(P_s^{(1)}(W\zeta_l))-P_s(a(W)\zeta_l)\}\\
 &\quad+K_*a(P_s^{(1)}(E_F\zeta_l))
            +P_s\big((K_*\mathfrak E)\zeta_l\big)\\
 &\quad+P_s\!\left(\frac{\chi}{j_F}\int_l
          \varphi\theta\,\tau_2(\ell/\sqrt M)\phi_{r+\ell\bar e}\,
                             K_*\nabla_{\rm lat}^*J_t\right) .
 \end{split}                                                       \tag{JC60}
\]
第一行两个 \(W\) 在热流输入 \(U'\) 或相应输出场上按函数运算。第二行 \(E_F,\mathfrak E\) 在输入用逆到 \(U\) 的值，像外乘积零。等式只用 \(dF W=W(FU)+E_F\)、\(a(W)(FU)=A(t)+\mathfrak E\) 及 \(K_*\bar e=0\)。

第一行用 [ZR42、52](../physical-zero173/MARK.md) 的整项估计，该估计允许每个输出行有自己的储备字和乘子。给定 \(U'\)，各行标记及参数导数在上述 Hilbert 空间内的范数平方都不超过
\[
                h_*(U')=C\frac{\chi(U)^2}{j_F(U)^2}
                              \int_l e^{C|r|^2}|\varphi|^2 .
 \tag{JC61}
\]
因此只收 \(E_{U'} e^{C z_l(U')^2}\nu(U')h_*(U')\)，移回 \(U\) 后用 JC50、49，再按 JC6 换到起点。末行用 \(K_*\nabla^*_{\rm lat}\) 收缩，和第二行后项同用标量热流 [ZR29](../physical-zero173/WEIGHT.md)，分别收 \(|J_t|^2,\mathscr G(\mathfrak E)\)。后项是先对标量胞表施 \(K_*\)，再与每行乘子相乘。

第二行首项需另核，因储备字可随输出行变化，不能对每行都用一次全算子范数再求和。有
\[
          \sup_e\sum_x|K_*(e,x)|+
          \sup_x\sum_e|K_*(e,x)|\le C L .
 \tag{JC62}
\]
证明用 \(K_*=\int_0^\infty\nabla_{\rm lat} e^{-t\nabla_{\rm lat}^*\nabla_{\rm lat}}dt\)。四维热核是四只一维热核之积，差分一轴的绝对和只需看这一维。环长 \(n=L/4\) 为偶数，一维核 \(p_t(j)\) 在 \(0\le j\le n/2\) 单调不增。对差 \(p_t(j)-p_t(j+1)\) 的热方程，内部为相邻差系统，两端以反对称延拓作负的对角项，初值非负，故由正性得证。于是全差绝对和为 \(2(p_t(0)-p_t(n/2))\)。一维 Fourier 和在 \(t\le n^2\) 上控为 \(C(1+t)^{-1/2}\)，在 \(t\ge n^2\) 去常数后上控为 \(C n^{-1}e^{-ct/n^2}\)。积分得 JC62。

令 \(\zeta_{l,e}\) 包括每行各自的储备字、乘子和参数导数，均满足 JC61。对每行按 \(|K_*(e,x)|\) 加权 Cauchy，首项的加权平方于是至多
\[
 C L \sum_{e,x}|K_*(e,x)|
  \sum_{x(i)=x}\int e^{C z_l^2}
        |f_i|^2\big|(P_s^{(1)}(E_F\zeta_{l,e}))_i\big|^2d\rho
 \ \le\ C L^2\int e^{C' z_l^2}|E_F|^2 h_*\,d\rho .
 \tag{JC63}
\]
左边的权只在输出补量支撑使用，支持外可按 ZR29 的截断权。对固定 \(i,e\) 用加权 JC9 和 ZR29 的输出行权 \(k_j=e^{-d(i,j)}\)。输入是 \(C e^{C'z_l^2}\sum_j k_j |(E_F)_j|^2h_*\)，对 \(e\) 用 JC62 第二个和，对 \(i\) 用指数和。这里保留 \(L^2\)，由 JC49 中 JC45 的误差支付。JC60 四项至此都由 \(C_P A_0'\) 支付，得到 JC58 第三式。

**常数顺序。** 先定上述统一 \(A_*\)，再照 ZR62–69 固定局部字、储备矩、参数代入权和输出指数。JC63 只多用一次同一短时热流估计。取 ZR29、42 均允许的短时 \(s_*\)，再取 \(D_0\) 超过全部所需输入指数及截断余量。由此定 JC36 的 \(K\)，随后按给定的 \(P\) 定 \(\eta,\delta,\epsilon,\chi\)。最后取 JC47 的 \(C_*\) 大于 \(2D_0\) 并保留截断余量。因 JC14 可用任意固定精度，这个次序不要求知道任何趋零的物理误差与 \(P\) 的关系。

## 5　取最优值

用 JC56、58 把 \(\langle Jb,\sum_l G_l\rangle\) 拆为 \(Jb-w\) 和 \(w\) 两项，再用 JC4 得
\[
       |E_U I_\gamma^F(\varphi)|
           \le C_P(\sqrt{{\cal D}_m(Jb)}+e^{-c_P V})\sqrt{A_0'} .
 \tag{JC64}
\]
先截断参数和振幅，再由以上平方估计延拓到有限平均费用。逐线可先固定 \(p\)，取最小二范 \(J=K_*(A-\dot p/\sqrt m)\)。\(p\) 的均值已定，其余部分和 \(\varphi\) 可用有理折线在 \(H^1\) 逼近。由一维一致收敛、\(J\) 的二范收敛和有限格各权有界，上确界可由可数列取到极限。先选前 \(n\) 个试验中商最大者，令 \(\varphi\) 再乘 \(I_\gamma^F/\mathcal A_P\)，零分母取零。JC64 左边为所选商的期望，右边最后一因子是同一期望的平方根。单调收敛及 JC4、7 即得换元信号的第一不等式。JC52 给原信号版本。固定 \(\varphi=\xi\)，用 \(\nu_P\ge1\) 即知 \(\Xi_P\ge c I_\gamma^2/C_P(\gamma)\)，由 JC7 得 JC48 全式。此论证不把任何一只辅助流作为实际保和扫描的一步。
