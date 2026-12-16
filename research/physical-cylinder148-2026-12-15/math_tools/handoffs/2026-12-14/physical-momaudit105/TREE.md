# 远离中心的背景在 \(k\asymp\log H\) 已经足够小

沿用 [审稿 §1–2](AUDIT.md) 的原行、\(\chi\)、方体局部字典与多周期格。
本页和 [中心图](CENTER.md)、[快变量衰减](DECAY.md) 都取
\[
 \ell=\log H,\qquad \ell^{A-1}\le n\le\ell^{A+3},\qquad
 L_i=n a_i,\quad S=\prod L_i,\quad T=n k,\quad V=ST,\qquad
 k=\lceil L\ell\rceil,\quad 1\le L<\infty .                        \tag{T0}
\]
\(A\) 是达到读径和 (14) 要求的充分大常数，
\(L\) 在极限前固定。\(\mathbf a\) 只需在给定的正紧矩形中且 \(L_i\) 为整数。
\(C,c>0\) 可随群和这个矩形改变。以下 \(\mathcal P\) 泛指 \(\ell\) 的固定幂上端，
允许依赖 \(A,L\) 等固定选择。\(y^C=\ell^{o(1)}\)，\(\epsilon=\beta^{-1/2}\asymp H^{-1/2}\)。
\(\epsilon_\infty\) 的含义见 [AUDIT](AUDIT.md)。

令 \(\mathcal Z_b\) 为 [TRANSFER (18)](../physical-segments105/TRANSFER.md)
的无插入中间格积分，时间闭合 \((y,T)\sim(y+b,0)\)，\(0\le b_i<L_i\)。
可直接将 \(\mathcal Z_b\) 的被积函数写成 \(\chi\mathscr W_b e^{R_b}\)，
\(\mathscr W_b\) 是 [HEALTH (H1)](../physical-matrixwell105/HEALTH.md)，
\(R_b\) 满足 (A1)，允许全场 \(e^{\pm\epsilon_\infty}\) 的夹取。
\(B=B_{n,\beta}(\mathbf a)\) 是 [矩阵稿 (M3)](../physical-matrixwell105/README.md)
的精确每步数。每根空间轴取从零片原点出发的直圈 \(H_i\)，
\(F=\ker\operatorname{Ad}\)，\(\rho=\max_{i\le3}d(H_i,F)\)，群距取弦距。
\(D=\dim G\)。本页证明，对任意固定充分小 \(d>0\)，
\[
 \begin{split}
  e^{-TB}\mathcal Z_b&\le H^{3D/2+o(1)},\\
  e^{-TB}\mathcal Z_b[\rho\ge d]
          &\le H^{3D/2+o(1)} e^{-c d k}+\epsilon_\infty,\\
  e^{-TB}\mathcal Z_0&\ge H^{D/2-o(1)} .
 \end{split}                                                       \tag{T1}
\]
第二行的 \(c\) 在 (T0) 的形状紧集上统一，和 \(L,A\) 无关。
本页只用 [FAR (F4)](../physical-matrixwell105/FAR.md)
的空间扭角真空差。若在时间缝删掉 \(O(SW)\) 个方向，就可能损失 \(O(SW\ell)\)
的对数，超过此处 \(cdk\) 的收益。下面在四维树规里只去掉四条基本圈边。

## 1　倾斜时间缝的树规

按 [R91 DET §§1–3、5](../../2026-12-13/physical-renorm91/DET.md)、
[HOLONOMY §§3–5](../../2026-12-13/physical-renorm91/HOLONOMY.md)
作以下修改。取 \(0\le y_i<L_i,\ 0\le j<T\) 为顶点代表。
覆盖格的周期基为前三根 \(L_i e_i\) 和第四根 \((-b,T)\)。
用从原点按 \(1,2,3,4\) 依次走到各点的路径并成根树 \(\mathcal T\)。
取三条空间原点轴圈的回边，加从 \((0,T-1)\) 到 \((b,0)\) 的回边，
记为 \(\mathcal W\)。第四圈在返回 \((b,0)\) 后沿树回根，故它的周期编号为 \(e_4\)。
在树规中 \(H_4\) 就是这条回边的值。令 \(\mathcal S\) 是其余边，
\(|\mathcal S|=3V-3\)。每条正边的起点加一步减终点代表，在周期基下记为
\(\lambda(e)\in\mathbb Z^4\)。时间回边的前三个分量为
\(\lfloor(y_i+b_i)/L_i\rfloor\)，第四分量为 1。置
\[
 U^H_e=H_1^{\lambda_1(e)}\cdots H_4^{\lambda_4(e)},\qquad
 U_e=\exp Z_e\,U^H_e,\qquad Z|_{\mathcal T\cup\mathcal W}=0 .
\]
给定圈值，任意树闭合的单边圈与按 \(\lambda\) 拼的基本圈在覆盖上同起终点。
两条路径长度至多 \(C(T+n)\)，用 \(C(T+n)^2\) 次邻步调换和回步抵消即可比较。
基本圈交换子也一样。因此凡 \(\max q_f\le\epsilon\mathcal P\)，都有
\[
        \|Z\|_\infty+\max_{i,j}q([H_i,H_j])\le\epsilon\mathcal P .   \tag{T2}
\]
乘积 Haar 在树规后给非树边概率 Haar，故 \(Z\) 的密度是
\(j_0^{3V-3} e^{o(1)}\)，四圈保留概率 Haar。

取两两交换复酉阵 \(U_i^\circ\) 近似 \(\operatorname{Ad}H_i\)，误差
\((\epsilon\mathcal P)^{1/8}\)，由 DET §5。让 \(T_i^\circ\) 表示向前一步，
加该边上按 \(\lambda\) 取幂的酉乘子。由周期编号相加可见这些平移可交换。
记 \(D_\nabla=(T_i^\circ-I)_i\)，\(d_\circ\) 为相应外积差分，
\(E_{\mathcal S}\) 是补零嵌入。在本节 \(M\) 是 (H2) 的面符号。
据 HOLONOMY (H5)，把背景的面小对数记作 \(C_H\)，在 (T2) 区间，
\[
 \log\mathscr W_b=-\tfrac{\beta}{2}
 \|M(T^\circ)^{1/2}(C_H+d_\circ E_{\mathcal S}Z)\|^2+o(1).
\]
确实每条边只乘有界个圈值，背景面距恒等至多 \(\epsilon\mathcal P\)。
每个槽的误差至多 \(C(1+\text{字长})(\epsilon\mathcal P)^{1+1/8}\)；
取绝对字长矩后乘 \(\beta V \epsilon\mathcal P\) 仍为 \(o(1)\)。
这里的精度只用于**各积分的上界和下界**。不把两次这样的误差相减。

设 \(K=(d_\circ E_{\mathcal S})^\dagger M(T^\circ)(d_\circ E_{\mathcal S})\)。
\(K\) 和逆阵均有 \(\mathcal P\) 上界。为核对下端，若边向量在树和四条回边上为零，
沿树闭合的单边圈作协变线积分，所得范数就是该边的范数。
同周期的基本圈乘积积分为零。一次步交换的费用至多
\(\|d_\circ E_{\mathcal S}Z\|_\infty\)，因为平坦酉搬运保持范数。
重复上面的路径比较给
\(\|Z\|_2\le C\sqrt V(T+n)^2\|d_\circ E_{\mathcal S}Z\|_2\)。
结合 \(M\ge y^{-C}I\) 即得。以原实伴随逐字替回所有乘子，矩阵变动至多
\(\mathcal P\epsilon^{1/8}\)，故
\(\log\det\Re K=\log\det K+o(1)\)。固定 \(H_i\) 后可用实变量完成仿射平方，
舍非负最小值，上界为
\[
  \exp[(3V-3)c_0-\tfrac12\log\det K+o(1)],\qquad
  c_0=\log j_0+\tfrac D2\log(2\pi/\beta).                           \tag{T3}
\]
无须对复近似作可测选择，右端稍后取统一上界。

## 2　只需固定秩的行列式比较

按共同酉本征色记空间角 \(\phi\in[-\pi,\pi]^3\)，时间角 \(\psi\)。
每色的频率为
\[
 p_j=((2\pi j_i+\phi_i)/L_i)_i,\qquad
 \theta_j=(\psi+p_j\cdot b)\bmod 2\pi\in[-\pi,\pi],\qquad
 v_{jl}=(2\pi l+\theta_j)/T .
\]
频率取模，格指标取居中代表，端点任选一致约定。由 \(T_4^{\circ\,T}\) 的绕行，
空间平移贡献 \(+p_j\cdot b\)。每色只去掉 \((j,l)=(0,0)\)。
保留的频率离四维零点至少 \(c/T\)，这个下端与 \(b\) 的阶无关。
以 \(f_M\) 记 (M3) 符号，则
\[
       -\tfrac12\log\det K
        =\sum_{\text{色}}\sum_{j,l}' f_M(p_j,v_{jl})+O(\log\ell).   \tag{T4}
\]

具体在每一色上，设 \(D_0\) 是梯度删根列，\(\Pi\) 为其像投影。
用列阵 \(\mathcal B=[(I-\Pi)E_{\mathcal S},D_0,(I-\Pi)E_{\mathcal W}]\)。
删两处投影等于剪切，树子阵按根距三角且对角模一，
故 \(|\det\mathcal B|=1\)，树上逐步求和给逆多项式界。
在边阵 \(d_\circ^\dagger M d_\circ+D_\nabla D_\nabla^\dagger\) 及点阵
\(D_\nabla^\dagger D_\nabla\) 上各加所删单模的投影，两阵及其逆均为 \(\mathcal P\)。
前者以 \(\mathcal B\) 拉回后与
\(\operatorname{diag}(K,(D_0^\dagger D_0)^2,I_4)\)
只差末四行列、根梯度一列的秩一项和所加秩四投影，
因为 \(d_\circ D_\nabla=0\)。点阵与
\(\operatorname{diag}(D_0^\dagger D_0,1)\) 亦只差有界秩。
所有这些正阵及逆只有多项式费用，故每次行列式对数差是 \(O(\log\ell)\)。
被加投影的单模也至多贡献这一量级。相减即 (T4)。

## 3　精确时间积分和真空差

设
\[
      \Phi(\phi)=\sum_j\int_{-\pi}^{\pi} f_M(p_j,v)\,\frac{dv}{2\pi}.
\]
每色都有
\[
     \sum_{j,l}' f_M(p_j,v_{jl})
       =T\Phi(\phi)+O\big(\log T+y^C(1+\log n)\big).                 \tag{T5}
\]
这笔对数费用是 \(o(\ell)\)。证明时可对符号用完整行，截长前后在每个非零频率上
\(f_M\) 的一致变化至多 \(\epsilon_\infty\)，因为 \(d^\dagger M d+P P^\dagger\)
除以 \(\Delta\) 后的条件数为 \(y^{O(1)}\)。积分和离散和都可用同一替换，
于是 \(M(0)=I\)。

分解 \(f_M=-\log\Delta+R\)，由 [R91 TORUS §2](../../2026-12-13/physical-renorm91/TORUS.md)，
\(R=O(y^C|p,v|)\)，五阶导至多 \(C y^C |p,v|^{-4}\)，一阶导至多 \(C y^C\)；
距离均取环距。\(j=0\) 用一维总变差估计再删一项，费用至多 \(C y^C\)。
若 \(j\ne0\)，则 \(|p_j|\ge c|j|/n\)，时间五阶导的 \(L^1\) 范数
至多 \(C y^C |p_j|^{-3}\)。时间频率按 \(T\) 点求和的误差由五次分部积分控制，
全体 \(j\ne0\) 合计至多 \(C y^C T^{-4}n^3(1+\log n)\)。

令 \(\omega=2\operatorname{arsinh}(\sqrt{\Delta_s(p_j)}/2)\)。
时间乘积为
\(\prod_l\Delta(p_j,v_{jl})=e^{T\omega}|1-e^{-T\omega+i\theta_j}|^2\)，
而时间积分的均值 \(\int\log\Delta=\omega\)。
\(j\ne0\) 时 \(T\omega\ge ck|j|\)，总误差 \(O(e^{-ck})\)。
\(j=0\) 时，去掉的 \(l=0\) 使余乘积除以 \(e^{T\omega}\) 成为
\[
       \frac{|1-e^{-T\omega+i\theta_0}|^2}
            {2(\cosh\omega-\cos(\theta_0/T))}.
\]
当 \(T\omega+|\theta_0|\le1\) 它与 \(T^2\) 可比，原点按连续值。
否则它介于正常数和 \(C T^2\) 之间。取对数即得 (T5)。

最后用 [FAR (F4)](../physical-matrixwell105/FAR.md)
\[
                       \Phi(0)-\Phi(\phi)\ge c|\phi|/n .
\]
该式在形状正紧集上一致。对 \(-\log\Delta\)，空间热和在零角最大，
当热参数 \(s\ge C n^2/|\phi|^2\) 时，扭角和由
\(\sum_j \exp[-cs(|j|^2+|\phi|^2)/n^2]\) 压到 \(1/2\) 以下。
用 \(\omega\) 的正表示中 \(s^{-3/2}\) 的密度下端积分。
\(R\) 的四维 Fourier 系数按五次分部积分和奇点截断，
至多 \(C y^C(1+\log(2+|l|))(1+|l|)^{-5}\)，
空间格倍频求差再用 \(|e^{i l\cdot\phi}-1|\le |l||\phi|\)。
余符号造成的损失至多 \(C y^C n^{-2}(1+\log n)|\phi|\)。
用 (T0) 即可吸收。

## 4　上下界与宽截断

由 \(B=3Sc_0+D\Phi(0)\)，(T3)–(T5) 扣 \(TB\) 后至多
\[
          -3c_0-c k\sum_{\text{色}}|\phi|+o(\ell).
\]
若 \(\rho\ge d\)，至少一个空间角满足 \(|\phi|\ge c d\)，
由有限核 \(F\)、李代数的 \(\operatorname{ad}\) 单射、紧性及 (T2) 的酉近似即得。
对四圈取概率 Haar 上端，(A1) 只添 \(o(1)\) 的对数。这给 (T1) 前两行。

为得第三行，仅在普通圆取四圈各距一小于
\(\epsilon^{1/2}\ell^{-B_0}\)，\(B_0\) 为充分大固定数。
此四球体积至少 \(H^{-D-o(1)}\)。取无扭转树矩阵 \(K_I\)，
在协方差 \(\epsilon^2 K_I^{-1}\) 下，先选 \(B_1\) 使
\(\|Z\|_2\le\epsilon\ell^{B_1}\) 的质量至少 \(1/2\)，
由第 1 节的逆阵和维数上端可行。背景面距一至多 \(C\epsilon\ell^{-2B_0}\)，
平移乘子换成恒等的算子误差至多 \(\mathcal P\epsilon^{1/2}\ell^{-B_0}\)。
故相对于无扭转二次指数，场上误差至多
\(C\mathcal P(\ell^{-2B_0}+\epsilon^{1/2})\)，其中固定多项式可依 \(B_1\) 而与 \(B_0\) 无关。
选 \(B_0\) 足够大使此量趋零。选择 (7)–(17) 的 \(P_0\) 足够大，
使这整个域都满足 \(\chi=1\)。将 (T4)–(T5) 用于无扭转矩阵，
下界的对数为 \(-3c_0-D\ell-o(\ell)=(D/2)\ell-o(\ell)\)，证 (T1)。

还有一个独立于 (T2) 的尾界，供中心图选择参数。
因 \(|TB|\le C V(1+\ell)\) 且 \(V\le C_L\ell^{4(A+3)+1}\)，
先取 \(P>2(A+3)+3\)，由直接项下端及其余行平方非负，
\[
 e^{-TB}\mathcal Z_b[\max q_f>\epsilon\ell^P]
  \le \exp\{C V(1+\ell)-c y^{-C}\ell^{2P}+o(1)\}=\epsilon_\infty.   \tag{T6}
\]
这里在 \(\chi=1\) 的范围内作上界，余项用 (A1)。
先定 \(A,P\)，再选 [中心图](CENTER.md) 用的慢、快球幂和本节 \(B_1,B_0\)，
最后确定 \(P_0\) 并按 [AUDIT §2](AUDIT.md) 放大 (13) 的其他参数。
(T6) 没有要求 \(P>P_0\)。
