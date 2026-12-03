# 四钉修正的后续估计 · 四边与弯六边的共同转动

2026 年 12 月 3 日。普通四维 SU(2) 各向同性 Wilson，半迹，β≥2，偶周期各至少四，允许长方盒。先在有限圆使用原作用，再在固定空间取时间真空。沿用[带荷逆矩](shear_charged_inverse.md)、[三边条件涨落](../math_tools/handoffs/2026-12-03/cut-arm-average/RADIAL.md)与[准入读数](shear_face_gate.md)。本稿是解析推导，几何、参数包围和标量校验见[复算卡](../math_tools/handoffs/2026-12-03/loop-score/README.md)。

## 1　勘误的适用范围

令 \(M=V^{-1/2}\sum(P_{xz}-P_{yz})\)。[8148a44b 的两处错误已撤回](../math_tools/handoffs/2026-12-03/inverse-colour/ERRATUM.md)。x、y、z 边的有符号面系数和 \(s_e\) 分别为 \(2,-2,0\) 再除以 \(\sqrt V\)。原多仿射在 β=32 的一阶噪声乘 β² 至少 \(3721/16\)，直接否定全耦合的 72 上端。两档 β≤3 的原 \(24/\beta\) 路仍可用。以下两把实际试词均含径向修正
\[
 A_\lambda=M(U)-\tfrac{\lambda}{2}\sum_e s_e(|U_e|^2-1-4/\beta),\qquad
 U=X+\beta^{-1/2}Z .
\]
\(Z\) 是独立标准高斯，X 按时间键搬到相同规范框。写
\[
 \mu=1-\frac{3}{2\beta},\qquad u=\max(\mu,68/157),\qquad
 \lambda_0=\frac{\beta\mu}{\beta+2},\quad
 \lambda_*=\frac{\beta u}{\beta+2}.
\]
每张面期望至少 u，见[单面比较和 Bessel 下界](shear_radial_cap.md)。同边 Hessian 的总费用乘 β² 为 \(16\lambda^2\)，两把都保留。按原建议只用零和单位边两个中心给 \(383/2\)，再取 \(\mu u_e\) 给 \(379/2\)。下文分别上控同点噪声 \(N_\lambda=\beta^2\mathcal N_\lambda\) 和相邻片交叉量 \(B_\lambda=\beta^2\mathcal J_N(M)\)，后者使用同一延拓。真空版对最高态取配对。

## 2　逐环积分分部

取一条不重复链接的有向路径，各边沿路径用四元数坐标 \(U_i\)，前缀 \(p_i=U_1\cdots U_i\)。分配非负权 \(a_i\)，总和一。对纯虚单位轴 \(\xi\)，同时实施
\[
 U_i(t)=p_{i-1}^{-1}\exp(t a_i\xi)p_{i-1}U_i .
\]
原前缀在右端。新前缀是 \(\exp(t\sum_{j\le i}a_j\xi)p_i\)，故有群律且三角变换保 Haar。令 S 为对数密度，\(Z_\xi=-D_\xi S\)，V 为全路径乘积。对三个正交轴有 \(E Z_\xi=0,\ E[(V-EV)Z_\xi]=\xi EV\)。若每一单位轴上 \(-E D_\xi^2 S=E Z_\xi^2\le I\)，得分协方差至多 \(I\,\mathrm{Id}\)。将 V 的四个实分量分别投影给
\[
 3|EV|^2\le I(1-|EV|^2).                                             \tag{1}
\]
例如直接对 \(\sum_\xi (\xi EV)\cdot(V-EV)\,Z_\xi\) 用 Cauchy 即得。I=0 时响应为零。式 (1) 也适用于只放开路径边的条件律。

一张受影响的面若只读路径中线性连续的一段，允许反向，则负二阶导恰为该段总权平方乘面半迹。因为前后两个前缀指数沿同一轴而相消。若跨路径选定的起点，则只用总权平方上界，逐因子一、二阶乘积法则即可。

**四边。** 取面均分，每边权 \(1/4\)。本面费用为一份，另有二十张单边面各 \(1/16\) 份。设 pₘₐₓ 为所有方向的最大面均值。对实现该最大值的环，用 \(I\le9\beta p_{\max}/4\) 及 \(|EV|\ge p_{\max}>0\)，消掉一个因子即得
\[
 p_{\max}\le q=\sqrt{1+(2/(3\beta))^2}-2/(3\beta).
\]
空间面和时间面均包括在内。没有假设长方盒可交换任意两轴。

**弯六边。** 相邻两条空间边路径与下一片对应路径的平行搬运内积是一条六边环。按次序写成 \(j,k,-j,-i,-k,i\)，k 为时间，i,j 为两个互异的有向空间轴。四根空间边各取 a，两根时间边各取 \(b=1/2-2a\)。二十六张单边面中十六张读空间边，十张读时间边。两张三边面各读连续三边，另两张双边面一张连续、一张跨起点。因此
\[
 I\le\beta\{q[16a^2+10b^2+2(2a+b)^2+4a^2]+4a^2\}.
\]
令 \(a=10q/(60q+4)\)，右端为 \(I_6=\beta[3q-100q^2/(60q+4)]\)。六边半迹均值至多
\(h_6=\sqrt{I_6/(3+I_6)}\)。跨起点的费用没有乘 q。此处 h₆ 只表示局部环上界，与热圆中点检验无关。

## 3　有符号一阶项

固定一根空间边及某张相邻空间面的方向，记 p 为该面均值。对于该面另三条边组成的钉，给定其余边，三边各取 \(1/3\)。除本面外另十五张面中三张平行于本面。取条件式 (1)，再对 \(I/(3+I)\) 用凹性。两枚对向钉的三边集互不共面，给定余边后独立，故其内积的期望至多
\[
 1-D(p),\qquad D(p)=\frac{3}{3+4\beta(p+q)/3}.
\]
这里用到 \(E I\le\beta[p+3p/9+12q/9]\)。同一方向的正负钉由平移给出相同的面均值。另有不同方向两钉的内积期望非负。沿中心边作切片，开路 W 给插入核 \(\sum_\alpha M_{W_\alpha}T_0 M_{W_\alpha}\)，与端点规范投影交换，压缩后仍正，补弧为正转移幂。详见[三边稿第 2 节](../math_tools/handoffs/2026-12-03/cut-arm-average/RADIAL.md)。该符号只在期望上使用。

令 G 为一阶同点噪声乘 β²，\(\bar p=(p_{xz}+p_{yz})/2\)。x、y 两边各读两钉，z 读两对对向钉，跨向四项均带负号。展开平方，用 D 的凸性得
\[
 G\le8\beta[2-D(\bar p)-2\lambda\bar p+\lambda^2].                   \tag{2}
\]
第二个上界在 z 边两对钉各减 \(2u\,u_e\)，对差用二倍平方和。每对中心化平方至多 \(4-2D(q)-4u^2\)。与 x、y 两向合并得
\[
 G\le\beta[8(1-2\lambda u+\lambda^2)+16(1-u^2)-12D(q)].             \tag{3}
\]
(2) 用于中等 β，(3) 负责大 β，均可单独使用。

## 4　同点与跨片

写 \(r=1-1/(4\beta)+1/(32\beta^2)\)。依[带荷公式](../math_tools/handoffs/2026-12-03/charged-inverse/CHARGES.md)，一阶导数沿一个端点的时间键取均值可乘 r。二阶跨不同边的六对中，四对相邻产生弯六边，两对相对使用两个同奇偶的端点给 \(r^2\)。三阶恰读一张时间面，四阶为常数。于是
\[
\begin{split}
 N_\lambda &=G+16\lambda^2+48+128/\beta+128/\beta^2,\\
 B_\lambda &\le rG+16\lambda^2+32\min(h_6,r^2)+16r^2+
                   128q/\beta+128/\beta^2.                          \tag{4}
\end{split}
\]
具体收缩见[逐边公式](../math_tools/handoffs/2026-12-03/charged-inverse/frames.py)。上界只在原律期望或相应时间真空配对上成立。

[有理区间证明](../math_tools/handoffs/2026-12-03/loop-score/bounds.py)把 [2,20] 分为 3000 个闭区间，两把 λ 逐一验证。对每段 \([l,b]\)，用 \(U=u(l)\)、\(Q\ge q(b)\) 向外取根。以 \(D_b(p)=3/[3+4b(p+Q)/3]\) 下控 D。在 U 处取切线，下界 \(D(\bar p)+2\lambda\bar p\) 为
\[
 D_b(U)+2\lambda(l)U+\min(0,[2\lambda(l)-4bD_b(U)^2/9](Q-U)).
\]
其余正项用上端，负项用下端。\(I_6\) 随 q、β 递增，因为它是上述非负、递增的费用族的最小值。β≥20 时两把 λ 一致，(3) 给
\[
 B_\lambda\le N_\lambda\le136-98/(\beta+2)+92/\beta+128/\beta^2-108\beta/(9+8\beta)<131.
\]
尾段丢弃负分式 \( -98/(\beta+2)\)，其余项取 20 即可。全区间得到
\[
 N_0^{\rm rad},N_*<167,\quad B_{\lambda_0},B_{\lambda_*}<263/2,\quad
 N_{\lambda_0}+B_{\lambda_0}<299,\qquad N_{\lambda_*}+B_{\lambda_*}<298 .
\]
这里 \(N_0^{\rm rad}\) 表示 \(\lambda_0\) 那把有径向项的试词。

在同一时间真空，令 \(f=P^dz\)，z 非零、平移不变且交换 x,y 为奇。准入读数 \(\mathcal R=4d\beta^2|\langle f,(I-P^2)M\rangle|^2/\|z\|^2\)。由 \(H_2(M)\le\int(x^{-1}-x)d\mu_M\le B_\lambda/\beta^2\) 和[真空配方](../math_tools/handoffs/2026-12-03/charged-inverse/CHARGES.md)，得到
\[
 \mathcal Q_{\lambda_0}\ge\mathcal R/299,\qquad
 \mathcal Q_{\lambda_*}\ge\mathcal R/298,\qquad
 4d\,\mathcal I(f)/\|z\|^2\ge\mathcal R/263 .                          \tag{5}
\]
前两式为相应单把的平方配对除以成本并乘 \(4d/\|z\|^2\)，最后一式直接在物理谱上 Cauchy。三式不可相加。逆矩配合 \(\beta^2 L_\beta\ge19/486\) 给所有 k 的 \(\mathcal I(P^k M)/H_2(P^k M)\ge19/63928\)。分母仍是两步能量。若改除以态的范数平方，原无隙逆矩对照仍适用。没有得到重整化源晚阶的 \(\mathcal R\) 下界或连续质量间隙。
