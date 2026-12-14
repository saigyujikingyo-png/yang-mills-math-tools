# 增长微观尺度上的磁曲率

本页在四维各向同性普通 Wilson 周期律上证明一类有限维分布极限。取固定紧连通矩阵群、忠实酉表示、归一实迹内积 \(\langle U,V\rangle=\operatorname{ReTr}(U^*V)/d_\rho\)。\(g=\dim G\)。所用的唯一全群乘子输入是第 56 轮的 [CASIMIR (1)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/51806165e1fa13191eeccc6d5e74c64b3010fb9e/research/neutral-growth-2026-12-12/math_tools/handoffs/2026-12-12/neutral-growth/CASIMIR.md)。基本 \(SU(2)\) 另给直接证明。所有格周期偶，\(\beta\to\infty\)。不使用物理极限的质量假设。

## 1　一个原面的矩

记 \(s(U)=1-\operatorname{ReTr} U/d_\rho\)。有固定 \(c>0\)，每个原面满足
\[
               E\exp(c\beta s(U_p))\le C_G.                       \tag{49}
\]
把该面的一根轴当作时间。仅把该电面的耦合改成 \(\alpha\beta\)，\(0<\alpha<1\) 固定。与原配分比恰为左端，\(c=1-\alpha\)。只须证明单边卷积的正算子序比较，因为张量其他正电核、两侧磁半权和 Gauss 投影后，与原转移的其余正幂相乘取迹保持比较。

设 \(z_b=\int e^{-b s}\)，按 Haar 概率。紧性和单位元非退化二次项给 \(z_{\alpha\beta}/z_\beta=O_{G,\alpha}(1)\)。令 \(r\) 为不可约 Casimir 平方根，\(c_r(b)\) 为归一卷积乘子，下标隐含具体表示。对 \(r\le\beta\)，CASIMIR 的常数 \(a,A\) 给
\[
 c_r(\alpha\beta)/c_r(\beta)
 \le (A/a)\exp\{r[A\log(1+r/\beta)-a\log(1+r/(\alpha\beta))]\}.
\]
取 \(a\log(1+1/\alpha)\ge A\)。凹性给后一个对数至少 \((r/\beta)\log(1+1/\alpha)\)，指数非正。对 \(r>\beta\)，在原 \(e^{-b}e^{b\operatorname{ReTr} U/d_\rho}\) 的非负字符级数中，仅有次数 \(j\ge r/k\) 的项，\(k\) 为基本表示与共轭的最大 Casimir 平方根。确由张量积上李代数生成元相加和三角不等式。未归一比值至多 \(e^{(1-\alpha)\beta}\alpha^{r/k}\)，再取 \(\log\alpha<-k\)。这证明 (49)。

基本 \(SU(2)\) 的归一乘子是 \(I_{n+1}(b)/I_1(b)\)。每个 \(I_{\nu+1}/I_\nu\) 是 \((-1,1)\) 上 \(e^{bt}(1-t^2)^{\nu-1/2}\) 归一后的均值，导数为方差。故归一比值至多一。且 \(b^{3/2}z_b\) 随 \(b\) 不减，由 \(u=b(1-t)\) 换元即可。因此此时任意 \(0<c<1\) 可取 \(C=(1-c)^{-3/2}\)。

## 2　把曲率送到根

在未绕回的整数盒内，按各轴固定次序的最短折线 \(T_x\) 从原点走到 \(x\)。取
\(B_p=\sqrt\beta\,\Pi_{\mathfrak g}(T_x U_p T_x^{-1})\)，
\(x\) 为面起点，\(\Pi_{\mathfrak g}\) 为环境实正交投影。反向的逆群元在此投影下恰取负。下文 \(d\) 是无规范的格点上余边界，\(d^*\) 为计数内积的伴随。根上的颜色基固定。

由 (49)，任意 \(q\ge2\) 下 \(\|\sqrt\beta(U_p-I)\|_q\le C\sqrt q\)。相邻两条根路与相接一边围成的环至多用 \(C(1+|x|)\) 张面铺回。确可把末步与各方向的其余步依次交换，每次移动只添一张面。积的弦差按各项弦差相加。记 \(m_x=1+|x|_1\)。对固定 \(q\)，在同一局部盒中有
\[
        \|B_p\|_q\le C_q,\qquad \|(dB)_c\|_q\le C_q m_x/\sqrt\beta.   \tag{50}
\]
后式把立方体六面先送到同一角，用格点 Bianchi 恒等式展开乘积。所有至少二次的项乘 \(\sqrt\beta\) 后为 \(O_q(1/\sqrt\beta)\)。改用各自根路时，每个共轭误差乘的是 \(U_p-I\)，故只再付 \(O_q(m_x/\sqrt\beta)\)。

有限支撑实李代数一形式 \(\eta\) 定义边导数 \(\mathcal D_\eta\)。每条正边 \(e\) 从其起点左乘，李代数方向为 \(\eta_e/\sqrt\beta\) 从根送回。该根路若含 \(e\)，将该步绕一张邻面，确保不读自身。于是每一项相对积 Haar 散度零。记 \(S_{\rm act}=\sum_p s(U_p)\)，\(\|\eta\|_{1,1}=\sum_e m_e|\eta_e|\)。有
\[
 \begin{split}
 \|\mathcal D_\eta(\beta S_{\rm act})-\langle d\eta,B\rangle\|_2
       &\le C\|\eta\|_{1,1}/\sqrt\beta,\\
 \|\mathcal D_\eta\langle w,B\rangle-\langle w,d\eta\rangle\|_2
       &\le C(\|w\|_\infty\|\eta\|_{1,1}
                       +\|w\|_1\|\eta\|_1)/\sqrt\beta .             \tag{51}
 \end{split}
\]
第一行左导数移到面基点，实迹的负号与反 Hermite 方向的伴随相消，给带取向正号的 \(B_p\)。将搬运方向与根方向比较只经过上一段的短回路。第二行原面的四个直接导数各有相同路径误差，再将剩余 \(U_p\) 换成单位元；连接路径的导数给与 \(B_p\) 的交换子，一条最短路径上的方向绝对值之和至多 \(\|\eta\|_1\)。逐面求和得 (51)。不需要为全格选择同一光滑规范截面。

## 3　有界缓冲的 Hodge 检验

令整数 \(l\to\infty\)，\(\beta\ge l^{20}\)，各偶周期至少 \(8l^7\)。取一组有限个二形式 \(w=w_l\)，其支持在半径 \(O(l)\) 的盒中，
\(\|w\|_1\le C l^2,\ \|w\|_\infty\le C/l\)。
在无限整数格上记 \(\Delta=dd^*+d^*d\) 是正格点 Laplace 算子，\(\Pi\) 为二形式中闭合的恰当像 \(\overline{\mathrm{im}\,d}\) 的投影。取
\[
 P=I-\Delta/16,\quad n=l^7,\quad G_n=\sum_{j=0}^{n-1}P^j/16,
 \qquad \eta=d^*G_n w,\quad b=d\eta=\Pi(I-P^n)w.
\]
该 \(P\) 仅在此为经典惰性步，不是 Wilson 转移。所有有限表未绕回。若 \(K_j\) 为 \(P^j\) 的核，下列估计对各方向有效，
\[
 \|\nabla K_j\|_1\le C/\sqrt{j+1},\quad
 \|\nabla K_j\|_{1,1}\le C,\quad
 \|\nabla^2 K_j\|_1\le C/(j+1),\quad
 \|K_j\|_2\le C/(j+1).
\]
第一步每次均匀选一轴，再在该轴以 \(1/4,1/2,1/4\) 走一步。给定轴计数，四坐标核是独立平移二项分布。一次差总变差由峰高控制，加同轴距离权后由单峰性望远镜给常数。其余轴的平均绝对位移至多 \(\sqrt j\)。所选轴计数小于 \(j/8\) 的概率指数小，故前两式成立。二次差把步数平分后卷积。最后一式用四个峰高的乘积控制最大值，再开根。

因此 \(\|\eta\|_1=O(l^{11/2}),\ \|\eta\|_{1,1}=O(l^9)\)，同样适用于 \(dG_n w\)。
\(\|b\|_1=O(l^2\log l),\ \|b\|_\infty=O(l^{-1}\log l)\)，
\(\|b-\Pi w\|_2\le C l^2/n\)。
代入 (51)，对 \(Y=\langle b,B\rangle\) 得
\[
 \mathcal D_\eta(\beta S_{\rm act})=Y+o_{L^2}(1),\quad
 \mathcal D_\eta Y=\|b\|^2+o_{L^2}(1),\quad
 \mathcal D_\eta\langle w,B\rangle=\langle w,b\rangle+o_{L^2}(1).
                                                                    \tag{52}
\]
假设 \(\|\Pi w\|\) 有界。积分分部
\(E\mathcal D_\eta f=E f\mathcal D_\eta(\beta S_{\rm act})\)
先用 \(f=Y\)，得到 \(E Y^2\le C+o(1)\|Y\|_2\)，继而 \(E Y^2=\|\Pi w\|^2+o(1)\)。对 \(f=e^{iuY}\) 积分，特征函数满足 \(\psi'=-u\|\Pi w\|^2\psi+o(1)\)，误差在紧 \(u\) 上一致。于是当相应 Gram 有极限时，有限列 \(Y\) 趋于该协方差的中心高斯。

## 4　排除看不见的常量

令 \(W=\langle w,B\rangle\)。若 \(\sum_x w_{\alpha\gamma}(x)=0\) 逐取向、逐色成立，分解
\[
 W-Y=\langle dG_n w,dB\rangle+\langle P^n w,B\rangle .
\]
第一项由 (50) 及上面的带权和给 \(O_{L^2}(l^9/\sqrt\beta)\)。第二项由核一次差给 \(O_{L^2}(l^3/\sqrt n)\)，因为各系数可先减同一原点质量。这两个误差都趋零。

[BUFFER](BUFFER.md) 所用的 \(w\) 在时间一片，取向 \(yz\)，关于 \(y\) 的面中心对称。沿 \(y\) 移动 \(a_l=2\lfloor Cl/2\rfloor\) 格，固定足够大 \(C\)。在两份中间取站点反射。将第一份所有路径从镜面上一点走进同一开半盒，第二份按反射取路。根颜色基先固定。镜反把有向面投影取负，改面起点时只添一条边的共轭。原站点反射正性给
\[
                 E W\,(\tau_{a_l}W)\le o_C(1).                     \tag{53}
\]
具体地，比较两种根时先从原点到镜面作共同搬运，给两份同时作用同一正交颜色变换。对**所有颜色求内积**消掉这个共同变换；对每个颜色的镜面试词分别用正性后求和。闭合路径长 \(O_C(l)\)，可用 \(O_C(l^2)\) 个面，改变整列的 \(L^2\) 误差至多 \(C_C l^4/\sqrt\beta\)。即使用粗界 \(\|W\|_2\le C l^2\)，交乘误差也趋零。故 (53) 先按颜色和理解，无须单色规范不变。

对每色 \(W-\tau_{a_l}W\) 使用零和结论。两份的颜色和二矩相同，故
\[
       \limsup_l\,\sum_c E W_c^2
       \le \limsup_l\,\tfrac12\sum_c\|\Pi(w_c-\tau_{a_l}w_c)\|^2 .
\]
当 \(C\to\infty\)，[BUFFER (54)](BUFFER.md) 的可积 Fourier 密度使远移交叉趋零。得 \(W\) 的总二矩上端。现在以 \(f=W\) 回用 (52)，给每色 \(E W Y=\|\Pi w\|^2+o(1)\)，因为总二矩已有界。合起来
\(\sum_c E|W_c-Y_c|^2\to0\)。
故上述全部固定表的联合高斯极限和二矩都可用。没有假定大盒中零动量衰减，也没有先去掉一个零原子。
