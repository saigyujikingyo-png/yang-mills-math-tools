# 旧面的两次平移与零动量误差

取普通四维各向同性 SU(2) Wilson，在固定周期空间 $L^3$ 取同盒时间真空。$E=(X_{-\ell},X_\ell)$ 读两张完整时间片。$A_i$ 是中央片上起点在第 $i$ 层的所有正向空间边，$J=A_0\vee A_1\vee A_2$。写 $P_E,P_0,P_1$ 分别为给 $E,(E,A_0),(E,J)$ 的条件期望，$\Delta=P_1-P_0$。沿法向一格平移 $U$ 同时作用于中央片和真实的两张端片，$\mathcal P=L^{-1}\sum U^i$。以下算子及内积用同一个原场概率。条件函数可带复系数。

令 $G_z=L^{-1}\sum_{xy}(p_{xz}-p_{yz})(x,y,z)$，$M=\sum_z G_z/\sqrt L$。保持同一时间转移 $P$，用 $p_1(x)=x$、$p_2(x)=x/256-11x^2/64+x^3$，$F_i=p_i(P)M$。对 $r$ 层的 $B_i=r^{-1/2}p_i(P)\sum_{z\in I}G_z$，$\mathcal PB=\alpha F$，$\alpha=\sqrt{r/L}$。目标是 $\|(\alpha F-\mathcal P\Delta G)c\|\le e\|Fc\|$。本轮实测 $r=1$。传播后的 $B_i$ 通常读整片，以下的试词只准读取 $(J,E)$。[主控 LOCAL](../winding-channel/LOCAL.md)

## 给真端点后的校正

设给定 $E$ 后，任意两张不同旧面上规范不变、条件中心化的函数间最大相关 $\le\rho<1$，逐端点成立。此条件在每个有限原盒可由中央树积分满足。$E$ 的值可以任意，时间链接仍对真实条件律积分。令 $S=(U+U^2)/2$，$T=P_0S$ 限制到 $\operatorname{ran}(P_0-P_E)$。空间平移保持真空律且 $P_EU=UP_E$。条件 Cauchy 后再对 $E$ 积分，得 $\|T\|\le\rho$、$\|Sw\|^2\le(1+\rho)\|w\|^2/2$。对任意 $g=P_1g$ 取
\[
 g^\circ=(I-P_E)g,\quad q=P_0g^\circ,\quad w=(I-T)^{-1}q,\quad
 \widehat g=g^\circ+(S-I)w .
\]
平移旧面的两份函数都可由 $(J,E)$ 读出。$P_0\widehat g=q+(T-I)w=0$，故 $\Delta\widehat g=\widehat g$。用 $\mathcal PS=\mathcal P$ 得随机变量的等式
\[
 \mathcal P\widehat g=(I-P_E)\mathcal Pg . \tag{1}
\]
因此 $\mathcal P\operatorname{ran}\Delta=(I-P_E)\mathcal P\operatorname{ran}P_1$ 在规范不变函数上成立。反包含用 $g=\Delta h$。这个等式保留不同布局间的全部有符号交叉。固定端点的具体取值只平移中央场，通常破坏上述等距性。24 状态有理例直接核实两种操作的区别。[联合平移检查](exact.py)

令 $t=1-\rho$。使用 $Tw=w-q$ 和 $\|w\|\le\|q\|/t$ 得
\[
 \|(S-T)w\|^2\le 2\Re\langle w,q\rangle-\|q\|^2-\tfrac12 t\|w\|^2
 \le[3/(2t)-1]\|q\|^2 .
\]
在 $\widehat g=(I-P_0)g^\circ+(S-T)w$ 中用二项 Cauchy，得 $\|\widehat g\|^2\le k\|g^\circ\|^2$，$k=3/(2t)$。对任意词表可先逐列构造同一线性算子，再取任意复组合。仅用前 $n$ 项时仍守住原分子，但 $P_0\widehat g_n=T^nq$ 须显式扣除。[原两平移成本](../weak-plane/LAYERS.md) · [有向旧面与两真端点](../endpoint-covariance/ANGLE.md)

对两读者的最优系数 $X$，有限级数再扣掉真正的旧条件均值后，其零动量误差比精确校正至多另加 $\rho^n\sqrt\Lambda$ 乘全波范数。这由 $P_0\widehat g_n=T^nq$、$\|qXc\|\le\sqrt{\Lambda}\|Fc\|$ 得到。六格已见的 $f_\star$ 可取 $n=4\cdot10^{135}$；用 $\rho^n\le e^{-n\epsilon}$、$n\epsilon>30$，总误差仍严格小于 $\alpha$。该数说明存在有限排程，实际数据检验使用正规方程与真条件投影。

一片的树比较取 $v=L^2,\ p=(v-1)/(2v),\ s=4\beta,\ Z(s)=2I_1(s)/s$。两个诱导树上的 Haar 积分和沿轴平移的树上 Hölder 给正反条件核对各自共同参考律的支配系数 $\epsilon=Z(s)^{v-2}/Z(s/p)^{v-1}$。中央规范变换在固定端片时仍自由，旧面向外的叶边先作规范平均。双向核的振幅收缩合成后取幂，给条件最大相关 $\rho\le1-\epsilon$。在两档空间尺寸 $\epsilon>8.28\cdot10^{-64},\,7.67\cdot10^{-135}$。两组张力同为 $\beta=2.299188$。[树图与角度](../stratified-proof/WILSON.md) · [有理级数](exact.py)

## 两把可读词与全表最小二乘

在 $z=1$ 的法向面半迹上取 $u$ 与 $u^2-\lambda u$ 的剪切差，分别按切向平面求和除以 $L$，记单布局词表为 $g$。置 $D=\sqrt L\,\mathcal P g=(M,H)$，$D_E=(I-P_E)D$，$C=D_E^*D_E$，$R=D_E^*F$，$A=F^*F$，$C_{\rm cut}=g^*g$。由 (1)，$\mathcal P\widehat g X=\alpha D_EX$。总体最优系数 $X=C^\dagger R$ 对所有时间系数同时实现
\[
 \frac{e_*^2}{\alpha^2}=1-\lambda_{\min}(R^*C^\dagger R,A). \tag{2}
\]
广义特征值取在 $A$ 的支撑。每个固定 $c$ 把最小特征值换成该方向商；一个实读者方向 $l$ 就有商下端 $|l^*Rc|^2/(l^*Cl\,c^*Ac)$。若只有括住参数的联合区间，可对所有 $l$ 在该同一事件内选取。总体最优 $X$ 的数值不确定度不妨碍这个存在性检验。复系数组合保留原矩阵。

若测到 $C_{\rm cut}\preceq\Lambda C$，则 $X^*CX\preceq A$ 给 $\|\widehat gXc\|^2\le k\Lambda\,c^*Ac$。进一步有 $\langle Fc,\widehat gXc\rangle=\alpha\,c^*X^*CXc$，所以每个方向直接得到
\[
 \frac{\|\Delta Fc\|^2}{c^*Ac}\ \ge\
 \frac{\alpha^2}{k\Lambda}\frac{c^*R^*C^\dagger R c}{c^*Ac}. \tag{3}
\]
两个盒子的含交叉单布局矩阵使 $\Lambda<1.064,\,1.057$。六格 $f_\star$ 的原工作下端由此 $>2.64\cdot10^{-144}$。这笔很大的损失来自允许任意条件旧面函数的成本。平方根零动量误差与单布局实际新增份额的数值相差很大。[单布局账及符号响应](MEASURE.md)

## 四格已有整表的交叉核验

回用四格第48轮 $s=(h_0,Q_1-h_0/2)$ 的两行，$u=(PM,32f_\star)$，同两张端片。$d=(I-P_E)\mathcal P s$，则 $d^*u=s^*(I-P_E)u$ 且 $d^*d\preceq s^*s$。原稿的上端 $D_+$ 保住 $R^*D_+^{-1}R\succeq .00053071u^*u$，于是校正 $\widehat s$ 后，按 (1) 同时可得 $e/\alpha<.999735$。其成本可直接用 $kD_+$，原 .040 工作事件。此表含绕完整周期的读者。单个 $f_\star$ 如允许 $(J,E)$ 的全部函数，可用旧 .0585 事件的两级总投影 $>.07802876A$。取 $T_1=\mathcal P(P_1-P_E)\mathcal P$，$0\preceq T_1\preceq I$。把 $\alpha P_1 f_\star$ 送进 (1)，$(I-T_1)^2\preceq I-T_1$ 即给 $e/\alpha<.960194$。这两个历史事件分别计入。[第48轮全表](../translated-strip/MATRIX.md) · [同一方向及事件](../six-strip-audit/README.md)

## 反向对照与量词

独立公平位 $a_i,b_i$ 分布在 $L=4,6$ 个层。取 $x=\sum a_i/\sqrt L$，$y=(\prod a_i)\sum b_i/\sqrt L$。二者正交单位，$x$ 确实是从局域一层读者平均得到的母源。对任一至多三层的信息，$\mathbb E[y\mid J]=0$。在二者的空间以 $a=1/64,b=3/64$ 为本征值，取转动本征基使 $x$ 在第一条线的平方权为 $4/5$，第二条为 $1/5$。其余非常数方向转移为 $c=1/256$、常数转移为一。所得可逆矩阵满足详细平衡，相对均匀密度至少 $1-c-2L(b-c)>0$。因 $4p_2(a)+p_2(b)=0$，$p_2(P)x$ 是非零的 $y$ 倍数。无端点时即使读尽全部三层也对它零响应。在有限状态模型中 $P^\ell$ 的核一致趋于常数，给定两真端点及中央三层的条件预测一致回到三层预测。故对所有充分远的端点不可能取得一个统一的 $e/\alpha<1$，即使这个链的非真空谱顶只有 $3/64$。这检验了从平移、正转移和母源的局域空间和推断整表可见性的步子。模型的作用与 Wilson 不同。[精确枚举](exact.py)

本轮新单项均为可收缩的基本面函数。一个读者在两个切向方向遍历全盒，严格校正 $\widehat g$ 还可以依赖整旧面及两张完整端片。固定 $r=1$ 细化时法向厚度为一个格距；保持物理厚度需换 $r(a)$，保持物理传播时长需换 $p_i(P)$ 的格步数。随后扩大物理盒时固定宽度的 $r/L$ 还会下降。投影极限、指定相的 Ward 匹配以及校正后单布局成本都需在同一分母上控制。