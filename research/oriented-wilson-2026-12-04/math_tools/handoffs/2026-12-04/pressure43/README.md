# 静止磁剪切的压力、零源体积增长和外源平均

普通四维 SU(2) Wilson，空间为偶立方周期盒 \(L^3=V,\ L\ge4\)，每盒先取时间真空，\(\beta\ge2\)。以同起点半迹 \(B_f\) 取
\[
 g_x=B_{xz,x}-B_{yz,x},\qquad M=V^{-1/2}\sum_x g_x .
\]
将**所有时片**的 \(xz,yz\) 磁面耦合分别改为 \(\beta(1+h),\beta(1-h)\)。其余磁面及全部电面保持耦合 \(\beta\)。令 \(M_h=M-\langle M\rangle_h\)，\(W_{n,h}=\langle M_h,P_h^n M_h\rangle_h\)，其中 \(P_h\) 为同一 \(h\) 的真空归一转移。原各向同性目标是 \(W_{2,0}\)。

| 参数范围 | 原有限空间盒结论 |
|---|---|
| 任意固定紧集 \(K\subset[2,\infty)\)，\(L\to\infty\) | \(\sup_{\beta\in K}\beta^2 W_{2,0}/V\to0\) |
| \(\beta\) 充分大，\(L\ge\beta^{1/20}\) | \(\beta^2 W_{2,0}\le C[1+V\beta^{-1/40}\log\beta]\) |
| 每个 \(L,\beta\)，\(-1/2\le h\le1/2\) | \(\int_{-1/2}^{1/2}(\beta^2W_{2,h})^2\,dh\le288\)。同一盒至少有一个 \(h\) 使**所有** \(n\ge0\) 同时满足 \(\beta^2W_{n,h}\le6/(2n+1)\) |
| 每个 \(L,\beta\)，只改相距两步的两张源片 | 两片磁面耦合各改 \(1/(128V)\)，同号与异号的对数配分比按 (6) 夹住 \(\beta^2 W_{2,0}\) |

前两行允许零源矩随 \(L\) 无界。第三行的 \(h\) 可随盒与耦合改变。第 42 轮两套源间距的共同相对损失仍要求 \(\sup_{L,\beta}\beta^2W_{2,0}<\infty\)。[原零源目标及双间距定理](../time42/VOLUME.md)

## 原各向同性零源

对 \(L\ge q\) 置 \(D_q=q^{-3}\sum_{x\in[0,q)^3}g_x\)。有限盒的空间平移不变子空间投影把 \(D_q\) 送到 \(M/\sqrt V\)。故
\[
        \beta^2 W_{2,0}/V\le\beta^2 W_{0,0}/V\le\beta^2 E D_q^2 .       \tag{1}
\]
取 \(L_i\to\infty,\ \beta_i\in K\)，沿子列使 \(\beta_i\to\beta_*\) 且在每个固定局部窗口取到原 Wilson DLR 聚点。对固定 \(q\)，右端收敛于该态的块平方乘 \(\beta_*^2\)。无限格同起点 \(g\) 在 \(x,y\) 交换下反号，镜奇估计 (3) 对这个空间块给
\[
 \beta_*^2 E D_q^2\le 2^4 C_2\,\beta_*^2 E g_0^2/q^3
                 \le 200 C_2/q^3,\qquad C_2=994555 .
\]
此处保留其时间和的第零项即可，因为 \(g\) 在整数时间反射面上。单面亏额的二阶矩至多 \(25/(4\beta_*^2)\)，两亏额皆非负。最后令 \(q\to\infty\)。该次序给表中紧集的一致结论。斜镜只用在无限格 DLR 聚点，有限周期上的 (1) 只用平移。[无限格镜奇估计](../../2026-12-03/mirror-state/ODD.md) · [周期聚点的反射前提](../../2026-12-03/mirror-state/DIAGONAL.md) · [单面二阶矩](../../2026-12-03/face-polynomial/WILSON.md)

在弱耦合范围令 \(Y_f=\beta(1-B_f)\)，\(\epsilon_\beta=\beta^{-1/40}\log\beta\)。在有限时间圆先取 \(N\ge\beta^{1/20}\)。同向面掩码的逐轴 Schatten Hölder 比较及自由树盒行列式界给任一方向、任意 \(m\) 张面 \(S\)
\[
 \log E\exp\Big(t\sum_{f\in S}Y_f\Big)
       \le m[-(3/4)\log(1-t)+C\epsilon_\beta],\qquad |t|\le 1/2.
\]
确实，改后耦合为 \(\beta e^s\)，\(s=\log(1-t)\)。掩码铺展至同向全部面，每张只付该齐次配分比的单位格点对数。用上游式 (4) 的**未除单面 Haar 配分 \(j\)** 版本，行列式项为 \(-3s/4\)。令 \(X=\beta\sqrt V M\)，在所选时间片取 \(xz,yz\) 各 \(V\) 面，以 Cauchy 分离两向。于是
\[
 \log E e^{tX}\le V[-(3/8)\log(1-4t^2)+C\epsilon_\beta],
 \qquad |t|\le 1/4.                                                 \tag{2}
\]
常数对允许的空间、时间周期一致，可先取该空间盒的时间真空。[同向任意掩码及行列式比较](../../../../scalar/shear_collective_cut.md) · [周期树盒尺度条件](../../../../scalar/equilibrium_energy.md)

由 \(x,y\) 交换，\(X\) 的分布对称。若 \(b=\log(2E e^{tX})\)，则 \(\Pr(t|X|\ge u)\le\min(1,e^{b-u})\)，积分得 \(t^2 E X^2\le b^2+2b+2\)。取 \(t=\sqrt{\epsilon_\beta+1/V}\)，对于上述充分大 \(\beta\) 落在 (2) 的范围。故 \(E X^2/V=\beta^2 W_{0,0}\le C'(1+V\epsilon_\beta)\)。这里 \(C,C'\) 及弱耦合起效阈值尚无数值。该界在固定物理空间盒且 \(\beta=O(1+\log(1/a))\) 的弱耦合细化中给出零源矩的体积密度趋零。

## 全时片同源压力

写 \(p_L(h)=V^{-1}\log[\lambda_{\max}(T_h)/\lambda_{\max}(T_0)]\)，使用未除局部配分 \(j\) 的 Wilson 权。固定盒的正紧转移最高本征值单纯并随 \(h\) 实解析。以 \(d\mu_h(s)=\langle M_h,E_{P_h}(ds)M_h\rangle_h\) 记中心化谱。有限热圆对真空的极限给
\[
 p_L''(h)=\beta^2\Big[W_{0,h}+2\sum_{n\ge1}W_{n,h}\Big]
         =\beta^2\int\frac{1+s}{1-s}\,d\mu_h(s).                    \tag{3}
\]
逐盒可由解析单纯本征值控制局部复邻域中其余谱的幂，故归一对数热迹的两阶导数收敛。也可直接对 \(T_{h+\delta}=e^{\delta\beta\sqrt V M/2}T_he^{\delta\beta\sqrt V M/2}\) 作二阶单纯本征值微扰，在真空正交补求和。这里固定盒只需自身谱隙。

交换 \(x,y\) 给压力偶性。沿共用空间轴 \(z\) 作转移，除一张指定面以外的权按 \(z\) 齐次，两种改后电卷积均正。把该面的电因子换作 SU(2) 角色 \(\chi_j\)，所得一步为正，与未改步的 \(L-1\) 次幂配迹非负。故删面测度的每个角色期望非负。重新放回强度 \(b\) 的指定面，归一角色系数 \(I_{j+1}(b)/I_1(b)\) 随 \(b\) 递增，得 \(E B_f\ge I_2(b)/I_1(b)\ge1-3/(2b)\)。末步因单 Haar 面亏额相对于率 \(b\)、形状 \(3/2\) 的 Gamma 密度多一递减因子 \((2-y)_+^{1/2}\)。时间圆的界传到同盒真空。于是
\[
 0\le p_L'(a)=\beta E_a(B_{xz,0}-B_{yz,0})
       \le \frac{3}{2(1-a)},\qquad 0<a<1 .                          \tag{4}
\]
在 \(a=1/2\)，\(\int_{-a}^a p_L''\le6\)。谱正性给 \((2n+1)\beta^2W_{n,h}\le p_L''(h)\)。在区间内任取一点使 \(p_L''\) 不超过均值，就同时控制所有 \(n\)。[删面角色比较](../../../../scalar/shear_four_link_midpoint.md) · [Haar 面亏额](../../../../scalar/shear_inverse_colour.md)

为控制二次平均，记 \(J_h=\int(s^{-1}-s)d\mu_h\)。原时间电核不受磁权变化，高斯逆一步的证明对新的正磁半权仍给
\[
 J_h\le\sum_{k=1}^4\frac{E_h\|\nabla^k F\|^2}{k!\beta^k},\quad
 F=\sum_f a_f\Big[B_f-\frac{\ell}{2}\sum_{e\in f}(|u_e|^2-1)\Big],\quad
 a_{xz}=V^{-1/2},\quad a_{yz}=-V^{-1/2}.
\]
常量中心化不改导数及 \(J_h\)。在 \(|h|\le1/2\) 取 \(\ell=1-2/\beta\ge0\)。各边一阶用其读面的数目作 Cauchy，\(x,y,z\) 各为 \(2,2,4\)。每张面的四边按这几个数加权之和为 12。三边钉 \(v_{ef}\) 为单位四元数，\(|v_{ef}-\ell u_e|^2=(1-\ell)^2+2\ell(1-B_f)\)。乘 \(\beta^2\) 后全部一阶费用至多 \(24\beta(1-\ell)^2+72\ell/(1-h^2)\)。同边二阶只剩 \(x,y\) 两向，费用为 \(16\ell^2\)。不同边的二、三、四阶依次为 \(48,\ 128/\beta,\ 128/\beta^2\)。所以
\[
 \beta^2J_h\le160-32/\beta+192/\beta^2\le192.                      \tag{5}
\]
最后一个二次式对 \(1/\beta\in[0,1/2]\) 凸，两端取最大值。[正磁半权的一步高斯证明](../../../../scalar/shear_charged_inverse.md) · [逐边高阶导数归一](../../../../scalar/shear_face_budget.md)

由 \(s/(1+s)^2\le 1/4\)，谱 Cauchy 给
\[
   (\beta^2W_{2,h})^2\le(\beta^2W_{0,h})^2
        \le \frac{\beta^2 J_h}{4}\,p_L''(h).
\]
结合 (4)–(5) 得表中 \(288\)。更强的零源输入 \(\sup_{L,\beta}p_L''(0)<\infty\) 足以付清第 42 轮，同源时间和可能比 \(W_{2,0}\) 更大。这里用的是裸磁面的压力，外部剪切应力求和规则还涉及能量密度、热减真空及零频。[Meyer，§II](https://arxiv.org/pdf/1005.2686)

## 两张源片的单次实配分比与原二步矩等价

回到未改作用的各向同性真空。在时片 \(-1,+1\) 记 \(X_\pm=\beta\sqrt V M(X_{\pm1})\)，每盒只取 \(d=1/(128\beta V)\)。令 \(Z_{\rm same}=E\exp[d(X_-+X_+)]\)，\(Z_{\rm opp}=E\exp[d(X_--X_+)]\)。这两次只在上述两片改面耦合，每张受影响面的**绝对**耦合改量都是 \(1/(128V)\)。有
\[
 \boxed{\quad \frac12\beta^2W_{2,0}
      \le \frac{\log(Z_{\rm same}/Z_{\rm opp})}{2Vd^2}
      \le \frac{25}{16}\beta^2W_{2,0}.\quad}                         \tag{6}
\]
因此对每个 \(L,\beta\) 的这一个非零外源，只须把同号与异号两片的对数配分比上控到 \(O(1/(\beta^2V))\)，就与原零源一致上界等价。普通有限热圆可在固定空间盒先取时间极限读这两个有界插入。

证明用原零源的 \(G=W_{0,0}-W_{2,0}\ge g/\beta^2,\ J_0\le J/\beta^2\)，\(g=19/486,\ J=379/2\)。省略 \(h=0\) 下标，谱 Cauchy 给 \(W_1W_{-1}\ge W_0^2,\ W_2W_0\ge W_1^2\)。由 \(W_{-1}\le W_0+J/\beta^2\)，得 \(\|PM\|/\|M\|\ge g/(g+J)=19/92116\)。令 \(X=\beta\sqrt V M,\ c=1/64\)，逐配置 \(|dX|\le c\)。在这个区间 \(|\sinh z/z-1|\le c^2/5\)，由正项级数从三次项起的相邻项比至多 \(1/20\) 即得。因 \(c^2/5<(19/92116)/4\)，收缩性给
\[
 \Big\|P\frac{\sinh(dX)}{d\sqrt V}-\beta PM\Big\|\le\frac14\beta\|PM\|.
\]
空间交换使 \(\cosh(dX),\sinh(dX)\) 的交叉时间矩为零，故 \((Z_{\rm same}-Z_{\rm opp})/(2Vd^2)=\|P\sinh(dX)/(d\sqrt V)\|^2\)。又 \(1\le Z_{\rm opp}\le Z_{\rm same}\le e^{1/32}\le32/31\)，下端用 Jensen。对数差由配分差乘 \([31/32,1]\) 内一数表示，得到 (6)。这里两片均在原真空取期望，是指定静止裸剪切的实源检验。[原零源局部两矩](../time42/VOLUME.md)

## 检查零源量词的模型

取任意 \(2\le k=k(V)\le V\)，令 \(b=\sqrt{k/V}\)。三个空间面向各有一枚全盒公平自旋 \(\sigma_i\)，每张面另有独立公平自旋 \(\eta_{i,x}\)。随时间，各自独立作两态对称 Markov 链，全盒自旋的翻转率为 \(1/(2k)\)，单面自旋为 \(1/4\)。置
\[
       B_{i,x}=1-\frac{2-b\sigma_i-\eta_{i,x}}{4\beta}.
\]
此有限模型保持空间立方对称、各面读数在 \([1-1/\beta,1]\)、严格正的可逆且谱正的时间转移。给定同一外源 \(h\)，每因子是 \(D_uT_qD_u\)，\(D_u=\operatorname{diag}(e^{u/2},e^{-u/2})\)。两个有符号全盒自旋用 \(u=\pm hbV/4\)，对应单面用 \(u=\pm h/4\)。故 \(|p_L'|\le(1+b)/2\le1\)。写 \(A=1-q,\ H^2=q^2+A^2\sinh^2 u\)，其两特征值为 \(A\cosh u\pm H\)，比值 \(s\) 取小除大。真空自旋方差为 \(q^2/H^2\)，并有
\[
   \operatorname{Var}_u(\sigma)(s^{-1}-s)
     =\frac{4Aq^2\cosh u}{(1-2q)H}\le\frac{4Aq}{1-2q}.
\]
合并各自旋后 \(\beta^2J_h\le9/16\)。零源 \(s_k=1-1/k\) 给
\[
 \beta^2 W_{n,0}=\tfrac18[k s_k^n+2^{-n}],\qquad
 \beta^2(W_{0,0}-W_{2,0})=\tfrac18[2-1/k+3/4]>19/486.
\]
这样满足第 42 轮的局部两矩数值界和本节外源积分界。令 \(k\to\infty,\ k=o(V)\)，则 \(\beta^2 W_{2,0}\sim k/8\) 可按任意这样的速率增长。固定 \(\beta\) 后，每张面中全盒自旋的振幅一致趋零，因此任何固定窗口的联合读数均收敛到独立空间自旋的时间链模型，极限局部剪切有有限空间及时间相关和。

在这个模型的零源单时片还可直接计算 (2) 的对应量，
\[
 \frac1V\log E e^{tX}
 =\frac2V\log\cosh(bVt/4)+2\log\cosh(t/4)
 \le \frac{b|t|}{2}+\frac{t^2}{16}
 \le\frac{5t^2}{16}+\frac{b^2}{4}.
\]
令 \(b^2=\epsilon_\beta,\ V\epsilon_\beta\to\infty\)，它也满足 (2) 的二次项及加性误差上端，同时 \(\beta^2W_{2,0}\sim V\epsilon_\beta/8\)。因此只使用 (2) 的误差规模时，表中第二行的阶数可以达到。对照的基本自由度为自旋。区分真实 Wilson 的额外输入需要估计局部块到整片的有限体积误差，或直接控制等向点附近的同源压力。

从项目根运行以下只读标准库检查。程序枚举原几何的边面重合、精确验算常数、谱 Cauchy 和模型矩。Wilson 压力和极限论证见上文。

~~~sh
python3 -B math_tools/handoffs/2026-12-04/pressure43/check.py
~~~
