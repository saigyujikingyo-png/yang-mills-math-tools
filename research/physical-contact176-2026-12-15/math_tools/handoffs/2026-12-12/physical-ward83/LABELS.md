# 四级参考系数的双向界与局部和的非退化性

本篇只在原构造的物理族上使用固定支架。下文的整数周期辅助场用于证明一个有限多项式的导数不消失，不改变 Wilson 的抽取、边界条件或权重。[NOISE](NOISE.md) 用此输入处理原 Wilson 条件分布。

## 同一次资金证明给出的双向界

设 \(a=a_N\) 为格距，\(\theta_N\) 为原阈值，\(P\) 为物理周期，\(p\) 为其指标。固定 \(d=4\)，\(v\) 为四级参考坐标。令 \(F\) 表示原 Frame，\(v^\circ=F.\mathrm{core}\,v\) 表示将第零坐标改为零，\(\|v\|_1=\sum_i|v_i|\)。由 [Frame 的单位及双次数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Basis.lean#L50-L57)、[core 和坐标范数](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L123-L128) 和 [toFirst](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/SharpGram/Prices/FirstFloor.lean#L25-L41)，所有非零编号的基向量工程度都是 4。更确切地，它们的双次数都是 \((4,2)\)。[spanFour](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Planes.lean#L10-L15) 的[张成定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/UVNext/FREE_STRESS_CERTIFICATE/Planes.lean#L73) 与 [ff_pair](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/TraceExtension/Chart/Auth.lean#L11-L19) 给出参考空间的生成元为单位和
\[
 \langle F_I,F_J\rangle,\qquad I,J\in\{01,02,03,12,13,23\},\quad I\le J .
\]
由 [pair_value](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Polynomial.lean#L50-L57)，这读出初级径向 jet 的两种旋度的颜色内积。把各 \(F_I\) 都取在同一个非零颜色方向、六个实系数任意，即见 21 个二次项独立。径向一次势 \(A_j=\tfrac12\sum_i F_{ij}x_i\) 可实现所有这些取值。轮换原多项式基只会引入固定范数常数。

记 \(T=(C.\mathrm{factory}\ 4\ N\ p).\mathrm{terminal}\)，\(D(w,o,U)\) 为原固定支架多项式。由[构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L35-L68)、[初值及读法](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L71-L114) 和 [scaled](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L58-L64)，
\[
 a^4 O(v,o,U)=c_{N,p}(v)+D(L_{N,p}v,o,U),\qquad
 L_{N,p}v=\theta_N^{-2}(T^{-1}v)^\circ.                                 \tag{L1}
\]
单位方向只产生配置无关常数。实际初值是 [固定多项式 evaluate 和 places](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L91-L116)，[Sound](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L139-L147) 包括单位、规范不变、实性和原 Taylor 匹配。这里无需判断多尺度展开中间层的好坏标志。

对任意 \(\epsilon>0\)，当 \(N\) 充分大时，对**全部周期和全部标签**有
\[
   a^\epsilon\|v^\circ\|_1
     \le\|L_{N,p}v\|_1
     \le a^{-\epsilon}\|v^\circ\|_1.                                      \tag{L2}
\]
给出前向估计的原件链。由[同一次 fromFunded](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L130-L155) 取 Broad.logBudget，按
[LogPackage](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Log/Plans.lean#L29-L33)、
[Package](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Replicas/Budget.lean#L13-L16)、
[TableTickets](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Rough/Factory.lean#L15-L27)
得到同一 factory 的 columns。由 system 的 [costs](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Biscuit.lean#L29-L31) 和 [cost](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Badlands.lean#L42-L45) 得 roomCost。设 \(r=C.\mathrm{ref}\,4\)，\(x_j\) 是输入 \(T^{-1}v\) 在 \(j\) 层的 entries 坐标，\(x_r=v,\ x_N=T^{-1}v\)。设 \(b_j\) 为第 \(j\) 步块长，\(c_{j+1}\) 为其 columns。原 [Triangle](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Columns/Accounts.lean#L19-L25) 直接给
\[
 \|x_j^\circ\|_1\le
  (K(J_{j+1})+\mathrm{barunit}(b_j))\|x_{j+1}^\circ\|_1
  \le c_{j+1}\|x_{j+1}^\circ\|_1.                                        \tag{L3}
\]
确切地，[Heading](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extra/SOURCE_HISTORIES/LocalDebt.lean#L67-L81) 与 core 对易，[vowel](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Loan.lean#L62-L63) 在四级非单位坐标上的块长幂是零次，最后使用 [roomCost](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Loan.lean#L29-L40) 中 \(64K(J_{j+1}+1)^2\le c_{j+1}\)、\(K\ge1\) 单调以及 \(\mathrm{barunit}\le1\)。这保留了 [worthCore](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/SharpGram/Prices/FirstFloor.lean#L52-L75) 在最后取整次块幂前的估计。

[原始列对数和](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L21-L56) 是 \(o(\log a^{-1})\)，迭代 (L3) 得所需下界。上界用 [同一路径的反向估计](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L58-L90) 于 \(v^\circ\)，单位坐标用 [unit_coord 和 reads](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L111-L127) 排除。\(\theta_N^{-2}\) 及其倒数都是 \(a^{-o(1)}\) 级，见[原阈值和仿射时钟](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L77-L85)。因此得到 (L2)。还可用更明确的 \(e^{\sum_{j<N}\log c_{j+1}}\) 分别代替 \(T^{-1}\) 两个方向的次幂损失。

## 常曲率周期场读出所有二次项

取无单位的 \(w\)，定义有限链变化量
\[
 \mathcal D_w(U)=\sum_{o\in\mathbb Z^4}
          [D(w,o,U)-D(w,o,\mathbf1)]                                    \tag{L4}
\]
用于只在有限多条边上异于单位的覆盖格配置。存在固定有限边集 \(\mathcal B\)、整数 \(q\ge2\) 与 \(c>0\)，使将 \(\mathcal B\) 中各边写成 \(\exp X_e\)，其余为单位时，有
\[
 \sum_{j=1}^q\|D_X^j\mathcal D_w(\mathbf1)\|\ge c\,\|w\|_1 .              \tag{L5}
\]
这里导数指对全部 \(X_e\) 在零点取导数，\(\mathcal B,q,c\) 与格距、周期和方向 \(w\) 无关。

先取非零颜色方向 \(H\) 使 \(\exp H=1\)，在表示矩阵中书写。这样的方向来自紧性。取非零 \(Y\) 属于李代数，一列趋无穷的正整数 \(l\) 使 \(\exp(lY)\to1\)，这是由 \(\exp(nY)\) 的收敛子列取正差得到的。近单位时其小对数 \(Z\) 仍在李代数且与 \(Y\) 对易，于是 \(lY-Z\) 可用。这里使用[原矩阵群指数图](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Chart.lean#L152-L169)，不要求整个群连通。

取整数反对称表 \(n_{ij}\)，在辅助整数周期 \(M\) 上用实模 1 的边角 \(u\)。对每个 \(i<j\)，叠加
\[
 u_j(x)\mathrel{+}= n_{ij}x_i/M^2,\qquad
 u_i(x)\mathrel{-}= \mathbf1_{x_i=M-1} n_{ij} x_j/M ,
 \qquad x_i\in\{0,\ldots,M-1\}.
\]
把边角送至 \(\exp(Hu)\)。逐面有
\(\nabla_i u_j-\nabla_j u_i=n_{ij}/M^2\bmod1\)，包括双缝。在任一固定有限锚点支架的外包立方上，取足够大 \(M\) 后，链接与
\[
        u_j(y)=\frac1{2M^2}\sum_i n_{ij}y_i
\]
规范等价。其比值在此可缩立方上逐面平坦，从根点逐边积分即可。这后一式正是只保留一次径向项 \(J_0\) 时、参数 \(h=1/M\) 的 [Hol.links](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L30-L62)，因为各矩阵对易且沿 \(j\) 边的径向系数恒定。由 [scaleJet 和 Projects](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Local.lean#L82-L89)，对任一锚点
\[
 M^4 [D(w,o,U^{(M)})-D(w,o,\mathbf1)]
                 \ \longrightarrow\ Q_w(n),                            \tag{L6}
\]
其中 \(Q_w(n)\) 是该二次标签在 \(F_{ij}=n_{ij}H\) 的读数。\(\{e_I,\ e_I+e_J:I<J\}\) 的六个单项和十五个双项读全二次型，故 \(w\ne0\) 时可取某个固定整数表与足够大 \(M\)，使一周期的和差非零。

若所有有限支撑变化量为零，将这个固定周期配置在覆盖格上重复 \(l\) 个周期每轴，外部改单位。因支架固定，(L4) 为 \(l^4\) 乘一周期的和差加 \(O_M(l^3)\)，矛盾。整个构造均在单位分支内，甚至只用一条圆。由有限维性，有限多个此类变化量已能分离所有 \(w\)，取其支架之并为 \(\mathcal B\)。每个见证都可将边写为沿固定李代数方向的指数，沿该单参数整条曲线 (L4) 为实解析函数。若在单位点所有正阶导数都为零，则沿这些曲线为常数，和差为零。各阶导数的公共核随阶数递减，有限维性给某个有限 \(q\) 后核为零，再由紧性得 (L5)。该论证包括四指标全异的反对称组合。只用紧支撑的连续阿贝尔势会遗漏这个方向。

## 应力和迹只需二阶

令 \(\mathcal E\) 为上述 21 个方向中两对指标有交集的 18 维子空间。它也是按四个坐标反射把全奇分量剔掉后的非单位空间。对 \(w\in\mathcal E\)，(L5) 可取 \(q=2\)。

事实上二次型在 \(n=e_i\wedge u\) 上的值已决定 \(\mathcal E\) 中的所有系数。固定 \(u_i=0\)，取周期边
\[
      U_j(x)=\exp\big(t H u_j\sin(2\pi x_i/M)\big).
\]
在各锚点的固定支架上，将指数中关于局部坐标 \(y\) 的常数项和线性项的对称部分作规范消去。具体地对
\(u_j(\sin b+(2\pi/M)y_i\cos b)\)，\(b=2\pi x_i/M\)，
减去离散梯度
\(\nabla_j[(u\cdot y)\sin b+(\pi/M)y_i(u\cdot y)\cos b]\)。
余下的一次项为
\((\pi/M)(y_i u_j-\delta_{ij}u\cdot y)\cos b\)，误差在固定支架上一致为 \(O(M^{-2})\)。它与 (L6) 同一个径向指数方向，仅以 \((2\pi/M)\cos b\) 替换 \(M^{-2}\)。在指数变量中，\(t^2\) 系数是二次型，故由 (L6) 或直接由 Projects 得每锚点该系数为
\[
 (2\pi/M)^2\cos^2 b\,Q_w(e_i\wedge u)+O_w(M^{-3}).
\]
一周期平均 \(\cos^2 b=1/2\)。若读数非零，大 \(M\) 时一周期的二阶和差非零。再作上述固定周期重复和截断，边界二阶系数也仅为 \(O_M(l^3)\)，得到有限支撑二阶见证。仍由有限维性统一为 (L5)。

按真实张量奇偶投影的对角应力和迹只含全偶项，非对角应力只含两奇项。原 [terminal 及其逆](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L111-L114) 保持这些符号类型，故可直接用 \(q=2\)。若任意另选固定代表，含全奇分量时使用一般的有限 \(q\) 即可。
