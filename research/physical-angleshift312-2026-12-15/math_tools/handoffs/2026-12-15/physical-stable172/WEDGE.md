# 将四次矩送入稀疏壁路径

NV47–54。承 [NV39–46](FOUR.md)。这是在 [ES1–16](../physical-spin172/FRAME.md)、[ES17–33](../physical-spin172/SPIN.md)、[ES34–48](../physical-spin172/RETURN.md) 的其余路径与反向积分输入下的加强。逐项列出改动，特别是零分支的权、壁规、四范域和散度。其余真核、同名边、两处提升的排序及一路只取一次的粗盒符号均保持。以下不使用 NV2 或 DA37 的旋转耦合。筛选只用 DA 的原对数档。

## 1　四范截断与局部权

在 ES8 中只将第一分支的径向截断改为
\(\zeta(\|Z_C\|_4^4/\varepsilon^4)\)，四块联合，边向量取三色欧氏范数。其余高斯读数密度、\(h_0=(2\pi^2)^{-1}\)、\(\det M\) 及第零分支原样。由 NV44 后的单射和 ES6 的正行列式，第一分支积分至多一，第二分支补成一。支撑在小角域内，固定阶绝对导数仍至多 \(e^{C_j r^4\log\beta}\)。例如每个矩阵元局部光滑有界，截断导数至多乘 \(\varepsilon^{-C_j}\) 和固定次 \(r\) 幂，行列式展开的项数至多 \(e^{C r^4\log r}\)。不求第零分支的对数导数。

取 \(a_C=\min(A_C^{(4)},\beta^2\varepsilon^4)\)，\(B_C=T_C^{(4)}+a_C\)。在 ES8 按读数取逆、接受或拒绝的实现中，NV43–44 与截断支撑给
\[
    l_C=0\ \Longrightarrow\ B_C\ge c\beta^2\varepsilon^4,\qquad
    l_C=1\ \Longrightarrow\ \beta^2\|Z_C\|_4^4\le C B_C .
    \tag{NV47}
\]
当 \(B_C<c\beta^2\varepsilon^4\) 时 \(a_C\) 未截，存在唯一小逆且接受率一。其余情况第二条由支撑直接给出。NV42、46 保证除 \(e^{-cV/\beta^4}\) 的联合质量，\(\sum_C B_C\le CKV\)。

按 ES1 的边归属 \(C(e)\)，以 \(x\) 为商格点，边项含两处两份。把 ES14 换成
\[
 w_x=1+\sum_{e:\ \operatorname{dist}(x,x_e)\le4}
   \left[\beta v_e^2+{\bf1}_{l_{C(e)}=1}(1+\beta v_e^2)^{3/2}\right]
       +\beta d^2\sum_{\operatorname{dist}(C,x)\le4}{\bf1}_{l_C=0}.
 \tag{NV48}
\]
这里 \(v_e=|(g\cdot U)_e-1|\)，\(x_e\) 为正边起点，距离取商格最大格距。只有第一分支的归属边加入三次部分。若对零分支也加三次项，\(\beta^{3/2}\) 的最坏点价会破坏下式。取 NV41 的 \(p\)，有
\[
           \Pr\{\sum_x w_x^p> C K\Lambda^8 V\}\le e^{-cV/\beta^4}.
 \tag{NV49}
\]
对第一分支的边用 \((1+\beta v_e^2)^{3p/2}\le C(1+\beta^2 v_e^4)\)，因为 \(3p/2=2+3/(2\Lambda)\)，\(v_e\le2\)。再用 NV47。零分支的本盒及邻域贡献至多
\[
 C (\beta d^2)^p r^4(\beta^2\varepsilon^4)^{-1}\sum_C B_C .
\]
按 NV41，这一前因子为 \(O(\Lambda^8)\)，因为 \((4/3)(1+2/16)+4/8=2\)，\(\beta^{(1+2/16)/\Lambda}\) 有绝对上端，且 \(\varepsilon^{-4}=\Lambda^8\)。因此 NV49 显式保留额外的八次对数。Hölder 中真正使用的是
\[
      (K\Lambda^8)^{1/p}\le (K\Lambda^8)^{3/4}\le K .
\]
固定阶导数的估计照 ES15，以实际 \(w_x^p\) 的总和作光滑截断。它与试验规 \(h\)、\(a_C\) 无关。

## 2　从切口到原雅可比

沿 ES17 的最长轴切法。对最长轴 \(R\) 的候选盒，横向扩带后体积仍至多 \(C R^4\)。在 NV49 放宽后的截断支撑中，候选刀的平均费用至多 \(C K d V^{1/p}R^{3-4/p}\)，至少固定比例刀满足两倍上端。正指数 \(3-4/p\asymp1/\Lambda\)，故沿祖先相加只多 \(O(\Lambda)\)，而非 \(O(\log L)\)。叶内逐点价粗界 \(C(\beta^{3/2}+\beta d^2)\)，乘 \(d(L/\beta)^3\) 可吸收。于是 ES19 在相同几何上改为
\[
   \sum_{x\in\mathcal B}w_x\le C K\Lambda\,d L^3,\qquad
   |\mathcal B|\le C d L^3,\quad
   |\mathcal B\cap W|\le C(d/r+d/\beta^3)L^3,\quad
   \#\mathcal A\le C L^3/r^3 . \tag{NV50}
\]
平行网壁仍可避开，因 \(d/r\to0\)。定向缝与粗网缝仍取 \(H=\lceil\beta^2\rceil\)。所有可能前缀仍由 \(e^{C(1+\log L)^2}\) 控制。对 ES23 的两种符号和按 [NV38](WALL.md) 在给定起点、网及点规后一次归一，阈值取 \(\mathfrak D\)。ES24 指数至少 \(c L^3/\beta^{11}\)，沿原列足够。该归一只用独立公平符号作为参考，归一后的符号不假定独立。

沿 ES20–27。旋转的二次差仍按 \(d^{-2}\sum w_x\) 收，零分支的粗面价也由 \(d^{-2}\beta d^2\) 付。第一分支上的非交换三次余项可改为
\(C\beta\sum|z_e|^3\le C\beta^{-1/2}\sum w_x\)。
确实一张纯第一分支面在两端均为小角，输入的主角与弦距可比，输出由四块正交混合控制三次和。混入零分支的面另用粗界。故 ES27 和 ES22 的总费用至多
\[
 C\left[\mathfrak D+
   (\beta^{-1/2}+d^{-2}+\beta^{-1}) K\Lambda\,d L^3+
   \beta(d/H+d/\beta^3)L^3\right]\le C'\mathfrak D . \tag{NV51}
\]
这一步若仍用 \(C\beta\varepsilon\sum|z_e|^2\) 收三次项，就无法把 \(\varepsilon\) 取为对数小量。

对变动且第一分支的盒，非壁边按每组四个向量作正交变换（含不动及精确交换）。四范数最多乘 \(4^{1/4}\)，由每组二次和不变及两次有限维范数比较。故 ES28 改为输出非壁边四范数至多 \(2\varepsilon\)，ES30 也只在这组非壁边上用同一四范限制。即使输出壁边不小，严格内点的散度及 \(M\) 只用非壁边，NV44 后的单射证明同样只用这些边。由 NV45，
\[
 \sum_{C\in\mathcal A,\ l_C=1}
   |\log\det M(Z_C(Y^g))-\log\det M(Z_C(X^g))|
   \le C\frac{L^3}{r^3}r^2\varepsilon^2
   \le C\mathfrak D .
 \tag{NV52}
\]
于是 ES31 成立，ES32 在未动或全换盒依靠四块置换精确成立。分支计数 \(C L^3/r^3\) 可吸收。去掉固定多盒再比较仍只多 \(O_j(\beta r^4)\)。整个推导不对未知的输出接受率作下界。

## 3　输出积分与晚时刻

核对 [ES34–46](../physical-spin172/RETURN.md) 余段对修改项的依赖如下。

* ES34 的自由壁规换元只用两份壁规的同时点规协变，四次的分母也满足。ES35 中的 \(9\log\beta\) 改为 \(12\log\beta\)，费用 \(C(d/r+d/\beta^3)\Lambda L^3\le C\mathfrak D\)。网选择密度 \(\pi_\alpha(X)\) 按 NV35 的全积分定义，符号密度按 NV38。二者固定阶导数至多 \(e^{C_j(1+\log L)^2}\)，无导数时上端分别为四和二。先对其绝对值取上端，保留符号限制及 NV49 支撑，余下正是 ES36 的积分次序。对非变动盒按标签求和时，无需 \(\pi_\alpha\) 或符号权随输出协变。
* ES37 的粗费用 \(C\beta d L^3=o(V)\)，流斜率 \(C\sqrt\beta\,d/L=o(1)\)。ES39 由 NV51 给 \(e^{C\mathfrak D}\) 上端。ES40–41 在真实反向输入上多求一阶导数，新增密度的绝对导数满足同一类界。ES42 的撤规段先去掉新增两项有界权，同样使用四次壁密度的单点条件界。\(r^4\log\beta\) 及 \((1+\log L)^2\) 都是 \(o(\mathfrak D)\)。
* 故在 ES43–44 所列切向分部与真核比较输入下，起点失质量只有 NV49（按 \(CK\Lambda^8 V\) 阈值）及 RT60 的低活跃数，合计至多 \(e^{-c V/\beta^4}\)。沿 [NV33](AUDIT.md) 取 \(\delta_0=e^{-a},\ a\ge\mathfrak D\)，按 RT90、92、94–95 的同一收尾，得
\[
 \frac{\langle v,T_n^m v\rangle}{\|v\|_\infty^2}
       \le C\left(e^{-c V/\beta^4}+e^{-ca}+\frac{e^{Ca}}m\right)
       \qquad (m\ge1,\ a\ge\mathfrak D).
 \tag{NV53}
\]
列 \(v\ne0\) 有界且对头两份交换取负。两份连续辅助扩散按 ES45 后的直接 Cauchy 版同样成立。这里 \(\mathfrak D=\Lambda^{160002}\beta^{-1/16}L^3\)，幂次很大，不给有限 \(\beta\) 的数值优势。指定任意固定 \(0<\gamma<1/16\)，取 \(a=L^3/\beta^\gamma\)，充分晚即大于 \(\mathfrak D\)。

在 [原普通 S1 无界列](../physical-stride168/INPUT.md) 的同一原号上，按 NV6 的整表归一、ES47 的扩散读法，
\[
 \sup_{n\ {\rm 偶},\ m\ge e^{C'\mathfrak D}}
   \big(\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle\big)
         \le C e^{-c\mathfrak D},\qquad
 m_A\le \lceil e^{C'\mathfrak D}\rceil .
 \tag{NV54}
\]
\(V/\beta^4\gg\mathfrak D\) 用了原 \(\beta=O(\log L)\)。固定两份仍仅实施原 (29)。本页按 ES 其他输入给出条件推论，不能只用 NV39 推出 NV53，也未证明物理慢谱或质量隙。
