# 切片、交片与 Hessian 的同一笔费用

采用[本轮共同输入](../physical-stride168/INPUT.md)与 [WF1–9、21–24](../physical-forms162/README.md)。\(\Pi_C\) 表示**给定**预定原边集 \(C\) 的条件期望，\(\Pi_\mathscr G\) 对全格平移和点规取平均。\(s\) 始终是辅助扩散时间。所有下界对共同系数空间上任意一个方向成立，故平方型不等式也给出 Gram 矩阵序。以下不需要把共同输入 (59) 当作假设。

## 1　同一个乘子恒等式

令 \(v\) 是平移不变标量的精确梯度，\(H_{eg}=\nabla_g v_e\)，\(B=\nabla^2 S\)。对与场无关的实数表 \(h_e\) 有
\[
 \boxed{\quad
 \|\mathcal D_\rho^*(hv)\|^2+
 N_h(v)=\langle h^2v,H_1v\rangle
 -\sum_{e<g}(h_e-h_g)^2 E_\rho\langle v_e,B_{eg}v_g\rangle,\quad
 N_h(v)={1\over\beta}\sum_{e<g}(h_e-h_g)^2 E_\rho|H_{eg}|^2 .
 \quad} \tag{EX1}
\]
\(e<g\) 是无序异边对。由闭性，外微分平方恰是 \(N_h\)。按 WF4 展开，只有共面的异边势项不与乘子交换。等式也适用于复相位，平方换成模方，内积取实部。若 \(h_e=0\) 于 \(C\)，则 \(\Pi_C\mathcal D_\rho^*(hv)=0\)，即使 \(v\) 依赖 \(C\)。先试只读 \(C\) 的光滑标量，再用稠密性。这一步只在正密度的有限原格上做。

### 1.1　复核 (59)，并记一笔非阿贝尔费用

对正窗 \(v=u\)，依次取 \(h_e=\exp(2\pi i x_{e,j}/L)\)，\(j=0,\ldots,3\)，求和。令 \(\delta=2\sin(\pi/L)\)。共面边对的相位差平方和为 \(\delta^2|x_e-x_g|_{\rm tor}^2\)，这里起点距离取最短欧氏值。一张正面四起点为 \(x,x+i,x+j,x\)，六对距离平方为 \(1,1,1,1,0,2\)。每根出边在六张面的距离平方行和合计 18。用 \(\|B_{eg}\|_{\rm op}\le1\) 及 \(2ab\le a^2+b^2\)，有
\[
 \sum_{j=0}^3 [\|\mathcal D_\rho^*(h_j u)\|^2+N_{h_j}(u)]
 \le(4b/Z_*+9\delta^2)\|u\|^2 .
 \tag{EX2}
\]
起点各轴最短距 \(d\) 对应相位差至少 \(4d/L\)，且有序和为无序和的两倍。因此
\[
 {1\over\beta}E_\rho\sum_{e,g}|x_e-x_g|_{\rm tor}^2|\nabla_g u_e|^2
 \le \left({b\over2X}+{9L^2\over8}\delta^2\right)\|u\|^2 .
 \tag{EX3}
\]
这里的 \(9\pi^2/2\) 比 WF24 的宽松常数小，原因是同一共面边对先把四轴合并再计。

核对 \(w=\chi u\) 时，用 [SU9–15、20a](../physical-screen165/README.md) 的共同档 \(R\le\beta^{29/48}\)。\(\nabla_g\chi_e\) 在起点距 \(C R\) 外为零，且 \(|d\chi_e|^2\le C(\beta^{-1/4}\log^2\beta+\beta\mathbf1_{\mathcal F_e})\)，后者在全平移平均后仍成立，放大固定邻域即可。\(u\) 在 \([0,1]\) 谱带，按 [PF13](../physical-force163/README.md) 对相对偏移求并，\(\sum_e E_\rho |u_e|^2\mathbf1_{\mathcal F_e}\le C R^4 e^{-c\log^2\beta}\|u\|^2\)。故新增导数自身的同单位平方至多 \(C\beta^{-1/24}\log^2\beta\,\|u\|^2\)。与 EX3 的交叉用开根后相加。这样得到 (59)，没有把该交叉也报成相同小阶。

另有 EX2 左端的下端。将某顶点八根全朝外，\(F_i\)、\(K_{ij}\) 依 WF7–8。只保留四根原入边的行。入出对的权为一，入入对为二，出出对为零。记 \(Q\) 为加权反对称块的无序平方和。把 \(\sum_{i\ {\rm 入}}\langle F_i,\sum_g K_{ig}\rangle\) 按无序对展开，Cauchy 给
\[
 (\sum_{i\ {\rm 入}} |F_i|^2)^2
 \le Q\left(4\sum_{i\ {\rm 入}}|F_i|^2+
       \tfrac12\sum_{i<j\ {\rm 入}}|F_i-F_j|^2\right)
 \le 6Q\sum_{i\ {\rm 入}}|F_i|^2 .
\]
每边恰入一个顶点。无共点异边起点不同，相位差平方和至少 \(\delta^2\)。WF9 证明里的 \(T\le8R\)、\(T\ge |u|^2\) 对有序对计，故这些远对另给 \(1/16\)。于是
\[
             \sum_j N_{h_j}(u)\ \ge\
         \left(\tfrac13+\tfrac1{16}\right){\delta^2\over\beta}\|u\|^2 .
 \tag{EX4}
\]
EX4 和 EX3 都用未截的精确梯度。EX4 不能从 EX3 右端再扣一次，EX2 左端还有四个散度平方。

若 \(\langle u,\chi u\rangle\ge\gamma\|u\|^2\)，则 \(\|w\|\ge\gamma\|u\|\)。因为 \(\chi_e\) 点规不变，\((\nabla w)D\) 的右端仍为 WF6 的 \(w_e\)。可恢复
\[
 \|\nabla w\|^2\ \ge\ \tfrac98\|w\|^2-o(1)\|u\|^2 .
 \tag{EX4a}
\]
只须在八边星上对称化。星内的 \(\nabla w-(\nabla w)^\top\) 总平方开根至多
\(C R^{-1}\|\nabla u\|+2C\|(d\chi)u\|=o(1)\|u\|\)，由 SU13、SU20a、共点有界重叠、\(\|\nabla u\|\le C\sqrt\beta\|u\|\) 和 SU15 的 \(R\gg\sqrt\beta\)。对称化后色反对称块的行和为 \(F_i(w)\) 加平方和开根 \(o(1)\|u\|\) 的误差，总行和仍为零。用 WF8 的同一最小平方和公式，保留共点异边部分 \(\ge\|w\|^2-o(1)\|u\|^2\)。WF9 的 \(T\le8R_{\rm far}\) 只用逐行外邻点方程，故对原 \(\nabla w\) 仍成立。于是距 \(K\sqrt\beta\) 以外的 Hessian 平方占比至多 \((4\pi^2+o(1))/(K^2\gamma^2)\)。这里给的是紧性尺度，固定 \(K\) 没有零尾或条件可测性结论。

## 2　两张空间片需要的可见性误差

只读时间法向 \(j=0\) 的原空间边，片距分别 \(L/4,3L/4\)。把一条实函数 \(\varphi\) 放在时间圆整数点。空间边取 \(h_e=\varphi(t_e)\)，时间边取两端均值。记
\[
 d=\overline{|\Delta\varphi|^2},\qquad
 \rho_\varphi=\frac{\overline{|(\Delta\varphi(t)+\Delta\varphi(t-1))/2|^2}}d,\qquad
 \bar\varphi=L^{-1}\sum_t\varphi(t).
\]
以下取 \(d,\rho_\varphi>0\)。用全格平移不变性将 EX1 与其平移平均。每张时间面的两空间边权差平方平均为 \(d\)，四个混合对各为 \(d/4\)，两时间边为零。每根边的总权为 \(3d\)，故势项至多 \((3/2)d\|u\|^2\)，也见 [PS11](../physical-screen131/POISSON.md)。

保留 \(N_h\) 中每个顶点两条时间边的行。对任一时间边，六个空间邻块的权均为 \(d/4\)，同轴反向块的权为 \(d\rho_\varphi\)，后者被两行共用，故每行只取一半。WF7 的色反对称行和与加权 Cauchy 给
\[
 N_h(u)\ \ge\ {d\over\beta}\,
       {4\over24+2/\rho_\varphi}\,\|u_{\rm time}\|^2 .
 \tag{EX5}
\]
其中 \(4\) 来自 \(|F_i|^2=2|u_i|^2\) 及两端。这里是未改片位的真时间边。若只用时间起点给它赋权，一半的混合项恰会消失。

取每段长 \(n\in\{L/4,3L/4\}\) 上 \(\varphi(t)=t(n-t)/(2L^2)\)，\(0\le t\le n\)。它在两片为零。离散分部或直接求和给
\[
 J_L=\bar\varphi={7\over192}-{1\over12L^2},\quad
 d=J_L/L^2,\quad \rho_\varphi=1-{L-2\over8L^2 J_L}\ge2/3
 \qquad(L\ge8).
\]
若只优化 \(\bar\varphi^2/d\)，此表在两端零的全部实表中达最优，数值为 \(L^2 J_L\)。证明是以此表的离散负二差在内点恒为 \(1/L^2\)，对任意试表分部一次再用 Cauchy。

令 \(f=f_z,\ u=u_z,\ Q_{\mathcal S}=1-\Pi_{\mathcal S}\)。由平移不变及谱窗正交，
\[
 \langle Q_\mathcal S f,\mathcal D_\rho^*(hu)\rangle
 =\langle f,\mathcal D_\rho^*(hu)\rangle
 ={J_L\over\sqrt{Z_*}}\|u\|^2 .
\]
这里 \(f\) 是 (55) 全低带，未把它的可见性传给单个正窗。EX1 首项按各方向先作平移平均再用 Cauchy，至多 \(\overline{\varphi^2}(b/Z_*)\|u\|^2\)，时间中点的均方不超过整数点均方。因此
\[
 \boxed{\quad X\|Q_\mathcal S f\|^2
 \left[\left({3\over2}+{b\,\overline{\varphi^2}\over X J_L}\right)\|u\|^2
                 -{4\over27\beta}\|u_{\rm time}\|^2\right]
 \ \ge\ J_L\|u\|^4 .\quad} \tag{EX6}
\]
每一平移片对有同一不等式，故也可在条件期望投影上取平均。全谱梯度另给 \(XL^2\|\mathcal D f\|^2\ge\|u\|^2\)。所以沿 \(L,X\to\infty\)，
\[
        X\mathfrak q_{\rm vis}(f)\ \ge\
                (1+7/288-o(1))\|u\|^2 .
\]
这是一项对原律的必要常数。若 (56) 的常数只知有限，不能由此撞出矛盾。特别不把 \(4/(27\beta)\) 读成物理质量。

### 2.1　把 (59) 的时间分量直接放进 EX6

给所有原边用时间中点 \(t_e^+=t_e+\mathbf1_{e\parallel 0}/2\)。定义有序矩
\[
 {\cal M}_0(v)={1\over\beta}
    \sum_{e,g}{\rm dist}_{\rm tor}(t_e^+,t_g^+)^2 E_\rho|\nabla_g v_e|^2,
 \qquad \mu_L={16\cos^2(\pi/L)\over L^4\delta^4 J_L}
              \longrightarrow {192\over7\pi^4}.
\]
EX6 的方括号里可取两个减项的**较大值**，即下式两项取最大
\[
   {4\over27\beta}\|u_{\rm time}\|^2,\qquad
   \tfrac12\mu_L {\cal M}_0(w)-o(1)\|u\|^2 .
 \tag{EX6a}
\]
事实上，按 \(1/L\) 归一，\(\varphi\) 的正一频系数模为
\(1/(\sqrt2 L^2\delta^2)\)。这是因为其离散负二差为 \(L^{-2}\) 减去两端各 \(1/(2L)\)，两端相位相差 \(\pi/2\)。对任一边的时间平移表 \(h_e\)，中点插值把这一系数乘上起点到中点的相位和幅度 \(a_e=1\) 或 \(\cos(\pi/L)\)。按 Parseval 只留正负一频，每对边权差平方的平移平均至少
\[
 {1\over L^4\delta^4}
     \left|a_e e^{2\pi i t_e^+/L}-a_g e^{2\pi i t_g^+/L}\right|^2
       \ge d\mu_L {\rm dist}_{\rm tor}(t_e^+,t_g^+)^2 .
\]
因此 \(N_h(u)\ge d\mu_L{\cal M}_0(u)/2\)。EX3 及 \(\|\nabla u\|^2\le C\beta\|u\|^2\) 使 \({\cal M}_0(u)\le C\|u\|^2\)。由 (59) 复核中的导数估计，\(\sqrt{{\cal M}_0(w)}\le\sqrt{{\cal M}_0(u)}+o(1)\|u\|\)，中点偏移至多半格。两个下界用的是同一笔外微分平方，不能相加。这项矩可以进一步压低 EX6 方括号的上端。仅有 (59) 不能强迫其归一值有正下端。

### 2.2　不预先选窗的共同矩阵下界

记 \(V_\varphi=\overline{\varphi^2}\)，\(H=H_0,\ m_L=V_\varphi,\ n_L=3d/2+6\Delta\)，其中 \(\Delta=O(d^2)\) 的精确值如下。对每个点规与平移不变的 \(f\) 都有
\[
 \|(1-\Pi_{\mathcal S})f\|^2
 \ge J_L^2\,\left\langle f,{H\over m_L H+n_L}f\right\rangle .
 \tag{EX6b}
\]
证明在 EX1 用 \(v=\mathcal D g\)。平移平均的首项与 \(V_\varphi\|Hg\|^2\) 之差恰为
\(-d\langle(\mathcal D g)_{\rm time},(\mathcal D H g)_{\rm time}\rangle/4\)。
在这个式子不能直接对两因子用总范数，再把 \(\|H^{3/2}g\|\) 当作 \(\|Hg\|\)。改用一个等方差的中点表如下。

令 \(\bar h_{\rm mid}(t)=(\varphi(t)+\varphi(t+1))/2\)，取时间边的新权
\[
 \widetilde h_{\rm mid}=J_L+
        \alpha_L(\bar h_{\rm mid}-J_L),\qquad
 \alpha_L=\sqrt{(V_\varphi-J_L^2)/(V_\varphi-J_L^2-d/4)} .
\]
空间边仍用 \(\varphi\)。分母由非零的一频及 \(\cos(\pi/L)>0\) 严格为正。这样首项恰为 \(V_\varphi\|Hg\|^2\)。混合对平均权差平方从 \(d/4\) 增至 \(d/4+\Delta\)，
\(\Delta=(\alpha_L-1)^2(V_\varphi-J_L^2-d/4)=O(d^2)\)，因为中点表与前后差正交。每时间边有十二个混合邻块，故共面上端为 \((3d/2+6\Delta)\|\mathcal D g\|^2\)。据此 EX6b 中取 \(m_L=V_\varphi,\ n_L=3d/2+6\Delta\)。把 \(g=(m_L H+n_L)^{-1} f\) 代入并用
\(\langle(1-\Pi_\mathcal S)f,\mathcal D_\rho^*(\widetilde h\mathcal D g)\rangle=J_L\langle f,Hg\rangle\)，Cauchy 即得，先取有限谱再逼近。该式可直接作用到整个号表的共同 Gram。

## 3　二维交片对正谱窗不可见

有一项更强的区分。令 \(C\) 是**任意预定**原边集，\(h\) 为格点实函数，在这些边的正起点上一律为一。置
\[
 {\cal C}_s(h)=L^{-4}\sum_x \left(h(x)^2+
                    18s\sum_j|h(x+j)-h(x)|^2\right) .
\]
对只作用在平移不变标量上的任意实谱乘子 \(m\)，若 \(m(0)=0\)，\(|m(\lambda)|^2\le\min(1,s\lambda)\)，则
\[
 \boxed{\qquad
 \|\Pi_C m(H_0)\Pi_\mathscr G\|_{\rm op}^2
 \le \min\{1,\inf_{h=1\ {\rm 于}\ C}{\cal C}_s(h)\}.
 \qquad} \tag{EX7}
\]
这里不要求原边集有空间对称性，也不要求条件期望与谱投影交换。证明取 \(g=m(H_0)\Pi_\mathscr G z\)，\(v=\mathcal D H_0^{-1} g\)，常数根另作零，故 \(\mathcal D_\rho^*v=g,\ \|v\|^2\le s\|z\|^2\)。在 EX1 用 \(h_e=h(x_e)\)，此时\(\Pi_C g=\Pi_C\mathcal D_\rho^*(hv)\)。首项恰为 \(\overline{h^2}\|g\|^2\)。共面起点最多相隔两步，每对平移平均的权差平方至多 \(2\overline{\sum_j|\Delta_j h|^2}\)，每行十八项，得 EX7。可先把 \(g\) 截至有限谱再取极限。

例如 \(C\) 的起点在任意两指定轴的半径 \(w\ge1\) 方管内，其余两轴贯通。给定 \(2w\le R\le L/4\)，用这两轴的最大环距 \(r\) 取
\[
 h(r)=\min(1,\log_+(R/\max(r,w))/\log(R/w)).
\]
用 \(r\ge1\) 的每圈 \(8r\) 个点，以及相邻差不超过 \(1/(r\log(R/w))\)，得
\[
 {\cal C}_s(h)\le C_0\left(
       {R^2\over L^2\log^2(R/w)}
       +{s\over L^2\log(R/w)}\right). \tag{EX8}
\]
均方项可在 \(R/2^{k+1}<r\le R/2^k\) 上按 \(\sum(k+1)^2 4^{-k}\) 求和。多管取各表最大值，右端按管数相加。取 \(R=\lfloor L/4\rfloor,\ w\le L^{1-\epsilon}\)。对固定条数及 \(a>0\) 有
\[
 \sup_C\|\Pi_C\mathbf1_{[a,\infty)}(Z_*H_0)\Pi_\mathscr G\|_{\rm op}^2
                  \le C_\epsilon\left({1\over\log^2 L}
                              +{X\over a\log L}\right)=o(1).
 \tag{EX9}
\]
最后一步用先定物理前缀再取充分细格，亦即本估计要求 \(X=o(\log L)\)。\(C\) 可覆盖四个正交片对交处的所有边和 \(O(\sqrt\beta)\) 邻带。对任意 \(f_z\)，在 EX9 的投影取伴随，有
\[
 \|(1-\Pi_C)f_z\|\ \ge
   \|\mathbf1_{[a,\infty)}(Z_*H_0) f_z\|-o(1)|z|
      \ \ge\ \|u_z\|/\sqrt b-o(1)|z| .
 \tag{EX10}
\]
因 (56)，同一个下端对 \((1-\Pi_C)\Pi_\mathcal S f_z\) 只再损 \(O(X^{-1/2})|z|\)。因此正失配支上，任一使 \(\|u_z\|^2\gtrsim |z|^2\) 的共同 \(\Omega(X)\) 维系数空间，不能压到这类交片。若另外给出同批 \(f_z\) 对另一法向片对 \(\mathcal T\) 也有 (56)，取 \(C=\mathcal S\cap\mathcal T\)。两片去交后的 \((\Pi_\mathcal S-\Pi_C)f_z,(\Pi_\mathcal T-\Pi_C)f_z\) 范数有正下端，差平方为 \(O(1/X)|z|^2\)。于是第一片去交后的像内有 \(\Omega(X)\) 维子空间，投影到第二片去交后的空间时，每个单位方向的投影长度都 \(\ge1-O(1/X)\)。这是**额外同批可见性**的条件推论，换轴后存在另一批号不够。

### 3.1　不选正窗的原标签后验检验

取 \(A=(\mathbf1_{A=j})_j\) 为未除 \(\sqrt{p_j}\) 的一热表，\(\|A\|=1\)，\(m(\lambda)=\sqrt{1-e^{-s\lambda}}\)。由 CF1，
\(\|(1-\Pi_\mathscr G) A\|^2\le C/X\)。把 \(A\) 分成 \((1-\Pi_C)A+\Pi_C A\)，对后者用 EX7 的伴随，得到
\[
 \boxed{\quad
 \sqrt{\Pr_\rho(A(U_s)\ne A(U_0))}
 \ \le\
 \sqrt{1-E_\rho\sum_j\Pr(A=j\mid U_C)^2}
 +\sqrt{\inf_h{\cal C}_s(h)}+C/\sqrt X .
 \quad} \tag{EX11}
\]
左边用原辅助扩散，右边第一项是给定 \(C\) 后两次独立重抽余场的错号率开根。对 EX9 几何，\(s=o(L^2\log L)\) 时第二项为 \(o(1)\)。因此在 \(s=Z_*\) 有正失配时，后验错号率至少 \(p_*-o(1)\)。反向若某一这类原记录给出后验错号趋零，则 \(p_*\to0\)，再由共同输入转极慢支。没有证明这种记录一定存在。
