# 从有限个实迹恢复局部标架

本页和 [SCALAR](SCALAR.md)、[BRANCH](BRANCH.md) 把 [MAGNETIC](MAGNETIC.md) 的矩阵源改成真规变不变的实标量环源。设原闭矩阵群 \(G\subset U(r)\) 具有非阿贝尔实单李代数，\(H=G^\circ\)，仍用原表示。记
\[
 \ell(g)=\Re\operatorname{Tr}(g)/r,\quad
 \langle a,b\rangle=\Re\operatorname{Tr}(a^*b)/r,\quad
 \mathcal B=\operatorname{span}_{\mathbb R} H\subset M_r(\mathbb C).
\]
距离和范数沿用这个实内积。特别 \(\langle a,b\rangle=\ell(a^{-1}b)\) 对群元成立。\(\mathcal B\) 是有限维实代数，包含单位且对星运算封闭，未假设表示不可约。对 \(g\in G\) 写 \(C(g)a=gag^{-1}\) 在 \(\mathcal B\) 上的作用。

## 1　连续不确定性只有局部规变

令 \(\mathcal N\subset O(\mathcal B)\) 为保持乘法且把 \(H\) 映到自身的全部正交变换。它是紧李群。其元素在 \(H\) 上是群自同构。\(C(G)\subset\mathcal N\)，\(C(H)\) 是正规子群，且
\[
       [\mathcal N:C(H)]<\infty,\qquad
       C_*=\ker(C:G\longrightarrow\mathcal N)\text{ 有限}.      \tag{43}
\]
后一条因为中心化 \(H\) 的李代数是单李代数的中心，故为零。对前一条，任一单参数自同构在李代数上给导子 \(D\)。紧单李代数的 Killing 型非退化，用与 \({\rm ad}\,Y\) 的迹配对取 \(Z\) 使 \(D'=D-{\rm ad}\,Z\) 与所有 \({\rm ad}\,Y\) 正交。于是
\[
 0=\operatorname{Tr}(D'{\rm ad}[Y,W])
   =\operatorname{Tr}([D',{\rm ad}\,Y]{\rm ad}\,W)
   =\operatorname{Tr}({\rm ad}(D'Y){\rm ad}\,W),
\]
可知 \(D'=0\)。连通 \(H\) 由指数生成，单参数自同构是内自同构，它在 \(H\) 上的值决定整个 \(\mathcal B\) 上的值。故 \(\mathcal N^\circ=C(H)\)，紧性给有限指数。另有
\[
   \min_{z\in C_*}\|g-hz\|\le C_G\|C(g)-C(h)\|.                   \tag{44}
\]
确实微分单射，在单位附近有此下端，其余点约化到 \(C_*\) 的邻域或由紧性比较。若 \(G\) 连通，\(C_*=Z(G)\)。一般 \(C_*\) 未必在 \(G\) 的中心。

## 2　正交变换的稳定性

存在有限多个实多项式 \(P_j:\mathcal B\to\mathbb R\) 在 \(H\) 上为零，使任一 \(L\in O(\mathcal B)\) 满足
\[
 {\rm dist}(L,\mathcal N)\le C_G\left[
  \max_{\|a\|,\|b\|\le1}\|L(ab)-(La)(Lb)\|
       +\max_{j,h\in H}|P_j(Lh)|\right].                         \tag{45}
\]

先令 \(P_j\) 在各点的梯度张成 \(H\) 的法空间。具体地，对单位处的每个法向量 \(v\)，在 \(H\) 的管状邻域中以最近点 \(h\) 定义
\(\langle hv,x-h\rangle\)，乘上在 \(H\) 附近为一的光滑距离截断并向外延零。这个函数对左乘 \(H\) 不变，单位处梯度为 \(v\)。在包含单位球的盒内以实多项式一致逼近函数及其一阶导数，再按左乘 \(H\) 作 Haar 平均并减单位值。这样的逼近可用逐变量 Bernstein 多项式，一阶导数是网格差商的同类平均，由一阶导数的一致连续性收敛。平均后仍为多项式，单位处梯度可任意逼近 \(v\)。对法向基各取一份，左不变性使任一点梯度都张成所需法空间。

这些多项式已给 \(\mathcal N\) 附近的 (45)。若不然，取最近的 \(N_i\in\mathcal N\)，令 \(L_i'=L_iN_i^{-1}\to I,\ \delta_i=\|L_i'-I\|>0\)。右侧括号对该右乘不变，可假设为 \(o(\delta_i)\)。抽取 \((L_i'-I)/\delta_i\to B\)，则 \(B\) 反对称，乘法项给 \(B(ab)=(Ba)b+a(Bb)\)，法向梯度给每个 \(Bh\) 在 \(h\) 处切于 \(H\)。线性流 \(\exp(tB)\) 因此保持乘法且保持 \(H\)，由流的唯一性即得。于是 \(\exp(\delta_iB)N_i\) 距 \(L_i\) 为 \(o(\delta_i)\)，矛盾。

对离开这个邻域的紧集，若乘法缺陷为零而 \(L\notin\mathcal N\)，则某个 \(Lh\notin H\)。这里 \(LH\subset H\) 自动给相等，例如紧度量空间到自身的保距映射总满射。用距 \(H\) 的函数作同样的零阶多项式逼近与左平均再减单位值，得到一个在 \(Lh\) 非零且在 \(H\) 为零的多项式。按紧性补有限份即得 (45)。

## 3　有限组环迹的定量恢复

取 \(d\ge1\) 足以包括 (45) 的全部次数，\(\mathcal P\) 是次数至多 \(d\) 的实多项式在 \(H\) 上的限制空间。固定一组基 \(q_1,\ldots,q_h\)。对 \(a_1,\ldots,a_h\in H\) 写
\[
          \delta(a)=|\det(q_j(a_i))_{1\le i,j\le h}|.
\]
若 \(\delta(a)\ge\tau,\ 0<\tau\le1\)，则任一 \(q\in\mathcal P\) 满足
\[
 \|q\|_{\infty,H}\le C_G\tau^{-1}\max_i|q(a_i)|.
\]
这是余子式公式。对所有实线性函数应用即知单位球中每个 \(x\in\mathcal B\) 都可写为 \(x=\sum_i c_i a_i,\ \sum_i|c_i|\le C_G/\tau\)，因为 \(H\) 张成 \(\mathcal B\)。

再给 \(b_1,\ldots,b_h\in H\)，两组的下列实迹逐个相差至多 \(\epsilon\le\tau^4\)，
\[
   \ell(a_i^{-1}a_j),\qquad \ell(a_i^{-1}a_j a_k)
                           \qquad(1\le i,j,k\le h).
\]
则存在 \(\nu\in\mathcal N\) 使
\[
                \max_i\|b_i-\nu a_i\|
                             \le C_G\tau^{-3}\sqrt\epsilon .       \tag{46}
\]
证明令 \(A,B\) 以这两组向量为列，\(A^+\) 是 \(A\) 的最小范数右逆。由前段 \(\|A^+\|\le C_G/\tau\)。\(A^*A,B^*B\) 相差 \(O_G(\epsilon)\)，所以
\[
 \|(BA^+)^*(BA^+)-I\|\le C_G\tau^{-2}\epsilon,\qquad
              \|B(I-A^+A)\|\le C_G\sqrt\epsilon .
\]
极分解或奇异值分解给一正交 \(L\)，满足
\(\max_i\|La_i-b_i\|\le C_G(\sqrt\epsilon+\tau^{-2}\epsilon)\le C'_G\sqrt\epsilon\)。三重实迹使
\(|\langle La_i,L(a_j a_k)-(La_j)(La_k)\rangle|\le C_G\sqrt\epsilon\)。
三次用单位球展开，得到 (45) 的第一项至多 \(C_G\tau^{-3}\sqrt\epsilon\)。对 \(q=P_j\circ L\) 用插值，第二项至多 \(C_G\tau^{-1}\sqrt\epsilon\)。由 (45) 得 (46)。

两条附带估计以后反复用到，均假设相应实迹误差至多 \(\epsilon\)。

* 若已知某个 \(p\in H\) 与 \(p'\in G\) 对各 \(a_i,b_i\) 的配对 \(\ell(a_i^{-1}p),\ell(b_i^{-1}p')\) 接近，则
\[
                   \|p'-\nu p\|\le C_G\tau^{-2}\epsilon^{1/4}.   \tag{47}
\]
  由单位球展开将 \(p\) 写成 \(a_i\) 线性组合，得 \(\langle\nu p,p'\rangle\ge1-C_G\tau^{-4}\sqrt\epsilon\)。双方都是单位向量。此处允许 \(p'\) 在 \(H\) 外，因而不需要预先知道第二组的分支。
* 若在另一个顶点还有一套 \(\widetilde a,\widetilde b,\widetilde\nu\)，允许与本顶点相同，且 \(g,g'\in G\) 给出的
\(\ell(a_i^{-1}g\widetilde a_jg^{-1})\) 与
\(\ell(b_i^{-1}g'\widetilde b_j(g')^{-1})\) 接近，则
\[
       \|C(g')-\nu C(g)\widetilde\nu^{-1}\|
                              \le C_G\tau^{-5}\sqrt\epsilon .     \tag{48}
\]
  将这组矩阵元先用 (46) 替换，再对两端各用一次单位球展开即可。

## 4　标架退化的概率直接按原 Wilson 律计算

存在 \(\alpha>0,\ K<\infty\) 使
\[
       {\rm Haar}_{H^h}\{\delta(a)<\tau\}\le K\tau^\alpha .
                                                                    \tag{49}
\]
行列式在紧连通实解析流形 \(H^h\) 上实解析，且不是恒零，因为各点评价张成 \(\mathcal P^*\)。零点处有某个方向的某个有限阶导数非零，否则实解析性与连通性给恒零。取有限个小坐标盒，在每个盒中固定阶 \(s\ge1\) 的单方向导数绝对值有正下端。沿该方向长度为 \(m\) 的小值集可选 \(s+1\) 个间距至少 \(m/(2s+2)\) 的点。由插值余项或反复中值定理，导数下端迫使 \(m^s\le C\tau\)。再用 Fubini 和坐标密度的有界性。远离这些盒的小值集在充分小 \(\tau\) 时为空。连通性只在 \(H\) 上使用。

在普通空间片上，从某根 \(x\) 沿第一轴出发，将 \(x+i e_1\) 的 \(23\) 空间面矩阵沿该线搬回 \(x\)，记 \(u_i(x)\)。可以选任意固定个互异 \(i\)，空间周期充分长即可。每个面有一根只被自身使用的第二轴边。条件于**全四维格**其余原边及这些待抽边的分支，待抽边律相对独立分支 Haar 的密度至多 \(e^{12\beta m}\)，其中 \(m\) 是待抽边数。因为每根边只碰六张面，各面价在 \([0,2]\)。对给定其余边，\(u_i(x)\) 仅对自己的待抽边作左右平移，故同一估计可用于这些 \(u_i\)。

若 \(G\) 连通，取 \(h\) 个 \(u_i\) 即得坏概率 \(\le K e^{12\beta h}\tau^\alpha\)。一般取 \(m_0=|G/H|^2 h+1\) 个 \(u_i\)。对其中任一组 \(h+1\) 个同分支的 \(u_{i_0},\ldots,u_{i_h}\)，令 \(a_j=u_{i_j}u_{i_0}^{-1}\in H\)。在分支 Haar 下它们独立服从 \(H\) 的 Haar，故坏概率仍由 \(C_G e^{12\beta m_0}\tau^\alpha\) 上控，包括有限种选组的并集。

以下按 [ELECTRIC (1)](ELECTRIC.md) 取 \(n\ge3,\ L=n^6,\ V=L^3,\ k=n^5\)，并限定 \(\beta\le C_0\log n\)。十月历史的每个固定 \(t>0\) 在足够细的格上有此上端，\(C_0\) 可取固定群常数。选仅依赖这些常数的正整数 \(A\) 足够大，再取
\[
      \tau=n^{-A},\qquad E=40A+100,\qquad
             \epsilon=n^{-E},\qquad S=n^{2E+100}.                 \tag{50}
\]
对原短圆的一片，取至多 \(V=n^{18}\) 个根，坏概率之和可取 \(\le C_G n^{-30}\)。不要求不同根之间独立。使用 \(S\) 的原因是当测量的标量数不超过 \(C_G V^2\) 时，(7) 的高斯误差给
\[
 \Pr\{\max_e |f_e(X)-\xi_e/S|>\epsilon/2\}
      \le4C_G V^2/(S\epsilon^2)\le C_G' n^{-64}.
\]
参数只作存在性估计，不主张此多项式次数对实际计算很小。
