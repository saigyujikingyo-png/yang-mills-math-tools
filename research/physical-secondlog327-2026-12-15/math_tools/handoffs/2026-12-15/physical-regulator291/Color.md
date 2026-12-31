# 短连通分支的共同标架和联合总变差

承接 [LP1–13](Rods.md)。要处理的真实短表为
\(B_xY_eB_y^{-1}\)，其中 \(B_x\) 先由较高的一层替身到达短分支根，再由较低的一层替身沿短树路取得。这里不能先给定 \(B_C\)，它可读到真实短分支的部分竖接头。本页直接比较在这些标架中读到的全部基本圈，证明 LP1。只用 [Joint A4–8](../physical-tube288/Joint.md) 的格林差分、截断分部和单面矩，以及 [Local L2](../physical-tube288/Local.md)。各次估计均列出维数代价。

### 1　扩张短图，留出每圈的独用原边

在每个短分支 \(C\) 内，保留所有短边及顶点。在时间 \(10jw,\ j=1,\ldots,w\) 处各放一份相同的短图，并对每个顶点在相邻层之间加入一条长度 \(10w\) 的时间段。记这些图的压缩边与顶点计数之和为 \(m\)，则
\[
           m\le CK^3 w,\qquad d_e\le r.
\]
不同图即使计入内部原点，在某个空间坐标也相隔 \(\ge r\)。每张图放在以原层 \(o_C\) 为心、半径 \(R/10\) 的提升盒内。以边的原长度为权作 Kruskal 树，平手时优先取 \(o_C\) 那条竖线上的全部时间段。跨每一层间切口的最小权正是 \(10w\)，故这条竖线确已全部取入。

对每条树外压缩边 \(i\) 留一根正向原边 \(e_i\) 不取，其余原边和所有树段完整放进原图树。按此树从 \(o_C\) 到 \(x\) 的实运输记为 \(T_x\)。以下 \(T_x\) 专指短图及其邻域，不与长管框架混用。令
\[
 W_i=B_C T_x U_{e_i} T_y^{-1} B_C^{-1},\quad e_i=(x,y),\qquad
 X_i=\sqrt{\beta/d_i}\operatorname{Im}W_i .
\]
\(d_i\) 是整条树外压缩边的长度。其基本树圈整数流为 \(J_i\)，只计原图树及独用边，外层 \(B_C\) 不计入。每个这样的圈含一整段独用的 \(d_i\) 根原键，其余圈均不用这一段。基本圈去掉往返公共前缀后，每段长 \(\le d_i\)，总长 \(\le C m d_i\)。按相邻单位步换序可选填充二链
\[
     d^*\sigma_i=J_i,\quad
     \|\sigma_i\|_1\le Cm^2 d_i^2,\qquad
     \operatorname{supp}\sigma_i\subset[-R/10,R/10]^4+o_C.          \tag{LP14}
\]
换序时每轴的有向步相对次序不动，因此不会走出原坐标包络。令实协方差矩阵块为
\[
 M_{ij}=\frac{\langle J_i,G_4J_j\rangle}{\sqrt{d_i d_j}}I_3
 \quad(i,j\text{ 同一分支}),\qquad
 M_{ij}=0\quad(i,j\text{ 不同分支}),
 \quad G_4=(8I-\operatorname{Adj}_{\mathbb Z^4})^{-1}.
\]
则 \(M\ge I/16\)，因为格林 Fourier 乘子下界为 \(1/16\)，独用整段已给归一流的 Gram 矩阵单位下界。若无树外边直接省去这个比较。

两条精确性质是关键。

* **所有 \(B_C\) 均不读任何 \(e_i\)。** 令 \(V_x\) 为从原层点 \(x\) 沿时间升至 \(15w^2\) 的真运输。每条较高替身都有 \(F_e^{(1)}=V_x\widehat F_e V_y^{-1}\)，中间所有键都在 \(15w^2\) 及以上，范数只读 \(\widehat F_e\)。归一后仍按此式分解，零分母选首路也如此。从 \(o\) 到 \(o_C\) 各中间的 \(V\) 完全消去。只剩两个根的竖线，这些竖线在扩张短图覆盖的部分均已入树。
* **真实改框架短表是全部 \(W_i\) 的确定函数。** 在短图上以 \(B_CT_x\) 改写原边，树边为一，其余为 \(W_i\)。在这一表上计算原层的较低替身 \(f^{(0)}\) 及其短树路径积，再左、右乘原层短边。每个内部点的改框架恰好消去，短分支根保留一份 \(B_C\) 及其逆，所得正是 \(B_xY_eB_y^{-1}\)。这个结论对退化圈字和重复读边也成立。

### 2　截断后只需一个有限维分部公式

取光滑 \(0\le\chi\le1\)，为所有原网树上 \(|F^{(1)}|^2\) 以及每个 \(\Re W_i\) 的单变量截断之积。前一组在 \(|F|\le c_0\) 取零，\(|F|\ge2c_0\) 取一。后一组在 \(\Re W_i\le1/2\) 取零，\(\Re W_i\ge3/4\) 取一。LP7–8 与单面弦距矩按面积相加给
\[
             E(1-\chi)\le CK^3w^{-1/3}+CR^5/\beta .               \tag{LP15}
\]
确实每个圈在局部盒可用 \(O(R^2)\) 张面填充，故 \(\|1-W_i\|_p\le C_pR^2/\sqrt\beta\)。外层运输对距离无影响。在 \(\chi\) 的支撑邻域内可只用光滑的归一公式。在退化处相关被积式以零延拓。

用 \(a=(i,c)\) 同时索引圈和单位颜色 \(E_c\)。下证对每个 \(a\)，对任意光滑有界且有界导数的实函数 \(f(X,\mathcal E)\)（远端变量只须可测），都有
\[
 \left|E\chi\left(X_a f-\sum_b M_{ab}\partial_b f\right)\right|
 \le C\|f\|_\infty
    \left[
       m^2(r/R)^{3/2}+\frac{m^4}{\sqrt r}+\frac{R^{19}}{\sqrt\beta}
    \right].                                                      \tag{LP16}
\]
右端不含测试导数的范数。只在原场上求导，不对给定远端的某一固定条件律提出一致性要求。

### 3　把 \(X_a\) 写成 Wilson 作用的导数

围绕 \(o_C\) 取局部坐标。以下一、二链使用正向格胞计数内积，\(d,d^*\) 为格胞外差及其伴随，\(\Delta=d^*d+dd^*\)。令 \(\lambda\) 为固定光滑立方截断，单位盒内取一，二倍盒外取零。取
\[
  v=\lambda(\cdot/R)(G_4*\sigma_i)/\sqrt{d_i},
  \qquad u=d^*v,\qquad \rho=\sigma_i/\sqrt{d_i}-\Delta v .
\]
由 LP14 与 Joint A6 的 \(j\) 阶差分界 \(C_j(1+|x|)^{-2-j}\)，
\[
 \begin{split}
 \|u\|_1&\le CR^6,\quad
 \operatorname{supp}\rho\subset\{R-2\le |x|_\infty\le2R+2\},\\
 \|\nabla^2\rho\|_\infty&\le C m^2d_i^{3/2}/R^6,\qquad
 |u_e|\le C m^2d_i^{3/2}/r^3
       \quad(e\text{ 在其他分支的扩张短图中}).
 \end{split}                                                      \tag{LP17}
\]
末式还需注意 \(\sigma_i\) 的支撑在本分支自身的空间坐标包络，故离其他分支至少 \(r\)。截断导数支撑在距本分支 \(\asymp R\) 的区域。第一式甚至可把 \(R^6\) 换成 \(Cm^2 d_i^{3/2}R\)。

在局部 \(4R\) 盒内，本分支扩张图上的 \(T_x\) 仍用其原图树，其他点用从同一根的任意固定坐标序实路。每条长 \(O(R)\)。对正向边 \(e=(x,y)\) 及正向面 \(p\) 记
\[
 V_e=B_CT_xU_eT_y^{-1}B_C^{-1},\quad
 A_e=\sqrt\beta\operatorname{Im}V_e,\quad
 F_p=\sqrt\beta\operatorname{Im} V_{\partial p}.
\]
每个 \(V_e\) 去掉外层共轭后为长 \(O(R)\) 的局部圈。单面矩和面积给
\(\|1-V_e\|_p\le C_pR^2/\sqrt\beta\)，
\(\|F_p\|_4\le C\)，以及
\(\|F_p-(dA)_p\|_2\le CR^4/\sqrt\beta\)。树上 \(A=0\)，所以有精确的实线性恒等式
\[
 X_i=A(J_i)/\sqrt{d_i}=(dA)(du)+(dA)(\rho).
\]
最后一步用了 \(d^*d u=d^*\Delta v\)。对边界项按 Joint A8 沿每个面自身两轴作矩形前缀分部。前缀自 \(-3R\) 起，权重为两轴混合差分，绝对值和由 LP17 至多 \(C m^2 d_i^{3/2}/R^2\)。每个矩形前缀和是 \(A\) 沿其边界的和。与 \(\sqrt\beta\operatorname{Im}\) 的真实有序边界积相比，二范余项 \(\le CR^6/\sqrt\beta\)，由 \(O(R)\) 个 \(V\) 的弦距和平方得到。主项由 Local L2 至多 \(C\sqrt R\)。从而
\[
          \|(dA)(\rho)\|_2
               \le C m^2(r/R)^{3/2}+CR^{10}/\sqrt\beta .           \tag{LP18}
\]

取原边上的向量场 \(Z_a\)，在每根正边 \(e=(x,y)\) 取沿
\[
          u_e(B_CT_x)^{-1} E_c(B_CT_x)
\]
左乘的微分。支撑在本分支根 \(3R\) 盒内，因而不动远端变量。求 \(Z_a S\) 时只需在当前场把框架冻结，在每张面内代入四个一次插入。正向插入是相应前缀对 \(E_c\) 的共轭，逆读带负号并经过多一根边。前缀与一的差四范 \(\le CR^2/\sqrt\beta\)，乘以该面 \(\|F_p\|_4\)，再以 \(dA\) 换掉 \(F_p\)。用 LP17 的 \(\|u\|_1\) 即得
\[
 \|\chi(\sqrt\beta Z_a S-X_a)\|_2
 \le C m^2(r/R)^{3/2}+CR^{11}/\sqrt\beta .                        \tag{LP19}
\]
符号采用 \(S=\sum_p(1-\Re U_p)\) 和 \(-\Re(E_c W)=\langle E_c,\Im W\rangle\)。

### 4　处理标架导数和不同分支

写 \(\mathcal B_{ab}=\beta^{-1/2}Z_a X_b\)。在截断支撑有
\[
 \begin{split}
 |\operatorname{div}Z_a|+|Z_a\chi|&\le CR^{10},\\
 \|\mathbf1_{\operatorname{supp}\chi}(\mathcal B_{ab}-M_{ab})\|_2
      &\le C m^3/r + C R^{11}/\sqrt\beta,\\
 |\mathcal B_{ab}|+|M_{ab}|+|D\mathcal B_{ab}|&\le CR^{14}.
 \end{split}                                                      \tag{LP20}
\]
末行 \(D\) 为任一单位单键方向。逐项说明这些粗幂。

* 各个较高替身的组成路无重边，每根原键上一、二阶固定方向导数均有界，平均后仍然有界。归一化在截断上只损失固定常数。每个 \(B_C\) 用至多 \(CK^3\) 因子，各单键一、二阶导数分别 \(\le CK^3,CK^6\)。局部 \(T_x\) 的对应上端为 \(CR,CR^2\)，故 \(B_CT_x,W_j\) 对应上端也是 \(CR,CR^2\)。截断因子总数 \(O(m)\)，故 \(|D\chi|\le CR^2\)。结合 \(\|u\|_1\le CR^6\)，给第一、三行。第三行中 \(\sqrt\beta\) 已抵消，\(M\) 用格林核有界和 LP14 之前的路长界即可。
* 记 \(b=(j,k)\)。作用在 \(W_j=B_{C'}W_j^{\rm loc} B_{C'}^{-1}\) 外层 \(B_{C'}\) 上的项是对易子，含一因子 \(W_j-1\)。故除去 \(1/\sqrt{d_j}\) 后二范至多 \(CR^9/\sqrt\beta\)。若 \(j\) 与 \(i\) 属同一分支，在剩余局部树圈中冻结当前框架，所有插入的前缀均在同一图上，树边为一，唯一树外边为 \(W_j\)。各插入的线性颜色项为带方向符号的 \(E_c\)，余项二范 \(\le CR^2/\sqrt\beta\)。主和恰是
\[
  \frac{\langle J_j,u\rangle}{\sqrt{d_j}}\delta_{ck}
       =\frac{\langle J_j,G_4J_i\rangle}
                  {\sqrt{d_jd_i}}\delta_{ck}=M_{ab},
\]
因为截断在图及邻域内全为一。共同树前缀上正逆两次插入也算在内，仅有至多两重。余项乘 \(\|u\|_1\) 满足第二行。
* 不同分支时不比较两套颜色。局部树圈公共前缀对应的变分为对易子，按前述 \(O(R^9/\sqrt\beta)\) 计。去掉公共前缀后只剩长 \(\le C m d_j\) 的圈，逐次插入用 LP17 的 \(u_e\) 上端，合计至多
\[
       C m \sqrt{d_j}\, m^2 d_i^{3/2}/r^3\le C m^3/r.
\]
这正是选取不同分支协方差块为零所付的代价。未要求它们的 \(R\) 邻域互不相交。

按原 Haar 测度对 \(\chi f Z_a\) 作分部。由 LP19–20，得
\[
 \left|E\chi(X_a f-\sum_b\mathcal B_{ab}\partial_b f)\right|
 \le C\|f\|_\infty[m^2(r/R)^{3/2}+R^{11}/\sqrt\beta].
\]
为去掉导数前的残差，在独用原边 \(e_j\) 上取 \(D_{j,k}\) 为沿
\((B_{C'}T_x)^{-1}E_k(B_{C'}T_x)\) 左乘的微分。第 1 节保证其散度恰为零，且仅微分 \(W_j\)，给 \(D_{j,k}W_j=E_kW_j\)。设 \(P(W)\) 为 \(E_k\mapsto\Im(E_kW)\) 的矩阵。在 \(\Re W\ge1/2\) 时其逆及逆的一阶导数有界，因为最小奇异值至少 \(\Re W\)。故
\[
 \partial_{j,k} f
   =\sqrt{d_j/\beta}\sum_l (P(W_j)^{-t})_{kl}\,D_{j,l} f .
\]
将右侧代入 \(\chi(\mathcal B_{ab}-M_{ab})\partial_b f\) 并沿 \(D_{j,l}\) 再分部。作用项用 \(\|\sqrt\beta D_{j,l}S\|_2\le C\)，这仅是六张面的单面矩。其余项用 LP20 和 \(|D\chi|\le CR^2\)。每个 \(b\) 的总上界为
\[
 C\|f\|_\infty\left[
   \sqrt r\left(m^3/r+R^{11}/\sqrt\beta\right)+R^{17}/\sqrt\beta
 \right].
\]
求和得到 LP16。两次分部用到的截断均在原场上，外层 \(B_C\) 不被视为独立币或额外条件。

### 5　从 LP16 到整表总变差

令 \(Z\sim N(0,M)\) 独立于真实 \(\mathcal E\)。取 \(h(X,\mathcal E)\) 有界一，在 \(X\) 上光滑且有界导数。对固定第二参数记
\[
   P_t h(x)=E h(e^{-t}x+\sqrt{1-e^{-2t}}Z),\qquad
   g(x)=-\int_0^\infty[P_t h(x)-E h(Z)]\,dt .
\]
直接求导得 \(\operatorname{Tr}M\nabla^2g-x\cdot\nabla g=h-Eh(Z)\)。高斯分部及 \(M\ge I/16\) 给每个分量
\[
       \|\partial_a g\|_\infty
        \le 4\int_0^\infty e^{-t}(1-e^{-2t})^{-1/2}\,dt\le 2\pi.
\]
用 LP16 于 \(f=\partial_a g\) 并对 \(a\) 相加。此时只剩有界测试之差，才撤去 \(\chi\)，故 LP15 的例外无需乘高斯微分代价。对有限格紧群远端变量，连续函数先在欧氏参数光滑逼近，再用有限测度正则性取总变差，任意远端函数由数据处理得到。于是
\[
 d_{\rm TV}(P_{X,\mathcal E},P_Z\otimes P_{\mathcal E})
 \le C\left[
 K^3w^{-1/3}+m^3(r/R)^{3/2}
      +m^5/\sqrt r+ R^{20}/\sqrt\beta
 \right].                                                        \tag{LP21}
\]
用 \(Z_i\) 乘 \(\sqrt{d_i/\beta}\) 作虚部，实部取非负平方根，虚部长超过一时返回一。此群表经第 1 节的精确短路运算给 \(\nu\) 的短边部分。真实 \(X\) 用相同反解仅在 LP15 已计的例外上可能不同。故 LP21 也控制整张改框架短表。特别是这里不对零流圈、依赖圈字或共用原边假设非退化密度。

把 LP21 与 [LP13](Rods.md) 的长表、独立点规及超长间隔的独立 Haar 合并。因 \(m\le CK^3w,\ r=w^{14},R=w^{18},\ \sqrt\beta\ge w^{384}\)，所得总误差 \(\le CK^6w^{-1/12}\)。按原路径拼回任意一开始指定的 \(Y\) 即为 LP1。

