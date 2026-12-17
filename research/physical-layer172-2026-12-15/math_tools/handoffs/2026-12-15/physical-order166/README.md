# 第 166 轮　四向生成元的交叉抵消、单层重抽与原平台容量

2026-12-17，式号 OD。本稿把标量上的两类检验分开。第一类用于**全部近零根**，包括 [SU30](../physical-screen165/README.md) 中比费用窗低得多的根。第二类以该稿的共同热时间和 [BA32、54–58](../physical-balance165/README.md) 为输入，保留原标量，给出四向生成元之间的常数及对真实更新的下端。§9 再回到原硬片号，比较中途插入一份更新和重复插入的首末失配，并给出同一批硬号上的变分结论。

## 1　范围和主要结果

基本 \(SU(2)=S^3\)，四维各向同性单面 Wilson，正边的概率 Haar 乘积，反向读逆。用单位球度量和 \(\dot U_e=v_e U_e\)。令
\[
 S=\sum_p(1-\operatorname{Re}P_p),\qquad
 d\rho=Z^{-1}e^{-\beta S}\,dU,\qquad B=\nabla^2 S,\qquad
 {\cal D}=\beta^{-1/2}\nabla .
\]
这里 \(\operatorname{Re}\) 是基本表示半迹，每个面只计一次。配置微分的星号均取原律伴随。\(P_i\) 表示只留第 \(i\) 向边的**平行**正交投影，\(a\in\mathbb R^4\) 给
\[
 P_a=\sum_i a_i P_i,\quad L_a={\cal D}^*P_a{\cal D},\quad
 L_i={\cal D}^*P_i{\cal D},\quad H_0=\sum_i L_i,\quad
 H_1={\cal D}^*{\cal D}+B+2/\beta .
 \tag{OD1}
\]
\(H_0,L_i,L_a\) 作用于标量，\(H_1\) 作用于一形式。\({\cal D}^*{\cal D}\) 在张量上取粗 Laplace。\(D_i\) 留给 BA2 的协变格差分。范数默认按全部自由指标、真格点、原律和任意实列求总平方。整格周长为 \(L\)。

对原边集 \(D\)，写 \(L_D\) 为只动 \(D\) 的同单位扩散生成元，记
\[
 {\cal E}_{D,s}(f)=\langle f,(I-e^{-sL_D})f\rangle,\qquad
 {\cal E}_{D,\infty}(f)=\|(I-E_\rho[\,\cdot\mid U_{D^c}]) f\|^2 .
 \tag{OD2}
\]
它们都是一次原平衡首末差的均方的一半。后一式给定全部其余边后作真条件重抽。给定外部的内纤维紧、连通、密度光滑正，故长时极限恰为此式。\(D\) 为全部第 \(i\) 向边时下标简写为 \(i\)。

**不筛场、不筛相的有限格下端。** 存在绝对 \(c>0,\beta_0\)，对 \(L\ge6,\ \beta\ge\beta_0\) 及每个 \(i\)，
\[
 \boxed{\quad
 {\cal E}_{i,1}(f)+\|H_0 f\|^2\ \ge\ \frac{c}{\beta}
                           \langle f,H_0 f\rangle .
 \quad}                                                          \tag{OD3}
\]
尤其在 \(H_0\le c/(2\beta)\) 的任意线性组合上，**每个轴**单独的一次单位时间运动都至少读到总 Dirichlet 费用的 \(c/(2\beta)\)。没有给标量的非零根加下端。§3 用一张电面上两根时间边的混合导数证明。§4 给出真片标签的二阶时差与只读空间边的变分根推论。

**完整热浴与平台。** §9.6–9.7 也只需上述有限格条件，无需 SU 的共同截断或普通 S1 的无界支。按任意预定次序作 \(n\ge1\) 轮完整扫描，每轮每条原边真条件重抽一至 \(l\) 次。对任意离散报告，OD52 给首末失配与同一原场上 \(n\) 单位 \(H_0\) 扩散的两侧常数比较，常数只依赖 \(l\)。OD56 给两块指定平台在这些观察时刻之间的真实容量比较，包含非可逆扫描。OD57 还比较任意多次观察中至少一次改变初号的概率，允许各段另选次序。各边单位速率的连续热浴也有这些结果，OD51 把固定小谱窗内的全部变分根与 \(H_0\) 的根相比较，不付加性误差。

**有局部平坦输入的加强。** 取 §5 的 \(w={\cal D} f,\ \|w\|=1\)，即 SU25 的未截梯度或其同型正交列族。令 \(M_i=\|P_i w\|^2,\ \sum M_i=1\)，取 BA5 的 \(g_4\)，定义
\[
 A_*=8g_4-1,\qquad B_*=(g_4+\pi^{-2})/6,\qquad
 q_i(a)=A_*\sum_{j\ne i}(a_i-a_j)^2+
           B_*\sum_{\substack{j<k\\j,k\ne i}}(a_j-a_k)^2 .
\]
对每个 \(|a|\le1\) 同时有
\[
 \boxed{\quad
 \beta\left\|\sum_i a_i L_i f\right\|^2
 \ \ge\ \sum_i M_i q_i(a)-o(1),\qquad
 \beta\left\|\sum_i L_i f\right\|^2=o(1).
 \quad}                                                          \tag{OD4}
\]
\(A_*\simeq0.23947,\ B_*\simeq0.04271\)。第一式右端主项至少为
\((A_*+3B_*)\sum_i(a_i-\bar a)^2\)，其中 \(\bar a=\sum_i a_i/4\)。所以四向只能沿总和这一维实现小残差。取一根时间轴 \(i\)，三组空间边合计记为 \(S_i\)，有
\[
 \begin{split}
 \beta\|L_i f\|^2&\ge A_*+2B_*+2(A_*-B_*)M_i-o(1),\\
 -\beta\langle L_i f,L_{S_i} f\rangle
   &\ge A_*+2B_*+2(A_*-B_*)M_i-o(1).
 \end{split}                                                     \tag{OD5}
\]
第二式用二者范数的三角不等式及总和的平方，容许单项发散。OD4 核查的是积分后的**标量生成元**。局部三阶变分里的有序括号、伴随搬运和联络均保留在 BA18 的 \(\dot K\) 中。

**一片上的真运动。** 给一个非空真轴子集 \(J\subsetneq\{1,2,3,4\}\)，在一张厚度 \(d\) 的片内取起点在片内、方向属于 \(J\) 的全部正边，记为 \(D\)。片法向任意选定。在超立方形窗口内也可限制 \(j=1,2,3,4\) 根坐标各占 \(d\) 格，其余绕满。令
\[
 N_*=\lfloor\beta^{1/128}\rfloor,\qquad
 R=\min(s,d^2,N_*),\qquad
 \Lambda(R)=R[1+\log(N_*/\max(1,R))].
\]
取 \(s>0\) 或 \(\infty\)，\(1\le d\le L\)，§5 的方向满足
\[
 \boxed{\qquad
 {\cal E}_{D,s}(f)\ \ge\ c_0(d/L)^j\,\Lambda(R)/\beta .
 \qquad}                                                         \tag{OD6}
\]
若只限一根坐标且它恰为 \(J\) 中**唯一**一轴，\(R\) 可改为 \(\min(s,N_*)\)。因此一整层时间键的真条件重抽有 \(c_0N_*/(\beta L)\) 下端，同层三向空间边合计的重抽有 \(c_0(1+\log N_*)/(\beta L)\) 下端。这些是未截标量 \(f\) 在 \(\|{\cal D}f\|=1\) 下的用量。原硬片号只读空间边，在时间键重抽中严格不变。

**原硬号的实际首末事件。** 记 \(Z_*=XL^2\)。若在某固定倍 \(Z_*\) 的原辅助时间上 SU29 的硬号失配有正下端，OD44–48 给出三项后果。

* 在前后两段等长、各为固定倍 \(Z_*\) 的原扩散之间，均匀选一层时间键重抽，真实失配至少增加 \(cN_*/(\beta L Z_*)\)。
* 若各时间层按单位速率重抽，或每一片的三向空间边按单位速率重抽，在均值为固定倍 \(Z_*\) 的独立指数时长上，真实失配至少增加 \(c\log\beta/\beta\)。
* 有同一批 \(\Omega(X)\) 维的归一化硬号系数。若以平方偏差加上固定倍 \(Z_*\) 的原 Dirichlet 型去逼近它们，每个单位方向一旦限制为只读空间边，最优值至少提高 \(c\log\beta/\beta\)。四个选定时间轴都适用。

OD49–50 另给固定总时长的比较。在预先选定的中央短时段加开逐层真重抽钟，可使失配至少增加 \(c(\log\beta/\beta)^2\)。对逐边真热浴选择相应的中央时段，该下端为 \(c(\log\beta/\beta)^{3/2}\)。若以相同概率选逐层时间键或逐片空间边，再在中央固定比例时段内只开所选的一类钟，OD58 给平均增量固定正下端。这几项也以原辅助时间上已有正概率失配为前提。

物理应用保留[原史提取](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1 无界子列](../physical-spectra116/RECORDS.md)、[CF1–3](../physical-clock160/README.md)、[SV1–2](../physical-survival164/README.md) 和 SU 的上游条件。\(u=2^nu_0\)，在空间 \(u(4,8,32)\) 读完整 Gauss 热迹的 \(X=K_n(1)^2/K_n(2)\to\infty\)，工作圆四边 \(La_{\rm lat}=16u\)，\(\log(XL)=O(\beta),\ \beta=O(\log L)\)。先固定有限物理前缀、形状、实际整数步和精度，在同一提取中取充分晚外盒及其各自充分细的相容格，最后增长物理层。指定支撑相、共同四体积减法、重数、首根一份、全部电通量和平移标记都沿用。辅助时间不作物理时间解释。

## 2　两个可重复使用的微分事实

以下界的常数只许依赖固定的张量阶数。令
\[
 \|T\|_{(r)}=\sum_{h=0}^r\|{\cal D}^hT\|.
\]
在任一指定槽取加权散度时
\[
 \|{\cal D}^* T\|_{(r)}\le C_r\|T\|_{(r+1)} .                     \tag{OD7}
\]
为见常数与球数无关，在正规架把 \({\cal D}_j\) 和收缩槽的 \({\cal D}_i^*\) 交换，得到
\[
 {\cal D}_j\sum_i{\cal D}_i^*T_{i\ldots}
  =\sum_i{\cal D}_i^*{\cal D}_jT_{i\ldots}
     +\sum_i B_{ji}T_{i\ldots}+\beta^{-1}({\rm Rm}*T)_{j\ldots}.
 \tag{OD8}
\]
最后一项是固定有限个积球曲率收缩。非零的相关指标全在同一个三球，算子范数有一致上端。\(B\) 及它的任意固定阶协变导数作为这里的**有槽矩阵**都有界。对一个输出边，非零项都在经过该边的六张面内，各输入边也只有有界重叠。额外每份缩放导数付 \(\beta^{-1/2}\)。一次分部用 OD8 给
\(\|{\cal D}^* T\|^2\le \|{\cal D}T\|^2+C\|T\|^2\)，再逐次用 OD8 得 OD7。不会从自由场指标上取一份无约束的迹。

若 \(b\) 在 \(H_1\) 的 \([0,1]\) 谱窗或 \(b=e^{-H_1}v\)，则
\[
 \|b\|_{(r)}\le C_r\|b\|\quad(\text{谱窗}),\qquad
 \|b\|_{(r)}\le C_r\|v\|\quad(\text{平滑}).
 \tag{OD9}
\]
更细地，在平滑情形若
\(\|v\|\le C,\ \|{\cal D} b\|+\sqrt{\mathfrak h(v)}\le C\delta,\ \delta\ge\beta^{-1/2}\)，则 \(\|{\cal D}^h b\|\le C_h\delta\) 对每个固定 \(h\ge1\) 成立。证法是用 \(H_1 b={\cal D}^*{\cal D} b+(B+2/\beta)b\)，作 \(k\) 次缩放微分后与 \({\cal D}^k b\) 配对。最高项为 \(\|{\cal D}^{k+1}b\|^2\)。OD8 及两次普通导数交换给
\[
 \|{\cal D}^{k+1}b\|^2
 \le \|{\cal D}^k b\|\left(\|{\cal D}^k H_1 b\|+
 C_k\|{\cal D}^k b\|+C_k\beta^{-1/2}\|b\|_{(k-1)}\right)
 \qquad(k\ge1).
\]
交换中的积球曲率平行，带力的同球项含 \(\beta^{-1/2}\nabla S\) 乘低阶张量，力逐边至多六。先对 \(b,H_1b,H_1^2b,\ldots\) 用同一归纳，谱定理预给所需有限阶的零次范数。这证明 OD9。平滑时所有带至少一个 \(H_1\) 的项在任一固定阶上还可用 \(C_k\sqrt{\mathfrak h(v)}\) 控制，先分出半个热时间即可。于是上式也给更细的界。

对光滑 \(f\)，令 \(w={\cal D}f,\ H=\nabla w=H^\top\)。对 \(|a|\le C\) 有
\[
 \begin{split}
 \beta^{-1/2}\nabla^2 L_a f={}&
 {\cal D}^*P_a{\cal D}H + B P_a H + H P_a B+
                   {\cal B}(P_a w)+E_a,\\
 {\cal B}(v)_{\cdot j}={}&(\nabla_j B)v,\qquad
 \|E_a\|\le C\big(\beta^{-1}\|H\|+
                 \|(|d_eS|\,|w_e|)_e\|\big).
 \end{split}                                                     \tag{OD10}
\]
粗 Laplace 中 \(P_a\) 作用于求导槽。由 OD8 或直接交换一次标量导数，
\[
 \beta^{-1/2}\nabla L_a f
       ={\cal D}^* P_a {\cal D} w+(B+2/\beta)P_a w .
\]
再作一次未缩放导数，漂移的导数给 \(H P_a B\)，原势乘法项给 \(B P_a H+{\cal B}(P_a w)\)。无权粗 Laplace 的交换只余同球 Ricci 和曲率乘 \(H/\beta\)，漂移交换的曲率只在同边有贡献。这里利用了权在每根边的三个色上相等。只要 \(\|w\|_{(1)}\le C\)，OD10 的余项为 \(O(\beta^{-1/2})\)。确实沿一根给定边的力分量作原律分部，再按边求和及 Cauchy，得到
\[
 \sum_e E_\rho |d_e S|^2|w_e|^2
 \le C\big(\beta^{-1}\|w\|^2+\beta^{-2}\|\nabla w\|^2\big) .
\]
同一证明用于固定偏移，见 BA8。整个 OD10 不需规不变性。

## 3　两根时间边强制每个轴上的更新有代价

反设 OD3 没有统一常数。沿 \(\beta\to\infty\) 选 \(\|w\|=1\)，且
\[
 \sqrt\beta\,\|H_0 f\|+\sqrt{\beta{\cal E}_{i,1}(f)}\longrightarrow0 .
 \tag{OD11}
\]
可先把 \(f\) 截在 \(H_0\le1\)。所删标量的平方范数及能量均至多 \(\|H_0 f\|^2\)，OD11 由正收缩的平方根三角仍成立，再归一即可。于是 \(w\) 在相应一形式谱窗，OD9 适用。由交织，
\(\mathfrak h(w)=\|H_0f\|^2,\ \|H_1w\|\le\|H_0f\|\)，且 \(\|\nabla H_1w\|\le C\sqrt\beta\|H_1w\|=o(1)\)。
现在将轴 \(i\) 记为时间，时间边集记 \(T\)，全部其余边记 \(S_i\)。

若 \(Z\) 只在时间边上有分量，则
\[
 |\langle w,Z\rangle|^2
 \le {\cal E}_{i,1}(f)\big(\|{\cal D}^* Z\|^2+\|Z\|^2\big).
 \tag{OD12}
\]
因为 \((1-e^{-x})^{-1}\le1+x^{-1}\) 对 \(x>0\)，而
\(\|L_i^{-1/2}{\cal D}^* Z\|\le\|Z\|\) 按型对偶成立，核上取零。先取 \(Z=P_iw\)，OD7、9 给 \(\|P_i w\|=o(1)\)。再取双指标矩阵 \(M\)，要求 \(\|M\|_{(2)}\le C\)，每项至少一端是时间边。按两端拆开，用 \(H=H^\top\) 把求导放在另一端，OD7、12 得
\[
                   |\langle H,M\rangle|=o(1) .                   \tag{OD13}
\]
这一步支付的是 \(\sqrt\beta\) 乘 OD12 的平方根。不能只由 \(\|P_iw\|=o(1)\) 断言该方向的导数小。

在每张电面取互相平行的两根时间边 \(e,g\)，以该面底层正向空间边的起点决定先后。只保留这些有序 \((e,g)\) 块，令
\[
       C_{eg}=\big[{\cal B}((1-P_i)w)\big]_{eg},
       \qquad\text{其余块为零}.
\]
周期至少六，一对这样的时间边只读一张面。由 OD9、局部有限重叠，\(\|C\|_{(4)}\le C_0\)。把 OD10 的 \(P_a=I\) 版本与 \(C\) 配对，左侧为 \(o(1)\)，因 \(\beta^{-1/2}\nabla^2 H_0 f=\nabla H_1 w\)。粗 Laplace 移到 \(C\) 后仍只在两端时间边，OD7 给二阶上界。\(BC,CB\) 各保留一端时间边，故三项都由 OD13 消失。剩余 \({\cal B}(P_iw)\) 的范数趋零。由此
\[
                            \|C\|^2=o(1).                         \tag{OD14}
\]

**逐电面核对。** 写面为 \(P=a_0 s b_0^{-1} r^{-1}=c+F\)。\(r,s\) 是两根时间边，\(a_0,b_0\) 是底面和顶面空间边。速度 \(z=w_{a_0}\)，\(y=\operatorname{Ad}_r w_{b_0}\)。在四元数 \(\mathbb R^4\) 内将 \(r\) 等距送到 \(1\)，将 \(s\) 先经 \(s\mapsto a_0 s b_0^{-1}\) 再右乘 \(r^{-1}\) 送到 \(P\)。因两个求导槽和空间速度在不同球上，\(C_{eg}\) 的范数恰是
\[
 \begin{split}
 |C_{eg}|^2
  &=\|\Pi_{1^\perp}(L_z-R_y)\Pi_{P^\perp}\|_{\rm HS}^2\\
  &= |d|^2+2|b|^2-|c d+b\times F|^2\\
  &\ge \tfrac13\big(|b|^2+|F|^2|d|^2\big),
       \qquad d=z-y,\quad b=z+y .                                \tag{OD15}
 \end{split}
\]
\(L_z,R_y\) 此处只指四元数左右乘法。实部的一阶变分是这两种乘法之差，下面三行矩阵为 \((d,\ [b]_\times)\)。去掉单位输入 \(P\) 后即得第二行。下界可丢掉平行于 \(F\) 的有利项，用两个实数 \(|F||d|,|b|\) 上的矩阵，主对角 \(1,1+c^2\)，非对角 \(-|c|\)，行列式一，迹至多三。特别在平坦面处保留 \(2|z+y|^2\)。这笔钱来自非交换乘法。

由 OD14–15，按全体电面及原律求和，\(\sum E|z+y|^2+\sum E|F|^2(|z|^2+|y|^2)=o(1)\)。还须排除负中心附近。用 [PF22–23](../physical-force163/README.md) 的半迹 \(\le-99/100\) 项，将 \(w\) 先投到 \(H_1\le\tau\)，\(\tau>0\) 为该处的小常数。窗外平方质量至多 \(\mathfrak h(w)/\tau=o(1)\)。故在上个和式中可把 \(|F|^2\) 换成 \(1-c\)，其余场用 \(1-c=|F|^2/(1+c)\)。这一步不需给根律加普通概率上确界。

按电面保留两根空间边在 \(B\) 中的交叉项，符号为
\[
         \langle z,B_{a_0 b_0} w_{b_0}\rangle
               =\operatorname{Re}(z P y)=-z\cdot(c y+F\times y).
\]
其和在原律下等于 \(\sum E|z|^2+o(1)=1+o(1)\)。把空间边按时间片切成 \(S_{i,t}\)。用 \(w_D\) 表示只留 \(D\) 的分量。每个 \(\mathfrak h(w_{S_{i,t}})\) 和 \(\mathfrak h(w_T)\) 都非负，任意不同片的导数项正交。空间片之间的交叉恰好只有上面这批电面，空间与时间的交叉至多 \(48\|w_T\|\)，见 PF3。于是
\[
 \mathfrak h(w)\ge \mathfrak h(w_T)+\sum_t\mathfrak h(w_{S_{i,t}})
                               +2-o(1)\ge 2-o(1),
\]
与 OD11 矛盾。OD3 得证。没有把每张面先作逐场非负估计。

## 4　对近零标量空间和两次实际读数的限制

取 \(\tau=c/(2\beta)\)，把 \(H_0\) 的 \([0,\tau]\) 投影记作 \(\Pi\)。\(f=f_-+f_+\) 按此窗分解。由 OD3，
\({\cal E}_{i,1}(f_-)\ge\tau\langle f_-,H_0f_-\rangle\)。
若 \(f\) 完全不读时间边，\({\cal E}_{i,1}(f_+)={\cal E}_{i,1}(f_-)\)，而 \(1-e^{-L_i}\preceq H_0\)。因此
\[
 \langle f_+,H_0 f_+\rangle
       \ge \tau\langle f_-,H_0 f_-\rangle .
 \tag{OD16}
\]
这里可让 \(f\) 只读指定的一片或两片。若 \(f\) 仅属 \(L^2\)，相同论证用 \(\|f_+\|^2\) 作左端亦成立。这给出原标量高窗上不可删的余量。

在点规及整格平移不变、与常数正交的扇区取 \(H_0\) 变分根 \(\lambda_j\)。再限制标量不读时间边，取相同型的变分根 \(\mu_j\)，没有足够维时按无穷计。若改在全部标量或更小的归约扇区，两侧都用同一扇区。对 \(0<\delta\le1/2\) 记 \(\lambda_j(\delta)\) 为原扇区中 \(H_0+\delta(I-e^{-L_i})\) 的变分根。则
\[
 \boxed{\quad
 \lambda_j\le\tau/3\ \Longrightarrow\
 \mu_j\ge(1+\tau/2)\lambda_j,\qquad
 \lambda_j(\delta)\ge (1+\delta\tau/2)\lambda_j .
 \quad}                                                          \tag{OD17}
\]
确实在原前 \(j-1\) 根的正交补内，先留 \(f_+\) 一半的能量，另一半用 OD16。对第二式用
\({\cal E}_{i,1}(f)\ge{\cal E}_{i,1}(f_-)/2-{\cal E}_{i,1}(f_+)\)。
若附加的对称不保所选 \(i\)，第二式按压缩二次型取根。两式的相对提高在 \(\beta\to\infty\) 时变小，故没有由此给 \(\lambda_j\) 本身加正下端。

**原硬标签。** 令 \(A\) 是任意只读该时间轴的空间边的离散报告，\(P_s=\Pr(A(U_0)\ne A(U_s))\)，路径为平衡下的 \(e^{-sH_0}\)。有
\[
          2P_s-P_{2s}\ \ge\ 
        \frac{c_1}{\beta}\min(s,s^{-1})P_s,\qquad s>0 .
 \tag{OD18}
\]
写 \(h=e_A\) 为独热向量，\(\Psi_s=1-e^{-sH_0}\)，则左边是 \(\|\Psi_s h\|^2\)，\(P_s=\langle h,\Psi_s h\rangle\)。令 \(f=\mathbf1_{[0,1]}(H_0)h\)，有
\[
 \|h-f\|^2+\|H_0f\|^2\le C\min(1,s)^{-2}\|\Psi_s h\|^2 .
\]
因 \({\cal E}_{i,1}(f)\le\|h-f\|^2\)，OD3 给低窗能量上端。低窗对 \(P_s\) 至多贡献 \(s\langle f,H_0 f\rangle\)。高窗直接用
\(\langle h-f,\Psi_s(h-f)\rangle\le(1-e^{-s})^{-1}\|\Psi_s h\|^2\)，合并即证。这里允许报告有不光滑分界。若 \(P_s=0\)，该式仍有意义。

## 5　把共同截断只放到测试张量上

以下固定 SU15、19 的共同档。SU20a 的阈值按 BA54 的要求充分小。用 \(H_{\rm lab}\) 表示 SU21 的归一化源映射，\(U_t=e^{-tH_0}H_{\rm lab}\)，\(D_t={\cal D}U_t\)。所用 \(f\) 可取如下任一对象。

* 取 SU25 的 \(\eta=\gamma=\epsilon_m^{1/3},\ \omega=\epsilon_m\) 留存的任一方向，用自身原梯度范数归一成 \(\|w\|=1\)。
* 对任一预先给定的正交列族 \(P\)，取 \(f=L U_t P/\|L D_tP\|\)，只要求分母在所看子列上有正下端。范数连列求和，列数不限。

这两类都允许随格改变系数。第二类尤其可用整表与任一待验二次型的负谱投影。§8 将移去该分母条件。令 \(\zeta_x=1-\bar W((x,1))\) 是 [SU11–20a](../physical-screen165/README.md) 的实乘子，每个顶点四向共用一份。写
\[
                 v_1(x)=\zeta_x w(x),\qquad
                 v(x)=\zeta_x^2 w(x),\qquad z=e^{-H_1}v .
 \tag{OD19}
\]
三者仅用于测试。所有 \(L_i f\) 和 OD2 首末核仍作用在未改的原标量。下面列出使用的误差，其中 \(H=\nabla w,\ H(v)=\nabla v\)。

### 5.1　截断与未截量之间

由 SU13、21、24–25、42，对于 \(b=v_1,v\)，
\[
 \begin{gathered}
 \|b\|^2=1-o(1),\qquad
 \sqrt{\beta\mathfrak h(b)}+\sqrt\beta\|\delta b\|
                                 \le C\beta^{-1/14},\\
 \|D b\|\le C\beta^{-3/16},\qquad \|\nabla b\|\le C\beta^{5/16},
 \qquad
 \|\nabla\zeta\,w\|\le C\beta^{-1/10},\quad
 |\zeta_x-\zeta_{x+j}|\le C/R_{\rm box}.
 \end{gathered}                                                   \tag{OD20}
\]
\(D,\delta\) 均取 BA2 的格算子，\(R_{\rm box}=R_i\) 是选中档的盒尺度。共用一根边的乘子，质量只多 \(C/R_{\rm box}\)，支撑半径留有限格步余量。对 \(\zeta^j\) 用 [SV7](../physical-survival164/README.md)，相邻差和配置导数只多固定因子。\(\delta\) 用水平式逐顶点减去同一实数。由 SU24，\(\sqrt\beta/R_{\rm box}\le C m\beta^{-1/12}\le C\beta^{-1/14}\)。在 SV7 的主项用 \(\|w\|\|H_1w\|\le C(1+\log\beta)^C/t\)，故开根后的 \(\sqrt{\beta\mathfrak h}\) 也可取 \(\beta^{-1/14}\) 这档。SU12、14、20a 在归一前后给 OD20 的导数项，最后对两份应用 BA55。两类 \(w=e^{-tH_1}w_0\) 的 \(\|w_0\|\) 至多为对数幂。谱定理给
\[
 \begin{gathered}
 \|w\|_{(r)}\le C_r,\qquad
 \|H_1w\|+\beta^{-1/2}\|\nabla H_1w\|\le C\beta^{-11/10},
 \qquad \|H\|\le C\sqrt\beta,\quad \|{\cal D}H\|\le C\sqrt\beta,\\
 \sqrt\beta\|z-v\|+\|\nabla z-\nabla v\|\le C\beta^{-1/14},
 \qquad \|{\cal D}^h z\|\le C_h\beta^{-3/16}\quad(h\ge1).
 \end{gathered}                                                   \tag{OD21}
\]
第一行先分出一步热时间用 OD9。第二行前式由 BA15 的谱证明，后式由 OD9 的细界。

### 5.2　局部 Hessian 和一次额外导数

使用 BA32、47–48、54–58 的证明，将核长度改为
\[
                     p=\lfloor\beta^{1/48}\rfloor .
\]
这里逐项核对 BA58 的范围。仍取 \(r'=\lceil\beta^{3/16}\rceil,\ \alpha=7/4\)，用 OD20 取 \(\lambda_0=\beta^{-1/14}\)。BA15 的误差由 \(\sqrt{\beta\mathfrak h(b)}\) 支付。BA16 中曲率和力分别至多 \(C\beta^{-1}\|H(b)\|\) 和 \(C(\beta^{-1/2}+\beta^{-1}\|H(b)\|)\)。BA47 的邻点、换路和近对称项使用 \(\|D b\|,\ \beta^{-1/6}\log\beta,\ \sqrt{\beta\mathfrak h(b)}\)，均不超过 \(C\lambda_0\)。因此这些地方能用同一调整。BA58 的前两种纯格误差 \(\beta^{-5/64}\)、\(\beta^{3/64-1/7}\) 均小于 \(p^{-2}\) 阶。含 \(p^2\) 的配置项为 \(O(p^2\beta^{-3/8})\)，余下只需 \(p^{17/4}\lambda_0^2=O(\beta^{17/192-1/7})\le C p^{-2}\) 及 \(p^{-11/4}\le p^{-2}\)。\(Cp\ll r'/16\)。因此 \(\mathcal E\le C p^{-2}\) 仍成立。记 \(\|\cdot\|_y\) 为只取输入起点等于输出起点加 \(y\) 的平方和开根。对 \(b=v_1,v\)，写 \(W=H(b)-T_{{\cal H}_p}(b)\)，其中 \({\cal H}_p\) 用 BA21 前的 \(G_p\) 替代 BA20 的 \(1/r\)。于是
\[
 \sum_{|y|\le 2p^{3/8}}(1+|y|)^{-15/4}\|W\|_y^2\le C p^{-2},
 \qquad \|H(b)-T_{\mathcal H}(b)\|_y\le C p^{-19/64},
 \qquad \|\zeta H\|_y\le C .
 \tag{OD22}
\]
后两式限于 \(|y|\le 2p^{3/8}\)。\(T_{\mathcal H}\) 此处只取 BA20 在这个偏移上的 Fourier 系数，按预定最短坐标路搬运。第一式为 BA58 的带权项，单个偏移的 \(W\) 范数至多 \(Cp^{-1}(1+|y|)^{15/8}\)。两种平坦乘子的逐系数差至多 \(C\int r^{-1/2}(1-r/16)^p\le C p^{-3/2}\)。由此得第二式，末式用 \(\zeta H=H(v_1)-d\zeta\otimes w\)。相关矩阵的槽次序按输出在先。

还需对 \(|y|+4\le 2p^{3/8}\) 的偏移有
\[
                         \|\zeta {\cal D}H\|_y\le C .             \tag{OD23}
\]
这是对未截 Hessian 的局部估计。先在 SU12 的大力事件 \(\mathcal F_x\) 上证
\(\sum_x E_\rho\mathbf1_{\mathcal F_x}|H_x|^2=O_A(\beta^{-A})\)，\(H_x\) 含输出在 \(x\) 的整行。对每一预定相对偏移，取力在 \(s_0/2\) 至 \(s_0=\log\beta/\sqrt\beta\) 间上升的光滑截断 \(\theta_x\)。PF13 及 \(w\) 在 \(H_1>1\) 上的指数尾给 \(\|\theta w\|\) 和 \(\|({\cal D}\theta)w\|\) 任意负幂的小量。以 \(\theta_x^2 w(x)\) 对 \({\cal D}^*{\cal D}w\) 作分部，一次 Young 给
\[
 \|\theta{\cal D} w\|^2
 \le 2\|\theta w\|\|{\cal D}^*{\cal D}w\|+4\|({\cal D}\theta)w\|^2.
\]
偏移总数只有多项式个。再取 OD10 中 \(P_a=I\) 的方程，对偏移 \(y\) 的各块乘 \(\zeta_x^2 H_{x,x+y}\) 后分部。邻块只动至多两格，故 OD22、\(|\zeta_x-\zeta_{x+j}|\le C/R_{\rm box}\) 及 \(\sqrt\beta/R_{\rm box}=o(1)\) 给 \(BH, HB\) 项常数上端。源项和方程余项用 OD10、21。梯度落在 \(\zeta\) 后只需
\(\|({\cal D}\zeta)H\|^2\le C\)，由 SU12、20a 及刚证的大力事件界成立。吸收一半主项即得 OD23。这一步不要求 \(\|\nabla H\|=o(\beta)\)。

## 6　以两次散度测试四向残差

### 6.1　平坦乘子及三份配对

沿用 BA18 的中心相位和格动量 \(k\in[-\pi,\pi]^4\)，积分为 \(dk/(2\pi)^4\)。四维指标上写 \(A=\operatorname{diag}(a_i)\)，并令
\[
 \begin{gathered}
 s_i=2\sin(k_i/2),\quad u_i=\cos(k_i/2),\quad r=s^\top s,\quad
 K=rI-ss^\top,\quad
 t_i=-{\rm i}u_i\,\operatorname{ad}_{v_i^0},\quad w_k=s^\top t,\\
 {\cal H}=(s t^\top+t s^\top-w_k I)/r,\qquad
 \dot K(v^0)=2w_k I-s t^\top-t s^\top ,\\
 \boxed{\quad D_a(k;v^0)=K A{\cal H}+{\cal H} A K+\dot K(A v^0).\quad}
 \end{gathered}                                                   \tag{OD24}
\]
\(v^0\) 是这里的四个输入色，转置只沿轴，色块保留原矩阵。\(D_a\) 为 Hermitian，且 \(D_a s=0,\ D_{\bf1}=0\)。前式由 \({\cal H}s=t,\ \dot K(Av^0)s=-KAt\) 得出。取 \(n=s/\sqrt r,\ P=I-nn^\top\)，可写成
\[
 D_a=\sqrt r\,P\big[(A n)t^\top+t n^\top A
                      -2(n^\top t) A+2(n^\top A t)I\big]P .
 \tag{OD25}
\]
于是 \(|D_a|\le C|a|\sqrt r\,|v^0|\)。乘 \(r\) 后改回起点坐标是三角多项式。这里不能丢 \(\dot K(A v^0)\)，否则纵向消去和总和为零都可能失效。

给两个这类线性乘子，定义
\[
 [U,V]_h= E_\rho\sum_x\zeta_x^h\int
        \operatorname{Re}\operatorname{tr}\big(U(k;w(x))^*V(k;w(x))\big)
                 \frac{dk}{(2\pi)^4}.
 \tag{OD26}
\]
有实列时每列分别读取后相加。给起点坐标系数有限的 Hermitian 乘子 \(U\)，按 BA §3.2 每偏移一条最短路，用当地 \(z(x)\) 作颜色系数，所得矩阵与其全转置作半和，记为 \(T\)。令
\[
 \Psi_U=({\cal D}^{\,2})^* T,\qquad
 V_{a,U}=U K A + A K U .
\]
\(\Psi_U\) 是标量，均值为零。记 \(n_U\ge1\) 为最大输入偏移的一范半径加一，\(m_U\) 为三角系数按色生成元分解后的绝对和。若 \(U_y\) 为该偏移的系数数组，记 \(\ell_U^2=\sum_y(1+|y|)^4|U_y|^2\)。用 \(n=\max(n_U,n_V)\)，限制 \(n+10\le 2p^{3/8}\)。下式中的常数对 \(|a|\le 2\) 一致，
\[
\boxed{\begin{aligned}
 \sqrt\beta\langle L_a f,\Psi_U\rangle
       &=[D_a,U]_2+O\left(p^{-1}\ell_U+m_U[p^{-3/2}+(1+n_U)^2\beta^{-1/20}]\right),\\
 \langle\Psi_U,\Psi_V\rangle
       &=2[U,K V K]_4+{\rm err},\\
 \langle\Psi_U,L_a\Psi_V\rangle
       &=2[U,K V_{a,V} K]_4+{\rm err},\\
 \langle L_a\Psi_U,L_a\Psi_V\rangle
       &=2[V_{a,U},K V_{a,V} K]_4+{\rm err},\\
 |{\rm err}|&\le C m_U m_V(1+n)^8\beta^{-1/6}\log\beta.
\end{aligned}}                                                    \tag{OD27}
\]
第一式只放一份 \(\zeta^2\)，其余三式放两份。对增长的测试不把缓慢趋零的截去质量乘一个 \(n\) 的幂。

### 6.2　线性配对的证明

左边第一式恰为 OD10 左边与 \(T\) 的内积。因该左边对称，可以先用未对称化的 \(T_U(z)\)。对作用与 Hessian 两个乘法项，先把 \(z\) 换成 \(v\)。OD21 使损失至多 \(C m_U\beta^{-1/20}\)。再将输出处 \(\zeta_x^2\) 从测试移到 \(H\) 一侧。若经过 \(B\)，输出移动只有有限格步，损失至多 \(C m_U\sqrt\beta/R_{\rm box}\)。在 \(H\) 上恢复 \(H(v)\) 的误差由 OD20 的乘子微分支付。在 \(W\) 上用 OD22 的第一式作带权 Cauchy，得 \(C p^{-1}\ell_U\)。这里把 \(B\) 移到测试侧只移动有界个偏移，且 \(15/4<4\)。从 \({\cal H}_p\) 换到 \({\cal H}\) 再付 \(C p^{-3/2}m_U\)。余下 \(B\) 取平坦值，按真实面把两条路径围成的闭路分成 \(O((1+n_U)^2)\) 张小面。所有这些面离一根带 \(v\) 的活跃边至多 \(2n_U+O(1)\)。把邻点搬回后的一份 \(v\) 换成本点值用 \(\|D v\|\)。与 \(T_U(w)\) 配对，误差共至多
\(C p^{-1}\ell_U+C m_U[p^{-3/2}+(1+n_U)^2\beta^{-1/20}]\)。
因此两项为 \([K A{\cal H}+{\cal H} A K,U]_2\) 加上述误差。\({\cal B}(P_a w)\) 只读固定邻边，同样将 \(\zeta^2\) 移到 \(w\) 上，用 BA18–19 的完整三次变分得 \([\dot K(Av^0),U]_2\)。OD10 余项为 \(O(m_U/\sqrt\beta)\)。

最后处理粗 Laplace。分部后将 \(z\) 换为 \(v\)，由 \(\|{\cal D}H\|\le C\sqrt\beta\) 和 OD21，误差至多 \(C m_U(1+n_U)\beta^{-1/20}\)。写 \(v=\zeta v_1\)。对每个输出 \(x\)，\({\cal D}T_U(v)\) 中的路径微分项和导 \(v_1\) 项都含 \(\zeta_x\)，导 \(\zeta\) 的项也含 \(v_1=\zeta w\)。把这一份移到 \({\cal D}H\) 上用 OD23。按偏移总绝对和，所得上端为
\[
 C m_U\big(\|{\cal D} v_1\|+(1+n_U)/\sqrt\beta+
                               \|({\cal D}\zeta)w\|\big).
\]
由 OD20 满足 OD27。没有在被截掉的场上给全 Hessian 强加常数上端。

### 6.3　双散度的范数和再作用一次

先说明一个通用估计。设对称矩阵 \(T\) 满足
\[
 \|T\|\le M,\qquad \sum_{h=1}^4\|{\cal D}^h T\|\le M\delta,
       \qquad \beta^{-1/2}\le\delta\le 1 .
\]
记 \(X_j=\sum_i{\cal D}_i^*T_{ij},\ \Psi={\cal D}^* X\)，这里 \(i,j\) 为整套配置指标。用 OD7–8，
\[
 {\cal D}_j X_i=(BT)_{ji}+O_{(2)}(M\delta),\qquad
 {\cal D}\Psi=2 B X+O_{(1)}(M\delta).
 \tag{OD28}
\]
第一式中未写出的散度是 \(\sum_k{\cal D}_k^*{\cal D}_j T_{ki}\)，至多需四阶导数。第二式有 \(B X\) 以及 \(\sum_i{\cal D}_i^*(BT)_{ji}\)，把 \(B\) 提出后的收缩 \(\sum_{i,k}({\cal D}_i B_{jk})T_{ki}\) 每行只含有界多项。于是
\[
 \begin{split}
 \langle\Psi,\Psi'\rangle
    &=2\langle T,BT'B\rangle+O(M M'\delta),\\
 L_a\Psi&=({\cal D}^{\,2})^*(T B P_a+P_a B T)+O_{L^2}(M\delta).
 \end{split}                                                     \tag{OD29}
\]
第一式先将一份散度移到 \(\Psi'\)，再将 \(X\) 的散度移到 \(B X'\)，用 OD28 和同样的有限收缩。第二式先对 OD28 末式用 \({\cal D}^*P_a\)，再把 \(B\) 移进 \(X\) 的散度，标量 Hessian 对称把两倍的一项换成两种次序。对 \(T B P_a+P_a B T\) 重用第一式只需二阶导数，四阶上界也成立。

对 \(T_U(z)\) 和对称化版本可取 \(M=C m_U\)，\(\delta=C(1+n)^4\beta^{-3/16}\)。这是 OD21 和路长上端，每阶导数至多按相应次数选出路径中的插入位置。多项式系数按绝对和控制，固定偏移逐点只读一个输入。取 \(B\) 的平坦值，先把两边矩阵中 \(z\) 换回 \(v\)，再用 OD20 换路及邻点，含转置的项也用 \(n\|D v\|\)。这几项只需 \(\|z-v\|\)、\(n\|D v\|\) 和 \(C(1+n)^2\beta^{-1/6}\log\beta\)。无需支付 OD27 第一个配对中 \(H\) 的损失。平坦值中的对称化就是 Hermitian 化。故 OD29 给 OD27 后三式。整个论证只在 \(v\) 上用一次配置导数，测试所需更高导数都在 \(z\) 上取得。

## 7　显式常数与低频检验

### 7.1　四个方向的共同余量

对固定有限路测试，先在 \(\Gamma_{ij}=E_\rho\sum_x w_i(x)\cdot w_j(x)\) 收敛的子列上作 OD27 的 Cauchy。固定测试时 OD26 的下标 \(2,4\) 均可换成零，因为 OD20 的根质量趋一。将测试趋近 \(D_a/r^2\)，有
\[
 \beta\|L_a f\|^2\ \ge\
       \tfrac12 [D_a,D_a/r^2]_0-o(1).
 \tag{OD30}
\]
具体可取 \(G_N(r)^3 r D_a\)，其中 \(G_N=16^{-1}\sum_{j=0}^{N-1}(1-r/16)^j\)。这给有限路 Hermitian 乘子，\(0\le rG_N\le1\)，在 \(r>0\) 时趋一。因 \(K D_a K=r^2 D_a\)，线性配对及范数的固定 \(N\) 极限再令 \(N\to\infty\)，控制函数是 \(C|w(x)|^2/r\)。零分母情形用零下端。允许先对 \(a\) 取收敛子列，故结论一致。

计算 OD30。不同方向 \(v_i^0,v_j^0\) 的交叉项积分为零，因为将 \(k_i\) 反号并在轴空间同时反射时，\(D_a\) 协变，只有第 \(i\) 根输入变号。固定方向 \(i\)，取 \(|v_i^0|=1\) 且其它为零。设 \(C=A-a_i I,\ h=Cn,\ b=n_i,\ e=e_i\)，仍用 OD25 的 \(P\)。除去色块及 \(\sqrt r\) 后的矩阵是 \(P(h e^\top+e h^\top-2b C)P\)。其平方范数等于
\[
 2[(1-b^2)|h|^2-(n^\top h)^2]+4b^2\operatorname{tr}C^2
  =2\sum_{\substack{j<l\\j,l\ne i}}n_j^2n_l^2(a_j-a_l)^2+
                      4 n_i^2\sum_{j\ne i}(a_j-a_i)^2 .           \tag{OD31}
\]
例如 \(P C P e=-b P h,\ (Pe)\cdot(Ph)=-b\,n^\top h\)。乘回 \(\|t_i\|_{\rm HS}^2=8u_i^2\)。记 \(x_i=s_i^2\)，对互异的 \(i,j,l\)，所需两个积分为
\[
 A_*=16\int u_i^2 x_i/r^2,\qquad B_*=8\int u_i^2 x_j x_l/r^3 .
\]
第一式是 BA26。这里给出第二式的零点边界。对 \(\sin k_i/r^2\) 在挖去半径 \(\xi\) 小球的区域积分一次偏导，内球的外法向指向原点，极限通量为 \(-1/(32\pi^2)\)。由置换对称，\(\int(1/r^2-4x_i/r^3)=0\) 在每个挖球域上成立。故
\[
 \int x_i^2/r^3=g_4/8-1/(32\pi^2),\qquad
 \int x_j x_l/r^3=g_4/24+1/(96\pi^2).
\]
BA26 给 \(\int x_j x_l/r^2=g_4/3\)。再对 \(\sin k_j\,x_l/r^2\) 作一次分部，内球通量趋零，得
\(\int u_j^2 x_j x_l/r^3=g_4/48\)。利用 \(\sum_i u_i^2=4-r/4\) 即得 \(B_*=(g_4+\pi^{-2})/6\)。因此 OD30 的右侧主项正是 OD4 所列。由 \(r=8(1-\tfrac14\sum_i\cos k_i)\)，对称化后保留常数与平方项，\(g_4\ge9/64\)，故 \(A_*> B_*>0\)。展开得到
\[
 q_i(a)=(A_*+3B_*)\sum_j(a_j-\bar a)^2+
                           4(A_*-B_*)(a_i-\bar a)^2 .
\]
OD4 的另一式由 \(\|H_0 f\|^2=\mathfrak h(w)\le\|H_1w\|\) 和 OD21。OD5 随即成立。

### 7.2　用多档测试恢复真实更新的量级

现在 \(a=\mathbf1_J\)，\(0<|J|<4\)。\(L_J\) 表示这些方向的整格生成元。取二幂 \(1\le N\le N_*\)，定义
\[
 U_N=N^4(1-r/16)^N r D_a,\qquad \Psi_N=\Psi_{U_N}.
\]
有 \(n_{U_N}\le N+C,\ m_{U_N}\le C N^{7/2},\ \ell_{U_N}\le C N^{5/2}\)。第一条由三角支撑。改回起点坐标，\(rD_a\) 是原点有三阶零点的三角多项式，\(h\le2\) 阶导数至多 \(C r^{(3-h)/2}\) 乘输入范数。对 \((1-r/16)^N\) 的 \(h\) 阶导数用 \(C_h N^{h/2}e^{-N r/32}\)，由 \(|\nabla r|\le C\sqrt r\) 及乘法法则直接得到。于是 \(U_N\) 各色系数的 \(h\) 阶导数在动量上的平方积分至多 \(C N^{3+h}\)。Parseval 对 \(h=2\) 连同低阶项给 \(\ell_{U_N}\) 的界，对 \(h=0\) 再用至多 \(C N^4\) 个偏移的 Cauchy 得 \(m_{U_N}\) 的界。OD27 的线性误差至多
\[
 C(\beta^{5/256-1/48}+\beta^{7/256-3/96}+\beta^{11/256-1/20})
       =O(\beta^{-1/768}).
\]
二次误差至多 \(C\beta^{15/128-1/6}\log\beta=o(\beta^{-5/128})\)。令 \(N\le M\) 都取这些档，有
\[
 \boxed{\begin{aligned}
 \sqrt\beta\,\langle L_J f,\Psi_N\rangle&\ge c_2,\\
 |\langle\Psi_N,L_J\Psi_M\rangle|&\le C(N/M)^4,\\
 |\langle L_J\Psi_N,L_J\Psi_M\rangle|&\le C M^{-1}(N/M)^4 .
 \end{aligned}}                                                   \tag{OD32}
\]
第一式按 OD31 去掉混合项，保留 \(4n_i^2\sum_{j\ne i}(a_j-a_i)^2\)。任一输入轴上的这份系数和至少一。在 \(|k|\asymp N^{-1/2}\) 的一段固定角域中 \(n_i^2\) 有正下端，\(N^4 r |D_a|^2\) 对该轴的积分有正常数下端。\(N=1\) 也可用同一小角域。最后按 OD26 的 \(\zeta^2\) 求和，所留质量趋一。后两式用
\[
 |U_N|\le C N^4 r^{3/2} e^{-Nr/16}|w(x)|,\qquad
 |V_{a,U_N}|\le 2r |U_N|.
\]
相应积分至多 \(C N^4 M^4\int r^6 e^{-Mr/16}\) 及 \(C N^4 M^4\int r^7 e^{-Mr/16}\)。四维 \(\int r^b e^{-Mr/16}\le C_b M^{-b-2}\)，得所列幂。最小的二次主上端为 \(N_*^{-5}\)，仍吸收误差。分母只用总根质量上端。

### 7.3　一张有限厚度片的核

先对所有平移位置求和，再用 \(f\) 的整格平移不变性。取限定的 \(j\) 个坐标，原窗口在它们上各有 \(d\) 个连续格点。对其平移 \(y\) 取权 \(\phi_y(x)\) 支撑在该窗口，依起点 \(x\) 定义，满足
\[
 \sum_y\phi_y(x)=1,\quad \sum_y\phi_y(x)^2=c_d\asymp d^{-j},
 \quad\sum_y|\phi_y(x)-\phi_y(x')|^2\le C c_d/d^2
\]
对共面边的起点成立。每轴用一只离窗口外距离的三角帽，按和归一后作乘积即可，\(d=1\) 用单点，\(d=L\) 可用常数。设 \(D_y\) 为第 \(y\) 只窗口的 \(J\) 向边，\(L_e={\cal D}_e^*{\cal D}_e\)，令 \(J_y=\sum_{e:\,{\rm dir}(e)\in J}\phi_y(x_e)L_e\)，所以 \(\sum_y J_y=L_J\)。对任意光滑标量 \(g\)，
\[
 \begin{split}
 \sum_y\|J_y g\|^2
 &\le c_d\big(\|L_Jg\|^2+C d^{-2}\langle g,L_Jg\rangle\big),\\
 \sum_y\|L_{D_y}^{-1/2}J_yg\|^2&\le c_d\langle g,L_Jg\rangle .
 \end{split}                                                     \tag{OD33}
\]
第一式的左边减去 \(c_d\|L_Jg\|^2\)，等于对 \(e,g'\) 的交叉
\(-\tfrac12\sum_y|\phi_y(x_e)-\phi_y(x_{g'})|^2\langle L_e g,L_{g'}g\rangle\)
求和。用 [MS12](../physical-multiscale149/README.md) 的两次分部，异边只有共面的势 Hessian 能使该和增加，块范数至多一，度至多十八。第二式用 OD12 中的型对偶，权重平方求和。若 \(j=1\) 且 \(J\) 恰为所限坐标的单轴，可能产生负交叉的两根正边起点该坐标相同，第一式的 \(d^{-2}\) 项可完全删除。

把 \(\langle f,L_J g\rangle\) 按 \(J_y\) 展开。对每个 \(y\) 用 OD12 的 \(s\) 时间版本，\(s=\infty\) 取投影。由平移不变和 OD33，
\[
 |\langle f,L_J g\rangle|^2\le
 C (L/d)^j {\cal E}_{D,s}(f)
    \big(\|L_Jg\|^2+(s^{-1}+d^{-2})\langle g,L_J g\rangle\big).
 \tag{OD34}
\]
可删 \(d^{-2}\) 时下式也删。令 \(\alpha_N=(N^{-1}+s^{-1}+d^{-2})^{-1}\)，取 \(g=\sum_N\alpha_N\Psi_N\)。OD32 给左边至少 \(c\beta^{-1}(\sum_N\alpha_N)^2\)。右端括号至多 \(C\sum_N\alpha_N\)。确实 \(N\le M\) 的配对用 \(\alpha_M(M^{-1}+s^{-1}+d^{-2})=1\)，余下按 \(M\) 几何求和。各二幂的 \(\alpha_N\asymp\min(N,R)\)，合计与 \(\Lambda(R)\) 可比。OD6 得证。无需沿不同片逐步相加同一错标事件，亦不需要在不同配置上独立生成各档的测试。

### 7.4　极慢根上的无筛选版本

回到 OD3 的全部标量。取任意非空方向子集 \(J\)，可含四向，仍用 §7.3 的片。若 \(H_0\) 谱支撑在 \([0,c/(2\beta)]\)，则
\[
 L^{-j}\sum_y{\cal E}_{D_y,s}(f)
   \ \ge\ \frac{c_3}{\beta}(d/L)^j\min(s,1)\langle f,H_0 f\rangle .
 \tag{OD34a}
\]
整格平移不变时，左边就是任一指定位置的 \({\cal E}_{D,s}\)。任取 \(i\in J\)，OD33 的 \(J_y\) 只使用 \(i\) 向的边。第二式仍可在整个 \(D_y\) 上作对偶。依 OD34 的证明，取 \(g=(I+L_i)^{-1}f\)，右侧括号至多是
\[
 C(1+s^{-1})(\|L_i g\|^2+\langle g,L_i g\rangle)
      =C(1+s^{-1})\langle f,L_i g\rangle .
\]
而 \(x/(1+x)\ge(1-e^{-x})/2\)，故 \(\langle f,L_i g\rangle\ge{\cal E}_{i,1}(f)/2\)，结合 OD3 得证。未要求各边生成元对易，也未用指数函数的算子单调性。对 OD6，若原 \(D\) 还含有其它更新边，同理可只挑其中一个非空真轴子集用于 OD33。尤其若方向含法向、只限一根坐标，则 OD6 仍可去掉 \(d^2\)。

## 8　同一批系数与测量概率

取 SU29–33 的平移多数版本，\(Z_*=XL^2\)，\(G_i=D_t^*P_iD_t,\ G=\sum_i G_i\)。若 \(a,J,d,s\) 乃至窗口都随格改变，仍有
\[
 \begin{split}
 L^2\operatorname{tr}\big(\beta U_t^* L_a^2 U_t-\sum_i q_i(a)G_i\big)_-
                      &=o(1) \qquad(|a|\le1),\\
 L^2\operatorname{tr}\left(
   \frac{\beta(L/d)^j}{\Lambda(R)}\,U_t^*(I-e^{-sL_D})U_t
                               - c_0 G\right)_- &=o(1).
 \end{split}                                                     \tag{OD35}
\]
负部取非负值。\(s=\infty\) 用 OD2 的真条件投影。第二行 \(c_0\) 取 OD6 可用常数的一半，宁取更小。逐行假设负部迹在某子列上有正下端，取其负谱投影的一组正交基 \(P\)。被减项均至多 \(C G\)，故 \(\|L D_tP\|\) 有正下端。§5 的第二类即可用 OD4 或 OD6 排除。此法不需各方向费用矩阵对易。

对 \(H_0\) 在 \(s'=c' Z_*\) 时长的真片标签失配 \(P_{s'}\)，固定 \(c'>0\)，[SU45](../physical-screen165/README.md) 给 \(L^2\operatorname{tr}G\ge 4P_{s'}/(5c')-o(1)\)。因此例如
\[
 \begin{split}
 \beta L^2\operatorname{tr} U_t^* L_i^2 U_t
    &\ge (A_*+2B_*)\,\frac{4P_{s'}}{5c'}-o(1),\\
 \frac{\beta L^2 (L/d)^j}{\Lambda(R)}\,
       \operatorname{tr} U_t^*(I-e^{-sL_D})U_t
    &\ge c_0\,\frac{4P_{s'}}{5c'}-o(1).
 \end{split}                                                     \tag{OD36}
\]
故任一固定正比例的实际失配，都会强制未截标量表在**每一层**时间键和每一片空间边的上述读数有下端。相反，若任何一份左端消失，原片在所有固定倍 \(Z_*\) 的辅助时长上都保持同号到 \(o(1)\)。这里先用 SU45 传递总能量。只凭 \(L^2\) 近似把 \(U_t\) 替换为硬标签会出错，因为时间键更新严格保留各张空间片。

还可以把迹估计与同一批方向的维数比较。用 SU25 的第一类方向，原像维数至少
\[
  X-o(X)-n_0(\epsilon_m^{1/3}),\qquad
  \text{或直接用}\quad \tfrac45 P_{c' Z_*}X-o(X)
\]
作下端。后一式沿 SU30–33，把额外删根数 \(C X\epsilon_m/(\eta\gamma)\) 计入。对该空间上所有线性组合，原梯度平方至少为 \(\eta/Z_*\) 乘系数平方，\(U_t\) 是收缩。因此将 \(I-e^{-sL_D}\) 压到这些平滑标量上，每一根至少为
\(c_0(d/L)^j \Lambda(R)\eta/(\beta Z_*)\)。若只有更慢的标量，OD3、16–18 仍适用，OD6 不自动传给任意相对归一的极慢根。

## 9　时间键在真实空间读数中何时出现

### 9.1　空间标量的生成元一定读取时间键

令 \(\Pi_{\rm sp}\) 是给定全部空间边的条件期望，固定任一轴作时间。对任意只读空间边的光滑 \(f\)，记 \(w={\cal D}f,\ F=H_0 f\)。令 \(D\) 是任一批时间键。对电面 \(p\) 设 \(a_p,b_p\) 为下面和上面的两条空间边，以正向读。只用单边条件律，在 \(\beta\ge1\) 时有
\[
 \boxed{\quad
 {\cal E}_{D,s}(F)\ \ge\
 \frac{c\min(1,s)}{\beta^2}\,
  \sum_{r\in D}\sum_{p\ni r} E_\rho\big(|w_{a_p}|^2+|w_{b_p}|^2\big).
 \quad}                                                         \tag{OD37}
\]
对每根单边也成立。取 \(D\) 为全部时间键，\(s=\infty\)，左端即
\(\|(I-\Pi_{\rm sp})H_0 f\|^2\)，右端双和为 \(4\|w\|^2\)。因此空间标量中没有非平凡子空间被原生成元保持。更精确地，若 \(K_t=\Pi_{\rm sp}e^{-tH_0}\Pi_{\rm sp}\) 是只观察全部空间边的两时刻核，则
\[
 \lim_{t\downarrow0} t^{-2}\langle f,(K_{2t}-K_t^2)f\rangle
                  =\|(I-\Pi_{\rm sp})H_0 f\|^2 .
 \tag{OD38}
\]
因为差正是两段热运动中间插入 \(I-\Pi_{\rm sp}\)。这个短时结论要求 \(f\) 在 \(H_0\) 定义域内。

给定空间边后，\(F\) 依赖一根时间键 \(r\) 的部分形如
\[
        \sqrt\beta\,r^\top g_r,\qquad
        g_r=\sum_{s'\sim r} A_{rs'}s',\qquad
        \|A_{rs'}\|_{\rm HS}^2=4(|w_{a_p}|^2+|w_{b_p}|^2),
        \quad
        \|A_{rs'}\|_{\rm op}^2\le\tfrac12\|A_{rs'}\|_{\rm HS}^2 .
 \tag{OD39}
\]
这里 \(s'\) 是同一电面的另一根时间键。矩阵只读空间边。逐面微分 \(1-\operatorname{Re}(a_p s' b_p^{-1} r^{-1})\)，除去正交乘法与总符号，矩阵是 \(L_z-R_{y'}\)，其中 \(z,y'\) 为两个只经空间边搬运的虚四元数。左右乘法在此 Hilbert–Schmidt 正交，算子范数至多 \(|z|+|y'|\)。另一端读转置。这个比值在逐根估计中有用。

任一单边的原条件律是球面上按 \(e^{t n\cdot r}\) 倾斜的均匀律，\(0\le t\le 6\beta,\ |n|=1\)。在 \(n^\perp\) 上的协方差至少 \(c/\beta\)，且
\(E(I-rr^\top)\succeq c I/\beta\)。当 \(t\le1\) 可同均匀律比较。若 \(t\ge1\)，球面分部给
\(t E[1-(n\cdot r)^2]=3E[n\cdot r]\)，右端随 \(t\) 不减且在一时严格正。三维正交补旋转对称，给出两式。因此
\[
 {\mathfrak e}_r(F)=\|{\cal D}_rF\|^2
  =E_\rho |(I-rr^\top)g_r|^2
  \ \ge\ c\beta^{-1}E_\rho |g_r|^2
  \ \ge\ c'\beta^{-2}\sum_{s'\sim r}E_\rho\|A_{rs'}\|_{\rm HS}^2 .
\]
最后一步逐个 \(s'\) 给定其余场，用条件方差下端及
\(\|A_{rs'}(I-nn^\top)\|^2_{\rm HS}\ge\|A_{rs'}\|^2_{\rm HS}/2\)，再按六邻取平均。

把 \(D\) 按时间键共面图至多七染色，取 \(\sum_r{\mathfrak e}_r(F)\) 最大的一色 \(D'\)。在这些球上 \(F\) 条件为常数加线性函数之和。单球的二阶导数是 \(-\sqrt\beta(r^\top g_r)\) 乘度量，故
\(\|{\cal D}_{D'}^2 F\|^2\le(3/\beta)\sum_{r\in D'} E|g_r|^2\)。用这些球的 Bochner 式和势 Hessian 有界得到
\(\|L_{D'} F\|^2\le C\sum_{r\in D'}{\mathfrak e}_r(F)\)。
最后在 OD12 的 \(D,s\) 版本取 \(Z={\cal D}_{D'}F\) 零延拓，分母至多 \(C(1+s^{-1})\sum_{r\in D'}{\mathfrak e}_r(F)\)，得 OD37。

若 \(\|H_0 f\|^2\le c\|w\|^2/(2\beta)\)，其中 \(c\) 是 OD3 的常数，则除常数外这种完全不读时间键的光滑 \(f\) 已由 OD3 排除。更有用的加强是下面两式。某个绝对 \(\delta>0\) 下，
\[
 \begin{split}
 \|H_0 f\|^2\le\delta\|w\|^2\quad&\Longrightarrow\quad
       {\cal E}_{i,1}(H_0 f)\ge\delta\beta^{-1}\|w\|^2,\\
 \|\Pi_{\rm sp}H_0 f\|^2\le\delta\|w\|^2/2\quad&\Longrightarrow\quad
       \|(I-\Pi_{\rm sp})H_0 f\|^2\ge\delta\|w\|^2/(2\beta).
 \end{split}                                                     \tag{OD40}
\]
取 \(\beta\) 足够大。为证第一式，反设 \(\|w\|=1,\ \mathfrak h(w)=\|H_0 f\|^2=o(1)\) 及 \(\beta{\cal E}_{i,1}(F)=o(1)\)。OD14 中 \(C\) 的每个指定块此时恰为
\(\beta^{-1/2}\nabla_e\nabla_g F\)，因为 \(f\) 和空间梯度均与时间键无关。用 \(C\) 测试，按时间键限定的 OD7 把一次散度移到 \(C\)，再用 OD12。\(C\) 的零至二阶缩放时间键导数均有常数上端，仅求导固定路。故
\(\|C\|^2\le C_0\sqrt{\beta{\cal E}_{i,1}(F)}=o(1)\)。再用 OD15 后的负中心排除和片分割即矛盾。第二式在第一式条件失败时直接用正交分解，否则用 \({\cal E}_{i,1}\le{\cal E}_{i,\infty}\)。

### 9.2　长时梯度只需要在同一截断内留下正质量

回到 SU29 的真片硬号，记 \(h=e_A\)，\(p(t)=P_t\)。取该处的 \(H_{\rm lab}\)，各列乘 \(\sqrt{p_j}\)，漏号补零，称为 \(g\)。SU21、29 和 \(p_j\asymp X^{-1}\) 给
\[
 \begin{gathered}
 \|h-g\|^2\le C/X,\qquad
 Z_*\|{\cal D}g\|^2\le C,\qquad
 b=\sqrt{Z_*}\,{\cal D} e^{-tH_0}g,\qquad
 \|(1-\zeta)b\|=o(1).
 \end{gathered}                                                   \tag{OD41}
\]
\(t\) 取 §5 的共同 SU 档，\(\zeta\) 也用同一份。原 \(A\) 点规不变，但没有先假定其整格平移不变。

固定 \(a>0\)，令 \(R_a=(1+a Z_* H_0)^{-1}\)，
\(Q_a=\langle h,(I-R_a)h\rangle\)，即按均值 \(a Z_*\) 的独立指数时长读取首末失配。以下两对 \((F,m)\) 均可取，
\[
 \begin{array}{c|c}
 F & m\\ \hline
 \sqrt{Z_*}\,e^{-a Z_* H_0} h & Z_* p'(a Z_*)\\[1mm]
 \sqrt{Z_*}\,R_a h & Q_a/a
 \end{array}
 \qquad
 \boxed{\quad
 \frac{\beta}{\Lambda(R)}(L/d)^j\, L^{-j}\sum_y
               {\cal E}_{D_y,s}(F)\ \ge\ c_a m^2-o(1).
 \quad}                                                         \tag{OD42}
\]
窗口和 \(\Lambda(R)\) 沿用 OD6、34a，允许参数随格变化。整层时间键取 \(R=\min(s,N_*)\)。这里的下端可在 \(m\) 有正下端的每条子列上使用，\(c_a\) 无需依赖该正下端。

**证明。** 第一行令 \(F'=F\)，第二行令 \(F'=e^{-H_0}F\)。置 \(w={\cal D}F'\)。直接用谱定理和 OD9 得
\[
 \begin{gathered}
 \|F'-F\|=O_a(Z_*^{-1/2}),\qquad \|w\|\le C_a,\qquad
 \|H_1w\|_{(r)}=O_{a,r}(Z_*^{-1/2}),\qquad
 \|w\|_{(r)}\le C_{a,r},\\
 \langle b,w\rangle=m+o(1),\qquad
 \|\zeta w\|\ge c m-o(1).
 \end{gathered}                                                  \tag{OD43}
\]
第一行第二种情形在 \(H_0\) 上留半个单位热时间，剩下的 \(\sqrt{Z_*}\lambda^{3/2}e^{-\lambda/2}/(1+aZ_*\lambda)\) 一致至多 \(C_a/\sqrt{Z_*}\)。对配对式先把 \(g\) 换成 \(h\)，误差 \(O_a(X^{-1/2})\)，因为 \(Z_* H_0\) 乘这两份滤波的算子范数有界。多出的 \(e^{-tH_0}\) 或 \(e^{-(t+1)H_0}\) 从 \(h\) 上去掉只付 \(O(X^{-1/2}+\sqrt{(t+1)/Z_*})\)，用 OD41 和谱定理即可。余下正是表列的 \(m\)。末式由 OD41。用共同短时梯度作配对保留了原硬号，未把 \(O(1/X)\) 的标量误差直接交给窄片核。

以下只看 \(m\) 有正下端的子列。OD19–23 用 \(w\) 重作，区别仅是 \(\|\zeta w\|\)、\(\|\zeta^2w\|\) 有正下端及常数上端，后者下端来自 Cauchy。具体地，OD20 的导数费用用 PF13 的 \(H_1\le1\) 窗，余下平方质量 \(O_a(Z_*^{-1})\) 足以支付任意固定次的 \(\beta\) 幂。归一化后用 BA55–58，所需的 \(\sqrt{\beta\mathfrak h}\) 和 \(\sqrt\beta\|\delta\cdot\|\) 仍由 SV7、共同 \(\zeta\) 的相邻上端和 OD43 得出。OD23 中大力事件上的 \(H\) 仍按相同的一次分部估计。因 \(\beta=O(\log L)\)，每份新尾都可吸收。由此 OD27 误差仍按原幂消失，允许误差常数依赖所取子列上的质量下端。把第一式中的 \(F'\) 改成 \(F\)，仅多
\(C_a\sqrt{\beta/Z_*}\|L_J\Psi_N\|\) 的误差。

令 \(M=\|\zeta w\|^2\)。在 OD32 第一行保留 \(c_2 M\) 的下端，后两行的主项各有同一因子 \(M\) 的上端，因为 OD26 的四次权小于二次权。余项在所看子列上吸收后常数与 \(M\) 无关。OD34 求和时保留 \(\sum_y{\cal E}_{D_y,s}\)，不作平移不变代换。取同一组 \(\alpha_N\)，最终得 OD42 左端至少 \(c M\)。结合 OD43 即得。若统一的 \(c_a m^2-o(1)\) 式失败，可取一条有固定缺口的子列，其上 \(m\) 必有正下端，已矛盾。

### 9.3　一次插入和有限速率的重复插入

令 \(p^{\rm mid}_{a,D,s}\) 为如下实际失配。原平衡出发，先按 \(H_0\) 运行 \(a Z_*\)，独立均匀选一个位置 \(y\) 插入一次 \(e^{-sL_{D_y}}\)，再按原 \(H_0\) 运行 \(a Z_*\)。照旧只读首末同一硬片号。\(s=\infty\) 表示条件重抽。令 \(B_{D,s}=d^{-j}\sum_y(I-e^{-sL_{D_y}})\)。由 OD42 第一行和自伴性，
\[
 \begin{split}
 p^{\rm mid}_{a,D,s}-p(2a Z_*)
  &=(d/L)^j\langle e^{-aZ_*H_0}h,B_{D,s} e^{-aZ_*H_0}h\rangle,\\
 \boxed{\quad
 \frac{\beta Z_*}{\Lambda(R)}(L/d)^j\big(p^{\rm mid}_{a,D,s}-p(2a Z_*)\big)
       \ \ge\ c_a [Z_*p'(a Z_*)]^2-o(1).
 \quad}
 \end{split}                                                     \tag{OD44}
\]
若某固定 \(b>0\) 有 \(p(bZ_*)\) 沿子列有正下端，则对每个固定 \(a>0\)，\(Z_*p'(aZ_*)\) 同样有正下端。确实按 \(h\) 的平方谱测度，\(\nu=Z_*\lambda\) 的尾 \(\nu>K\) 由 OD41 至多 \(C/K+C/X\)，而在 \([0,K]\) 有 \(\nu e^{-a\nu}\ge c_{a,b,K}(1-e^{-b\nu})\)。故单次插入一整层时间键重抽，实际失配至少增加 \(c N_*/(\beta L Z_*)\)。原片号单独接受时间键重抽时的失配严格为零。夹在两段长运动中时，正增加量来自同一原片号的热传播。

**重复更新。** 固定 \(\theta>0\)，也允许其逐格改变。以 \(H_0+\theta B_{D,s}\) 为生成元，按同一均值 \(aZ_*\) 的独立指数时长读原片，失配记为 \(Q_{a,D,s,\theta}\)。即对每个位置以 \(\theta/d^j\) 的速率插入该片更新，各位置的钟独立，单边被选中的总速率为 \(\theta\)。令 \(s_0=\min(s,1/\theta)\)，\(R_0\) 为 OD6 中按 \(s_0\) 算出的 \(R\)，同样适用去掉 \(d^2\) 的情形。则
\[
 \boxed{\qquad
 \frac{\beta}{\theta\Lambda(R_0)}\left(Q_{a,D,s,\theta}-Q_a\right)
         \ \ge\ c'_a Q_a^2-o(1).
 \qquad}                                                         \tag{OD45}
\]
特别地，当 \(p(b Z_*)\) 沿子列有正下端，\(Q_a\) 也有正下端，因为 \((a\nu)/(1+a\nu)\ge c_{a,b}(1-e^{-b\nu})\)。固定 \(\theta=1\)，各时间层按单位速率重抽，或各空间片按单位速率重抽，实际的指数时长失配都至少增加 \(c\log\beta/\beta\)。其系数可依赖所取的概率下端和 \(a,b\)。

证明只用正算子的逆序。先按型有
\[
 0\preceq B_{D,s_0}\preceq B_{D,s},\qquad
 B_{D,s_0}\preceq s_0 d^{-j}\sum_y L_{D_y}
                         =s_0 L_J\preceq s_0 H_0.
\]
故 \(C=a Z_*\theta R_a^{1/2}B_{D,s_0}R_a^{1/2}\) 满足 \(0\preceq C\preceq I\)，以及
\[
 R_a-(I+aZ_*(H_0+\theta B_{D,s}))^{-1}
 \succeq R_a^{1/2}(I-(I+C)^{-1})R_a^{1/2}
 \succeq (aZ_*\theta/2)R_a B_{D,s_0}R_a.
\]
取 \(h\) 的二次型，代 OD42 第二行得证。没有声称固定总时长时重复插入也逐项增加失配。此处用指数时长保留真转移核，同时避免那条未经证明的单调性。

### 9.4　同一批硬号方向上只读空间边的额外变分费用

以上读数还可以在原 \(M=X+O(1)\) 个硬号的归一化列空间上保留下来。写
\(\mathsf A=H_A\)，\(\mathsf H\) 是 SU21 的 \(H_{\rm lab}\) 漏号补零，暂不乘各列概率。沿用同一个 \(a>0\)，定义
\[
 \begin{gathered}
 {\bf Q}=\mathsf A^*(I-R_a)\mathsf A,\qquad
 {\bf Q}^{\,\theta}
   =\mathsf A^*\big[I-(I+a Z_*(H_0+\theta B_{D,s}))^{-1}\big]\mathsf A,\\
 {\bf T}=\sqrt{Z_*}\,{\cal D}e^{-tH_0}\mathsf H,\qquad
 S_*={\bf T}^*{\bf T},\qquad \operatorname{tr}S_*\le C M .
 \end{gathered}
\]
\({\bf Q}\) 和 \({\bf Q}^{\,\theta}\) 是真实首末核的归一化压缩差。对硬号系数 \(z\)，按全部标量和按不读第 \(i\) 向边的标量分别取下确界，
\[
 \begin{split}
 \langle z,{\bf Q} z\rangle
   &=\inf_g\big(\|\mathsf A z-g\|^2+a Z_*\|{\cal D} g\|^2\big),\\
 \langle z,{\bf Q}_{{\rm sp},i} z\rangle
   &=\inf_{g:\,P_i {\cal D} g=0}
          \big(\|\mathsf A z-g\|^2+a Z_*\|{\cal D}g\|^2\big).
 \end{split}                                                     \tag{OD46}
\]
在原闭型域内取值，第二式是有限维二次型。第一式由完成平方。加入 \(\theta B_{D,s}\) 就多付
\(a Z_* \theta\langle g,B_{D,s}g\rangle\)，因此若只更新 \(i\) 向边，有
\({\bf Q}_{{\rm sp},i}\succeq{\bf Q}^{\,\theta}\succeq{\bf Q}\)。

对 OD45 中的任一选择，存在仅依赖上游常数和 \(a\) 的 \(c_a>0\)，使
\[
 \boxed{\qquad
 \frac1M\operatorname{tr}\left[
 \frac{\beta}{\theta\Lambda(R_0)}({\bf Q}^{\,\theta}-{\bf Q})
       -c_a\,{\bf Q}(I+S_*)^{-1}{\bf Q}\right]_- =o(1).
 \qquad}                                                         \tag{OD47}
\]
此处保留 \(S_*\)，不把迹界写成算子范数界。右侧比较矩阵可以与每个更新选项共用。

**证明。** 置
\({\bf W}=\sqrt{Z_*}\,{\cal D} e^{-H_0}R_a\mathsf A\)。由谱定理及 OD41 的列版本，
\[
 \|{\bf W}\|_{\rm op}\le C_a,\qquad
 \|(1-\zeta){\bf T}\|_{\rm HS}=o(\sqrt M),\qquad
 \|{\bf W}^*\zeta{\bf T}-{\bf Q}/a\|_{\rm HS}=o(\sqrt M).
\]
最后一式先移去 \(\zeta\)。余下是
\(\mathsf A^*(I-R_a)e^{-(t+1)H_0}\mathsf H/a\)。用 SU29 及
\(\|(I-e^{-(t+1)H_0})\mathsf H\|_{\rm HS}^2\le C(t+1)/L^2\)
即得。由 \({\bf T}(I+S_*)^{-1}{\bf T}^*\preceq I\)，
\[
 {\bf W}^*\zeta^2{\bf W}
 \ \succeq\ {\bf W}^*\zeta{\bf T}(I+S_*)^{-1}{\bf T}^*\zeta{\bf W}
 \ =\ a^{-2}{\bf Q}(I+S_*)^{-1}{\bf Q}+o_{\rm tr}(M).
\]
这里余项的迹范数为 \(o(M)\)，用两份 Hilbert–Schmidt 的乘积界。

另一方面，记
\[
 Y=\frac{\beta Z_*}{\Lambda(R_0)}
           \mathsf A^* R_a B_{D,s_0} R_a\mathsf A .
\]
有 \(M^{-1}\operatorname{tr}(Y-c{\bf W}^*\zeta^2{\bf W})_-=o(1)\)。否则取负谱投影的一组正交基 \(P\)，令 OD42 第二行的 \(h=\mathsf A P/\sqrt M\)。它的范数至多一，点规不变，且 \(\|\zeta{\bf W}P\|_{\rm HS}^2/M\) 必有正下端。OD43 的上端照旧。直接从 OD42 证明中保留 \(c\|\zeta{\bf W}P\|_{\rm HS}^2/M\)，无需以配对再降一次，得矛盾。最后 OD45 的逆序比较给
\(\beta({\bf Q}^{\,\theta}-{\bf Q})/(\theta\Lambda(R_0))\succeq aY/2\)，得证。

**维数。** 若 \(p(bZ_*)\) 沿子列有正下端，则 \(Q_a\) 有正下端，
\(Q_a=\sum_j p_j{\bf Q}_{jj}\le5\operatorname{tr}{\bf Q}/(4M)\)。由 \(0\preceq{\bf Q}\preceq I\)，存在 \(q,\alpha>0\) 使 \({\bf Q}\ge q\) 的谱空间至少有 \(\alpha M\) 维。再要求 \({\bf Q}z\) 落在 \(S_*\le K\) 部分，损失至多 \(CM/K\) 维。取固定 \(K\) 足够大，余下的方向满足
\(\langle z,{\bf Q}(I+S_*)^{-1}{\bf Q}z\rangle\ge q^2|z|^2/(1+K)\)。
预定任意**固定有限个**更新选择，包括四轴的逐层时间键及逐片空间边。每项在 OD47 中删去负部超过上述下端乘 \(c_a/2\) 的谱空间，共损失 \(o(M)\) 维。因此有同一 \(\Omega(X)\) 维的硬号系数空间，其上每份重复更新的费用差至少为
\(c\theta\Lambda(R_0)|z|^2/\beta\)。特别在四个轴上都取单位速率的逐层时间键重抽，由 OD46 同时得到
\[
 \boxed{\quad
 \langle z,({\bf Q}_{{\rm sp},i}-{\bf Q})z\rangle
        \ge c\,\frac{\log\beta}{\beta}|z|^2,\qquad i=1,2,3,4 .
 \quad}                                                         \tag{OD48}
\]
这给只读空间片的近零标量替代一项额外费用。它适用于带原硬号平方偏差的变分问题。§9.7 另以热浴扫描与扩散比较指定边值的两集合容量。若原硬号在 \(bZ_*\) 尚未开始改变，维数论断不随之成立。

### 9.5　固定总时长内的重复更新

仍假定 \(p(bZ_*)\) 有正下端。预定总时长 \(2a Z_*\)。仅在中央一段长度 \(u=\sigma Z_*\) 内加开更新钟，其余时刻照旧。取 \(0<\sigma\le\min(a,1)\)。记 \(B=B_{D,\infty}\) 为单位速率的逐层真重抽，\(B_1=B_{D,1}\) 为逐层的一次单位扩散。也允许取逐边版本，取 \(j=4,d=1\)，\(J\) 为单轴，或把几个单轴的逐边钟相加。始终有 \(B\succeq B_1,\ B_1\preceq H_0\)。设 \(v_0=e^{-aZ_*H_0}h,\ v=e^{-(a-\sigma/2)Z_*H_0}h\)，记 \(\epsilon=\log\beta/\beta\)。OD44 在 \(s=1\) 给
\(\langle v_0,B_1v_0\rangle\ge c\epsilon/Z_*\)。这适用于逐层时间键、逐片空间边及每个轴的逐边钟。

以 \(C\) 表示所加生成元，亦即中央一段改按 \(H_0+C\) 运行。真实失配增量为
\[
 \Delta(C)=\langle v,(e^{-uH_0}-e^{-u(H_0+C)})v\rangle .
\]
设 \(R=(I+uH_0)^{-1}\)。对 \(C\succeq B_1\)，用 \(1-e^{-x}\ge x/(1+x)\)、\(1-e^{-x}\le x\) 及 OD45 的逆序比较得
\[
 \begin{split}
 \Delta(C)
 &\ge \tfrac u2\langle Rv,B_1 Rv\rangle-u^2\|H_0v\|^2\\
 &\ge \tfrac u4\langle v_0,B_1 v_0\rangle-C_a\sigma^2 .
 \end{split}                                                     \tag{OD49}
\]
末行用 \(\|H_0 v\|\le C_a/Z_*,\ \|H_0^{1/2}(Rv-v_0)\|\le C_a\sigma/\sqrt{Z_*}\)，两者都由谱定理。取 \(\sigma=\kappa\epsilon\)，\(\kappa>0\) 充分小且固定，则 **各层真重抽**的 \(\Delta(B)\ge c\epsilon^2\)，时间键和空间边均可各自单独使用。常数允许依赖失配下端。

对于 \(C=B_1\)，以及下节的逐边真热浴 \(C=\sum_{e\in E}(I-P_e^{\rm cond})\)，还可取
\[
 \sigma=\kappa\sqrt{\epsilon},\qquad \Delta(C)\ge c\,\epsilon^{3/2}.
 \tag{OD50}
\]
这里 \(E\) 可为任意非空轴组上的全部正边，\(B_1\) 对应于这些边的逐边单位扩散。证法如下。记 \(T(r)=e^{-rH_0}v,\ U(r)=e^{-r(H_0+C)}v,\ Z=T-U\)。由 \(Z'=-H_0 Z+C U\) 及 Duhamel 式，
\[
 \begin{split}
 \Delta(C)&=\int_0^u\langle T(u-r),C U(r)\rangle\,dr,\\
 \int_0^u\langle T(r),C U(r)\rangle\,dr
 &=\int_0^u\big(\|C^{1/2}U(r)\|^2+\|H_0^{1/2}Z(r)\|^2\big)\,dr
                        +\tfrac12\|Z(u)\|^2 .
 \end{split}
\]
将第一行的 \(T(u-r)\) 换为 \(T(r)\)，用 Cauchy 付第二行首项的一半，另付
\(\tfrac12\int_0^u\|C^{1/2}(T(u-r)-T(r))\|^2\,dr\)。
该项至多 \(C_a\sigma^3\)。对 \(C=B_1\) 直接用 \(B_1\preceq H_0\)。对逐边真热浴用下节 OD51 的低谱上端及全谱粗界。差分 \(T(u-r)-T(r)\) 的 \(H_0^{1/2}\) 范数至多 \(C_a\sigma/\sqrt{Z_*}\)，超过固定谱窗的部分还多 \(C_a e^{-c_a Z_*}\) 因子。由 \(B_1\preceq C,H_0\) 及 \(T=U+Z\)，得到
\[
 \Delta(C)\ge\tfrac14\int_0^u \|B_1^{1/2}T(r)\|^2dr-C_a\sigma^3
       \ge \tfrac u8\langle v_0,B_1v_0\rangle-C'_a\sigma^3 .
\]
取 \(\kappa\) 足够小即得。这里始终比较同一固定总时长，只对中央一段指定了额外时钟。

### 9.6　全部低根与按任意预定次序的完整热浴扫描

本节回到 OD3 的有限格，只要求 \(L\ge6\) 和 \(\beta\) 充分大。对每条原边，\(P_e^{\rm cond}\) 是给其它边的条件期望，\(Q_e=I-P_e^{\rm cond}\)。文字内简记 \(P_e^{\rm cond}\) 为 \(\mathsf P_e\)，避免与方向投影 \(P_i\) 混淆。令 \(G_{\rm hb}=\sum_e Q_e\)，这是各边以单位速率独立开钟的原热浴生成元。存在绝对常数 \(c,C,\tau>0\)，有
\[
 \boxed{\begin{gathered}
 c\,H_0(I+H_0)^{-1}\preceq G_{\rm hb}\preceq C\beta H_0,\\
 \langle f,G_{\rm hb} f\rangle\le C\langle f,H_0 f\rangle
        \qquad (f\in {\bf1}_{[0,\tau]}(H_0)L^2).
 \end{gathered}}                                                 \tag{OD51}
\]
由极小极大，若 \(\lambda_j(H_0)\le\tau\)，则
\(c\lambda_j(H_0)/(1+\lambda_j(H_0))\le\lambda_j(G_{\rm hb})\le C\lambda_j(H_0)\)。
这里取变分根。对 \(G_{\rm hb}\) 固定充分小阈值以下的谱投影，第一行还直接给有限维，因为 \(H_0\) 有紧预解。可在共同归约的点规及平移扇区内取根。

**证明。** 逐边 Bochner 展开给
\[
 \sum_e\|L_e g\|^2
 \le \|{\cal D}^{\,2}g\|^2+C\|{\cal D}g\|^2
 \le \|H_0 g\|^2+C'\langle g,H_0 g\rangle .
\]
首项仅取同边的 Hessian 块，第二式用 OD1 的交织和 \(\|B\|\le24\)。取 \(g=(I+H_0)^{-1}f\)，因 \(\mathsf P_e L_e g=0\)，
\[
 \langle f,H_0 g\rangle^2
 =\left|\sum_e\langle Q_e f,L_e g\rangle\right|^2
 \le C\langle f,G_{\rm hb}f\rangle\,\langle f,H_0g\rangle .
\]
这得下端。对上端，\(r_e\) 为单边条件律的六钉合向量长度，\(z_e\le r_e\) 为该边六个面半迹之和。由 [WF17 前后的倾斜三球隙](../physical-forms162/README.md)，
\[
 \langle f,G_{\rm hb}f\rangle\le
 E_\rho\sum_e\frac{\beta}{2+\beta r_e/2}|{\cal D}_e f|^2 .
\]
在 \(r_e\ge6/5\) 处系数有常数上端。其余处用 \(\beta/2\)。若 \(f\) 在所列低谱窗，\({\cal D}f\) 在相同的一形式窗，故 PF23 给后者至多
\(C\beta e^{-c\sqrt\beta}\|{\cal D}f\|^2\)。这说明即使 \(\lambda_j\) 远小于 \(1/Z_*\)，所用比较也没有加性余项。

**真实首末比较。** 令 \(K\) 是连续执行 \(n\ge1\) 轮扫描的核，每轮按任意预定次序重抽每根原边至少一次至多 \(l\) 次。顺序可逐轮变化，允许与场及热浴抽样独立的随机顺序。允许把不共面的独立边一次同时重抽。这等于对应的单边条件投影逐个相乘。在函数上依次施加投影时，真实更新的时间顺序取反也符合相同条件。对任一实 Hilbert 值读数 \(h\) 有
\[
 \boxed{\qquad
 c_l\langle h,(I-e^{-nH_0})h\rangle
 \ \le\ \langle h,(I-K)h\rangle\
 \le C_l\langle h,(I-e^{-nH_0})h\rangle .
 \qquad}                                                         \tag{OD52}
\]
对任意离散报告 \(h=e_A\)，这就是首末失配的比较。特别 \(K\) 无需自伴。常数不随扫描轮数、每轮中独立色的分组数、\(L,\beta\) 改变。用 \(e^{-tG_{\rm hb}}\) 代替 \(K\) 也成立，右左的 \(n\) 同时换成 \(t\ge1\)。先证这一连续钟情形。低根下端用 OD51 第一行对 \(1-(I+tG_{\rm hb})^{-1}\) 作逆序比较，再用 \(x/(1+x)\asymp1-e^{-x}\)。标量上 \(t x/(1+x+t x)\ge \tfrac12 t x/(1+t x)\)。上端用 OD46 的完成平方方式，试
\[
            g={\bf1}_{[0,\tau]}(H_0)(I+tH_0)^{-1}h .
\]
由 OD51 第二行，
\(\|h-g\|^2+t\langle g,G_{\rm hb}g\rangle\le C\langle h,(I-e^{-tH_0})h\rangle\)。
常数允许依赖固定 \(\tau\)。

**扫描证明。** 先固定所有次序。记各个单边投影的中间值为 \(h_0=h,h_j=\mathsf P_{e_j} h_{j-1}\)，最终 \(h_N=Kh\)。记
\[
 p_K(h)=\langle h,(I-K)h\rangle,\qquad
 D=\sum_{j=1}^N\|h_{j-1}-h_j\|^2=\|h\|^2-\|Kh\|^2\le 2p_K(h).
\]
任一前缀及任一测试 \(g\) 有
\[
 |\langle g,h-h_k\rangle|
 \le \left(l n\,\langle g,G_{\rm hb}g\rangle\right)^{1/2}\sqrt D ,
                                                                    \tag{OD53}
\]
因为每份差都在对应 \(Q_{e_j}\) 的像内。以 \(g\) 为源再用自身测试得到
\(p_K(g)\le2ln\langle g,G_{\rm hb}g\rangle\)。\(p_K\) 是正二次型且至多 \(2\|\cdot\|^2\)。以上一段的 \(g\) 取 \(t=n\)，用平方根三角即得 OD52 上端。

下端需要每轮都完整。只看一轮，设这一轮的总平方损失为 \(D_r\)，末值为 \(v_r\)。则
\[
                    \langle v_r,G_{\rm hb}v_r\rangle
                               \le 18^2 l\,D_r .                 \tag{OD54}
\]
对固定原边 \(e\)，该轮最后一次施加 \(\mathsf P_e\) 后，\(Q_e\) 的读数为零。随后每根不共面边的投影与 \(Q_e\) 对易，故该范数不增。每根共面邻边至多增加这一步的差范数。只有十八根这样的邻边，每根至多出现 \(l\) 次。平方后 Cauchy，再对 \(e\) 求和，每步至多被十八根邻边计入，得到 OD54。这里对易性来自给定其余边后的两根条件独立。

选 \(D_r\le D/n\) 的一轮。令 \(g={\bf1}_{[0,\tau]}(H_0)v_r\)。由 OD51、54，
\[
 \|v_r-g\|^2+\langle g,H_0 g\rangle+\langle g,G_{\rm hb}g\rangle
                          \le C_l D/n .
\]
用 OD53 在该轮结束处测试这个 \(g\)，得 \(|\langle g,h-v_r\rangle|\le C_l D\)。由正交及到该处的损失不超过 \(D\)，
\[
 \|h-g\|^2
    =\|h\|^2-\|g\|^2-2\langle g,h-v_r\rangle\le C_l D.
\]
故 \(\langle h,(I-e^{-nH_0})h\rangle\le2\|h-g\|^2+2n\langle g,H_0g\rangle\le C_l p_K(h)\)，得证。独立选序时最后再平均。若随场选择下一根边，一般无法对整条路径按这样的预定投影乘积计算。

这把 SU33 的固定失配条件和 OD44–48 的前提直接转给完整扫描。对于 \(n\) 为固定倍 \(Z_*\) 的整数取整，可用 \(n/Z_*\) 两侧固定正倍数夹住。若候选慢支使同一时段的原扩散首末失配趋零，所有这些完整扫描的失配也一致趋零。反向亦成立。OD51–54 没有把任一方向的比较换成物理传递根。

### 9.7　原平台之间的真实容量与多次观察的首次离开

写 \(T=e^{-nH_0}\)，\(E(f)=\langle f,(I-T)f\rangle\)，\(K\) 取 OD52 的任意 \(n\) 轮核。以下结论也适用于单位速率连续热浴 \(K=e^{-nG_{\rm hb}}\)。先有
\[
 \left|\langle f,(I-K)g\rangle\right|\le C_l\sqrt{E(f)E(g)},\qquad
        \|g\|^2-\|K g\|^2\ge c_l E(g).                           \tag{OD55}
\]
对第一式，取 \(f_0={\bf1}_{[0,\tau]}(H_0)(I+nH_0)^{-1}f\)。由 OD51，
\(\|f-f_0\|^2+n\langle f_0,G_{\rm hb}f_0\rangle\le C E(f)\)。
用 OD53 估 \(f_0\) 与 \((I-K)g\) 的配对，再对差用
\(\|(I-K)g\|^2\le2p_K(g)\) 和 OD52。第二式直接对 \(K^*K\) 用 OD52，这是 \(2n\) 轮的完整扫描，反序也可用。连续钟则用自伴正性和 OD52。常数不随 \(n\) 增长。

**两平台容量。** 给任意不交的可测原场事件 \(A_0,A_1\)，两者均有正质量。只在每 \(n\) 轮末读一次，或对原扩散每隔 \(n\) 读一次。用同一个核连续作这些读数，设 \(\tau_j\) 为首次命中 \(A_j\) 的观察编号，\(\tau_0^+\) 从编号一开始计。定义
\[
 {\rm cap}_K(A_0,A_1)=
           \int_{A_0}\Pr_x^K(\tau_1<\tau_0^+)\,d\rho(x).
\]
则
\[
 \boxed{\quad c_l\,{\rm cap}_T(A_0,A_1)
 \le {\rm cap}_K(A_0,A_1)\le C_l\,{\rm cap}_T(A_0,A_1).\quad}       \tag{OD56}
\]
固定格的完整扫描各条件密度光滑严格正，至少更新每根一次，因此有只依赖该固定格和步数的严格正小化常数。连续钟也有正概率恰按一次完整次序更新。原扩散为紧连通流形上的椭圆热核。因此以下命中函数可直接由首次读到任一平台定义。令 \(u=\Pr_x^K(\tau_0<\tau_1)\)。它在两平台上取一、零，在外部满足 \(u=K u\)。故任一有相同边值的 \(f\) 满足
\[
 {\rm cap}_K(A_0,A_1)
       =\langle u,(I-K)u\rangle=\langle f,(I-K)u\rangle .
\]
对 \(T\) 由自伴性和相同的调和方程得
\({\rm cap}_T(A_0,A_1)=\inf_f E(f)\)。左界用 OD52 作用于 \(u\)。右界用 OD55 的交叉配对，
\({\rm cap}_K\le C_l\sqrt{E(f){\rm cap}_K}\)，最后取下确界。这比较的是非可逆 \(K\) 本身的真实事件。

**多次观察。** 可以逐段更换 \(K_1,\ldots,K_m\)，每段各含 \(n\) 轮，顺序仍须预定或独立选定。对任一原场集合 \(A_0\) 记
\[
 q_K(A_0,m)=\Pr_\rho(U_0\in A_0,\ \exists j\in\{1,\ldots,m\}:U_j\notin A_0).
\]
则
\[
 \boxed{\quad
 q_K(A_0,m)\ \asymp_l\
 \inf_{g=0\ {\rm on}\ A_0^c}\big(\|{\bf1}_{A_0}-g\|^2+m E(g)\big)
 \ \asymp_l\ q_T(A_0,m).
 \quad}                                                         \tag{OD57}
\]
\(q_T\) 每段都用同一 \(T\)。常数与 \(m,n\)、平台质量和形状无关。将 OD57 对任意离散号的各原像求和，真实观察中**至少一次改变初号**的概率就有相同的两侧比较。包括离开后又回到原号的路径。不计观察间隔内未被读到的变化。

证明时以相反次序处理段核，令 \(u_0={\bf1}_{A_0}\)，
\(u_j={\bf1}_{A_0}K_{m+1-j}u_{j-1}\)。
由路径展开，
\(q=q_K(A_0,m)=\langle u_0,u_0-u_m\rangle\)。
\(0\le u_j\le u_0\)，其积分不增，故 \(\|u_0-u_j\|^2\le q\)。用 OD55 后式逐段求和，
\[
 \sum_{j=1}^m E(u_{j-1})
       \le C_l(\|u_0\|^2-\|u_m\|^2)\le 2C_l q .
\]
选一份 \(u_{j-1}\) 使能量至多 \(2C_l q/m\)，即得所写下确界至多 \(C'_l q\)。另一方向以任一允许的 \(g\) 测试，OD55 前式给
\[
 q=\langle u_0-g,u_0-u_m\rangle
     +\sum_{j=1}^m\langle g,(I-K_{m+1-j})u_{j-1}\rangle
 \le \|u_0-g\|\sqrt q + C'_l\sqrt{m E(g)q}.
\]
这就给上端，取各段 \(K_j=T\) 用同一证明。因为常数对所有预定次序相同，最后可对独立于场及样本的整段选序再平均。OD56 若选用随机次序的混合核，则各段按该核重抽次序。

### 9.8　覆盖全部边的分块更新可给固定的失配增量

对任一把所有原边分成不交组的分割 \(\mathcal P\)，并不需要各组内部条件独立。有
\[
 \sum_{D\in\mathcal P}(I-e^{-L_D})
             \succeq c H_0(I+H_0)^{-1}.
 \tag{OD58}
\]
确实 OD51 下端证明中的 Bochner 和式可以逐组应用。保留同组的 Hessian 块总平方至多全平方，势的各主块算子范数仍至多二十四。用同一 \(g=(I+H_0)^{-1}f\)，对
\(\langle f,H_0g\rangle=\sum_D\langle f,L_D g\rangle\)
按 OD12 和 Cauchy 估计，得
\[
 \langle f,H_0g\rangle^2
 \le \left(\sum_D{\cal E}_{D,1}(f)\right)
          \left(\sum_D \|L_Dg\|^2+\langle g,H_0g\rangle\right)
 \le C\left(\sum_D{\cal E}_{D,1}(f)\right)\langle f,H_0g\rangle .
\]
这给出与组数无关的下端。长时真条件重抽也有同一侧的界。

在 OD49 的固定总时长上，用这样的各组单位速率真条件重抽。若 \(p(b Z_*)\) 沿子列有正下端，则**存在固定 \(\sigma>0\) 使失配增量也有固定正下端**。并且可将所有组再分成 \(k\) 类，中央时段一开始独立均匀选**一类**，在整个中央时段只开这一类的钟。对固定有限 \(k\) 仍有相同结论。特别可选逐层时间键和逐片空间边两类。证明是把 OD49 对各类取平均。各类的单位扩散和均不超过 \(H_0\)，相加后由 OD58 控制。由 OD44 后的谱尾论证，有
\(\langle v_0,H_0(I+H_0)^{-1}v_0\rangle\ge c/Z_*\)。
故平均增量至少 \(c\sigma/k-C_a\sigma^2\)，选充分小的固定 \(\sigma\) 即可。这里取各类的平均。若要求每个预定的单类都严格增加，OD49 的短中央时段和较小下端仍有作用。

## 10　前轮核查、适用边界和复算

**SU1–39 的独立核查。**

* SU5–8 中 \(Y_{ij}(x)\) 以同一首点取向，逆序即取负。六条三步路按 \(ijk,jik,jki,kji,kij,ikj\) 环排，相邻积的六份虚部之和是 \(-d_UY\)，积为一。截断乘在面基点，平移一格才须付 \(C/r\) 的权差。延零后四维标量 Sobolev 可直接作用于 \(|W|\)，边界在较大盒内。小作用项的系数 \(C(a+\sqrt a)\) 可吸收，无需对整场取对数。
* SU20a 的大锚过渡区，在附近力都小的条件下导数平方费用为 \(O(\beta^{-1/4}\log^2\beta)\)，坏力区也可用 \(\sum_g|d_g A_z^+|^2\le C A_z^+\) 的粗界。两套网分别有界重叠。\(r_+^4\log\beta=o(\beta)\)，对 SU19 最宽档所得新误差为 \(O(\beta^{-1/48}\log\beta)\)。SU24 的下端 \(R_{\rm box}\gtrsim\beta^{7/12}/m\) 足够。SU23、25 只比较同一系数的两个像，不能用它们估 \(H_1 v\) 的强范数。
* SU36–39 用的是 \(\beta E[v_s v_s^\top\mid U_s]\)。给场高斯动量的 SU38 有 \(\beta E[v v^\top\mid U]=B(U)B(U)^\top\)。位置的加权散度与动量的高斯散度反号，反转动量给时间反演。重发独立高斯时位置整步可逆。对 \(c_s=0,d_s=1\)，\(w^2=\epsilon_m T^2\)。单步率和同核重复的终端失配上端由 KT7–9 付 \(O((1+w/L)/X)\) 的首末错标，未把该项逐步乘 \(k\)。压到负幂的对数下端必须保留 \(T^2\epsilon_m\le c Z_*\)。仅固定正概率失配时，超出这个单步范围已满足所需下端。未发现这一范围内的致命缺口。

**物理反查。** 紧 \(U(1)\) 中四元数的两个乘法合并。平坦、两根空间边同速时 OD15 保留的非零项消失。平坦角、绕数和整数通量须保留，不能将圆上的常速度一形式计作单值标量的精确梯度。用 [C36–39](../physical-cross118/README.md) 和 BA §10 所列的真紧圆检验，在 \(B_0\log(1/a_{\rm lat}), B_0>8\) 的取法下先固定物理盒加细，有 \(X\to\infty\) 而普通 S1 失败。具体地，\(v_j=\coth(\pi j/32)\)，单色与三色的 \(K(2)/\sqrt{K(1)K(3)}\) 上极限分别至多 \((2\sqrt{v_1v_3}/(v_1+v_3))^{2b_0}\)，其中 \(b_0=1,3\)，均严格小于一。

三色自由 Maxwell 同样没有 OD24 的颜色括号。第一非零纵波满足 \(a_{\rm lat} E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x)\)。每盒先加细，方盒 \(x=Y\) 给 \(Y E=2\pi\)，固定 \(Y,Z\) 后 \(x\to\infty\) 给零。去谐和横向高斯的零动量配对辅助根分别满足 \((Y/a_{\rm lat})^2\lambda\to8\pi^2\) 和零。固定耦合保留三色整数通量、时间按 \(x\) 同放且 \(Z\) 固定时，方盒的 \(X\asymp x^3\)，仅拉长 \(x\) 时 \(X\) 有界。 固定这两个伸长次序，若以 \(j\rho x\) 为时间，保留整数电磁通量时每个空间边长 \(\ell\) 给因子
\[
  [\Theta(j\rho g^2\ell^2/(YZ))\Theta(j\rho g^{-2}\ell^2/(YZ))]^3,
       \qquad \Theta(t)=\sum_{n\in\mathbb Z}e^{-\pi t n^2}.
\]
对 \(x=Y\to\infty\) 而 \(Z\) 固定，短边项为 \((x/(j\rho Z))^3(1+o(1))\)，它的 \(K(1)K(3)/K(2)^2\) 趋 \(64/27\)。对 \(Y,Z\) 固定只放长 \(x\)，短边项固定。不能从方盒的无量纲值推断长盒正隙。

四维固定形状共形窗口若有有限极限热迹、真空及正激发，热秩有界，\(\log K\) 严格凸，仍与普通 S1 有界支相容。含物质的 Banks–Zaks 或热边界超对称模型没有本稿的纯 Haar 单面密度。固定短边 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界满足 \(Z_c/u_n\to0\)。C39 的 \(2s\times R'\times R'\) 原 Ising 反查在固定 \(s\ge6\) 后增 \(R'\)，任何固定有限正逆温均能有很大的两片读数，不能据此识别临界。 具体有两片亲和度 \(\alpha_{R'}\le e^{-c_{\beta,s}^2(R')^2/72}\)，\(K(1)\ge\alpha_{R'}^{-2/3}\)，此处 \(c_{\beta,s}>0\) 不要求对 \(s\to\infty\) 一致。

**局限。** OD3 排除整个近零空间由只读空间边的精确慢函数实现，OD4–6 排除 SU 留存方向的任意非平凡四向分组不付这些代价。两者都容许近零根本身很多，也容许 BA28 的领先括号完全支付。OD44–45 的失配增加量可以趋零，且只有基准实际读数出现固定失配时才推出所列量级。尚未取得原真片的快失配上端、普通 S1 的证明、指定相物理正隙或单尺度 32。

**本地复算。** 在本目录执行下列命令，依赖 Python 和 NumPy。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -I -B check.py
~~~

脚本用逐电面的四元数插入、三色动量矩阵、去原点奇性的四维求积、有限维高斯和分数幂次复核 OD15、20–40。离散首末事件、指数时长、固定区间和压缩变分另外用不对易矩阵复核。最后在六个二值点的周期最近邻 Gibbs 律上直接做 60 组扫描段，比较投影损失、命中概率、调和延拓和首离事件。这一步检验 OD52–57 的核次序和型比较方法。Wilson 的 OD51 低谱上端依赖 PF23 及 WF17。无生产场抽样，有限数值没有替代谱窗、分部和共同限序。
