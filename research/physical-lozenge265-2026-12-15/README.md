# 第 265 轮　首部合并正列后，补部必须保留哪些整列激发谱

2026-12-28，式号 LZG。[两向同一投影 RFL](math_tools/handoffs/2026-12-15/physical-glide264/README.md) · [条件分离秩 PVT](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) · [补部顶根 SMM](math_tools/handoffs/2026-12-15/physical-summit265/README.md) · [交叉给定 CBR](math_tools/handoffs/2026-12-15/physical-crossbar265/README.md) · [局部反例 TFL](math_tools/handoffs/2026-12-15/physical-torusfoil265/README.md) · [输入和复算](math_tools/handoffs/2026-12-15/physical-lozenge265/INPUT.md)

**问题。** 一个保持非负的闭包投影可以把许多不交正列压成一列。丢掉的方向在高热能处是否还能看见？补部不保持非负，直接把首部的正核证明套给补部会出错。

本轮沿三条线核对同一原史。

* 固定空间，在任一能级由下向上取尚余部分的首个不交正基。若首部把其中 \(m\) 列合成一列，则这列所带的首部**全部**正热根和每个整数动量都至少在原表出现 \(m\) 份，补部至少保留 \(m-1\) 份。各份与点规、空间平移及全热步相容。中心翻层在份数指标上作真实置换，另有上层自身的中心作用。见 LZG8–17。
* 直接把横向中心正负号加在两轴换切和斜切上。中心差迹在全表及首部各有一个二选一结论。它或在全部长宽、全部实移缝上严格正，或所有热根的每个整数动量内两号都严格等数。LZG24–32 给判据和有限次下界。这个结论还约束被首部整组杀掉的方向。
* [SMM1、39](math_tools/handoffs/2026-12-15/physical-summit265/README.md) 分别在补部和它的两个中心号上证明最高根只能有偶动量。[CBR2](math_tools/handoffs/2026-12-15/physical-crossbar265/README.md) 在另一轴也开窗，按每个非平凡主角平面量出交叉给定要增加的条件秩。[TFL](math_tools/handoffs/2026-12-15/physical-torusfoil265/README.md) 构造一个局部格模型，在普通半周缝上补部迹可为负。该模型用变秩群和额外场，不能用来判定本题的动力学。

## 1　只用同一原史的正热列

普通四维各向同性基本表示 \(SU(2)\) Wilson 圆，正键概率 Haar，反键取逆，正向面各计一次，作用为 \(\beta\sum_p(1-\operatorname{ReTr}U_p/2)\)。真实时间键全积。沿原提取、指定相，取普通全尾 S1 有界支，单位长、空间 \((4,8,32)\) 的热概率 \(p\) 满足
\[
             X=(\sum p_i^2)^{-1}=O(1),\qquad
                X\sum p_i(Xp_i-1)^2=O(1).                         \tag{LZG1}
\]
以 \(2^j u_0\) 量长。每次先给定正长有限菜单、正空隙及整步，比对同一裸格，沿共同晚外盒、各自充分细格和随后升层的顺序取星限。可用共同保尾超滤。以下用 [RFL2–4、28–36](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的同一四体积扣除、普通正热步与固定正长保尾。给定 \(x\) 长 \(L\)，旁轴长 \(8,32\)。在沿 \(t\) 读的正热列空间 \(\mathcal H_L\) 上写
\[
 T_s=T_s^L,\quad U_\theta=\text{横移 }\theta L,\quad
 R=\mathcal R_L=Q_L=C_L,\quad R_1=R,\quad R_0=I-R.                 \tag{LZG2}
\]
\(R\) 是保持函数非负的正交投影，\(R_i\) 与热步和空间平移对易。\(R_0\) 的核不要求非负。\(Z\) 翻转穿过一层的全部 \(x\) 键。由 [FC22](math_tools/handoffs/2026-12-15/physical-fibercut248/README.md) 和 [SMM38](math_tools/handoffs/2026-12-15/physical-summit265/README.md)，它在 Gauss 列上与层位无关，保非负，是对易的实酉对合。实空间上证明序性质，取复化读整数动量。\(T_s\) 在热列上单射，原极限空间其余方向取零。不假定有限裸格有精确的低能重数。

## 2　按不交正列拆开首部

### 2.1　两个层次的分解

沿用 [LCT6–7](math_tools/handoffs/2026-12-15/physical-contiguity242/README.md) 的分解，限于那里的谱尾及正核论证。固定 \(L\)，在尚余空间取最高单位热根的不交非负正交单位基，逐次划去每列生成的序理想。每个正门槛以上仅有限步，所得为
\[
  \mathcal H_L=\bigoplus_i H_i,\quad
  H_i=\overline{\{v\in\mathcal H_L: |v|\le C_v\xi_i\}},\quad
  T_1\xi_i=a_i\xi_i,\quad \|\xi_i\|=1.                             \tag{LZG3}
\]
实空间物理投影是正时间降至零的强极限，保持非负。对任一保持非负的正交投影 \(P\)，由 \(|Pv|\le P|v|\) 和范数知值域对绝对值封闭。因而物理空间和 \(R\) 的像都是向量格。不交理想的投影 \(\Pi_i\) 满足 \(0\le\Pi_i v\le v\) 对 \(v\ge0\) 成立。每个 \(H_i\) 约化热步，最高根只有 \(\xi_i\) 一列。任一非负单位热本征向量在 \(H_i\) 的非零部分与 \(\xi_i\) 的内积必严格为正，故只能同根且成比例。这里用到 \(v\in H_i,\ v\ge0,\ \langle v,\xi_i\rangle=0\Rightarrow v=0\)，由理想定义直接得到。

各 \(U_\theta\) 在每一批同根正射线上作连续置换，故逐列固定，并保持每个 \(H_i\)。\(Z\) 则给对合置换 \(\tau\)。因为 \(R\xi_i\ge0\) 且热根相同，\(R\) 在所有这些射线上由分根的实非负正交投影描述。去掉零行，在它的正元图中取连通分量 \(B\)。幂等性把每条路径压成一条正边，每个这样的有限块严格正，所有非零本征值均为一，故秩一。可得
\[
  R\xi_i=\sqrt{w_i}\,\eta_B,\quad
  \eta_B=\sum_{i\in B}\sqrt{w_i}\,\xi_i,\quad
       w_i>0,\quad \sum_{i\in B}w_i=1 .                            \tag{LZG4}
\]
这里的 \(B\) 只指 LZG4 的分量，不是 [NCK25](math_tools/handoffs/2026-12-15/physical-necklace257/README.md) 的观测等价组。记 \(D=\{i:R\xi_i=0\}\)。在 \(D\) 上整个理想被消去，在 \(B\) 上 \(R\) 把 \(\bigoplus_{i\in B}H_i\) 送回自身。确实先对 \(|v|\le C\eta_B\) 或 \(|v|\le C\xi_i,\ i\in D\) 使用保正序，再取闭包；自伴性给约化。故
\[
        R\mathcal H_L=\bigoplus_B V_B,\qquad
             V_B=R\left(\bigoplus_{i\in B}H_i\right).              \tag{LZG5}
\]

### 2.2　分量内的权重不能随激发态改变

在 \(V_B\) 上写 \(N_i=R\Pi_i|_{V_B}\)，\(i\in B\)。由 \(R\) 保非负且 \(Rv=v\)，
\[
    0\le N_i v\le v\ (v\ge0),\qquad
          N_i\eta_B=w_i\eta_B .                                    \tag{LZG6}
\]
这两句已足够。对任意实 \(v\in V_B,\ |v|\le C\eta_B\)，任一实数 \(a\)，由 \(|v-a\eta_B|\in V_B\) 得
\[
   |N_iv-w_i v|\le (1+w_i)|v-a\eta_B|.                             \tag{LZG7}
\]
把右端在 \([-C,C]\) 的有限网点中逐点取最小值，上界为 \((1+w_i)\) 乘网距再乘 \(\eta_B\)。只用了有限格运算，网距可在星限之后趋零。这些 \(v\) 稠密，因任意 \(V_B\) 列可先按 LZG3 逼近再施 \(R\)。复化后仍有
\[
            \boxed{\quad R\Pi_i R|_{V_B}=w_i I_{V_B}.\quad}          \tag{LZG8}
\]
这一步排除了只在顶根算一次权重、随即把权重不加证明用到所有激发根的跳跃。

令 \(m_B=|B|,\ e_i\) 为坐标列，\(w_B^{1/2}=(\sqrt{w_i})_{i\in B}\)，定义
\[
 \begin{split}
   J_i v&=w_i^{-1/2}\Pi_i v,\qquad
   J_B(e_i\otimes v)=J_i v,\qquad
   J_B(w_B^{1/2}\otimes v)=v,\\
   R J_i v&=\sqrt{w_i}\,v,\qquad
   J_B^*J_B=I_{\mathbb C^B\otimes V_B}.
 \end{split}                                                       \tag{LZG9}
\]
等距性来自 LZG8 及不同理想正交。\(J_i\) 保持热步、全部平移和实结构。若 \(Y\) 是保持各 \(H_i\) 且与 \(R\) 对易的有界算子，则 \(YJ_i v=J_i Yv\) 对 \(v\in V_B\) 同样成立。特别可取切片上留正宽横缺口的一致有界乘子压到热列，前一性质来自序理想，后一性质由缺口内的 [RFL3](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 强实现得到。允许这类压缩算子的有限乘积、伴随、线性组合及一致有界的强极限。未断言跨越整个横圈的任意乘子有后一性质。

令 \(W_i=H_i\ominus J_i V_B\) 对活动 \(i\) 定义。写出精确正交分解
\[
 \boxed{\displaystyle
 (I-R)\mathcal H_L=
 \bigoplus_{i\in D}H_i\ \oplus\
 \bigoplus_B J_B\big((w_B^{1/2})^\perp\otimes V_B\big)
 \ \oplus\ \bigoplus_{i\notin D} W_i .}                           \tag{LZG10}
\]
\(W_i\) 中的向量与整份 \(R\mathcal H_L\) 正交，因为内积可先在第 \(i\) 项取 \(\Pi_i\)。每个 \(W_i\) 约化热步和平移，允许为空。没有使用 \(W_i\) 的核保非负。

### 2.3　中心号、动量与可查的不等式

\(\tau\) 保持 \(D\)，置换各块 \(B\)，有 \(w_{\tau i}=w_i,\ Z V_B=V_{\tau B}\)，故
\[
          ZJ_i v=J_{\tau i}Zv,\qquad Z W_i=W_{\tau i}.             \tag{LZG11}
\]
以下可固定任一正根和任一整数动量，也可固定它们的任意有限集合 \(\mathcal E\)。以 \(n(H)\) 记相应子空间的维数，对 \(Z\) 不变的 \(H\) 用 \(n_\pm(H)\) 区分中心号。LZG10 首先给出
\[
 n((I-R)\mathcal H_L)\ge
      \sum_{i\in D}n(H_i)+\sum_B(m_B-1)n(V_B).                      \tag{LZG12}
\]
若 \(\tau B=B\)，写 \(j_B=\#\{i\in B:\tau i=i\}\)。在该块的补部除 \(W_i\) 外，两号计数恰为
\[
    \left(\frac{m_B+j_B}2-1\right)n_\pm(V_B)
              +\frac{m_B-j_B}2 n_\mp(V_B) .                         \tag{LZG13}
\]
若 \(\tau B\ne B\)，两块合在一起扣掉两份首部后，每号恰留 \((m_B-1)n(V_B)\) 份，仍另计 \(W_i\)。被杀的两只互换理想也按每号一份计算。上述各式直接由置换模去掉固定单位向量所得。

对固定热长 \(s>0\)，LZG12–13 可逐项乘实际热权求和。特别若所有活动块都满足 \(m_B\ge m\)，在该空间有
\[
 \mathcal Z_0(s,L)\ge (m-1)\mathcal Z_1(s,L)+
                       \operatorname{Tr}(\Pi_D T_s),\qquad
                 \Pi_D=\sum_{i\in D}\Pi_i.                         \tag{LZG14}
\]
这里 \(\mathcal Z_i(s,L)=\operatorname{Tr}(R_i T_s)\)。假设 \(m_B\ge m\) 若只在某一批顶根成立，右侧首部只能算这些块带的 \(V_B\)。

还有一条实用的消元。若首部某个固定块 \(B\) 满足 \(\tau B=B,\ j_B=0\)，则在该块全空间的每一能量和动量上中心正负必等数，且补部的两号差恰为首部两号差的负数。更一般记 \(\chi_H=\operatorname{Tr}_{H\cap\mathcal E}Z\)，把 \(\mathcal E\) 也用作其张成空间。逐个固定块有
\[
 \chi_{\oplus_{i\in B}H_i}= j_B\chi_{V_B}+
                 \sum_{i\in B:\tau i=i}\chi_{W_i}.                 \tag{LZG15}
\]
这使相邻多层的扇区重数可以逐根比对，无须配对不同周长上的本征向量。

### 2.4　标准空间的必付份数

在长度 \(4\) 的横墙按 [PVT55–56](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 取原最高热根 \(a\) 的 \(r_0\) 个不交正列。以 \(d_i=\|R\xi_i\|^2\)，由 LZG4，\(d_i=0\) 或 \(d_i=w_i\)。活动列数不超过 [NCK25](math_tools/handoffs/2026-12-15/physical-necklace257/README.md) 各图独立数之和。若原图缺额为 \(\Delta\)，则
\[
        h_D:=\#\{i:a_i=a,\ i\in D\}\ge \Delta .                   \tag{LZG16}
\]
对这一最高根记 \(h_F\) 为活动块数，\(h_J\) 为固定活动块数，\(h_Z\) 为固定原列数。中心差在最高根上整体为 \(h_Z\)，首部为 \(h_J\)，补部为
\[
        h_Z-h_J=
       \#\{i\in D:a_i=a,\tau i=i\}
          +\!\sum_{B:\,a_B=a,\,\tau B=B}(j_B-1),                  \tag{LZG17}
\]
其中 \(a_B=a_i\) 对 \(i\in B\)。总补份数恰为 \(r_0-h_F\)。若 \(h_Z=0<h_J\)，LZG17 强制负差，不能把补部的中心差当成非负计数。LZG16 对 \(\Pi_D\) 本身计数，以下会用到它的保非负性。

## 3　同一层中心号在普通切口与高斯斜切口上的位置

给 \(i=0,1,\ \sigma=\pm1\)，定义
\[
  R_{i,\sigma}=R_i(I+\sigma Z)/2,\qquad
  F_{i,\sigma}(s,L;\theta)=\operatorname{Tr}(R_{i,\sigma} U_\theta T_s).
                                                                    \tag{LZG18}
\]
在 \(t=0\) 的短横臂内，先放 [RFL3](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的 \(f_c^{[1]}=f_c,\ f_c^{[0]}=I-f_c\) 中一只，右方隔正距取第 \(j\) 层的全部 \(x\) 键作翻层，在右端前再留正空程。乘 \((I+\sigma Z_{x,j})/2\) 得强实现，两个因子逐格对易。

### 3.1　同一标记沿两轴读

以下先用格步。把切口下侧的 \(x\) 键取作实变量。上侧第 \(j\) 层 \(j\to j+1\) 的 \(x\) 键取负。含这些键的 \(xy,xz\) 面有两根变号，磁半权各自无变。只有底角 \((t,x)=(0,j)\) 的整排 \(tx\) 面基本迹变号。沿 \(x\) 读宽 \(B\) 的开带，将 \(x=j+1,\dots,B-1\) 的全部 \(t:0\to1\) 键变号作 Haar 换元，负号移到 \(x=B-1\) 的面，等价于在右墙翻 \(t:0\to1\) 键。每个 \(ty,tz\) 面有零或两根翻键。交线 \(y,z\) 键和 \(yz\) 四分之一权无变。\(f_c\) 的控制线、私变量均未动。于是从左墙映到右墙的开核恰为
\[
  D_B^s(f_c^{[i]}(I+\sigma Z_{x,j})/2)
     =\tfrac12(I+\sigma Z_{t,0})D_B^s(f_c^{[i]})
      \ \xrightarrow{\rm HS,*}\ R_{i,\sigma}^{\,s}S_{b'}^s,        \tag{LZG19}
\]
\(b'\) 是整段的极限物理宽，上标 \(s\) 表示换轴后的横圈长。等式先用有限分割再依 LFD6 撤去。翻层在镜像上反向取逆仍为负号。

故对 \(q\ge1,\ (a,q)=1,\ a\bar a\equiv1\bmod q\)，取 \(b'<L/q\)。按 RFL29 的真周期基沿两向读该带，得到
\[
       F_{i,\sigma}(s,L;a/q)=F_{i,\sigma}(L/q,qs;\bar a/q).
                                                                    \tag{LZG20}
\]
\(q=1\) 取两边零缝。在所选宽度内 \(j+raL/q\bmod L\) 只有 \(r=0\bmod q\) 回到本带，翻层只发生一次。先对每个分母用对齐格，回任意步列用 [SMM39 后的同奇偶比较](math_tools/handoffs/2026-12-15/physical-summit265/README.md)。那里的补部检验可换成首部或整层，二范只需一份收缩和一段有正余量的开核。奇数步比较先固定同一邻偶盒，再改变奇分母。逐正根上的动量表因而不依赖取整选择。长度连续性及局部解析标号可再照 RFL35–38。没有在一次细化中让有理分母增长。

### 3.2　在斜切直接翻一整排高斯

用 \(u=t+x,v=x-t\)。底角 \((t,x)\) 的 \(tx\) 面中心坐标为 \((u,v)=(t+x+1,x-t)\)。在 \(u\) 切面把该 \(v\) 处的全部 \(y,z\) 高斯同时取负，记实酉对合 \(J_{u,v}\)。[RFL8](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 只对一侧作此替换，积分还原 \(e^{-\beta(1+A\cdot B)}\)，即上节的变号面。空单层 \(K_u:u\to u+1\) 内，把连接 \((u,p)\to(u+1,p\pm1)\) 的整排边翻号。它改变下切面中心 \(p\pm1\) 和上切面中心 \(p\) 的各一条半路，旁向面变号成对。故
\[
        K_uJ_{u,p+1}=K_uJ_{u,p-1}=J_{u+1,p}K_u .                  \tag{LZG21a}
\]
取伴随再乘知 \(J\) 与双步 \(K_u^*K_u\) 对易，在全部正斜热根上同切面的 \(J\) 与位置无关，记为 \(Z_\triangle\)。切向平移不改变它。

在 \(0\le u\le W\) 的真斜带中，原变号面中心为 \((j+1,j)\)。翻 \(x=j+1,\ldots,W-1\) 的 \(t:0\to1\) 键把它移到右端，翻 \(x=0,\ldots,j\) 的同向键则移到左端。两串都不碰横臂私变量。斜带开核 \(K_i^\triangle\) 带 \(f_c^{[i]}\)，括号内另记插入，有
\[
 K_i^\triangle(Z_{x,j})=J_{W,W-1}K_i^\triangle
                              =K_i^\triangle J_{0,-1}.             \tag{LZG21b}
\]
取 RFL39 的二范极限后消去正热步，得 \([Z_\triangle,\mathcal R_{\triangle,\ell}]=0\)。采用 RFL41 的 \(d,z,\ell,g,L',c'\) 和 RFL42 的 \(V_z,D_\ell\)，将同一插入安在第一短臂内即得
\[
 \boxed{\displaystyle
      F_{i,\sigma}(g,L';c'/L')=
       \operatorname{Tr}\left(\mathcal R_{\triangle,\ell}^{[i]}
                  \frac{I+\sigma Z_\triangle}{2} V_z D_\ell^d\right).} \tag{LZG21}
\]
特别在 \(z=0,\ d=mg,\ell=ng\)，正互素 \(m,n\) 及 \(a=2mA-1,\ mA-nB=1\) 下，
\[
        F_{i,\sigma}(g,2mng;a/(2mn))\ge0 .                         \tag{LZG22}
\]
若该号在一普通空间非空则严格大于零。确实 LZG20 零缝使它在所有普通空间非空，RFL44 的同一方盒使该号的斜投影非零。RFL47 的 Gram 也按中心号分别成立。这里没有把所有长宽的半周缝列进 LZG22。

## 4　两号差在何时严格为正

### 4.1　非负核不等式的适用范围

令 \(P\) 取 \(I,R,\Pi_D\) 或 LZG3 理想某个对 \(\tau\) 不变的并，亦可取按 \(\tau\) 封闭的一批 \(V_B\) 的直和投影。取 \(Y=Z\) 或 \(I\)，定义
\[
      G_P(s,\theta)=\operatorname{Tr}(P Y U_\theta T_s),
      \qquad Z_P(s)=\operatorname{Tr}(P T_s).                      \tag{LZG23}
\]
各 \(P\) 保持非负且与 \(Y,U_\theta,T_s\) 对易。对 \(Y=Z\)，\(G_R=F_{1,+}-F_{1,-}\)。对任意固定 \(L,\theta,\ 0<r<s\)，有
\[
 \boxed{\quad 0\le G_P(s,\theta)\le Z_P(s),\qquad
   2G_P(s,\theta)^2\le
   (Z_P(s-r)+G_P(s-r,\theta))G_P(s+r,\theta).\quad}                \tag{LZG24}
\]

为使比较适用于没有预先选取局部代表的 \(\Pi_D\)，补充星空间的二范细节。把 \(PT_{s/2}\) 在全切片极限空间上按零延拓，得保持非负的 Hilbert–Schmidt 算子。它在二范张量积中可由原格非负核逼近。先取有限项实张量和逼近。在左右两侧分别用有限个不交非负单位向量的张成空间逼近所用的有限个因子。为此逐格除以各因子绝对值平方和的平方根，按有限维单位球分箱，取分箱指标乘该平方根，舍掉零范数箱。误差由网距乘原有限列二范给出。用这两侧正交投影压原算子，压缩系数均非负，二范误差任意小。等价地，取二范极限代表后，核的负部二范趋零，可直接取正部作代表。此论证只处理二范张量积中的向量，没有断言任意一致二范有界的原格核都有可分的极限。

取该非负核为 \(A\)，用同格真翻层及平移作 \(B=YU_\theta A\)。则 \(\langle A,B\rangle_2\) 趋 \(G_P(s,\theta)\)。用 [RFL49–50](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的逐格比较处理这对核，\(A+B\) 用 \(T_{r/2}(A_-+B_-)\) 替换时误差二范趋零，由热尾与对易性保证。\(T_r\) 左乘仍用普通原格核。Cauchy 后取极限即 LZG24。上界也由酉性直接得到。若改取 \(P=R_0\) 或只取中心负号，该证明缺第一步的非负性。

### 4.2　取首个固定分量

全空间的分量取 \(H_i\)，首部取 \(V_B\)。后者最高根也简单，最高列为 \(\eta_B\)，因为 LZG4 是秩一投影。两边平移各自固定每个分量和最高列。被 \(Y\) 互换的两分量对 LZG23 的贡献逐根为零，所以在 \(G_P\) 中只须留下 \(Y\) 固定的分量。称其和投影为 \(P_*\)，即使仅把某个 \(B\) 整体固定也要在首部计入。令 \(a_*\) 是其中最大的单位热根，重数为 \(h_*\)，其余根至多 \(a_* e^{-\kappa}\)，其中 \(\kappa>0\)。若有固定分量，则
\[
          G_P(s,\theta)=a_*^s(h_*+O(e^{-\kappa s}))
                 \qquad(s\to\infty)                                \tag{LZG25}
\]
对实 \(\theta\) 一致。因为最高根处 \(YU_\theta\) 按单位作用，更低处按迹范界。LZG24 使一个零点推出其左邻一段为零。由热迹在正半轴的解析性，这与 LZG25 矛盾。若没有固定分量，则对每个正根和每个动量均有同重的正、负号，且 \(G_P\equiv0\)。

对 \(P=I\) 及 \(R\)，在任一 \(L\) 用 \(\theta=0\) 的 LZG20 交换所有 \(s,L\)，结论就在所有空间同时成立。故分别对这两个 \(P\)，取 \(Y=Z\) 有且只有一种情形：
\[
 \boxed{\begin{array}{ll}
   G_P(s,\theta)>0 &\text{对全部 }s,L>0,\ \theta\in\mathbb R,\\
   G_P(s,\theta)=0 &\text{对全部 }s,L>0,\ \theta\in\mathbb R .
 \end{array}}                                                     \tag{LZG26}
\]
第二行等价于一个固定 \(L\) 的所有分量均被成对交换，也等价于在一个固定 \(L\) 的每一正热根和每个整数动量上中心两号等重。要判定第一行，只须在任一空间找到一个被整体固定的分量，允许其底能量严格高于全局最低能量。单看全局最高根两号等重不够。对 \(\Pi_D\) 仅在固定空间使用此论证，不作逐理想换轴。

**跨缝的一条限制。** 对 \(P=I\) 或 \(R\)，所有实角度上有
\[
         \operatorname{Tr}\left(P \frac{I+Z}{2}U_\theta T_s\right)
      \ \ge\left|\operatorname{Tr}\left(P\frac{I-Z}{2}U_\theta T_s\right)\right|.
                                                                    \tag{LZG27}
\]
直接对 \(Y=I,Z\) 用 LZG24。对非空 \(P\) 且 LZG26 第一行，两端严格不等。若全表取第二行而首部取第一行，则所有实缝上补部中心差均严格负。在 LZG22 的缝上，这要求 \(F_{0,-}\ge G_R>0\)，且 \(F_{0,+}=F_{0,-}-G_R\)。这些断言不需要对补部核保正作假设。

## 5　不用热长外推的有限下界

LZG25 的长圆证明给严格性。给定根间隔和一个较短热迹，还可在**指定短圆**直接量化。对固定分量非空的情形，令
\[
        M=a_*^{-s/2}Z_{P_*}(s/2),\qquad
        \widehat G(v)=a_*^{-v}G_P(v,\theta).
\]
对 \(3s/4\le v\le s\)，在 \(P_*\) 上以 \(r=s-v\) 用 LZG24，各归一根至多一，得
\[
             0\le\widehat G(v)
               \le\sqrt{M\,\widehat G(s)} .                         \tag{LZG28}
\]
端点 \(v=s\) 用 \(\widehat G(s)\le M\)。注意用的是 \(2v-s\ge s/2\)，这里不能把较短热迹省掉。

任取 \(n\ge1\)，置 \(\rho=e^{-\kappa s/(4n)}\)。对任意实多项式 \(P_n(x)=\sum_{j=0}^n b_jx^j\) 满足 \(P_n(1)=1\)，令
\[
          U_n=\max_{0\le x\le\rho}|P_n(x)|,\qquad
          B_n=\sum_j|b_j|.
\]
对每只单位根 \(\lambda\) 以 \(x=(\lambda/a_*)^{s/(4n)}\) 代入。\(x^{3n}P_n(x)\) 在最高根为一，其余项至多 \(U_n x^{3n}\)。因此
\[
 \begin{split}
 h_*-(M-h_*)U_n
   &\le \sum_{j=0}^n b_j\widehat G\big((3n+j)s/(4n)\big)
        \le B_n\sqrt{M\widehat G(s)},\\
 G_P(s,\theta)&\ge a_*^s
           \frac{[h_*-(M-h_*)U_n]_+^2}{M B_n^2}.                  \tag{LZG29}
 \end{split}
\]
第一行只要尾的绝对迹界，允许根上有相消。可取第一类 Chebyshev 多项式
\[
       P_n(x)=\frac{T_n(2x/\rho-1)}{D_n},\quad
       D_n=T_n(2/\rho-1),\qquad A_n=T_n(2/\rho+1).                  \tag{LZG30}
\]
因全部根在 \((0,\rho)\)，系数逐次交替，故 \(U_n=1/D_n,\ B_n=A_n/D_n\)，得到同时对全部实缝的界
\[
          \boxed{\quad
 G_P(s,\theta)\ge a_*^s
     \frac{[h_*D_n-(M-h_*)]_+^2}{M A_n^2}.\quad}                   \tag{LZG31}
\]
\(D_n=\cosh(n\,\operatorname{arcosh}(2e^{\kappa s/(4n)}-1))\to\infty\)，固定 \(s,\kappa>0\) 时有有限 \(n\) 使它严格为正。实际可预取 \(0<\kappa\) 为间距下界，也可把 \(M\) 换成已知的较大值，\(h_*\) 换成正下界。这里的物理输入还包括 \(a_*\)，全表的首根不一定是固定部分的首根。

例如 LZG16 中若 \(\Delta>0\)，取 \(P=\Pi_D,\ Y=I,\ a_*=a\)，用全表去掉首簇后的间距，\(M=a^{-s/2}\operatorname{Tr}T_{s/2}\)。对全部实缝，LZG10 中 \(\Pi_D\) 对补部迹的贡献至少
\[
        a^s \frac{[\Delta D_n-(M-\Delta)]_+^2}{M A_n^2}.           \tag{LZG32}
\]
这是补部的一个确切子项。合成整体时还须处理其余项。

### 5.1　回到有符号补部

下文在 LZG23 中取 \(Y=I\)。对 \(H=H_i,V_B,\Pi_D\mathcal H_L\)，记 \(g(H)\) 为 LZG31 获得的任一非负下端，也可取零，\(G(H)\) 表示对应的移位迹。由 LZG9–10
\[
  F_0=G(\Pi_D\mathcal H_L)
     +\sum_B\bigg(\sum_{i\in B}G(H_i)-G(V_B)\bigg),
           \qquad F_i=F_{i,+}+F_{i,-}.                            \tag{LZG33}
\]
以 \(Z(H)=\operatorname{Tr}_H T_s\) 计无移热权，以 \(Z^{\ne0}(H)\) 计其中的非零动量权。写
\(D_B=\sum_{i\in B}[\,2 Z^{\ne0}(W_i)-Z(W_i)\,]\)。
对任意实缝有
\[
 \boxed{\displaystyle F_0\ge g(\Pi_D\mathcal H_L)+
       \sum_B\max\left\{
       \sum_{i\in B}g(H_i)-Z(V_B),\
                     (m_B-1)g(V_B)-D_B\right\}.}                  \tag{LZG34}
\]
第一项直接由 LZG33。第二项在每层取出 \(m_B-1\) 份副本，余项中零动量给正号，其余只用实部不小于负一。若按给定 \(\theta\) 已知负余弦窗，可再缩小损失。各级数由全迹控制。没有稳定间距时可以只在一个有限菜单上取非零 \(g\)。若实测补部迹为负，则至少一个活动块中必有 \(W_i\ne0\)，且
\[
       2\sum_{i\notin D} Z^{\ne0}(W_i)
       \ge -F_0 + g(\Pi_D\mathcal H_L)
              +\sum_B(m_B-1)g(V_B)+\sum_{i\notin D}Z(W_i).         \tag{LZG35}
\]
因此，纯粹在首部合并不交正列及整个杀掉理想都不能单独制造这种负迹。若所有 \(W_i=0\)，LZG10 给 \(F_0\) 为一族保非负分量的正整数加权和，非空时在每个实缝严格正。

**一个有限对照。** 两份相同的连通热表，\(Z\) 互换两份，\(R\) 只取对称组合。令 \(U\) 同时在各份内作一个可交换的置换。全表的中心差为零，首部的中心差为单份移位迹，补部中心差为其负值。两份的普通移位迹都非负。把首部缩小到各份的常向量的对称组合可以出现 \(W_i\)，此时仍满足 LZG34。这是对分量账目的演算。具有两向真动量、斜镜正性且普通补部迹确为负的例子见 [TFL1、35–40](math_tools/handoffs/2026-12-15/physical-torusfoil265/README.md)。

## 6　适用范围和复算

* 同一轴，LZG10 把补部中的额外物理问题留在 \(W_i\)。一旦某块内由留弧乘子和热步作用于 \(\xi_i\) 的向量在 \(H_i\) 中稠密，LZG9 使该 \(W_i=0\)。这里没有把逐格柱函数稠密直接带到极限。
* 不同轴，LZG20 的两轴指 \(t,x\) 同一平面。另取 \(y\) 作空间方向时适用 [交叉给定 CBR](math_tools/handoffs/2026-12-15/physical-crossbar265/README.md)。没有从两次换切推出不同轴的投影相等或对易。最高根奇动量由 [SMM](math_tools/handoffs/2026-12-15/physical-summit265/README.md) 另排，非零偶动量仍须独立判断。
* 这里没有排除紧致 \(U(1)\) 或三色 Maxwell。中心翻层的有用额外结构是原 \(SU(2)\) 上的真实二阶中心元，其他有二阶元的群也可能具有。方盒 \(x=Y\) 下 \(YE=2\pi\) 的自由模，在固定 \(Y\)、\(x\to\infty\) 给零。普通热列和重数条件本身不能排除 Banks–Zaks、热边界超对称共形谱或固定短边三维 Ising 解禁闭临界情形，各自还需检查原反射和作用前提。LZG31 需要固定空间的首根间距，不能反向用作无限体积统一间距的证明。
* [离线程序](math_tools/handoffs/2026-12-15/physical-lozenge265/check.py) 验有限正热表复制与中心号、变号面位置、斜单层交织、四项热迹比较、有限多项式和相消边界。[Lean](math_tools/handoffs/2026-12-15/physical-lozenge265/Audit.lean) 只验有限引理。未形式化原场极限，未运行新生产链。运行方式及另三稿见 [INPUT](math_tools/handoffs/2026-12-15/physical-lozenge265/INPUT.md)。
