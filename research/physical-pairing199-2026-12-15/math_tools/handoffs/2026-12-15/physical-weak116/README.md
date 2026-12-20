# 第 116 轮　同一盒两个时长的差值与高热秩层的密度

固定 [BRIDGE](../../2026-12-14/physical-roofaudit100/BRIDGE.md) 和 [#107 移动窗](../../2026-12-14/physical-propagate107/INTERVAL.md) 所用的同一张第二层 Wilson 实表。保留原群、表示、完整 Gauss 正转移谱、各中心、正整数重数、联合整数平移、原轴与斜轴正转移、真实换基和共同四体积减法。每个有限物理前缀先按原提取加细、扩盒，再在该表上取层列。明确接到严格初值的结论，还用原相接口的支撑相与平移谱输入。**以下均为条件定理，未验证实际原 Wilson 历史通过任一读数。**

沿用 [#107 (3)–(6)](../../2026-12-14/physical-mark107/README.md) 的记号，令 \(u_n=2^n u_0\)，空间省略时为 \(S_*=(4,8,32)\)，立方为 \(S_0=(1,1,1)\)。写
\[
 \begin{gathered}
 Z_n(t;S)=e^{t a_n(S)}K_n(t;S),\quad
 K_n(t;S)=\sum_i e^{-t w_{ni}(S)},\quad 0=w_{n1}\le w_{n2}\le\cdots,\\
 a_n(S)=u_n^4\operatorname{vol}(S)P(\infty,u_n S),\quad
 a_n=a_n(S_*),\quad b_n=a_n(S_0),\\
 A_n=K_n(1),\quad D_n=K_n(1)-K_n(2),\quad
 l_n=\log(1+D_n),\quad X_n=A_n^2/K_n(2),\\
 J_n=\tfrac12\log[K_n(1)K_n(32)]-\log K_n(33/2),\quad U_n=1+X_nJ_n .
 \end{gathered}
\]
差值按**本空间首根归零**，换轴时始终恢复 \(Z\)。本文的 \(A,D\) 与前几轮的二阶零点原子、双长轴常数分别记账。

## 1　结论

**全尾、稀疏覆盖。** 在这张表上有等价关系
\[
 \boxed{\quad
 \sup_n A_n<\infty
 \ \Longleftrightarrow\ \sup_n D_n<\infty
 \ \Longleftrightarrow\
 \text{存在间隔有界的无穷层列，其上 }D_n=O(1).
 \quad}                                                        \tag{W1}
\]
第一项也等价于 \(K_n(t;S)\) 在每个正紧形状盒上一致有界。W1 **单独只给有界性**。再有 \(\liminf_n D_n=0\)，或 \(\liminf_n\log[A_n/K_n(2)]=0\)，就得到严格有限初值。§2 另给有界 \(X_nJ_n\) 时的平方根门槛。

**长区间。** 不再假定 \(X_nJ_n\) 有界。给定 \(0\le\theta<1\)。沿任意 \(H=A_n\to\infty,\ D_n\le H^\theta\) 的层列，凡整数 \(N\) 满足
\[
 \log H=o(N),\qquad N=o((\log H)^2),
\]
就有
\[
 \boxed{\qquad
       \frac1N\sum_{n\le i<n+N}\log(1+D_i)\longrightarrow+\infty .
 \qquad}                                                       \tag{W2}
\]
例如可取 \(N=\lceil(\log H)^{3/2}\rceil\)。这里 \(D_n\) 在起点容许增长，区间中其余读数不设逐点上端。证明见 §§4–6。

**密度。** 令 \(I_j\) 是长度 \(N_j\to\infty\) 的整数段。若
\[
 \frac1{N_j}\sum_{i\in I_j} l_i=O(1),\qquad
 \max_{i\in I_j}\log A_i=o(N_j),
\]
则
\[
 \boxed{\qquad
 \lim_{M\to\infty}\limsup_j
       \frac{\#\{i\in I_j:A_i>M\}}{N_j}=0 .
 \qquad}                                                       \tag{W3}
\]
对从零起的前缀，若所有前缀的 \(l_i\) 平均有界，则 W3 无需第二项。若只给一列前缀，第一项换成 \(l_i^{1+\epsilon}\) 的平均有界（任意 \(\epsilon>0\)）也无需第二项。特别地
\[
 \boxed{\quad
 \log[A_n/K_n(2)]\longrightarrow0,\qquad
 \liminf_{N\to\infty}\frac1N\sum_{i<N}\log(1+D_i)<\infty
       \quad\Longrightarrow\quad
 \text{严格有限初值及 }\inf_\xi\Delta_\xi>0 .
 \quad}                                                        \tag{W4}
\]
这里对数平均的下极限可为任何有限数。不需要全尾的 \(U_i\) 或 \(D_i\) 上端。§7 给只在正比例层上检验小相对差的版本。 §9 的 W27–W29 还可完全去掉平均值，仅要求两节点差超过固定门槛的比例随门槛升高而趋零。

**一个有限物理盒。** 以下每行独立充分，第二行加用 [#89 LINEAR](../../2026-12-13/physical-seed89/LINEAR.md) 的联合有理缝和斜频率输入。记 \(A=A_n,\ D=D_n,\ u=u_n\)，不需要任何其余层的费用。
\[
 \begin{array}{c|c|c}
 \text{本盒判据}&\text{使用的立方宽比 }m&\text{所有指定相}\\ \hline
 A^8 D\le 2^{-53}&2^{16}(10A/9)^3&
     \displaystyle u\Delta_\xi\ge
             4\sqrt8\,\lceil5A/3\rceil/m\\[2pt]
 A^2 D\le 2^{-69}&2^{22}(4A/3)&
     \displaystyle u\Delta_\xi\ge3/2^{21}
 \end{array}                                                    \tag{W5}
\]
这是同一张实表上的固定有限物理盒。有限裸格或有限抽样的点估计不能替代原限序及严格误差。§3 有只用同一个短圆四次、六次迹的充分读法。

## 2　W1 的短证与层移的方向

两节点先自动给出
\[
 0\le 2J_n\le \log[A_n/K_n(32)]
       \le31\log[A_n/(A_n-D_n)],\qquad
 U_n\le C(1+D_n)^3.                                             \tag{W6}
\]
第一行用对数凸性。若 \(D_n\le A_n/2\)，则 \(X_n\le2A_n,\ X_nJ_n\le62D_n\)。若 \(D_n>A_n/2\)，用 \(K_n(2)\ge1,\ X_n\le A_n^2,\ 2J_n\le\log A_n\)。也有 \(A_n\le X_n\le A_n^2\)。

**严格初值反推。** 一旦同表有 [#88 (49)–(52)](../../2026-12-13/physical-scale88/CUBIC.md) 的严格初值，令 \(T_j=2^jT_0\)，传播给 \(K(T_j;(4T_j)^3)\le h\)。[P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 逐根放开三条有限轴，得
\[
 a(4,4,4)\le(3/16)\,[a(4,4,4)+\log h]
\]
以 \(T_j\) 为单位。因此该四盒的 \(\log Z\) 有统一上端。对任一给定正紧形状盒选 \(T_j\asymp u_n\) 充分小，使其 \((1,4,4,4)T_j\) 被全部目标逐轴支配。由压强逐轴非增与四体积比有界，目标的 \(K\le Z\) 一致有界。只用实表的严格初值，未将已知某一相有隙当作前提。反之只要 \(A_n\) 有界，对 \((1,4,8,32)\) 用 \(81/1024\) 代替 \(3/16\)，再以固定更早一层作同样比较，即有每个正紧盒的上端。

**平方根门槛。** 加回全尾 \(\sup X_nJ_n<\infty\)。若无严格初值，则
\[
              \liminf_n D_n/\sqrt{A_n}>0.                        \tag{W7}
\]
确实由 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 有 \(a_n=O(1),\ Z_n(1),Z_n(2)=h_n+O(1),\ h_n\asymp X_n\asymp A_n,\ |h_{n+1}-h_n|=O(1)\)。故
\[
   D_n=h_n e^{-a_n}(1-e^{-a_n})+O(1).
\]
若 \(A_n\to\infty\) 而 \(D_n/\sqrt{A_n}\to0\) 沿一列成立，则 \(X_n a_n^2\to0\)。压强单调给 \(b_{n+5}\le1024a_n\)，且 \(X_{n+5}\asymp X_n\)，与 [#108 子列审计 P1、§3](../../2026-12-14/physical-windcheck108/PRESSURE.md) 的 \(\liminf X_i b_i^2>0\) 冲突。若 \(A_n\) 有界沿该列，则 \(D_n\to0\)，由 W5 第一行亦矛盾。此处用的是 P1 的第二项，不用该页 §4 的移动长轴。

若 \(D_n\) 有界而 \(A_n\) 无界，W6、W7 给出严格初值。前段又使 \(A_n\) 有界，矛盾。于是 W1 头两项等价。不必先验证 [#115 PA12](../physical-paudit115/README.md) 的局部谱假设。间隔有界的版本由 §4 推回全尾。

## 3　两个节点给首指数上端和有限盒判据

### 3.1　伸长第一空间边

在第 \(n\) 层，写 \(B(x)=256x\,u_n^4[P(\infty,x,8,32)-P(\infty,\infty,8,32)]\)，压强的所有有限边均省略单位 \(u_n\)。按 [#103 (11)](../../2026-12-14/physical-affinex103/FLAT.md)、[R1–R2](../../2026-12-12/physical-thermal85/ROOTS.md) 和 P3，
\[
 B(4)\ge(47/64)a_n,\quad B(2)\le8a_{n-1}\ (n\ge1),\quad
 x B(x)\text{ 非增},\quad
 4B(2)\le2B(4)+\log A .
\]
最后一式把时间 4 与长度 2 互换，在时间 4 保留空间 \((2,8,32)\) 的首根。

取 \(0<\delta\le1,\ x=4+2\delta,\ r=1+\delta,\ \gamma=1-1/r\)，左端为 2。记 \(v_i=e^{-w_i}\)，撇号指伸长后的同序号。R2 给
\[
 w'_i\ge w_i/r-\gamma B(2)-B(4)/r+B(x).
\]
令 \(k=\#\{v_i>1/2\}\)。由 \(D=\sum v_i(1-v_i)\) 有
\[
 k\le A+2D,\quad \sum_{i>k}v_i\le2D,\quad
 \sum_{i>k}v_i^{4/r}\le \sum_{i>k}v_i^2\le \min(D,4D^2).
\]
换向给 \(K_n(x)=e^{-xB(4)+4B(x)}\sum_i e^{-4w'_i}\)。前 \(k\) 份的乘子至多 \(e^{-(x-16/x)B(4)}\)。其余用 R2 后的乘子至多
\[
 e^{4\gamma B(2)+(4/r-x)B(4)}
 \le A^\gamma e^{-(2\delta+2\gamma)B(4)} .
\]
因 \(x-16/x\ge2\delta+2\gamma\)，且 \(K_n(x)\ge A-5D\)，得到
\[
 \boxed{\quad e^{(2\delta+2\gamma)B(4)}(A-5D)
       \le A+2D+A^\gamma\min(D,4D^2).\quad}                      \tag{W8}
\]
若取 \(\delta=1\) 且 \(n\ge1\)，用 \(B(2)\le8a_{n-1}\) 直接得到另一式
\[
           e^{3B(4)}(A-5D)\le A+2D+e^{16a_{n-1}}D .             \tag{W9}
\]
W8 在 \(D\le A/10\) 时给 \(a_n\lesssim_\delta A^{\gamma-1}D\)。W9 在 \(a_{n-1}=O(1)\) 时给 \(a_n\lesssim D/A\) 于同一范围。若只知道 \(D_n\) 有界，W8 的 \(\delta=1\) 与 \(a_n\le(81/943)\log A_n\) 已给该层 \(a_n\) 有界。后一个粗界来自 §2 的逐轴 P3。

### 3.2　按同一减法伸到立方

W5 任一行成立时 \(D\le 1/(1024\sqrt A)\)。在 W8 取 \(\delta=1\) 得
\[
 a_n\le\frac{64}{141}\frac{7D+4\sqrt A\,D^2}{A-5D}
       \le\frac{10}3 D/A .                                     \tag{W10}
\]
先将时间从一伸到四，再将空间按 \(4,8,32\) 的顺序逐根伸至 \(4m\)，其中 \(m\ge8\)。每步的另外三根轴排序后均逐轴不短于 \(4,8,32\)。故用换轴后的首指数作对数导数上端，每单位新增四体积付至多 \(a_n/1024\)。包含原先的 \(a_n\) 后共得
\[
 K_n(4;4m,4m,4m)\le A\exp(m^3 a_n/4)
                      \le A\exp\!\left(\frac56 m^3 D/A\right).    \tag{W11}
\]
首行 W5 的末指数至多 \((5/6)(10/9)^9/32<1/10\le\log(10/9)\)。于是 [#88 (53)](../../2026-12-13/physical-scale88/CUBIC.md) 可取 \(K=10A/9,\ h=\lceil5A/3\rceil,\ T=4mu\)。第二行至多 \((5/6)(4/3)^3/8=20/81<1/4\le\log(4/3)\)，[#89 (1)、(11)](../../2026-12-13/physical-seed89/LINEAR.md) 可取 \(K=4A/3,\ s=4u\)。两处都有严格余量。没有把三条空间轴放大时的时间留在一。

若另用 [#92 ROOF](../../2026-12-13/physical-spectral92/ROOF.md) 的全部首次接触输入，记 \(\rho_*=3\pi/\mathrm B(1/2,1/4)\)。则在任一 \(A_n\to\infty\) 的列上，对每个 \(\beta>3/\rho_*-1\) 必有 \(A_n^\beta D_n\to\infty\)。否则再取子列 \(D_n=O(A_n^{-\beta})\)。因 \(\beta>1/2\)，W10–11 可用。取 \(\rho<\rho_*\) 和 \(1/\rho<p<(1+\beta)/3\)，令 \(m=A_n^p\)，则 W11 至多 \(A_n e^{o(1)}<m^\rho\)。取足够晚的一只有限盒，ROOF 给严格初值，与 §2 冲突。这条没有给出可用的数值起点。

### 3.3　同一只短圆的有限幂

按 [#107 普通对径片](../../2026-12-14/physical-propagate107/README.md)，令 \(P\) 在本段专指两片联合密度逐点根核的算子平方。置
\[
 p=\|P\|=1/A,\quad r=\operatorname{Tr}P^2=K_n(2)/A^2,\quad
 s=\operatorname{Tr}P^3,\quad \operatorname{Tr}P=1 .
\]
对 \((k,c)=(8,2^{-53}),(2,2^{-69})\)，任一项均足够得到相应 W5
\[
      s-r^2\le c^2 r^{2k+5},\qquad
      (\operatorname{Tr}P^m)^{1/m}\le r+c r^{k+2}\quad(m\ge2).
                                                                    \tag{W12}
\]
确实 \(p\ge r,\ A^kD=(p-r)/p^{k+2}\)，且
\(s-r^2=\sum p_i(p_i-r)^2\ge p(p-r)^2\)。第二式用 \(p\le(\operatorname{Tr}P^m)^{1/m}\)。两项独立。未规定高阶幂与裸格距联动。

## 4　从一层传到后面

### 4.1　已有一个更早的压力读数

设 \(j>i\ge1,\ q=2^{j-i}\)。有
\[
 \begin{aligned}
 A_j&\le A_i\exp(16q^4 a_{i-1}),\\
 A_j-D_j&\ge A_i-16q^4D_i-164q^4A_i a_{i-1}.
 \end{aligned}                                                    \tag{W13}
\]
为得上界，在第 \(i\) 层先将时间一伸到 \(q\)，依次将三根空间边伸为原来的 \(q\) 倍。每步的其余三轴排序后支配 \((2,4,16)\)，因为 \(q\ge2\)。每单位四体积付 \(16a_{i-1}/1024\)，起始 \(a_i\) 也由这个费率控制。

下界按同序号搬运，每步 R2 取左端 2，倍率至多 \(2q\)。括号内的加项可用该短端的 \(a_i(2,Y,Z)\)，三次分别至多 \(8a_{i-1},4q a_{i-1},q^2a_{i-1}\)。末尾还有换单位的 \(q\)。因此
\[
 w_{j,k}\le8q^4w_{i,k}+82q^4a_{i-1},\qquad
 K_j(2)\ge e^{-164q^4a_{i-1}}K_i(16q^4).
\]
用 \(A_i-K_i(t)\le(t-1)D_i\) 于 \(t\ge2\) 即得。特别在 \(q^4a_{i-1}=O(1)\) 时，
\[
           |A_j-A_i|+D_j\lesssim q^4(D_i+A_i a_{i-1}).            \tag{W14}
\]
常数允许依赖该上界。

**补齐 W1。** 若好层间隔至多 \(L\)，好层 \(D_i\le B\)，由 W8 后的说明，好层 \(a_i\) 有界。由 \(a_{i+1}\le16a_i\) 得全部层有界，W9 给好层 \(A_i a_i\le C\)（\(D_i>A_i/10\) 时直接用有界 \(A_i\)）。取前一好层 \(g<i\)，W13 给 \(A_i\le C_L A_g\)，故 \(A_i a_{i-1}\le C_L A_g a_g\le C'_L\)。在 \(i<j\le i+L\) 用 W14 即得全部 \(D_j\) 有界。全程没有把缺失层的两时长差当作已知。

### 4.2　起点之前完全未测

固定 \(0<\gamma\le1/2,\ \delta=\gamma/(1-\gamma)\)。当 \(j-i\ge2,\ H=A_i,\ D_i\le H/10,\ q^4 H^\gamma D_i\le H\) 时，
\[
      \boxed{\quad |A_j-H|+D_j\ \lesssim_\gamma\ q^4 H^\gamma D_i .\quad} \tag{W15}
\]
上端从 \((1;4,8,32)\) 开始先将时间伸至 \(q\ge4\)，依次伸其余三轴，此时各自的另三轴支配 \(S_*\)。故 \(A_j\le H e^{q^4 a_i}\)，用 W8 即够。

下端使用 §3.1 中已经伸到 \(x=4+2\delta\) 的空间。该处
\[
 \sum_{k'>k} e^{-4w'_{k'}}\le
    e^{xB(4)-4B(x)}H^\gamma D_i\lesssim_\gamma H^\gamma D_i,\qquad
 \sum_{k'\le k}(1-e^{-4w'_{k'}})\lesssim_\gamma H^\gamma D_i.
\]
第一式由 W8 证明中的尾项及 \(a_i=O_\gamma(1)\)。第二式由总和至少为 \(K_i(x)\ge H-5D_i\)、\(k\le H+2D_i\)。并有 \(k\ge H-2D_i\)。从 \(x,8,32\) 逐根伸至 \(4q,8q,32q\)，此时左端一律可取 **4**。三组短端正是
\((4,8,32),(4,4q,32),(4,4q,8q)\)，故费用至多 \(a_i,qa_i/2,q^2a_i/8\)。三次倍率至多 \(2q/\delta,2q,2q\)。换单位后
\[
 w_{j,k'}\le C_\gamma q^4(w'_{k'}+a_i).
\]
对前 \(k\) 份用 \(1-e^{-2w_{j,k'}}\le C'_\gamma q^4(1-e^{-4w'_{k'}}+a_i)\) 后相加即得 W15。这里保留**整个**前 \(k\) 份，未把能量排序解释成同一本征向量。

## 5　从有限平均中选取一层

反设 W2 失效。沿一列 \(H=A_n\to\infty,\ D_n\le H^\theta\)，有 \(L=\log H=o(N),\ N=o(L^2)\) 及
\[
                       \sum_{n\le i<n+N}l_i\le C N.              \tag{W16}
\]
由 §2 必无严格初值。

### 5.1　整个内段的热迹仍与 \(H\) 同阶

选 \(\gamma\in(0,1/2]\) 足够小，再取常数 \(\theta+\gamma<\eta<1\)。选 \(\kappa>0\) 满足
\(\kappa<\min\{\eta-\theta-\gamma,\eta/2\}\)，置 \(s_0=\lfloor\kappa L/\log16\rfloor\)。在
\(I=[n+2,n+N)\) 的全部整数点有
\[
        D_j\le H^\eta,\qquad |A_j-H|\le (j-n)H^\eta=o(H).        \tag{W17}
\]
对 \(2\le j-n\le s_0\) 直接用 W15，右边至多 \(C_\gamma H^{\kappa+\theta+\gamma}=o(H^\eta)\)。

往后逐点归纳。对 \(j-n>s_0\)，在 \(1\le j-i\le\lfloor s_0/2\rfloor\) 中可取一点 \(i\)，使
\[
                  \max(D_i,D_{i-1},D_{i-2})\le H^{\eta/2}.
\]
确实这三点都在已控制段。由 W16，全部超过该门槛的位置至多 \(2CN/(\eta L)=o(L)\) 个，每个位置至多删去三个选择。归纳上端与 \(N H^\eta=o(H)\) 给三份热迹均在 \([H/2,2H]\)。W8 以足够小的固定幂 \(\gamma'<1-\eta\) 给 \(a_{i-2}=o(1)\)，故 W9 给 \(A_i a_{i-1}\lesssim D_{i-1}\)。用 W14 即有
\[
 |A_j-A_i|+D_j\lesssim H^{\kappa+\eta/2}=o(H^\eta).
\]
加到归纳式上完成 W17。层 \(n+1\) 不在 \(I\) 中。

### 5.2　一次高峰要在前面支付平方量级的总和

W17 和 W8–9 在 \(i,i-1,i-2\in I\) 时一律给
\(a_{i-2}=o(1),\ A_i a_{i-1}\lesssim D_{i-1}\)。设 \(m\) 距 \(I\) 左端至少 \(|I|/8\)，令 \(z=l_m\)。取固定小常数 \(\lambda>0\) 使
\[
 \lambda\log16<1/4,\qquad \eta(1+\lambda\log16)<1 .
\]
对 \(1\le s\le\lfloor\lambda z\rfloor\)，有 \(16^s a_{m-s-1}=o(1)\)，且 \(z\le\eta L+1=o(N)\)。因此 W14 给
\[
              D_m\le C 16^s(D_{m-s}+D_{m-s-1}).
\]
若 \(z\) 大于一个固定常数，则每对中至少有一个 \(l\) 不小于 \(z/2\)。每个位置至多重复两次，从而
\[
         \sum_{h=m-\lfloor\lambda z\rfloor-1}^{m} l_h
                                  \ge c_\lambda z^2 .             \tag{W18}
\]
并没有假定 \(D_{m-1}\) 是唯一能支付这次上升的读数。

由 W16 可在 \(I\) 自身的 \(1/4\) 至 \(1/2\) 段取 \(j\)，使 **包含 \(j\) 的每个子段** 的 \(l\) 平均值均至多 \(T=64(C+1)\)。事实上在平均 \(>T\) 的段中依次取最长段，删掉与之相交的段。被删者都在所选段按中心扩成三倍的范围内，坏点数至多 \(3CN/T\)。把 W18 的区间扩至含 \(j\)，得
\[
 l_m\le C_T(1+\sqrt{|m-j|})\qquad
      (m\in I,\ m-\min I\ge |I|/8).                              \tag{W19}
\]
这用的是 \(z^2\lesssim T(|m-j|+\lambda z+2)\)，小 \(z\) 由常数吸收。

### 5.3　真正的矩形下端

由 W6、W17，\(\max_I(\log X_i+\log U_i)=O(L)=o(|I|)\)。按 [#107 INTERVAL §1 末段](../../2026-12-14/physical-propagate107/INTERVAL.md) 的有界段版本和 [PREFIX (20)](../../2026-12-14/physical-propagate107/PREFIX.md)，存在固定整数 \(p\ge1\)，在所选中段有
\[
 Z_j(4;1,1,1)-Z_j(2;2,1,1)\ge
    \exp(-C R_j),\qquad
 R_j=\max_{i\in I} U_i^p e^{-|i-j|/2}.                           \tag{W20}
\]
引用的是该页保留下来的矩形差，不要求 \(\sum_I\log U_i=o(|I|)\)。直接看其证明，段首和段末只用 \(\max_I(\log X_i+\log U_i)=o(|I|)\) 压住截尾。W19、W6 使距离左端至少 \(|I|/8\) 的部分对 \(R_j\) 有固定上端。其余点距 \(j\) 至少 \(|I|/8-O(1)\)，由 \(\max_I\log U_i=o(|I|)\) 即可。因此 W20 给出固定正下端。

## 6　只在选出的层附近使用整数绕数

本节说明为何 [#108 绕数独核](../../2026-12-14/physical-windcheck108/README.md) 的反证仍可用。其原假设的全尾一致上端在这里可能不存在。我们直接给出所需的一次增长和唯一用到远层移上端的地方。各 \(j\) 是 §5.2 选出的层。

### 6.1　紧形状、长轴及层移

令 \(d\in\mathbb Z\) 逐个固定，\(m=j+d\)，置 \(B_d=\exp(C_0(1+\sqrt{|d|}))\)，\(C_0\) 取足够大。由 W17、W19、W8–9，
\[
 D_m+A_m a_m\lesssim B_d,\qquad
 A_m/H\to1,\qquad |A_{m+1}-A_m|\lesssim B_d .
\]
最后一式只用 W14。对任一正紧时空盒 \(I_0\)，一致有
\[
 |Z_m(t;S)-A_m|+|K_m(t;S)-A_m|+A_m a_m(S)
       \lesssim_{I_0} B_d .                                     \tag{W21}
\]
为核对，选固定 \(k\) 使全部目标在第 \(m-k\) 层的时间至少四、三条空间边逐轴不短于 \(4S_*\)。先读该层 \(D_{m-k}\) 及 \(A_{m-k}a_{m-k-1}\)。压强由再早一层付，在伸长各轴时用共同四体积乘压强上界，得到上端。按 W13 下界的同序号比较逐轴用固定左端 2，三次倍率与时间乘子均有只依赖 \(I_0\) 的上端。短端费用也由固定早移层支付，必要时再多退五层以支配任何所用三边。故下端至少 \(A_{m-k}-C_{I_0}B_d\)。有限个层移用 \(B_{d-k}\le e^{C_0\sqrt{|k|}}B_d\)，以及相邻差界回到 \(A_m\)。各固定 \(d\) 可有不同的起用层号。

同时提取 \(G_d(t;S)=\lim(Z_{j+d}(t;S)-A_{j+d})\) 和所需带标记表。首指数在任一固定正紧盒一致趋零。W21 的凸割线和二阶中心差给原迹的前两阶导数上端，三点非零标记界用 [T9](../../2026-12-14/physical-flataudit103/TRIANGLE.md)。固定形状上非零标记不趋零，用[相位倍乘](../../2026-12-14/physical-rigid103/POWER.md)。任一固定离零能窗副本数有界，重数及标记保留。固定形状的标记紧性按 [#106 §7](../../2026-12-14/physical-additive106/README.md) 使用 W21，那里斜表取上下界、去公共常数和相位积分只需同层每个固定紧盒的界。R2 先取固定左端再送到零，伸长一边 \(r\ge1\) 时各正极限能量在同标记配对下满足 \(E/r\le E'\le rE\)。这些操作均在 \(d\) 固定后作。普通迹用四轴对称及凸性取紧盒极限，所需有理角、固定层移和能谱窗可一起对角提取。因而
\[
 G_d(\mathbf v)=G_0(2^d\mathbf v)-\Delta_d,\qquad
                 \Delta_d=\lim(A_{j+d}-A_j).
\]

**一次上端直接来自两点。** 对正紧空间 \(S\)，在每个固定 \(L\ge2\) 用
\[
 K_m(L;S)\ge K_m(1;S)-(L-1)[K_m(1;S)-K_m(2;S)],\qquad
 Z_m(L;S)\le Z_m(1;S)e^{(L-1)a_m(S)}.
\]
先送 \(j\to\infty\)，由 W21 得
\[
 |G_d(L;S)|\lesssim_{I_0}(1+L)B_d,\qquad
 |G_0(t;L,Y,Z)|+M_0(t;L,Y,Z)\lesssim_{t,Y,Z}1+L ,                \tag{W22}
\]
其中 \(M_0\) 为全部非零标记的极限热和。第二式用换轴及 T9，可在 \(t,Y,Z\) 的正紧盒一致。未使用 [MELLIN (27)](../../2026-12-14/physical-cusp108/MELLIN.md) 的全族假设。另在两根边同阶放大至 \(L\) 时，普通余量和非零标记热和至多 \(O(1+L^2)\)。确实以时间和第一空间边为这两根，伸长的首指数上端给对数增量 \(O(L^2/A_j)\)。下端用 R2 左端 \(1/2\) 从单位长空间边伸长，得到新能量至多 \(C L(w+C/A_j)\)，再用旧空间的时间一、二差给下端 \(A_j-O(L^2)\)。每次先固定 \(L\)。这也足够支付 [斜切独核 D4](../../2026-12-14/physical-windcheck108/DIAGONAL.md) 所需的两根大边上端。

### 6.2　旁观半移仍有正的一次项

以下只用 \(G=G_0\)。依 [#108 绕数独核 §1](../../2026-12-14/physical-windcheck108/README.md)，写
\[
 \alpha(t,Y,Z)=\lim_{L\to\infty}G(t;L,Y,Z)/L,\quad
 d(t,Y,Z)=\alpha(t,Y,Z)-\alpha(2t,Y,Z)/2.
\]
此处函数 \(d\) 与整数层移分开。凸性和 W22 给极限。由真实半移，\(d\) 是沿长轴半移的亏量除 \(L\) 的极限，余缝在固定空间上的长时间消失。由标记比较，\(t d(t,Y,Z)\) 非负且非增。[#106 AREA (17)–(19)](../../2026-12-14/physical-dilate106/AREA.md) 的证明只在固定形状用上述二阶和、同序配对和真实半移。故 W20 给
\[
  d(1,1,1)\ \ge\ \tfrac14[G(4;1,1,1)-G(2;2,1,1)]>0.
\]
若在所有二进 \(t,Y,Z\) 上，两条旁观轴各自半移的亏量除以 \(L\) 都趋零，则 \(\alpha(t,Y,Z)=\alpha(2t,Y/2,Z)\)，另一轴同理。旁观亏量除 \(L\) 的极限存在，因为以 \(L\) 作时间时有缝表仍给凸函数，且由 W22 控制。于是对 \(r=2^{-k}\) 得
\[
  0<d(1,1,1)\le r^3d(r^3,1,1)=r^3d(r,r,r)
      \le C r^2 B_{-k}\longrightarrow0.                         \tag{W23}
\]
末步先固定 \(k\)，用 \(G_0(L;r,r,r)=G_{-k}(L/r;1,1,1)+\Delta_{-k}\) 和 W22，对 \(2r,r,r\) 同理。此处只要 \(B_{-k}=o(4^k)\)。故有一组固定旁观边和时间，其旁观半移亏量有严格正的一次项。

### 6.3　整数重数矛盾

此后只在一张 \(G_0\) 上工作。列出 [#108 绕数独核 §§2–4](../../2026-12-14/physical-windcheck108/README.md) 的接口，以免把局部提取误作全尾。

1. 以 \(m,h\) 表示长轴和选中旁观轴的整数标记。W22 及沿 \(L\) 的有缝凸性给该稿 (4) 的旁观标记紧性。其 [D2–D9](../../2026-12-14/physical-windcheck108/DIAGONAL.md) 用本页 W21、W22、两根长边的上端及同表斜转移，给 \(\sum m^2e^{-tE}\lesssim L^3\)。其中 D4 只需 \(O(L^4)\)，所以 §6.1 已足。没有用远移 \(d\) 上的斜核估计。
2. 在真实联合有理缝上取任意素数 \(RL<q\le16RL\)。模逆与傅里叶反演给每个固定 \(h\ne0\) 的单动量热和有界，按 \(m\bmod |h|\) 的同余节点满足该稿 (7) 的连续性上端。去混叠时长轴尾由二阶矩支付，旁观尾由 (4) 支付。因此 (8)–(9) 的 \(L^1\) 强收敛保留每个单点的整数热谱。W23 所迫的正一次项给一条非空的奇 \(h\) 行。
3. 对所有 \(b=2^k\) 用该稿 (10)–(11)。节点宽度为 \(|h|/L\)，频率伸缩后出现 \(1/b\)。在共同满测集上取基准行内一份有限能量的总重数 \(N_*>0\)。热和唯一性给 \(\sum_{r=0}^{b-1} n_r e^{2\pi i r/b}=N_*/b\)，\(n_r\) 是非负整数。左边是整数循环矩阵的特征值，有理时只能为整数。令 \(b>N_*\) 即矛盾。

所以 W16 不可能，证明 W2。该证明对物理层的所有新用量均已在 W17–W21 核对。它不需要 #114 的双长轴算术平方谱、#115 的复根小窗或无界热秩的全尾趋零压强。

## 7　密度推论和可选读数

**W3。** 若结论失败，沿一列整数段有固定正比例的位置满足 \(A_n\ge M_j\to\infty\)。在各段内按 §5.2 的最长区间删法，取 \(T\) 充分大，舍掉含有平均 \(>T\) 子段的点，仍保留固定正比例。再舍去靠右端足够小的固定比例，可选 \(n\) 满足 \(H=A_n\to\infty,\ l_n\le T\) 及全部段内前向平均 \(\le T\)。记整段长为 \(N_j\)，令
\[
      L=\log H,\quad
      N=\left\lceil \min\{L^{3/2},\sqrt{L N_j}\}\right\rceil .
\]
由 \(L=o(N_j)\)，有 \(N=o(N_j),\ L=o(N),\ N=o(L^2)\)。故整个前向区间留在段内，与 W2 矛盾。

若对从零起的**全部**前缀有 \(\sum_{i<M}l_i\le C M\)，则可在 \([0,2N_j)\) 做删法，仍可在原 \([0,N_j)\) 选 \(n\)。对更远的右端 \(m>2N_j\)，有 \(\sum_{i=n}^{m-1}l_i\le C m\le2C(m-n)\)。直接用 \(N=\lceil L^{3/2}\rceil\) 即可。若只在前缀子列上有 \(\sum l_i^{1+\epsilon}=O(N_j)\)，则 \(\max l_i=O(N_j^{1/(1+\epsilon)})=o(N_j)\)，由 W6 及 [#107 T2](../../2026-12-14/physical-winaudit107/TWO.md) 的 \(X_m\le X_0+C\sum_{i=1}^m X_iJ_i\)，也有 \(\max\log A_i=o(N_j)\)。

**正比例的相对小量。** 在 W3 任一情形下，只要
\[
 \lim_{\epsilon\downarrow0}\limsup_j
   \frac{\#\{i\in I_j:D_i/A_i\le\epsilon\}}{|I_j|}>0,             \tag{W24}
\]
即可验收。由 W3 固定一个有限 \(M\)，使 \(A_i>M\) 的比例上极限小于 W24 的一半。在一批层上即有 \(A_i\le M,\ D_i\to0\)，用 W5 第一行。若原假设如 W4，则 W6 给 \(J_i\to0\)，由 [#107 T2–T3](../../2026-12-14/physical-winaudit107/TWO.md) 或其相邻式
\((1-CJ_{i+1})X_{i+1}\le X_i\) 得 \(\log A_i=o(i)\)。所选前缀 \(\max\log A_i=o(N_j)\)，W24 也自动成立。这证明 W4。

这里的平均允许 \(\sup D_i=\infty\)。例如在纯数列中，除 \(i=k^2\) 处放 \(D_i=e^k-1\) 外均取一，则 \(\sum_{i<N}l_i=O(N)\)。此例只表示允许的费用分布，没有给出四轴表。反过来，W3 的紧性不能按纯数列逻辑换成 \(\sup A_i<\infty\)。孤立高层仍需 W1、W2 或其它输入。

**二节点不必精确倍长。** 若实际读取 \(D_n^\circ=K_n(1)-K_n(t_n)\)，且 \(1+\epsilon\le t_n\le C\)，则
\[
      \min(1,\epsilon)D_n\le D_n^\circ\le\max(1,C-1)D_n .
\]
逐个 \(v_i\in[0,1]\) 比较 \(v_i(1-v_i^{t_n-1})\) 即得。W1、W3、W4 可直接用这些读数，W2 可稍增 \(\theta<1\)，W5 用 \(D_n^\circ/\min(1,\epsilon)\) 作上界。

## 8　#115 局部假设的核查与另一项加强

本节恢复**全尾** \(X_nJ_n=O(1)\)，并采用 [#115 CLOSE §§1–3](../physical-scaling115/CLOSE.md) 的全部上游谱引理。W1–W24 均不依赖本节。写 \(h_i=A_i[A_i/K_i(32)]^{1/31}\)。

**局部量词。** 在这些上游引理内，[PA12–PA13](../physical-paudit115/README.md) 要求的局部统一性可以从同一张表推出。详细的限定如下。

* 考虑**全部** \(b_{m_j+d}\to0\)（每个固定整数 \(d\)）的列所给的带标记聚点。如果这个族为空，下段的计数增加判据由反证直接成立。否则它对整数移位封闭，且每个聚点列都可对角再取本族聚点。在选第 \(j\) 份原层时，要求前 \(j\) 个紧盒及角度读数误差小于 \(1/j\)，另要求 \(\max_{|d|\le j} b_{m+d}<1/j\)，层号严格增加。共同紧性来自 #107 (3)、凸割线及 [#106 §7](../../2026-12-14/physical-additive106/README.md)。在任一正紧空间盒先固定 \(k\) 使 \(2^kS\ge S_0\)，再用 \(a_{m+d}(S)\le\operatorname{vol}(S)16^k b_{m+d-k}\)。故任一固定左端、固定形状、有限分母和固定移位均有首指数消失。
* [#110 K2–K7](../physical-cone110/README.md) 在各固定形状用上述首指数消失，斜表用整数比换向的上端。所用的短时幂由 [#108 §2](../../2026-12-14/physical-cusp108/README.md) 的逐轴二次上端及**固定**二进移位得到。[K42](../physical-cone110/EUCLIDEAN.md)、[#112 L7](../physical-light112/MEASURE.md)、[#113 双长轴](../physical-rigid113/README.md)、[#114 E1](../physical-energy114/README.md) 和 [C1](../physical-cusp114/README.md) 的其余极限均在已提取的 \(G\) 上做。包括质量平方谱论证中放大的纵整数及温度，不再从未选的物理层读取。这里核对的是这些纸面引理的使用范围，未独立重证 E1。
* [C34 的 §12](../physical-cusp114/README.md) 只需要此族的紧性及固定移位。具体地 \(M(v;1)\lesssim v^{-6}\) 用短时移位后的三点差，层移常数直接消掉。若 \(t_j\to\infty\) 而 \(M_{G_j}(t_j;t_j)\) 不趋零，则对角取 \(G_*\) 后，每个固定 \(L\) 都有 \(M_{G_j}(t_j;t_j)\le M_{G_j}(L;L)\to M_{G_*}(L;L)\)。最后一步可先用分母 \(q\) 的角平均，再以 K42 和半时间支付 \(O_L(e^{-\pi q})\)。随后令 \(L\to\infty\)，违反 C1。故得到所需三种旁观对的共同下端。
* [Y3–Y9](../physical-shape115/README.md) 先固定热步长 \(\eta\) 和空间紧集。Y4 用刚才的短时幂，向 \(j\eta\) 积分时只需原首指数最终不超过一，门槛可依赖 \(\eta\)。Y5 先固定 \(\tau\) 和实部紧集，再送所选层趋于无穷。Y6–Y9 及 [L2–L5](../physical-scaling115/CLOSE.md) 的长轴与低窗都在完成聚点提取后放开。所需两端为实际同序号配对，参见 [PA3、PA5–PA8](../physical-paudit115/README.md)。因此小窗伸长方向对该族统一。此核查不允许把后来选的大 \(X\) 或小能窗与原层同时变化。

**高热秩上的两节点条件。** 在本节输入下，有 \(C<\infty,\ \zeta>0\) 使
\[
 \begin{split}
 h_v-h_u&\le C\big(1+\#\{u\le i<v:D_i/A_i\ge\zeta\}\big)
                            \qquad(v>u\gg1),\\
 \sup_i A_i=\infty&\ \Longrightarrow\
                \sup_{i:\,D_i/A_i\ge\zeta} A_i=\infty .            \tag{W25}
 \end{split}
\]
确实用 [#115 PA1–PA4](../physical-paudit115/README.md) 取一个固定小窗，原指数计数 \(N_i=h_i+O(1)\)。若不存在固定 \(K,\epsilon>0\) 使每次充分晚的 \(N_{i+1}>N_i\) 都有 \(\max_{|d|\le K}b_{i+d}\ge\epsilon\)，则可取上面的局部列，由小窗伸长方向矛盾。压强单调给 \(b_{i-K}\ge16^{-2K}\epsilon\)，故 \(a_{i-K-5}\ge16^{-2K}\epsilon/1024\)。#107 (3) 给前一层 \(a\) 的统一上端，按 W9（或 \(D/A>1/10\)）得到 \(D_{i-K-5}/A_{i-K-5}\ge\zeta\)。因 \(|h_{i+1}-h_i|=O(1)\)，每次计数增加有界，求和后吸收固定移位端点即得首式。再选计数创新高的层，固定早移仍有 \(h\to\infty\)，得第二式。

因此全尾 \(X_iJ_i=O(1)\) 时，只要**每一条** \(A_i\to\infty\) 的列上 \(D_i=o(A_i)\)，便有 \(\sup_i A_i<\infty\)。这里只对高热秩层作相对小量要求。与 W7 对比，W7 用一条列上的 \(o(\sqrt{A_i})\) 即可直接给严格初值，依赖也较少。W25 不把单个 \(b_{m_j}\to0\) 自动换成每个固定负移位均趋零。

**只检查接近旧记录的层。** 令 \(X_i^*=\max_{k\le i}X_k\)，给定任意间隔有界的无穷层列 \(\mathcal S\) 和任意 \(g(x)\to\infty\)，例如 \(g(x)=\log\log(3+x)\)。W25 进一步给
\[
 \boxed{\quad
 \sup_i A_i=\infty\ \Longrightarrow\
 \limsup_{\substack{i\in\mathcal S,\ X_i\to\infty\\
                      X_i^*-X_i\le g(X_i)}}D_i/A_i>0 .
 \quad}                                                         \tag{W26}
\]
右式按存在满足限制且比值有正下端的列理解。取上面 \(N_{i+1}\) 创新高的层，在 \(i-K-5\) 或之前取最近的 \(\mathcal S\) 中的层 \(s\)。若最大间隔为 \(L\)，则 \(a_s\ge16^{-L}a_{i-K-5}\) 仍有统一正下端。由 \(N_r=h_r+O(1)=X_r+O(1)\) 和有界相邻增量，\(X_s^*-X_s=O_{K,L}(1)\)。故 W9 再给 \(D_s/A_s\) 的正下端。只在上述记录附近的指定层检查 \(D_s=o(A_s)\) 即足以排除热秩无界。

## 9　只要求超过门槛的比例趋零

这一节回到 W2 的输入，**不加** §8 的费用和谱引理。对长度 \(N_j\to\infty\) 的一列区间，称非负数列 \(Y_i\) 在这些区间上按比例有界，如果
\[
              \lim_{B\to\infty}\limsup_j
                \frac{\#\{i\in I_j:Y_i>B\}}{N_j}=0 .
\]
即每个允许的例外比例都有一个固定有限门槛。结论是
\[
 \boxed{\quad
 D_i\text{ 按比例有界}\quad\Longleftrightarrow\quad
 A_i\text{ 按比例有界} .
 \quad}                                                         \tag{W27}
\]
适用范围为以下两种情形之一。

* \(I_j\) 是任意一列满足 \(\max_{I_j}\log A_i=o(N_j)\) 的区间。
* 使用从零起的**全体**前缀，不限制 \(\max\log A_i\)。

因而对任意一列 \(N_j\to\infty\)，有更弱的两点验收式
\[
 \boxed{\quad
 \log[A_n/K_n(2)]\longrightarrow0,\qquad
 \lim_{B\to\infty}\liminf_j
 \frac{\#\{0\le i<N_j:D_i\le B\}}{N_j}=1
 \ \Longrightarrow\ \text{严格有限初值及 }\inf_\xi\Delta_\xi>0 .
 \quad}                                                         \tag{W28}
\]
W4 的第一项保证 W27 第一种情形的增长条件，故可在 W27 后用 W24。一般情形只要 W27 和 W24 同时适用即可。门槛 \(B\) 在取 \(j\) 极限前固定，不允许给每个 \(B\) 各挑不同的前缀族。

### 9.1　允许任意慢的发散函数

设 \(f:[0,\infty)\to[1,\infty)\) 非减且 \(f(z)\to\infty,\ f(z)\le1+z\)。W2 可作如下代换，起点条件不变，
\[
 \boxed{\quad L=\log H=o(N),\quad N=o\!\left(L f(L/4)\right)
      \quad\Longrightarrow\quad
      \frac1N\sum_{n\le i<n+N} f(l_i)\longrightarrow+\infty .
 \quad}                                                         \tag{W29}
\]
以下逐处核对 §§5–6。假设右侧沿一列至多 \(C\)。在 §5.1 另取 \(\eta>1/2\)。超过 \(H^{\eta/2}\) 的读数至多 \(CN/f(L/4)=o(L)\) 个，仍足够选连续三点。又 \(N=o(L^2)\)，故 W17 原样成立。

W18 中每对至少一项达到 \(z/2\)，所以相应子段的 \(f(l)\) 之和至少为 \(c_\lambda z f(z/2)\)。在 §5.2 改用 \(f(l)\) 的子段平均选 \(j\)，可得
\[
 z f(z/2)\le C_1(|m-j|+z+1).
\]
常数允许依赖 \(f\)。对大 \(z\) 吸收右侧 \(C_1 z\)，对小 \(z\) 增大常数。于是 W19 可换为 \(l_m\le\omega(|m-j|)\)，其中
\[
 \omega(s)=1+\sup\{z\ge0:z f(z/2)\le C_2(s+1)\}.
\]
因 \(f\to\infty\)，有 \(\omega(s)=o(s)\)。而 \(z f(z/2)\) 在任意长度 \(h\) 上的增量至少是 \(h\)，故 \(\omega(s+k)\le\omega(s)+C_2 k\) 于 \(k\ge0\)。这两个性质足够使 W20 的 \(R_j\) 有界，并在 W21 取 \(B_d=\exp(C_3\omega(|d|))\)。固定早移只损失固定常数，且 \(4^{-k}B_{-k}\to0\)。W23 后全部在 \(G_0\) 上作证，故矛盾不变。W29 没有宣称每一列在长度 \((\log H)^{3/2}\) 时对任意慢的 \(f\) 都成立。

### 9.2　从尾部比例选一个函数

若 \(D_i\) 在给定区间族按比例有界，则 \(l_i\) 也如此。选递增的 \(t_r\ge r\)，使
\(\sup_j \#\{i\in I_j:l_i>t_r\}/N_j\le2^{-r}\)，可先用上极限再放大 \(t_r\) 覆盖有限首段。令
\[
                  f(z)=1+\sum_{r\ge1}\mathbf1_{z>t_r}.
\]
则 \(f\) 满足 §9.1 的要求，而且每个区间的 \(f(l_i)\) 平均都至多二。按 §7 的删法，若正比例的 \(A_n\) 趋于无穷，可选到 \(H=A_n\to\infty\)，起点 \(f(l_n)\) 与可用的全部前向平均均有统一上端。特别 \(D_n=O(1)\)。在任意段的情形取
\[
    N=\left\lceil\min\{L\sqrt{f(L/4)},\,\sqrt{L N_j}\}\right\rceil .
\]
此段留在原区间内并满足 W29 的两个长度条件。若已知全体前缀，则如 §7 般可用任意前向长度，直接取 \(N=\lceil L\sqrt{f(L/4)}\rceil\)。两种情形都与 W29 矛盾。反向由 \(D_i\le A_i\) 即得。

这个放宽严格反映了数列条件的差别。例如只在 \(i=k^2\) 处令 \(D_i=e^{k^2}-1\)，其余为一。则在全部前缀 \(D_i\) 按比例有界，\(l_i\) 的平均却趋于无穷。这个例子未给出原作用。

## 10　用有限次核幂检验 W1 和 W28

W12 只用于小差值的一次验收。这里给 W1 和 W28 的等价有限幂读数，沿用 §3.3 的 \(P,p,r\)。以 \(X=1/r\) 选取
\[
 m=\left\lceil\sqrt X\log(2X)\right\rceil,\qquad
 B=\operatorname{Tr}\!\left[P\big(T_m(2XP-I)-I\big)^2\right],
 \qquad Y=\frac{\sqrt X}{m}\operatorname{arcosh}(1+\sqrt B),
\]
\(T_m\) 为第一类 Chebyshev 多项式。这使用与 [#108 S5](../../2026-12-14/physical-windcheck108/CUBE.md) 相同的正平方，次数按本页的绝对差另选。只需对径片根核的偶次幂，最高 \(4m+2\) 次。可以在同一实表上先读四次迹再决定整数 \(m\)。若先在原格选阶而取整临界，可用两侧相邻整数各核一次。

**无增长前提的比较。** 各层有
\[
 \boxed{\quad
 2\sqrt D-1\le Y\le 2(1+D)\sqrt D+3,\qquad
 \log[A_n/K_n(2)]\to0\quad\Longleftrightarrow\quad
                         Y_n/\sqrt{X_n}\to0 .
 \quad}                                                         \tag{W30}
\]
因此 W1 的两个差值上端与 W28 的尾部比例读数都能以 \(Y_i\) 等价替换，W28 的相对小量也能只读 \(Y_i/\sqrt{X_i}\)。不需要由高阶矩恢复整张谱。

令 \(k=Xp=A/K_n(2)=1+\delta\)，故
\(D=X\delta/k^2,\ k=1+D/K_n(2)\le1+D\)。置
\(w=\operatorname{arcosh}(1+2\delta)=2\operatorname{arsinh}\sqrt\delta,\ z=\operatorname{arcosh}(1+\sqrt B)\)。保留一份最大热概率 \(p\ge1/X\)，对其余项用 \(|T_m|\le1\) 于 \([-1,1]\) 和 \(T_m(\cosh t)=\cosh(mt)\)，得
\[
  X^{-1}(\cosh(mw)-1)^2\le B\le\max(4,(\cosh(mw)-1)^2),\quad
  mw-\log(2\sqrt X)\le z\le mw+\operatorname{arcosh}3 .
\]
第二组下端用 \(e^{mw}\le2\cosh(mw)\le2\sqrt X\cosh z\)。由
\(\sqrt\delta/(1+\delta)\le\operatorname{arsinh}\sqrt\delta\le\sqrt\delta\)，以及 \(\operatorname{arcosh}3<3\log2\)，得 W30 第一组。

在 \(X\to\infty\) 的子列上，\(z/m-w\to0\)。在 \(X\) 有界的子列上，\(m\) 有界，下端直接给 \(z/m\to0\Rightarrow\delta\to0\)。反向用 \(y_i=Xp_i\)，则 \(\sum p_i y_i=1,\ 0\le y_i\le1+\delta\)，故 \(\sum p_i(y_i-1)^2\le\delta\)。当 \(\delta\le1\)，有限个多项式 \(T_m(2y-1)-1\) 在 \([0,2]\) 的模至多 \(C|y-1|\)，故 \(B\le C^2\delta\)。两种子列合并得相对小量等价。这里没有控制统计误差经过多项式系数的放大。

## 11　只要 \(J_i\to0\) 的长段版本

仍采用 W27 的上游输入。可以把 W28 的相对小量换成更弱的 \(J_i\to0\)。准确地，若 \(J_i\to0\) 且无严格初值，则 \(A_i\to\infty\)，并且对每个非负、非减、趋于无穷的函数 \(\Phi\)，都有
\[
 \boxed{\qquad
 N\to\infty,\quad \log A_a=o(N)
 \quad\Longrightarrow\quad
 \frac{1}{N}\sum_{a\le i<a+N}\Phi(D_i)\longrightarrow+\infty .
 \qquad}                                                        \tag{W31}
\]
起点 \(a\ge0\) 允许移动。这里没有 W29 的区间长度上端，也不要求起点的 \(D_a\le A_a^\theta\)。代价是给出全尾 \(J_i\to0\)。若只读两个时长，仍可由 W6 以 \(\log[A_i/K_i(2)]\to0\) 保证这项。

事实上若 \(A_i\) 有界沿一无穷子列成立，由 [#103 ANGLE (7)](../../2026-12-14/physical-affinex103/ANGLE.md)
\[
     (\sqrt{A_i/K_i(32)}-1)^2\le2 A_i(1-e^{-J_i})
\]
得同列 \(D_i\to0\)，W5 即给严格初值。又由 [#107 T2](../../2026-12-14/physical-winaudit107/TWO.md) 有 \((1-C J_{i+1})X_{i+1}\le X_i\)。在任意固定的足够晚起点以后，逐步上升的对数代价至多 \(2C J_{i+1}\)。故 W31 中的整段都满足 \(\max \log A_i\le 2\log A_a+o(N)\)，有限首段可另付常数。若左侧平均在子列有界，则 \(D_i\) 在这些区间按比例有界，由 W27，\(A_i\) 也如此，与 \(A_i\to\infty\) 矛盾。同理，给 \(J_i\to0\) 和 W28 的尾部比例条件即可直接得到严格初值。

例如 \(\Phi(t)\) 可取 \(\log\log(3+t)\)，亦可取给定的任意慢的发散台阶函数。本式对每个固定函数成立，未给出全体函数共享的速率。即使 \(J_i\to0\)，本文仍需要一种关于 \(D_i\) 的输入。

## 12　反向检查和复算

* [#103 FAMILY (31)–(32)](../../2026-12-14/physical-affinex103/FAMILY.md) 的光子加有限静态直和，在每个固定直和数上 \(A_n,D_n\) 不随 \(n\) 变化，且 \(D_n>0\)。立方短迹不通过 #88，固定截断以后的尾和也不趋零。它保留四轴与真实格基变换，缺少共同局域 Wilson 作用。故 W1 不能靠这些形式输入单独升级为严格初值。
* [#102 反向谱 §6](../../2026-12-14/physical-coldpose102/README.md) 给出 \(A_n=n+O(1),D_n=O(1)\)，正根按横轴倍率比较仍成立。该例缺共同四轴压强。它同时反驳从一张抽象热谱的两点直接推出 W1、W2 的做法。
* W2 的上端限制 \(N=o((\log H)^2)\) 用于找到三个连续的前置读数，\(N/\log H\to\infty\) 用于 W20 的有限段截尾。W3 只给高热秩层比例趋零，不声称每个大点消失。没有给出 W2 的发散速率。

从项目根运行

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-weak116/check.py
~~~

[脚本](check.py) 只用标准库，不写文件。核查有理常数、伸长倍率、含碰撞的有限热谱、核幂读法、Chebyshev 正平方、区间删法、峰值所需的前置量以及同余绕数因子。有限核查不认证原 Wilson 输入、无穷极限、解析引理或实际物理读数。
