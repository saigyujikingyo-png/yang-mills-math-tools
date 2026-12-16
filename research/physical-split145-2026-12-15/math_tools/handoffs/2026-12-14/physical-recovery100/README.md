# 第 100 轮　相隔半圈的同位带、热谱分组和局部恢复

2026 年 12 月 14 日。沿十月指定 Wilson 构造，用原正向链接的张量积，
保留 Gauss 平均、所有扇区和重数。本文给出有限格定理和有条件的逐相结论。
**未证原四维低温的严格次立方幂，也未证无条件正隙。**

### 可以直接看第 6 节的两条上端

沿任一空间轴平分单片 \(X=P Q\)，半圈另一端为 \(Y=P'Q'\)，普通传递 \(T\) 已除首根。
记 \(K_v=\operatorname{Tr}T^v\)，真双片振幅 \(C=T^{s/2}/\sqrt{K_s}\)。
第 6 节只用半片交换、正谱与原核，无需横向热界。

1. 把 \(C\) 在 \(P\) 上偏迹得 \(R_Q\)，再取半片正核
   \(G_P=\operatorname{Tr}_Q[(I\otimes R_Q)C]\)。
   只给两端同位半片的双片约化即可形成这个核。式 (32)–(34) 给
   \[
      \log K_{s/2}\le 2\log\operatorname{Tr}\sqrt{G_P}\le3\log K_{s/4}.
   \]
   纯真空时中项精确为零，即使切口上有任意大的表示和纠缠。
   同一指定提取上，若中项有 \(R^{\alpha+o(1)}\)、\(\alpha<3\) 的上端，
   即得共同下端 \(2(3-\alpha)/C_0\)。式 (33) 有全正原积分的有限表。
2. 以 \(F\) 覆盖半片 \(P\) 对整张 \(Y\) 的约化 \(\rho\)。
   若 \(F\) 是 \(r\) 项带符号的乘积算子之和，整体自伴，
   \(\varepsilon=\operatorname{Tr}(\rho-F)_+<1/2\)，则 (29) 给
   \[
       K_s\le16\max(1,r\|F\|_1)/(1/2-\varepsilon)^2 .
   \]
   只需超额的负对数和分解成本的对数都有次立方幂。常数门槛及超额的平方幂有反向检验。

### 分离带和局部恢复

下面两个结论都用 [第 99 轮 STRIPS (Q1)](../physical-spectrum99/STRIPS.md)，但用到它的不同部分。

* **只看两端同一位置的一条带。** 在普通热圆上取热态的规范纯化。宽度为 \(w\) 格的带与另一端同位带的量子互信息为 \(M(w)\)，单片全热熵为 \(H\)。对物理时长 \(t=C_0\log R+o(\log R)\)，第 85 轮矩形界的前提下，有
  \[
  M(w)=\frac{2w}n H+O(R^2),\qquad
       S_3-S_1=\tfrac12 H+O(R^2).
  \]
  第一式对所有带宽同时成立。第 1 节保留了更小的自适应误差。
  若物理带宽 \(W=R^{\theta+o(1)}\)，\(0<\theta\le1\)，
  则 \(M(w)/(R^2 W)\le R^{-\delta+o(1)}\) 给逐相下端
  \(\min(\delta,2\theta)/C_0\)。这里读不到另外一端带外的链接。
* **四等带恢复容许固定错误率。** 沿用 [第 99 轮 RECOVERY](../physical-spectrum99/RECOVERY.md) 的
  \(A\to ABC\) 恢复，按 \(\tfrac12\|\cdot\|_1\) 计误差 \(z\)。第 2 节证明
  \[
  (1-2z)\log K_s \le
      4 S_x((n/4-1)/2)-S_x(n)+O(1+\log(1+\log K_s)).
  \]
  因而任一固定 \(z<1/2\) 的上端就足以得到 \(2/C_0\)。若再读入熵为次体积幂的消息，下端按 (18) 调整。第 3 节给小盒和条件谱版本。
  判据只要热谱分组后的平均误差，允许逐组更换通道。分组数、整片维数和很小的热权都无需预设下限或上限。

第 4 节把真实边界类型标签的跨时信息压至薄带上端，只在重数空间检验覆盖。
第 5 节分开计算紧 \(U(1)^3\) 原面作用和投到全局颜色单态的三色无质量场，两者均无所需的体积幂节省。
第 7 节列出来源、计算和证据界线。

## 0　对象、量词与第 99 轮核查

在 \(s\times n^3\) 普通周期格，\(s=2h\ge4\)。记 \(T\) 为首根归一后的普通时间传递，\(K_s=\operatorname{Tr}T^s\)，
\[
 \omega=T^s/K_s,\quad H=S(\omega),\quad L=\log K_s,\qquad
 |f\rangle_{XY}=\operatorname{vec}(T^h)/\sqrt{K_s}.
\]
\(S\) 是自然对数 von Neumann 熵。\(X,Y\) 为两端空间片，\(Y\) 用共轭空间。第一轴坐标按正边尾点分带，带内包括前进的跨带边。
\(S_x(v)\) 为**同一作用**换轴后除以该轴首根的普通对数迹，横截面周期 \(s,n,n\)。
对间距至少 \(g\ge2\) 格的 \(k\ge2\) 个平行带，
记 \(B_g=2 S_x((g-1)/2)\)。用 (Q1) 时，无论单片还是两端同位带一起保留，均有
\[
  \rho_{\cup_i U_i}\le e^{k B_g-S_x(n)}\bigotimes_i\sigma_i,\qquad
  {\cal T}(U_1,\ldots,U_k):=\sum_i S(U_i)-S(\cup_i U_i)
                \le k B_g-S_x(n).                                  \tag{1}
\]
单带时总相关为零。上式的乘积因子未必是实际边缘。

我复核了以下细节，未发现足以推翻三个指定页面主式的错误。

1. [STRIPS (Q3)–(Q5)](../physical-spectrum99/STRIPS.md) 使用
   [WINDOW (W1)](../physical-spectrum99/WINDOW.md) 的多项式求积。后者每根片边两侧的次数之和至多 \(12d\)。横读时匹配时间两端的切向指标才给自伴正传递。
   保留等值块的正交投影是分块对角投影，对 Hermite 矩阵的谱绝对值封闭。
   一格恒等缓冲使其落在正确的块上，不能直接压掉非对角读数。
   单带任意正测试在 Kraus 和下给 \(\operatorname{Tr} H_i V H_j V^*\)，按两端本征基求和后
   可用 \(|H_i|,|H_j|\) 支配。这个论证既不要求边缘可交换，也不要求符号矩阵逐元非负。
   连续极限中有限测试向量足以通过算子序。固定格上核的光滑性给约化谱任意幂可和，熵有限，无需对格距一致的熵连续性。
2. [CONDITIONAL (K2)–(K5)](../physical-spectrum99/CONDITIONAL.md) 只在两端固定同一 \(a\)。
   对固定 \(a\) 的振幅 \(F_a\)，两个正算子 \(F_a^*F_a,F_aF_a^*\) 有相同非零谱。
   把中途也钉住会改变后者。交叉项用 \(w_i^2\) 的条件平均恰为保留的正秩，
   不须对最小正根作统一除法。三项 Hölder 的第一项用独立边缘平均
   \(\operatorname{Tr}\omega^2=K_{2s}/K_s^2\)，其余两项分别在真实条件分布下平均。
   POVM 情形联合测量后，确可把另一端未归一态再细分成纯态系综。
3. [RECOVERY (R1)–(R3)](../physical-spectrum99/RECOVERY.md) 中 \(I(BC:Y|A)=2(S_3-S_1)\) 要求 \(Y\) 仍量子化。
   尾中 \(q=e^{-u},u>L_0\ge4\) 满足 \(u q\le L_0 e^{-L_0/2}\sqrt q\)，
   故该页的熵尾和两次丢标记的费用有效。普通恢复的 Stinespring 环境还含原先被丢弃的 \(BC\)，
   不能仅靠纯化重叠宣称从 \(AD\) 可解出整片。

物理结论均按 [第 83 轮 CONE (7)–(9)](../../2026-12-12/physical-cone83/CONE.md)
的原词、提取、相和全部前提，以及 [第 85 轮 PRESSURE (P6)](../../2026-12-12/physical-thermal85/PRESSURE.md)
的矩形纸面前提。先固定十月原盒 \(R\)，\(n=R d_N\)，同一裸参数下取偶 \(s\)，使
\(s/d_N\to t=t_R\sim C_0\log R\)。每个盒先沿原提取加细，随后沿原提取扩盒。用
\(G=g/d_N\)，在 \(1\le G\le R/4\) 时可于各盒所选物理尺度的充分深处使用
\[
             H\le C R^3/t,\qquad B_g\le C R^2 t/G .               \tag{2}
\]
对固定倍数的单位时间以下先用正形状热界。应用到增长量的充分条件均指同一列任意大的原盒、各盒任意深的原细格，允许阈值依赖盒。若 \(L\le R^{3-\nu+o(1)}\)，
则 \(J_R(s/d_N)\le L\) 给每一个指定支撑相 \(\Delta_\xi\ge\nu/C_0\)。

## 1　薄带控制反射熵与互信息之差

对任一空间区域 \(U\)，用 \(U'\) 指 \(Y\) 上同位置的区域，\(U^c\) 指 \(X\) 上的补。置
\[
 \chi(U)=I(U:Y),\qquad M(U)=I(U:U'),\qquad
 h(U)=\chi(U)-M(U)=I(U:Y\setminus U'\mid U').
\]
下文的 \(h(U)\) 有区域参数，区别于整步半圈 \(h\)。单带宽 \(a\) 的量简记 \(\chi(a),M(a)\)。
由纯化、次可加与数据处理，
\[
 \chi(U)=H+S(U)-S(U^c),\qquad
 \chi(U)+\chi(U^c)=2H,\qquad 0\le M(U)\le\chi(U)\le 2H.          \tag{3}
\]
又 \(h(U)=S(UU')-I(U:U^c)_\omega\)，正是规范纯化的反射熵与单片互信息之差。
本节只用 (1) 的总相关上端。令 \(2\le g\le n/4\)，写
\[
                 E_g=200\bigl(g H/n+B_g\bigr).
\]

### 1.1　稀疏平移和薄带

任意互不相交区域 \(U_i\) 都满足
\[
 \sum_i\chi(U_i)\le\chi(\cup U_i)+{\cal T}(U_1,\ldots,U_k)
                      \le 2H+{\cal T}(U_1,\ldots,U_k).             \tag{4}
\]
第一步为条件次可加 \(\sum_i S(U_i|Y)\ge S(\cup U_i|Y)\)。
若 \(N\) 是至多四条平行带之并，总宽不超过 \(4g\)，则
\[
                   \chi(N)\le 192g H/n+4B_g.                    \tag{5}
\]
当 \(n\le96g\) 可直接用 \(2H\)。其余情形把小于 \(g\) 的内部间隔并入 \(N\)，
得到包住它的 \(p\le4\) 条带，总宽 \(l\le8g\)，间距至少 \(g\)。
在长度 \(n\) 的离散圆上贪心放置这一整组带的平移。已放一组对新组禁掉的位移数至多
\(2pl+2p^2g\le96g\)，因为两条宽 \(a,b\) 的带之间禁掉至多 \(a+b+2g\) 个位移。
可放 \(k\ge n/(96g)\) 组。每组用原 \(N\)，组间总相关不大于所有包带的总相关，
由 (1) 至多 \(pk B_g\)。这是先将组内相关从总相关扣去，再作各组的局部偏迹。
代入 (4) 即得 (5)。没有把几条不相交薄带对 \(Y\) 的互信息直接相加当上端。

### 1.2　只在最后一步付薄带与整片的信息

设 \(U\) 由一条或两条带组成。在补的每个连通间隔中，两端各取 \(g\) 格作为 \(N\)，
不够 \(2g\) 的整段取走，余下为 \(F\)。则
\[
 \begin{split}
 h(U)
 &= I(U:F'|U')+ I(U:N'|U'F')\\
 &\le I(UU':FF')+ I(X:N'|Y\setminus N')\\
 &= I(UU':FF')+\chi(N)
 \le 192g H/n+8B_g .                                            \tag{6}
 \end{split}
\]
最后的等式用 \(XY\) 纯态，\(I(X:N'|Y\setminus N')=I(X:N')\)，再用两端对称性。
\(U,F\) 间至少隔 \(g\) 格，同类相邻而间隔太小的可并成包带。
故第一项由至多四条带的 (1) 控制。\(F\) 空时第一项为零。
关键是先给远端 \(F'\)，使最后的条件项能按整片纯化消去。

取两条带 \(P,Q\)，双向空距均至少 \(g\)，\(U=P\cup Q\)。恒有
\[
 M(U)-M(P)-M(Q)=I(PP':QQ')-2 I(P:Q).
\]
于是由 (4)、(6) 有
\[
 -2B_g\le \chi(U)-\chi(P)-\chi(Q)\le E_g .                         \tag{7}
\]
这个差还等于 \(I(P:Q|Y)-I(P:Q)\)，所以
\(I(P:Q|X\setminus U)=I(P:Q|Y)\le E_g+2 B_g\)。
条件后不会把尚未支付的贴面互信息引回来。
尤其取四等带的 \(P=A,Q=C\)，则 \(\chi(U)=H\)，
\(\chi(A)=H-D_s\)，\(D_s=S_3-S_1\)，故
\[
        \boxed{-2B_g\le 2D_s-H\le E_g,\qquad
               |2M(n/4)-H|\le3E_g.}                              \tag{8}
\]

### 1.3　任意带宽的同一线性系数

令 \(f(a)=\chi(a)\) 在 \(0\le a\le n\) 上取值。它单调、\(f(0)=0\)，
\(f(a)+f(n-a)=2H\)。以下消去贴边效应的理由是先在**内部**挖一个间隔。

若 \(c=a+b,\ a\ge g,\ b\ge2g,\ n-c\ge g\)，
沿圆依次放 \(P,G_0,Q,Z\)，宽为 \(a,g,b-g,n-c\)。
对 \(Z,G_0\) 用 (7)，由互补性
\[
  f(c)-\chi(P\cup Q)=\chi(Z\cup G_0)-\chi(Z)\le f(g)+E_g .
\]
再对 \(P,Q\) 用 (7)，得到 \(f(c)\le f(a)+f(b-g)+f(g)+2E_g\)。
取 \(a=g\)，用 (5) 即得在 \(3g\le c\le n-g\) 时 \(f(c)-f(c-2g)\le4E_g\)。
\(c<3g\) 时直接用 (5)，\(c>n-g\) 时对补用相同论证。故
\[
       f(c)-f(\max(0,c-2g))\le4E_g\qquad (0\le c\le n).             \tag{9}
\]

对任意 \(a+b=c\le n\)，有 \(|f(c)-f(a)-f(b)|\le7E_g\)。
上端在 \(a,b\ge2g,\ n-c\ge g\) 时已得。若 \(n-c<g\) 且 \(a,b\ge2g\)，
先减去 \(g\)，对 \(a-g,b\) 用内部挖空式，再以 (9) 补回。若较小的一项小于 \(2g\)，直接用 (9)。
下端在 \(n-c\ge2g\) 时给 \(a,b\) 插宽 \(g\) 间隔，用 (7) 和 (9)。
在 \(n-c<2g\) 时，\(f(a)+f(b)\le2H\) 且 \(2H-f(c)=f(n-c)\le E_g\)。

于是 \(\varphi(a)=f(a)-2Ha/n\) 是离散圆上的函数，满足
\(|\varphi(a+b)-\varphi(a)-\varphi(b)|\le7E_g\)，越过端点时对 \(n-a,n-b\) 用上式。
固定 \(a\) 对 \(b\) 作全圆平均，两项均值相消。与 (6) 合并，
\[
 \boxed{\ \left|\chi(a)-2aH/n\right|\le7E_g,\qquad
         \left|M(a)-2aH/n\right|\le8E_g\quad(0\le a\le n).\ }      \tag{10}
\]
这里的 \(M\) 是一对局部量子约化的互信息。只测链接值一般只能给它的下端。

### 1.4　物理后果

由 (2)，取 \(G=t\) 即得开头的 \(O(R^2)\)。
在每盒的物理形状聚点上也可优化 \(G\)，得到
\[
             O\big(\sqrt{RtH}+Rt\big)                              \tag{11}
\]
的同一误差。确实在 \([1,R/4]\) 内将 \(G\) 取为
\(\sqrt{R^3t/H}\) 的截断值，\(H=0\) 时取上端。
这里 \(H\) 可取该聚点全热熵，任一子列均可先抽出该标量的聚点。
横向上端仅于固定盒、选定的物理宽度使用。
特别地，若无公共正隙，则对每个 \(0<\epsilon<2\)，充分大的盒和相应充分深的格上
\(H\ge L\ge c_\epsilon R^{3-\epsilon}\)，故 \(D_s/H\to1/2\)，随 \(N\) 和 \(R\) 按所述次序理解。
它排除了靠抵消更多边界项把这笔体积热熵消掉的可能。

更适合验收的形式是令 \(W=a/d_N=R^{\theta+o(1)}\)，
固定一个充分小的常数 \(\eta>0\)，例如 \(1/4000\)，取 \(g=\lfloor\eta a\rfloor\)。
由 (10) 将右端的 \(1600gH/n\) 项移回，得到
\[
         H\le C(R/W) M(a)+C R^3 t/W^2 .                           \tag{12}
\]
因此只需同位带量子互信息的密度 \(M(a)/(R^2W)\le R^{-\delta+o(1)}\)。
这时 \(\Delta_\xi\ge\min(\delta,2\theta)/C_0\)。也可对 \(M(a)\) 代入
相对于任一对局部积态的相对熵上端。这个新判据尚缺真实低温输入。

## 2　无需 \(K_{s/2}\) 的恢复误差门槛

### 2.1　分组后可保留远片的量子相干

按 \(\omega_Y\) 的正热权 \(q\)，将 \(j\le-\log q<j+1\) 的完整本征空间投影记为
\(P_j\)，\(j=0,1,\ldots\)。令 \(p_j=\operatorname{Tr}\omega_Y P_j>0\)，
\(\ell_j=-\log p_j,\ v_j=j+1,\ d_j=\operatorname{rank}P_j\)，忽略空组。
在 \(Y\) 上投影并归一得 \(|f_j\rangle\)，\(X\) 边缘为 \(\omega_j\)，熵 \(H_j\)。
不测组内编号。用热态的规范纯化可知每组仍具有相同的平移对称性，且
\[
  v_j>L,\qquad
  v_j-1-\ell_j\le H_j\le\log d_j\le v_j-\ell_j,\qquad
  \omega_j\le e^{\ell_j}\omega .                                  \tag{13}
\]
后式只用于单片，不能用于投影后的双片纯态。
所以任一组的**单片**分离带总相关仍受 (1) 控制，只多付一次 \(\ell_j\)，
因为相对某积态的算子序给相对熵上端，再扣去非负的各边缘相对熵。

分组成本有一个与谱尾无关的界
\[
             L\sum_j p_j\ell_j/v_j\le W(L):=2\log(1+L)+1/e .       \tag{14}
\]
取 \(r_j=1/[v_j(v_j+1)]\)，全体非负整数上和为一。
在 \(\ell_j=\log(1/r_j)+\log(r_j/p_j)\) 中，
前一项乘 \(L/v_j\) 至多 \(2\log(1+L)\)，因为 \(\log(1+x)/x\) 递减。
后一项用 \(p_j\log(r_j/p_j)\le r_j/e\) 和 \(L/v_j\le1\)。
这一步允许分组熵本身很大。

### 2.2　一条通用估计

给定 \(A\subseteq U\subseteq X\)，要从 \(A\) 恢复 \(UY\) 的联合态，\(Y\) 原样保留。
可以另有一个消息系统 \(M_0\)，其与 \(A,Y\) 的联合态在忘掉它后仍为真实的 \(AY\)。
例如从 \(X\setminus A\) 抽一个经典报告或送一份量子存储。
分组后令
\[
  b_j=I(M_0:Y|A)_j,\quad b=\sum_j p_j b_j,\quad
  z_j=\tfrac12\|\rho^j_{UY}-
            ({\cal R}_j\otimes{\rm id}_Y)(\sigma^j_{A M_0 Y})\|_1,\qquad
  \bar z=\sum_j p_j z_j .
\]
可令消息为空，此时 \(b=0\)。允许各组使用不同的通道与消息扩张。
若同用分组前的消息和通道，则 \(\bar z\le z\)，其中 \(z\) 是原未分组的迹距离，
并且 \(b\le I(M_0:Y|A)\le2 S(M_0)\)，经典消息可用 \(S(M_0)\)。
前两式分别用 \(Y\) 上保留组号的测量对迹距离的收缩，以及条件互信息在非条件系统上的数据处理和链式法则。

若实际目标态各组满足
\[
      I(U:Y)_j-I(A:Y)_j \ge \kappa H_j-C-a\ell_j,\qquad
               0\le\kappa\le2,\quad C,a\ge0,                      \tag{15}
\]
则
\[
 \boxed{\ (\kappa-2\bar z)L
        \le C+b+\kappa+2\log2+(\kappa+a)W(L).\ }                  \tag{16}
\]
证明用恢复输出与真实目标的 \(Y\) 边缘相同。通道数据处理和
[Winter 引理 2](https://arxiv.org/pdf/1507.07775v6#page=2) 给
\[
 I(U:Y)_j-I(A:Y)_j
 \le b_j+2z_j\log d_j+(1+z_j)h_2(z_j/(1+z_j)).
\]
只需 \(Y\) 的维数有限，\(U\) 可以无限维。
例如把两态差写成 \(z_j(\tau_+-\tau_-)\)，两边各加相反一支再除以 \(1+z_j\) 得到共同混合态。
条件熵介于成分平均与它加混合标记熵之间，且绝对值至多 \(\log d_j\)，给上式。
最后一项至多 \(2\log2\)。
用 (13) 移项可得
\[
 (\kappa-2z_j)v_j\le C+b_j+\kappa+2\log2+(\kappa+a)\ell_j.
\]
乘 \(L p_j/v_j\) 后求和，用 (14) 得 (16)。
即使大部分热熵集中在概率很小的高能尾，这一步也成立。若只在部分组实施恢复，对其余组记 \(z_j=1\) 即可。

### 2.3　四等带及多等带

取 \(m\ge4\) 为偶数且 \(m\mid n\)，带宽 \(u=n/m\ge2\)，
\(A,D\) 是其中任意两条不同的带，\(U=X\setminus D\)。令
\[
             C_m=m S_x((u-1)/2)-S_x(n).
\]
按奇偶分成两组 \(O,E\)，两组各自在 (13) 的单片态上用总相关上端 \(C_m+\ell_j\)。
再用 (4)、(3)，
\[
       m\chi_j(A)\le\chi_j(O)+\chi_j(E)+2(C_m+\ell_j)
                     = 2 H_j+2(C_m+\ell_j).
\]
因此 (15) 可取
\[
        \kappa=2-4/m,\qquad C=4 C_m/m,\qquad a=4/m .
\]
特别 \(m=4\)，得可直接使用的
\[
 \boxed{(1-2\bar z)L\le
  4S_x((n/4-1)/2)-S_x(n)+b+1+2\log2+2W(L).}                       \tag{17}
\]
这里保留 \(Y\) 的整个谱组，不能用每个组内的一份经典概率表替换。
实际门槛不涉及热截断维数。用两个相邻空间四分之一区恢复其它部分的任何主张，
都须首先核对通道输入确实满足这里的 \(A,M_0\) 限制。

例如 \(b\le R^{\alpha+o(1)}\)，\(1/2-\bar z\ge R^{-\gamma+o(1)}\)，
\(\alpha,\gamma\ge0,\ \max(1,\alpha)+\gamma<3\)，则由 (2)、(17)
\[
      \boxed{\quad \Delta_\xi\ge
          \frac{3-\max(1,\alpha)-\gamma}{C_0}\quad}                 \tag{18}
\]
对每个指定支撑相成立。\(b=0\) 可取 \(\alpha=0\)。
在无公共正隙的假设下，任意 \(b\le R^{1+o(1)}\) 的四带恢复就必须满足
\(\bar z\ge1/2-O_\epsilon(R^{-2+\epsilon})\)，每个固定 \(\epsilon>0\) 都适用。
这里用的是 (7) 的低窗反向量词。\(1/2\) 是本证明给的充分门槛，没有断言最优。

## 3　三根轴的局部盒和条件谱

每根轴等距装入 \(m\ge2\) 条宽 \(l\) 的带，空距至少 \(g\) 格，
例如 \(m=\lfloor n/(l+g)\rfloor\)，余数放在最后一处。取它们的 \(k=m^3\) 个交盒，
\(c_m=1+1/m+1/m^2\)。对于组 \(j\) 的单片盒约化，总相关满足
\[
       {\cal T}_j(\text{全部盒})/k
                \le c_m(B_g+\ell_j/m).                            \tag{19}
\]
沿第一轴将盒分成 \(m\) 组，组间总相关由整带的 (1)、(13) 不超过
\(m B_g+\ell_j\)。组内沿第二轴同样分，再在每个子组沿第三轴分。
总相关按树恰好相加，收费节点有 \(1+m+m^2\) 个。
这使用不同轴的 (1)，没有假设全部小盒的算子序可按相同成本直接相乘。

**量子恢复。** 选同宽立方 \(A\) 和与它不交的同宽立方 \(D\)，
仍取 \(U=X\setminus D\)。盒的平移对称性和 (4)、(19) 给
\(\chi_j(A)\le2H_j/k+c_m(B_g+\ell_j/m)\)，对 \(D\) 亦同。
因此 (16) 可用
\[
        \kappa=2-4/k,\qquad C=2c_m B_g,\qquad a=2c_m/m .           \tag{20}
\]
例如 \(A,D\) 的物理边长各为一，选物理间隔 \(G=R^\theta,\ 0<\theta<1\)。
若 \(b=0\)，\(1-\bar z\ge R^{-\zeta+o(1)}\)，
\(\zeta<\min(3-3\theta,1+\theta)\)，则有
\(\Delta_\xi\ge(1+\theta-\zeta)/C_0\)。
取 \(\theta=1/2\) 时，连 \(1-\bar z\ge R^{-1+o(1)}\) 也足够给 \(1/(2C_0)\)。
这是小盒作为通道输入、目标只漏另一只小盒的量子检验，仍保留远端全片。

**条件谱。** 同一排布中，在每个盒上用相同的局部测量。
\(V(r)\) 取 [第 99 轮 CONDITIONAL (K1)](../physical-spectrum99/CONDITIONAL.md) 的记号。
有另一条可与 (K4) 取小的有限格上端
\[
 \boxed{\ (V(r)-1/k)L\le
       V(r)\log r+c_m B_g+1+\log2+(1+c_m/m)W(L).\ }               \tag{21}
\]
这里 \(r\) 可很大。若 \(k\to\infty,\ V(r)\ge c>0\)，
解出 \(L\) 时 \(\log r\) 的系数趋向一。若 \(V(r)-1/k\) 很小，则旧 (K4)
只对该超额付对数，可能强得多。

证明先看有限测量，组 \(j\) 内只给盒 \(i\) 的测量结果 \(Z_i\)，记该组平均前 \(r\) 根和为 \(V_j\)。
每个后验态沿前 \(r\) 根和余下两块算熵，故
\[
 H_j-I(Z_i:Y)_j\le \log2+V_j\log r+(1-V_j)(v_j-\ell_j).
\]
对全部 \(Z_i\) 用条件次可加，**联合经典报告**与量子片之间的互信息至多 \(H_j\)，
由 (19) 得 \(I(Z_i:Y)_j\le H_j/k+c_m(B_g+\ell_j/m)\)。于是
\[
 (V_j-1/k)v_j\le V_j\log r+c_m B_g+1+\log2+(1+c_m/m)\ell_j .
\]
按 (16) 的权重求和，右侧首项至多 \((\sum_j p_j V_j)\log r\)。
又 \(\sum_j p_j V_j\ge V(r)\)。逐报告取原后验态前 \(r\) 根组成的正算子，
各组压缩后仍不超过该组未归一后验态，秩仍至多 \(r\)，所有组的迹和恰为原前 \(r\) 根和。
故 \(L\ge\log r\) 时移项即可，\(L<\log r\) 时 (21) 自动成立。
可数或连续的原链接测量由有限分割逼近，按平均迹范数收敛及前 \(r\) 根和的 Lipschitz 性取极限。

## 4　允许带符号的覆盖，去掉整笔边界表示标签

这里给可以直接代入原约化核的版本。只要求一个乘积算子之和从上方覆盖大部分真态。
核中可有负系数、非正交项及非对角读数。所有的序都是算子序。

### 4.1　两条无维数因子的有限格估计

设 \(\rho\) 为两系统的态，\(F=F^*\) 为迹类算子，允许 \(F\) 非正、非归一，
其算子 Schmidt 秩至多 \(r\)，即为至多 \(r\) 个两侧迹类算子的张量积之和。
定义
\[
    a=\max(1,r\|F\|_1),\qquad
    \varepsilon=\min(1,\operatorname{Tr}(\rho-F)_+).
\]
\(\varepsilon\) 是单侧缺口。对于正归一试态它就是迹距离。若缺口大于一可改用 \(F=0\)。
任一给定的正余项 \(\rho\le F+\Delta\) 也可用 \(\operatorname{Tr}\Delta\) 上控缺口。

**乘积上端。** 存在积态 \(\Pi\) 使 \(F\le a\Pi\)。
取第一侧由第二侧有界 Hermite 泛函收缩 \(F\) 所得的实空间。
它在迹范数下维数 \(r_0\le r\)，因为复化后是全部有界泛函的收缩像。
从单位球取使行列式绝对值最大的基 \(X_i\)，则各 \(\|X_i\|_1=1\)，
替换任一列可知对偶坐标范数亦为一。延拓成迹类上的范数一 Hermite 泛函，写为与自伴收缩 \(J_i\) 配对。
于是 \(F=\sum_i X_i\otimes Y_i\)，
\(Y_i=\operatorname{Tr}_1[(J_i\otimes I)F]\)。记 \(D=\operatorname{Tr}_1 |F|\)，则
\(-D\le Y_i\le D\)。确实取第二侧向量 \(v\)，逐项在 \(F\) 的谱分解上用
\(-I\otimes|v\rangle\langle v|\le J_i\otimes|v\rangle\langle v|\le I\otimes|v\rangle\langle v|\)。
因此
\[
            F\le\sum_i |X_i|\otimes D .
\]
右边是迹 \(r_0\|F\|_1\) 的正积算子。零算子另取任一积态。
对所给分解不必先估计各项迹范数之和。

**容许小缺口。** 再给任一积态 \(\Pi_0\) 使 \(\rho\le e^D\Pi_0\)，此处 \(D\ge0\) 改指对数费用。
则
\[
                  I(1:2)_\rho\le \log(4a)+\varepsilon(1+D).      \tag{22}
\]
为证此式，将 \(\Pi,\Pi_0\) 同侧的因子分别等权平均，再取两侧乘积为 \(\Sigma\)。于是
\[
   \rho\le A\Sigma+\Delta,\quad \rho\le M\Sigma,\quad
   A=4a,\quad M=4e^D,\quad \Delta=(\rho-F)_+,\quad
   \operatorname{Tr}\Delta\le\varepsilon .
\]
在有限维的 \(\Sigma\) 支撑上压缩 \(\Delta\)。对数单调性给
\[
 I(1:2)_\rho\le D(\rho\Vert\Sigma)
   \le \log A+\int_0^{1/A}
      \operatorname{Tr}\rho\,\frac d{du}\log(\Sigma+u\Delta)\,du .
\]
迹内导数是正算子，由正逆核
\(\int_0^\infty (B+x)^{-1}\Delta(B+x)^{-1}dx\)，\(B=\Sigma+u\Delta\) 给出。
又 \(\rho\le\min(M,1/u)B\)，且把迹内的 \(\rho\) 换成 \(B\) 只得到 \(\operatorname{Tr}\Delta\)。
积分至多 \(\varepsilon[1+(\log(M/A))_+]\)，故 (22) 成立。全程无需假设 \(\rho,F\) 对易，
也没有把 \((\rho-F)_+\) 错当成 \(\rho\) 的子算子。
可分空间先将两侧各投有限维，余下汇成标记。上面两个正序和余项的迹保留，
对有限熵的真态，互信息收敛由各边缘的谱熵尾或相对熵下半连续性即得。
以下真态在固定格上都有有限边缘熵。

### 4.2　半片对整片，容许固定覆盖缺口

令 \(P\) 为宽 \(n/2\) 的单带。只在 \(P,Y\) 两因子间计算 \(F\) 的算子 Schmidt 秩。
取 \(\rho=\rho_{P Y}\)，按上节定义 \(a,\varepsilon\)。**无需横向估计**，有
\[
 \boxed{\quad (1-2\varepsilon)L
         \le \log(4a)+2+\log 2 + W(L).\quad}                       \tag{23}
\]
按第 2 节分组，用 \(F_j=(I\otimes P_j)F(I\otimes P_j)/p_j\)。
算子 Schmidt 秩不增，\(\sum p_j\|F_j\|_1\le\|F\|_1\)，
单侧缺口 \(\sum p_j\varepsilon_j\le\varepsilon\)。
后式可直接把 \((\rho-F)_+\) 也分组作余项。
\(a_j=\max(1,r\|F_j\|_1)\) 满足 \(\sum p_j a_j\le1+r\|F\|_1\le2a\)。
对每一组，\(\chi_j(P)=H_j\) **精确成立**，因为两个半片互为平移。
纯态 \(|f_j\rangle\) 的 Schmidt 秩为 \(d_j\)，由对 Schmidt 和作 Cauchy 得
\[
           |f_j\rangle\langle f_j|
              \le d_j^2\,\omega_j\otimes(P_j/d_j).
\]
第一侧偏迹到 \(P\)，用 (22) 取 \(D=2\log d_j\)。于是
\((1-2\varepsilon_j)v_j\le\log(4a_j)+2+\ell_j\)。
按 (14) 求和，对 \(\log a_j\) 用 Jensen，得 (23)。

特别，若固定 \(\varepsilon\le1/2-c,\ c>0\)，且
\(\log a\le R^{\alpha+o(1)},\ 0\le\alpha<3\)，则
\[
                    \Delta_\xi\ge(3-\alpha)/C_0.
\]
此处甚至不必使用 (2)，因为 (23) 右端的 \(\log(1+L)\) 可直接吸收。
例如正归一试态与真半片对整片的迹距离至多 \(0.49\)，算子 Schmidt 秩至多
\(\lceil e^{R^2}\rceil\)，便足以给 \(1/C_0\)。
这是**跨原时间**的混态算子分解，和 [第 99 轮 AREA](../physical-spectrum99/AREA.md)
对沿空间切口逼近完整振幅的 Schmidt 秩下端针对不同算子。
这里没有只给局部量子态的一组边缘就声称获得全态覆盖。

### 4.3　同位带只付重数空间的覆盖

现在取一条真子带 \(P\) 与 \(P'\)。按
[第 98 轮 CUT §1–2](../../2026-12-13/physical-orbit98/CUT.md)
分解每侧带内的边界顶点群。两端规变独立，Schur 引理给
\[
 \rho_{PP'}=\bigoplus_{\lambda,\mu} p_{\lambda\mu}
       \frac{I_\lambda}{d_\lambda}\otimes\frac{I_\mu}{d_\mu}
                    \otimes\rho_{\lambda\mu}^{MN}.
\]
\(M,N\) 是两端重数空间，可能依各自标签而变。零权块跳过。表示矩阵腿对互信息的贡献精确为零。
还可把**整组类型标签**的相关单独压到薄带费用内。设
\[
                 I_{\rm mult}=\sum_{\lambda,\mu}p_{\lambda\mu}
                                        I(M:N)_{\rho_{\lambda\mu}} .
\]
则
\[
                  0\le M(P)-I_{\rm mult}\le 2E_g.                \tag{24}
\]
将两组标签记为 \(\Lambda,\Omega\)，把重数空间嵌入共同可分空间。
链式法则给出差恰为
\(I(\Lambda:\Omega N)+I(M:\Omega|\Lambda)\)，
后项至多 \(I(\Lambda M:\Omega)\)。两笔分别至多 \(I(\Lambda:Y)\) 与 \(I(X:\Omega)\)。
因每个边界顶点的群作用只碰该点的入边和出边，
带内边界表示类型的中心投影可由两处切口各自邻近的宽至多两格的带联合读出。
这在原边张量积上成立，可先对各顶点规变按角色投影，再限制到内部规变不变子空间。
不同顶点的投影可交换。故对上述两笔各用 (5) 即证。没有给标签本身的 Shannon 熵任何格距一致的上端。

对每个 \((\lambda,\mu)\) 可独立用第 4.1 节的 \(F_{\lambda\mu},a_{\lambda\mu},\varepsilon_{\lambda\mu}\)。
置 \(A_*=\sum p_{\lambda\mu}\log a_{\lambda\mu}\)，
\(e_*=\sum p_{\lambda\mu}\varepsilon_{\lambda\mu}\)。有
\[
 \boxed{ I_{\rm mult}\le
       \log4+A_*+e_*\,[1+3\log K_{s/3}-L+\log(1/e_*)]. }            \tag{25}
\]
约定 \(e_*=0\) 时尾项为零。证明在完整片热本征基取
\(\sigma=\omega^{1/3}/Z,\ Z=\operatorname{Tr}\omega^{1/3}\)，
则 \(|f\rangle\langle f|\le Z^3\,\sigma\otimes\bar\sigma\)。
实际上将 \(f\) 用两侧因子的负半幂缩放，二范平方为
\(Z^2\sum q^{1/3}=Z^3\)。缩放先在正有限谱上实施。
两端局部偏迹、读标签、去掉表示矩阵腿，以 \(\alpha_\lambda,\beta_\mu\)
记右侧两边的标签概率。故 (22) 可取
\[
 D_{\lambda\mu}=3\log K_{s/3}-L+
                        \log(\alpha_\lambda\beta_\mu/p_{\lambda\mu}).
\]
按 \(p_{\lambda\mu}\varepsilon_{\lambda\mu}\) 加权 Jensen，
最后一个对数的加权和至多 \(e_*\log(1/e_*)\)，得到 (25)。
读数只要求同位带的真实两端密度和在各块上的覆盖。求上端时只需 \(K_{s/3}\) 的已知粗界，
无需计算未知 \(L\) 或参考标签概率。

例如物理带宽为 \(R/4\)，由 (8)、(24)、(25) 对 \(g=\lfloor n/16000\rfloor\)
吸收 \(gH/n\) 后，若 \(A_*\le R^{\alpha+o(1)}\)，\(e_*\le R^{-\gamma+o(1)}\)，
\(\alpha<3,\gamma>0\)，则
\[
          \Delta_\xi\ge\min(2,3-\alpha,\gamma)/C_0 .
\]
这里对 \(K_{s/3}\) 用 (P6)。消息、覆盖的所有成本仍要在所指原格支付。
若对照群为 \(U(1)^3\)，表示矩阵腿本来就是一维，重数空间的热关联仍可很大。

## 5　两个分别核算的无质量对照

以下只取一条同时增长的试验列。\(R\in4\mathbb N,\ n=R^2,\ d=R\)，
\(s\) 是 \(C_0 R\log R\) 附近的偶数，\(b=n/s\to\infty\)。
两种对照都有
\[
   L=(\pi^2/15+o(1))b^3,\qquad H=(4\pi^2/15+o(1))b^3,\qquad
   D_s=M(n/4)+o(b^3)=(2\pi^2/15+o(1))b^3 .                        \tag{26}
\]
第一种是真正的四维紧阿贝尔 Wilson 面作用，取特定快增裸耦合。
第二种是两个三色实自由场并投影到全局颜色单态。两者的测度、零模、Gauss 条件各不相同，
均不采用十月的非阿贝尔时钟。这里的结论限于列出的试验模型与列。

### 5.1　紧 \(U(1)^3\) 原面作用

取三个圆的对角忠实表示，裸系数 \(3e^R\)，即三份独立单圆的系数 \(\beta=e^R\)。
[第 99 轮 ABELIAN §1–3](../physical-spectrum99/ABELIAN.md) 的第一条配分公式
允许最小边至少四、最大边至多 \((\log\beta)^A\)。
固定空间周期 \({\bf l}\)，时间长度 \(u\) 取 \(s\) 或其固定正倍数的整格，
或换轴后的 \(u\asymp s,\ u\asymp n\)，空间周期相应为 \(s,n,n\)。
取 \(q=R^2\) 后 \(qu,2qu\) 仍在上述范围。对这些辅助长圆，非零空间频率的 \(qu\,\omega\)
至少为 \(c qu/n\to\infty\)，全频率和指数小。用同页最高根夹逼，除以 \(q\)
后剩余常项至多 \(O((R+\log R)/q)=o(1)\)。因此每个单圆的首根归一对数迹为
\[
 \tfrac32\log(2\pi\beta)+\tfrac12\log(l_1l_2l_3)-\tfrac32\log u
       -2\sum_{p\ne0}\log(1-e^{-u\omega(p)})+o(1),
 \quad \omega(p)=2\operatorname{arsinh}(\sqrt{\Delta(p)}/2),\quad
 \Delta(p)=4\sum_{i=1}^3\sin^2(p_i/2).                             \tag{27}
\]
此处没有把固定长宽比下的极限常项外推到变化长宽比。用的是有统一小角误差的配分公式本身。

在三条长轴上，每个实振子的非零模和满足
\[
 -b^{-3}\sum_{p\ne0}\log(1-e^{-s\omega(p)})
   \longrightarrow \frac1{(2\pi)^3}\int_{\mathbb R^3}
                   -\log(1-e^{-|k|})\,dk=\pi^2/90 .
\]
在主频区 \(\omega(p)\ge c|p|\)，按 \(s|p|\) 作球壳求和。
低于 \(\delta\) 的归一贡献至多 \(C\delta^3(1+|\log\delta|)\)，高端指数可和。
中间用 \(\omega(p)/|p|\to1\)。积分展开指数级数后为
\(\pi^{-2}\sum_{j\ge1}j^{-4}\)。用 \(n,n,s\) 作横截面时同一求和给
\(O(b^2)\)（\(u\asymp s\)）及 \(O(1)\)（\(u\asymp n\)），
可先固定短轴的频率编号，非零编号按指数尾求和，零编号只剩二维和。
在 (27) 还要加上 \(O(R)\) 的调和项。
三份单圆相乘给 (26) 的 \(L\)。对实热长的对数迹用左右整格割线夹住导数，
先令 \(R\to\infty\)，再让时长倍数 \(1\pm\eta\to1\)，得到 \(H=L-sL'\) 的系数。
取 \(g=s\)，\(E_g=O(b^2+R)=o(b^3)\)，由 (8) 便得其余两式。
(24) 还给 \(I_{\rm mult}(n/4)=(2\pi^2/15+o(1))b^3\)。
换轴宏观间距费用 \(O(R)\)，所以无消息的四带恢复满足
\(\bar z\ge1/2-O(R/b^3)\)。这只是在真实紧圆原格上的反向检验，没有断言其它裸耦合列的红外相。

### 5.2　三色无质量场，即使只留全局单态

在每站点取两个三分量实向量，作用为六份普通最近邻
\(\frac12\sum_{x,\nu}|\phi_{x+e_\nu}-\phi_x|^2+\frac1{2n^2}\sum_x|\phi_x|^2\)，
最后一项是物理质量 \(1/R\) 的有限盒红外正则。取全局 \(SO(3)\) 在两个向量上的同一旋转，
等价于 \(SU(2)\) 伴随旋转，投到不变态。这里仅有全局颜色投影。
两个实向量按六个传播分量计数，不把它们的局域划分解释为规范势的横向投影。

未投影时每个实振子首根归一后的谱为 \(\exp(-j\omega(p))\)，\(j=0,1,\ldots\)，
其中将 (27) 的 \(\Delta\) 改为 \(\Delta+n^{-2}\)。
事实上单模对称核指数为 \(-\cosh(\omega)(x^2+y^2)/2+xy\)，
直接代入尺度为 \(\sinh\omega\) 的 Hermite 生成函数即可。
\(p=0\) 的贡献为 \(O(1+\log b)\)，其余按 (27) 的求和给同一 \(L\) 首项。
未投影时也可用 (1)。先在每个实数变量上作有限区间正网格求积，单步电核为正半定的高斯核，
按站点的列分割用 [STRIPS §2–3](../physical-spectrum99/STRIPS.md)，
此时只有匹配端点的等值块，无额外的规范投影。
固定格上由正质量高斯尾截断，再作分片常值的二范核逼近。
周期整步迹和首根均收敛，首根可用一步核的 Hilbert–Schmidt 范数误差。
计算 (1) 的费用时将 \((g-1)/2\) 向下取正整数，按同页 §4 的算子序极限处理即可。
以下只用 \(g\asymp s\) 或 \(g\asymp n\)，故不需对短分数幂作外推。

写 \(P=\int U(k)\,dk\) 为全局单态投影，
\(p_0=\operatorname{Tr}(P\omega)\)。对每个实空间本征方向取两套三色振子，
对称幂生成函数 \(\prod_{j=1}^3(1-z\lambda_j)^{-1}\) 给
\[
 p_0=\int_{SO(3)}
      \prod_p\left(\frac{(1-q_p)^2}
           {1-2q_p\cos\vartheta+q_p^2}\right)^2dk,\qquad
        q_p=e^{-s\omega(p)} .                                     \tag{28}
\]
旋转角为 \(\vartheta\)，计入实频率的全部重数。
被积函数处处非负。角度至多 \(n^{-3}\) 时，\(1-q_p\ge c/n\)，
对数损失至多 \(C n^3 n^2 n^{-6}\)，Haar 质量至少 \(c n^{-9}\)，所以
\(p_0\ge c n^{-9}\)。单态真空仍在，\(L_{\rm sing}=L+\log p_0\)，
割线同样给 \(H_{\rm sing}\) 的首项。投影后单片态不大于 \(p_0^{-1}\omega\)，
因此单片的 (1) 只多付 \(O(\log n)\)。特别 (17) 的四带误差下端现在为
\(1/2-O((\log n)/b^3)\)。

**双片要另证。** 不能将上述单片算子序直接用于投影后的纯化。
取总振子占据数 \(\le J=n^5\) 的空间。旋转矩阵元是九个坐标的总次数至多
\(J\) 的多项式，因为第 \(l\) 层是单粒子表示的第 \(l\) 对称幂。
在其矩空间用凸包定理，存在 \(m\le\binom{J+9}{9}+1\) 个旋转和概率 \(w_i\)
使 \(Q=\sum_i w_i U_i\) 在上述空间上与 \(P\) 一致。
余部的未投影热质量至多
\[
        \exp(-c sJ/n)\, K_{s/2} \le e^{-c' n^4}
\]
于充分大 \(n\)，因为 \(\omega_{\min}\ge c/n\)。
故 \((Q\otimes I)|f\rangle\) 与 \((P\otimes I)|f\rangle\) 归一后的二范距离为
\(O(e^{-c'' n^4})\)，两者归一前范数平方均至少 \(c n^{-9}/2\)。
对第一份的任意 \(k\) 条双片带约化，向量平均的外积由外积平均上控。
每个旋转在读带上按各带作张量积，因此由 (1) 及
\(\bigotimes_a U_{i,a}\sigma_a U_{i,a}^*
 \le\bigotimes_a\sum_{i'} U_{i',a}\sigma_a U_{i',a}^*\)
得到总相关至多 \(k B_g+O(k\log n)\)，\(B_g\) 用未投影横向谱。

为把这项传给第二份，在每站点用单位频率的六个局部振子数算子之和。
全片总期望在未投影态为 \(O(n^5)\)，由
\(c/n\le\sinh\omega\le C\) 及 \(\coth(s\omega/2)\le C n\) 的两个方差公式可得。
总数与全局旋转交换，\(Q,P\) 是收缩，两份归一后全局期望均 \(O(n^{14})\)。
任意所需约化态在相应局部总数 \(>n^{36}\) 部分的质量 \(\delta\le C n^{-22}\)。
该部分归一后熵至多 \(C n^3[1+\log(1+C n^{14}/\delta)]\)，
将每模同平均数的几何分布作参照，用相对熵非负与次可加即得。
先分开两块再将尾并为标记，熵差绝对值至多
\(h_2(\delta)+C\delta n^3[1+\log(1+C n^{14}/\delta)]=o(1)\)。
保留维数的对数 \(O(n^3\log n)\)，普通熵连续性使两份压缩后熵差仍是 \(o(1)\)。
因此真实单态纯化的双片总相关也只多付 \(O(k\log n)\)。
第 1 节只用总相关，取 \(g=s\) 便完成 (26)。
这个对照说明即便有真实全局非阿贝尔单态约束，局部相互作用仍是待分析的动力学输入。

## 6　两条不用热谱分组的直接覆盖式

本节加强 (23)，并给出同位半片的另一条原作用读数。均可独立于 (1)、(2) 使用。
仍将 \(X=P Q\) 分成两个半片，平移 \(n/2\) 互换两半。
下文固定两半的这一同构，另一端对应的共轭空间用撇号。

### 6.1　只付超额的对数，半片对整片

取 \(\rho=\rho_{P Y}\)，令 \(F,a,\varepsilon\) 如第 4.1 节。现在有
\[
    \boxed{\qquad
       \varepsilon<1/2\quad\Longrightarrow\quad
       K_s\le\frac{16a}{(1/2-\varepsilon)^2}.
          \qquad}                                                 \tag{29}
\]
所以即使 \(1/2-\varepsilon\ge e^{-R^{\eta+o(1)}}\)，
\(\log a\le R^{\alpha+o(1)}\)，\(0\le\eta,\alpha<3\)，
也有 \(\Delta_\xi\ge(3-\max(\alpha,\eta))/C_0\)。
已有 \(F\le a\sigma_P\otimes\tau_Y\) 时可直接用这个 \(a>0\)，无需有限算子 Schmidt 秩。

**证明。** 在两半用同一正交基，取 \(\sigma_P\) 的本征基。
将其正谱按 \(2^{-l-1}<\sigma_i\le2^{-l}\) 分块，记 \(E_l\) 为该块，
\(n_l\) 为秩，\(D_l=\sum_{j\le l}n_j\)。零谱在最后设一个额外块。
对 \(r>0\)，取 \(J=1_{\tau_Y\le r/K_s}\)。
删去的秩至多 \(K_s/r\)，故在真实 \(Y\) 态上删掉质量至多 \(1/r\)。
写 \(f=\sum_{i,j}|i\rangle_P |j\rangle_Q\,v_{ij}\)。
在 \(E_l\otimes J\) 中，以一份 \(Q\) 指标 \(j\) 为一列，取
\[
           u_{lj}=\sum_{i\in E_l}|i\rangle_P Jv_{ij}.
\]
投到所有 \(Q\) 块编号 \(\le l\) 的列的张成空间，得到 \(B_l\)，秩至多 \(D_l\)。
零谱块取整个 \(\ker\sigma_P\otimes J\) 的投影。
这些投影正交，令 \(B\) 为它们的和。这是 \(P,Y\) 上的合法一次二元检验。

在真实态上，保留的每一列都完整贡献它的平方范数。
两半同时测块号的概率在互换下对称，故 \(Q\) 块号不大于 \(P\) 块号的概率至少一半。
先用此对称性再扣 \(J\) 的损失，得到
\[
           \operatorname{Tr}B\rho\ge 1/2-1/r .
\]
不要求 \(\tau_Y\) 与远片平移可交换。试算子一侧有
\[
 \operatorname{Tr}BF\le
     \frac{ar}{K_s}\sum_{l\ge0}2^{-l}D_l
    =\frac{2ar}{K_s}\sum_{j\ge0}2^{-j}n_j
    \le\frac{4ar}{K_s}.
\]
零谱块在右侧为零。最后一步是每根正特征值至多按其两倍计费。
因此 \(1/2-\varepsilon\le1/r+4ar/K_s\)，取 \(r=\sqrt{K_s/(4a)}\) 即证。
若目标保留的空间区域还包含 \(P\)，先偏迹到 \(P\) 即可，缺口和乘积费用不增。

**常数门槛及平方幂不能任意改。** 仅用半片交换对称和正半定振幅时，
给每半片符号 \(0\)、\(m\) 个私有编号及另外 \(d\) 个公共编号。
取 \(K=2m+d\) 个正交基对
\[
     (i,0),\ (0,i)\ (1\le i\le m),\qquad (u,u)\ (u\text{ 为公共编号}).
\]
热态在这些基对上等权，振幅取其规范纯化，\(Y\) 上分别保留对应编号。
在 \(Q\) 偏迹后，第一批留下纯最大纠缠分支，第二批留下
\(P=0\) 与 \(Y\) 上第二批均匀混合，公共分支留下 \(d\) 个匹配的经典对。
若 \(d=0\)，用第二批的归一积态作 \(F\)，误差恰为 \(1/2\)，而 \(K\) 无界。
再取正偶数 \(d\)，\(K=16d^2,\ m=(K-d)/2\)。令 \(\sigma_P\) 在 \(0\) 上权 \(3/4\)，
在公共编号上均分 \(1/4\)。令 \(\tau_Y\) 在第二批均分 \(3/4\)，在公共批均分 \(1/4\)。
\(F=\sigma_P\otimes\tau_Y\) 在第二批每项的权重 \(9/(16m)\ge1/K\)，
公共对角每项 \(1/(16d^2)=1/K\)，在第一批正交分支为零。因此
\[
        a=1,\qquad \varepsilon=m/K=1/2-1/(8\sqrt K).
\]
这是对 (29) 的幂次检验，不是 Wilson 动力学反例。

### 6.2　只读同位半片的一个非负二次型

这次只用 \(P,P'\) 的真实约化 \(\nu=\rho_{P P'}\)。
令 \(J\) 是 \(P\) 的任一有限秩投影，\(B\) 是其上严格正的矩阵，在外部为零，
\(B^{-1}\) 仅在 \(J\) 内取。写
\[
  p_v=\operatorname{Tr}[(J\otimes I_Q)T^v]/K_v,\qquad
  \Gamma(B)=\operatorname{Tr}_J(B^{-2})\,
             \langle\operatorname{vec}B|\nu|\operatorname{vec}B\rangle .
\]
可不取任何无限维逆。则
\[
 \boxed{\quad
   \Gamma(B)\ \ge\
    \max\left\{K_s(2p_s-1)_+^2,\ 
               \frac{K_{s/2}^2}{K_s}(2p_{s/2}-1)_+^2\right\} .
           \quad}                                                  \tag{30}
\]
右边两种边缘质量只需分别在原热长或较暖的半热长上计算。\(B\) 可依格、带及给定试态选择。
第一种只用同一热圆。若 \(J\) 的秩为 \(d\)，取 \(B=J\)，
则 \(\Gamma=d^2\) 乘该同位半片在 \(J\) 上归一最大纠缠投影的概率。

**证明。** 令 \(C=\sqrt\omega=T^{s/2}/\sqrt{K_s}\)。
向量化与偏迹给
\[
 \langle\operatorname{vec}B|\nu|\operatorname{vec}B\rangle
           =\|\operatorname{Tr}_P[(B\otimes I)C]\|_2^2 .
\]
右边的二范是 Hilbert–Schmidt 范数。取 \(Q\) 上相同的 \(B^{-1}\) 作测试，
Cauchy 给
\[
     \sqrt{\Gamma(B)}
          \ge \operatorname{Tr}(B\otimes B^{-1})C
          \ge \operatorname{Tr}(J\otimes J)C .
\]
第二步用交换对称性，两个顺序的测试有同一迹。
在共同本征基中 \((x/y+y/x)/2\ge1\)。
\(C=(K_{s/2}/\sqrt{K_s})\,T^{s/2}/K_{s/2}\)，又 \(C\ge\sqrt{K_s}\,\omega\)。
对任一所用热长，两个 \(J\) 的共同质量至少 \(2p_v-1\)，即得 (30)。
这里必须使用原传递的正半定平方根，任意纯化不保留上述测试式。

若 \(\log\Gamma(B)\le R^{\alpha+o(1)}\)，
且 \(2p_s-1\ge\exp(-R^{\eta+o(1)})\)，则
\(\Delta_\xi\ge(3-\max(\alpha,\eta))/C_0\)。
若改为 \(2p_{s/2}-1\) 满足此下端，则结论提高为
\(2(3-\max(\alpha,\eta))/C_0\)，因为 \(K_{s/2}^2/K_s\ge K_{s/2}\)。
两者都要求 \(0\le\alpha,\eta<3\)。不要求 \(J\) 来自全局能量本征空间。
对切口上最小特征值极小的情况，选择 \(J,B\) 仍需控制真读数。

### 6.3　同位半片的精确乘积支配直接控制更暖的热迹

设在 \(P,P'\) 上有任意概率密度算子 \(\sigma,\bar\tau\) 满足
\(\nu\le a\sigma\otimes\bar\tau\)。那么
\[
          \boxed{\qquad K_{s/2}^2/K_s\le a .\qquad}                \tag{31}
\]
先令 \(\theta=(\sigma+\tau)/2\) 忠实。取其递增有限谱投影 \(J\) 穷竭，
令 \(B=J\theta^{-1/2}\)，则 \(\operatorname{Tr}_J B^{-2}\le1\)。
置 \(D=(\sigma-\tau)/2\)。交叉项按迹循环相消，
\[
 \langle\operatorname{vec}B|\sigma\otimes\bar\tau|\operatorname{vec}B\rangle
       =\operatorname{Tr}B\sigma B\tau
       =\operatorname{Tr}J\theta-\operatorname{Tr}(B^{1/2}D B^{1/2})^2\le1.
\]
代入 (30) 取极限。非忠实时将两因子各混入 \(\epsilon\) 的同一忠实态，价格乘
\((1-\epsilon)^{-2}\)，最后令 \(\epsilon\downarrow0\)。
结合第 4.1 节，任意 \(F\ge\nu\) 的有限算子 Schmidt 秩试算子都给
\(K_{s/2}^2/K_s\le r\|F\|_1\)。若只能证明有余项 \(\nu\le a\sigma\otimes\bar\tau+\Delta\)，
给定 \(J,B\) 后须再付
\(\operatorname{Tr}_J B^{-2}\langle\operatorname{vec}B|\Delta|\operatorname{vec}B\rangle\)。
单给余项的迹不能直接替代。用一般小迹缺口时仍可走第 4.3 节。

### 6.4　不取逆的半片核，及全正积分的有限表

(30) 还可变成**一个正算子平方根的迹**。只用原传递的未归一核，
记 \(F_0=\mathcal L^{s/2}\)，\(Z_s=\operatorname{Tr}\mathcal L^s\)，仍令 \(C=F_0/\sqrt{Z_s}\)。
在 \(Q\) 上取 \(R_Q=\operatorname{Tr}_P C\)，再在 \(P\) 上取
\[
      G_P=\operatorname{Tr}_Q[(I\otimes R_Q) C].
\]
它为正，因为偏迹内 \(R_Q\) 可拆成左右两个平方根。对于原格连续群，核为
\[
       G_P(u,v)=Z_s^{-1}\int dy\,dy'\,dw\
           F_0((u,y),(v,y'))F_0((w,y'),(w,y)).
\]
这里 \(u,v,w\) 只在半片 \(P\)，\(y,y'\) 在 \(Q\)，各用原 Haar。固定格上这个核光滑，
正平方根迹有限。于是
\[
   \boxed{\qquad K_{s/2}/\sqrt{K_s}=\operatorname{Tr}C
                 \le \operatorname{Tr}\sqrt{G_P} .\qquad}         \tag{32}
\]
该核是把同位半片密度 \(\nu_{ii',jj'}\) 对 \(j=j'\) 求和后将 \(i,i'\) 看成矩阵的两个指标。
**纯真空校验。** 若 \(C=|\psi\rangle\langle\psi|\)，则 \(G_P=(\operatorname{Tr}_Q C)^2\)，
(32) 两边等于一，不论空间切口上有多少纠缠。

证明及有限表如下。取 \(J\) 内任一正交归一基 \(b_i\)，
\(U_i=(\langle b_i|\otimes I) C (|b_i\rangle\otimes I)\)，
\(R_J=\sum_i U_i\)，\(A_{ij}=\operatorname{Tr} U_i U_j\ge0\)，\(r_i=\sum_j A_{ij}\)。
令 \(B\) 在此基的对角元为 \(w_i>0\)。按 \(2w_iw_j\le w_i^2+w_j^2\)，
\[
     \Gamma(B)=\Big(\sum_i w_i^{-2}\Big)\sum_{ij}w_iw_j A_{ij}
           \le\Big(\sum_i w_i^{-2}\Big)\sum_i r_i w_i^2.
\]
取 \(w_i=r_i^{-1/4}\)，零行让 \(w_i\uparrow\infty\)，即得 (30) 右端
不超过 \((\sum_i\sqrt{r_i})^2\)。
在 \(J\) 内将 \(J\operatorname{Tr}_Q[(I\otimes R_J)C]J\) 对角化，\(r_i\) 恰为它的本征值。
因 \(R_J\le R_Q\)，该矩阵由 \(J G_P J\) 上控。压缩的有序根不超过全根，
故 \(\sum_i\sqrt{r_i}\le\operatorname{Tr}\sqrt{G_P}\) 对这一选基成立。
让 \(J\) 强增至恒等，用 (30) 第二项即得 (32)。

若希望**只做正积分**，可取非负、支撑两两不交的 \(b_i\)，如半片可测分割上归一指示函数。
此时任一 \(U_i\) 的核由
\[
      Z_s^{-1/2}\int du\,dv\, b_i(u)F_0((u,y),(v,y'))b_i(v)
\]
给出。\(r_i\) 及 \(p_s,p_{s/2}\) 都由非负原积分求得。
这种选基直接给
\[
   K_s(2p_s-1)_+^2,\quad
   (K_{s/2}^2/K_s)(2p_{s/2}-1)_+^2
                      \ \le\ \left(\sum_i\sqrt{r_i}\right)^2 .      \tag{33}
\]
不要求所选基使 \(G_P\) 对角。加细分割可在任一固定格令 \(p_v\to1\)，
并不保证右端的增长率。带符号选基仍可用正算子的迹保证 \(r_i\ge0\)，
但相应原核积分的被积函数一般有符号。以上未把一次正性校验当作已实现的次立方上端。

### 6.5　这只核确实没有裸切面罚项

(32) 还有反向的温度比较。令 \(L(v)=\log K_v\)，得到
\[
  \boxed{\quad L(s/2)\le 2L(s/2)-L(s)
       \le 2\log\operatorname{Tr}\sqrt{G_P}
       \le 2L(s/4)+L(s/2)-L(s)\le 3L(s/4).\quad}                   \tag{34}
\]
把 \(C=\sum_i c_i|\psi_i\rangle\langle\psi_i|\) 的单位态矢写成从共轭 \(Q\) 到 \(P\)
的矩阵 \(A_i\)，二范为一。则 \(G_P=\sum_i B_i B_i^*\)，
\(B_i=\sqrt{c_i}\,A_i\sqrt{\bar R_Q}\)。
将所有 \(B_i\) 当成一个横排分块算子，迹范数恰为 \(\operatorname{Tr}\sqrt{G_P}\)。
按块三角与 Schatten Hölder，
\[
 \operatorname{Tr}\sqrt{G_P}\le\sum_i\|B_i\|_1
       \le \sum_i\sqrt{c_i}\sqrt{\operatorname{Tr}R_Q}
       =\frac{K_{s/4}\sqrt{K_{s/2}}}{\sqrt{K_s}} .
\]
真实固定格上右侧有限，故无限分块也按迹范数收敛。这一上端不依赖两端局部空间的维数。
由 (P6)，在所述热时 \(2\log\operatorname{Tr}\sqrt{G_P}=O(R^3/\log R)\)。
若能将其改为 \(R^{\alpha+o(1)},\ \alpha<3\)，即由 (34) 和 CONE 给
\(\Delta_\xi\ge2(3-\alpha)/C_0\)。两种无质量对照在这里都强制
\(2\log\operatorname{Tr}\sqrt{G_P}\asymp (R/\log R)^3\)。

## 7　来源、复算与边界

### 已核对的原文

* 十月原工程固定提交为 [3456e5e75cf8d4cd558955a5c7638fba2d68f464](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。
  本次按该提交重读了 [Independent/ConstructionRun.lean 10–34](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L10-L34)
  的选定运行、[Gauge/Lie.lean 174–186](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L174-L186)
  的非阿贝尔实单性、[Gauge/MatrixGroup.lean 102–120](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L102-L120)
  的归一实迹价格、[Wilson/Law.lean 27–88](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L27-L88)
  的面和、概率 Haar 与正权，以及 [Lattice/Scale.lean 28–80](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L80)
  的分母和四整除。其余运行接口据 [第 83 轮 INPUT](../../2026-12-12/physical-rg83/INPUT.md)。
  本次没有重编 Lean，也没有将第 83、85、99 轮纸面结论改标为 Lean 定理。
* E. H. Lieb 与 M. B. Ruskai，
  [Proof of the Strong Subadditivity of Quantum-Mechanical Entropy](https://www.numdam.org/item/RCP25_1973__19__A5_0/)。
  第 1–3 节使用强次可加及链式法则。
  A. Winter，[arXiv:1507.07775v6，引理 2](https://arxiv.org/pdf/1507.07775v6#page=2)，
  第 2 节只用其中有限被条件化系统的连续性界。
* S. Dutta 与 T. Faulkner，
  [arXiv:1905.00577v1，式 (1.1) 和 §2.1](https://arxiv.org/pdf/1905.00577v1#page=2)，
  P. Hayden、O. Parrikar 与 J. Sorce，
  [arXiv:2107.00009v3，式 (2.7)](https://arxiv.org/pdf/2107.00009v3#page=13)。
  对照规范纯化与反射熵差的条件互信息恒等式。本文没有使用全息假设或极值面公式，
  (5)–(12) 的薄带估计来自原格 (1)。
* W. Donnelly，[arXiv:1109.0036v2，式 (32)](https://arxiv.org/pdf/1109.0036v2#page=4)。
  用于对照边界标签、表示维数和块内熵。这里按原边尾点分割，
  具体投影用第 98 轮 CUT，标签跨时间的上端另由 (5)、(24) 证明。
  第 4、6 节关于带符号覆盖、正余项、半片检验与正核的推导均列在本文，未将外部模型的结论当作原 Wilson 估计。

### 离线复算

在项目根运行以下命令。

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-recovery100/check.py
~~~

Python 3.10 以上及 NumPy，本次实测 NumPy 1.26.4。固定种子，无网络，不读写外部数据。
脚本使用整数、有理数或双精度线性代数，带容差的矩阵检查是数值回归。

* 枚举 11,584 份一带或两带的切口和薄层，另查 160 份大圆排布、6,217 个贪心平移。
* \(8\times4\times1\times1\) 的 \(\mathbb Z_2\) Wilson 对照保留两个长度一的旁观轴。
  每个旁观轴的环边给一份二维 Ising 转移，原 \(x,t\) 两轴余下连续电荷相同的两态扇区，
  比值为 \((\tanh\beta)^{ns}\)。按此分解计算两端和单端约化，核对 (3)、(6)–(8) 的熵代数。
  退化周期仅用于检验，不能外推成生产格。另在四站点单份转移上核对 24 份恢复与后验、219 个热谱组。
* 108 份复 Hermite 带符号覆盖逐份核验三处非对易对数导数。
  半片秩一临界例及 30 个平方幂例用有理数核验。
  320 次二元检验及 224 次有限投影同位读数还检查了复共轭、(30) 的两种温度、
  (32) 的偏迹与重排两种算法、(33) 的行和及 (34) 的反向界。
* 六模直接求和只核对自由谱系数，不把它当成真实 Wilson 积分的数值认证。
  \(n=448,s=22\) 时，删零模与有正则的归一对数迹分别约 \(0.661498,0.663130\)，
  极限为 \(\pi^2/15\)。另对一套和两套三色振子比较 (28) 的角平均。
  这些小计算未在十月实际裸提取上测得任何所需低温超额。

**尚缺的估计。** 在同一原历史上，尚未把 (32) 的平方根迹对数、(29) 的覆盖对数、
(17) 的恢复误差或 (12) 的同位带互信息密度推到各自阈值。
两种无质量对照表明，只用正核、平移、分离带和全局颜色单态条件不足以取得所需结论。
