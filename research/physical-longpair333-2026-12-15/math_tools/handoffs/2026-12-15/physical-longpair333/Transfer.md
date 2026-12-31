# 第三条无限轴附近，两条空间边同时任意放长

2026-12-31。条件推导，沿 [#277 A277.1–7](../physical-peakrelay277/README.md) 和 [#324 C3](../physical-contact324/Contact.md) 的同一条四维各向同性基本表示 \(SU(2)\) Wilson 原史。保留普通全尾 S1、真实时间键、正向面只计一次、概率 Haar、负向边取逆、完整 Gauss 迹、指定支撑相、通量、普通正核、真实平移及换轴、所有整数重数和按实际四体积乘同一密度的减法。每次先定有限物理几何、余量、整步与分母，原提取加细扩盒，得到同一相容实表后才改变长度和升层。任意大的长度均在该表上取。固定充分大 \(m\) 时可用于 A277.4 导出的末下穿峰，不用 \(T\) 与下文 \(R\) 的比例。

## 1　结论与分支

固定剩余一边为一，用同一物理层无量纲量
\[
 A(x,y)=P(\infty,x,y,1),\qquad Q(y)=P(\infty,\infty,y,1),\qquad
 p=P(\infty,\infty,\infty,1),\quad a=A(1,1),\quad b=Q(1).
\]
这里 \(A\) 表示压强。普通空间 \((x,y,1)\) 上，热指数为 \(\lambda_i(x,y)\)，从大到小逐份计重，\(\lambda_1=xy A(x,y)\)，真实归首能量 \(w_i=\lambda_1-\lambda_i\)。记
\[
 q(y)=y(Q(y)-p),\quad B_y(x)=xy[A(x,y)-Q(y)],\quad
 D_i^y(x)=xy Q(y)-\lambda_i(x,y)=w_i-B_y(x).
\]
假设
\[
       p\ge p_0>0,\qquad R\to\infty,\qquad
       0\le\delta=a-p\le R^{-1},\qquad L=\log R,\qquad U=R^{1/8}.
                                                               \tag{1}
\]
对所有充分晚的合格层，有同一组 \(K\in\mathbb N\)、\(c,C>0\)，与 \(R,x,y,h\) 无关，满足

* **两个空间长度可同时任意大。** 对所有 \(x\ge U,\ 1\le y\le x\)，
\[
  \boxed{\quad D_i^y(x),\ w_i(x,y)\ge cL
            \qquad (i>K\ \text{或三维真动量非零}),\qquad
           0\le B_y(x)\le C e^{-c Lx}.\quad}                 \tag{2}
\]
  这里所减去的 \(xyQ(y)\) 用实际的 \(y\)，不能在 \(x/y\) 无界时直接换成 \(pxy\)。
* **第二次放长的压强尾。** 对所有 \(x,y\ge1\)，有
\[
 \boxed{\begin{aligned}
   0\le Q(y)-p&\le C R^{-1}e^{-cL(y-1)},\\
   0\le A(x,y)-Q(y)&\le C R^{-1}e^{-cL(x-1)},\\
   0\le A(x,y)-p&\le C R^{-1}\big[e^{-cL(x-1)}+e^{-cL(y-1)}\big].
 \end{aligned}}                                                   \tag{3}
\]
  第一式在 \(y\) 很大时是同层到无限边的界。第二式的旁观边 \(y\) 无上限。证明只把固定紧旁观边的常数用在指定的有限菜单。
* **两条边增长时的谱。** 存在同层固定的 \(0=\rho_1\le\cdots\le\rho_K\)，对 \(x,y\ge U\)、\(1/2\le x/y\le2\)，有
\[
 \boxed{\quad
 |\min(pxy-\lambda_i(x,y),c_1L)-\min(xy\rho_i,c_1 L)|
             \le C e^{-c_2L\min(x,y)}\qquad(i\le K).
 \quad}                                                           \tag{4}
\]
  这里用同层的三向无限压强 \(p\)。由 (2)–(4)，对 \(t,x,y\ge U\) 三者之比在任一固定正紧段内，有
\[
  e^{-ptxy}[Z(t,x,y,1;\theta)-h]
       =\sum_{i\le K}e^{-txy\rho_i}
           +O(e^{-c' L\min(t,x,y)}).                              \tag{5}
\]
  \(\theta\) 是普通空间的任意时间缝。第 6 节也给超出固定比例的范围。

此处先证压强与普通谱。与 [Pressure477 (1)–(4)](../physical-propagate329/Pressure.md) 相比，(2)–(5) 要让一条旁观边也随层无界，归一斜率在换向时会变。单层起步只引用 [#319 D1](../physical-coldgap319/Audit.md)，未将 [#114](../physical-boundary114/README.md) 的小立方首值极限用于此处的正压强层。

对原全零堆积反设，若某个固定 \(m\) 和选定下穿列有 \(a-p\to0\)，取 \(R=1/(a-p)\)，精确零时可任取大 \(R\)。若只知 \(T(a-p)\le C_0\)，可取 \(R=T/(1+C_0)\)。非全接触列中 \(b-p\) 可以保持正下端，不能由 \(a-b\to0\) 代替 (1)。本页不宣称排除 A277.4。

## 2　热迹延长与正二差

用
\[
 F_y(t,x)=e^{-Q(y)txy}[Z(t,x,y,1)-h],\qquad
 H(t,x,y)=e^{-ptxy}[Z(t,x,y,1)-h].
\]
\(F_y\) 对 \(t,x\) 对称，\(H\) 对三边全对称。\(M_y(t,x)\) 为普通谱全部非平凡三整数的 \(e^{-tD_i^y(x)}\) 之和。由 [#85 P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，对 \(x\ge z\ge1,\ y\ge1\)，
\[
 xB_y(x)\le z B_y(z),\quad xq(x)\le z q(z),\quad
 B_y(1)\le y\delta,\qquad
 g(x,y):=xy[A(x,y)-p]=xq(y)+B_y(x)=yq(x)+B_x(y).
                                                                 \tag{6}
\]
因此 \(B_y(x)\le\delta y/x,\ q(x)\le\delta/x\)。以下所有上端保留扣平台的 \(h\)。

**延长引理。** 沿一轴热时 \(s\) 令 \(Z(s)=\sum e^{s\lambda_i}\)，归一系数 \(b_0\asymp V\ge1\)，其中 \(V\) 为另外两条非单位空间边的乘积，记 \(f(s)=e^{-b_0s}[Z(s)-h]\)。假设 \(\lambda_1\le b_0+D,\ D\ge0\)，在 \([s_0,s_0+c_0/V]\) 有 \(|f|\le P_0\)。则
\[
 \begin{split}
 \sum_{\lambda_i\ge b_0/2}e^{s_0(\lambda_i-b_0)}&\le C P_0,\\
 f(s)&=\sum_{\lambda_i\ge b_0/2}e^{s(\lambda_i-b_0)}
          +O(P_0 e^{-c V(s-s_0)})\qquad(s\ge s_0),\\
 |f(s)|&\le C P_0 e^{(s-s_0)D}\qquad(s\ge s_0).
 \end{split}                                                      \tag{7}
\]
这里及下文只在 \(D\le C V\) 使用。取 \(d\asymp 1/V\) 使三点在已知段内。正二差给第一式。删去高根后，在 \(s_*=s_0+d\) 用凸割线和中心正二差得余迹减 \(h\) 的值、一阶导和二阶正和分别至多 \(C P_0 e^{b_0 s_*}\) 乘 \(1,V,V^2\)。二阶和延长至 \(s\) 至多再乘 \(e^{b_0(s-s_*)/2}\)，积分两次、归一即得。短段直接用已知界和第一式。若取 \(s_0\ge1\)，还可令 \(d=s_0/(2r)\)，\(r\asymp s_0 V\) 为足够大的整数，按 [#325 Three (2)](../physical-twoarc325/Three.md) 得
\[
       \sum_{\mathbf k_i\ne0} e^{s_0(\lambda_i-b_0)}
                  \le C (1+s_0V)^4 P_0 .                          \tag{8}
\]
所有常数可依赖固定的 \(c_0>0\)。

两个起始界如下。其一，\(u\) 在任一固定正紧段，\(r,s\ge1\)，
\[
                  |Z(u,r,s,1)-h|\le C e^{Crs}.                    \tag{9}
\]
先沿 \(r\) 从一读起，\(s\) 在一附近用 A277.2 和时间二次积分给 \(C e^{Cr}\)。再沿 \(s\) 用 (7)，因为谱顶 \(\le C r\)，得 (9)。其二，\(z\) 在固定紧段 \([1,Z_0]\)，\(r\to\infty\)，\(r\delta\le C_0\)，有
\[
 \begin{gathered}
 |F_z(u,r)|\le C\quad(1\le u\le2),\qquad
 D_i^z(r)\ge c\log r\quad(i>K_0\ \text{或}\ \mathbf k_i\ne0),\\
 M_z(u,r)\le C e^{-c (u-1)\log r}
                    + C r^4 e^{-c r(u-1)}\qquad(u\ge1).
 \end{gathered}                                                     \tag{10}
\]
首式在空间 \((u,z,1)\) 沿 \(r\) 读，保留 \(\lambda_i\ge p_0/2\) 的有限份，因 \(rB_z(u)\le C_0 Z_0\)，余部积分后指数小。中式直接用 #319 D1 及 [#103 POWER](../../2026-12-14/physical-rigid103/POWER.md)，其两向斜率为 \(zQ(z)\ge p_0\)，短端一，\(rB_z(1)\le C_0 Z_0\)。D1 的 D4–D9 只用该斜率下端及固定紧盒常数，故对变化的 \(z\) 一致。扣 \(B_z(r)\le Z_0\delta/r\) 可缩小 \(c\)。最后一式用 (7) 的高根及 (8) 的低根延时。这里 \(K_0,c\) 可依赖 \(Z_0\)。

## 3　同时放长两条边的起步

先证当 \(U/16\le x\le U,\ 1\le y\le x\) 时
\[
      D_i^y(x)\ge c_0 L\quad(i>K\ \text{或}\ \mathbf k_i\ne0).
                                                                  \tag{11}
\]
取 (10) 在 \(Z_0=4\) 的 \(K_0\) 作 \(K\)。若 \(y\le4\)，结论已得。若 \(y>4\)，取 \(n=\lfloor y/2\rfloor,\ z=y/n\in[2,4]\)。在下面固定的读数 \(t_j=2j,\ j=1,\ldots,K+1\)，把 \(t_j\) 当旁观边。以 \(x\) 作热时、空间含 \(y\)，插入 \(1/n\) 周。由 [#308 Transfer (2)–(3)](../physical-rootmarks308/Transfer.md) 换成热时 \(z\)、空间含 \(nx\) 的逆元缝。于是
\[
  |F_{t_j}(x,y)- F_{t_j}(z,nx)|
       \le 2 M_{t_j}(x,y)+2 M_{t_j}(z,nx)\le C e^{-c L}.           \tag{12}
\]
第二项按 (10) 重取 \(Z_0=2(K+1)\)，因 \(nx\le U^2\)、\(z\ge2\)。第一项在 \(y\) 足够大用同式，\(4\le y\le C\) 用紧盒上 POWER 加 A277.2 的非平凡热和及统一正间隔，\(xB_{t_j}(y)\le Cx\delta\)。重取 (10) 只用其标记结论，没有扩大 \(K\)。

三长乘积相同，\(t_jxy\delta\le C U^2/R\)，(10) 与 (7) 给 \(F_{t_j}(z,nx)=O(1)\)。所以 (12) 改归一为
\[
                  F_y(t_j,x)=F_z(t_j,nx)+O(e^{-cL}).
\]
右侧从 (10) 的一时高根和及 (7) 延长，等于 \(\sum_{i\le K}e^{-t_jD_i^z(nx)}+O(e^{-cL})\)。左侧在 \(1\le t\le 2\) 也有常数上端。确实 \(F_t(y,x)\) 用 (10)、(7) 及 \(y B_t(x)\le C y\delta/x\)，再改归一只需 \(O(U^2/R)\)。故左侧可用 (7) 截去 \(\lambda_i<xyQ(y)/2\)，误差 \(O(e^{-cxy})\)。比较前 \(K+1\) 阶幂和，节点分别为高根的 \(e^{-2D_i^y(x)}\) 和右侧至多 \(K\) 个 \(e^{-2D_i^z(nx)}\)。幂和有界，Newton 恒等式给左侧第 \(K+1\) 初等对称函数至多 \(Ce^{-cL}\)。非负性与整数重数给 \(D_{K+1}^y(x)\ge c'L\)，低根自然满足。再用 POWER 和 \(B_y(x)\le\delta\) 给全部非平凡角色，得到 (11)。

起步只用了有限个固定短边作为新的旁观边，另一个方向在 \([2,4]\) 读出。若一直把两条原旁观边定为一，就没有式 (12) 的比较。

## 4　同层翻倍，不限制两边的比例

取 \(X=2^j U\)。已知 (11) 在 \(U/16\le x\le X,\ 1\le y\le x\) 成立，间隔记为 \(m_X\asymp L\)。在所有已经完成的步中另保留
\[
    0\le B_y(s)\le C e^{-c Ls}
       \qquad(U/2\le s\le X/2,\ 1\le y\le 2s).                    \tag{13}
\]
起始 \(X=U\) 时该条取空，以后端点均包括。常数在下文由 \(m_X\ge c_0L/2\) 统一确定。取 \(y=2s\)，由 (6)
\[
 B_{2s}(s)\ge 2s^2[Q(s)-Q(2s)]\ge\tfrac32 s q(s).
\]
故已完成段上 \(g(s,s)=s q(s)+B_s(s)\le C e^{-c Ls}\)。

### 4.1　先在比当前段短的两条边读初值

取 \(v=X^{1/3}\)，下文允许 \(v\) 在 \([X^{1/3},2X^{1/3}]\) 分别变化。对 \(1\le y\le2X\) 一致有
\[
     g(v,v)\le C/X,\qquad B_y(v)\le C/v .                           \tag{14}
\]
当 \(v<U/2\) 或 \(X=U\)，由 \(X\le U^3\)，直接用 (6) 的 \(2\delta,2X\delta/v\)。其余情形 \(v\le X/2\)，已完成段给第一项。若 \(y\ge v\)，
\[
 B_y(v)\le y q(v)+ B_v(y)
       \le 2X q(v)+(v/y)B_v(v)\le C/v.
\]
若 \(y<v\)，则 \(B_y(v)\le (y/v) B_y(y)\)，对 \(y\ge U/2\) 用 (13)，更小的 \(y\) 用 \(y B_y(y)\le y\delta\le1\)。

对 \(X/16\le r\le2X,\ 1\le y\le2X\)，在热时 \(v\) 有
\[
      |F_y(v,r)|\le e^{C X^{2/3}}.                                 \tag{15}
\]
先证 \(|F_y(v,v')|\le e^{C X^{2/3}}\) 于 \(v,v'\in[X^{1/3},2X^{1/3}]\)。若 \(y\le 2X^{1/3}\)，从紧热时一用 (9)，再用 (7) 延长，增长项 \(v B_y(v')\) 由 (14) 支付。若 \(y>2X^{1/3}\)，先在三边都属于该区间时用刚证的界。改成 \(H\) 至多多乘 \(e^{C X\delta}\) 这一粗估在极大 \(X\) 时不够，实际用
\[
     vv' q(y')\le C X^{-1} v v'/y'\le C\qquad
             (X^{1/3}\le y'\le2X^{1/3}),
\]
由 (14) 给出。现在沿第三边从区间左端延至 \(y\)。由单调性，
\(g(v,v')\le 4 g(\min(v,v'),\min(v,v'))\le C/X\)，因此按 (7) 只付常数。改归一回 \(F_y\) 只乘不超过一的因子。最后固定 \(v,y\)，把 \(v'\) 从区间左端延到 \(r\)，(14) 支付 \(r B_y(v)\le C X^{2/3}\)。得 (15)。

若在空间 \((r,y,1)\) 已知 \(D_i^y(r)\ge m\asymp L\) 于 \(i>K\) 或非平凡标记，令 \(t\asymp X\)。用 (7)–(8)、(15) 从 \(v=X^{1/3}\) 延时，得
\[
  \left|F_y(t,r)-\sum_{i\le K}e^{-tD_i^y(r)}\right|
       +M_y(t,r)\le C e^{-m t+C m X^{2/3}}.                        \tag{16}
\]
若尚无间隔，仍有 (7) 的高根公式，误差 \(O(e^{-cX^2})\) 和高根在 \(v\) 的和至多 \(e^{C X^{2/3}}\)。对于 \(t,r\) 在 \(X\) 的其它预定固定正倍段，上述推导相同。\(1\le y\le2X\) 在 (15)–(16) 可改任一固定倍上端，只改常数。

### 4.2　半周比较与整数计重

本小节固定 \(1\le y\le2X\)，假设
\[
 D_i^y(r)\ge m\quad(X/16\le r\le X,\ i>K\ \text{或}\ \mathbf k_i\ne0),
                  \qquad c_0L/4\le m\le C L.                      \tag{17}
\]
对任一 \(X\le S\le2X\) 和 \(A X^{-1/3}\le\epsilon\le1/2\)，证明
\[
 \begin{split}
 D_{K+1}^y(S)&\ge(1-\epsilon)m,\\
 |D_i^y(S)-2D_i^y(S/2)|&\le Ce^{-c\epsilon mX}
 \quad\text{若}\quad i\le K,\ 
       \min(D_i^y(S),2D_i^y(S/2))\le(1-\epsilon)m.
 \end{split}                                                       \tag{18}
\]
常数 \(A\) 仅需固定得充分大。证明沿 [Pressure477 §4](../physical-propagate329/Pressure.md)，这里只再核对变旁观边的费用。

置 \(N=\lfloor m X/8\rfloor,\ t=(N+j)/m,\ 0\le j\le4K\)。对 \(X/2\le r\le X\) 插入半周，把 \((t,r)\) 换为 \((r/2,2t)\)。按 (16) 去两道缝，再换回较长轴读时间，可得
\[
 \left|\sum_{i\le K}e^{-r D_i^y(t)}
            -\sum_{i\le K}e^{-r D_i^y(2t)/2}\right|
                    \le C e^{-mt+CmX^{2/3}} .                     \tag{19}
\]
这里 \(r,r/2,t,2t\) 都满足 (17)。两侧每个频率至多 \(C/X\)，因为 \(B_y(t),B_y(2t)\le C/X\)。后者在 \(y\le v\) 时由 \(tB_y(t)\le vB_y(v)\le C\) 成立，\(y>v\) 亦然。把 (19) 中的差乘 \(e^{-Cr/X}\)，在第一段取步 \(h_0=X/(16K)\)，\(l=\lceil(S-3X/4)/h_0\rceil\)，起点 \(r_0=S-lh_0\)。头 \(2K\) 个点全在已知段，底数属于 \([0,1]\)，对 \(z^l\) 作 Newton 插值，系数绝对和至多 \(\sum_{k<2K}2^k\binom l k\)，是固定常数。故 (19) 延至 \(r=S\)，重底数可先合并。

在 \(r=S\) 用已知空间 \(t,2t\) 撤去截断，再以 \(S/2\) 作已知空间、\(S\) 作未知空间，分别用 (16) 与 (7)。设
\[
  z_i=e^{-D_i^y(S)/m}\quad(\lambda_i(S,y)\ge S y Q(y)/2),\qquad
  p_i=e^{-2D_i^y(S/2)/m}\quad(i\le K).
\]
得
\[
  \left|\sum z_i^{N+j}-\sum p_i^{N+j}\right|\le C e^{-N+Cm X^{2/3}},
  \quad \sum z_i^{mv}\le e^{C X^{2/3}},\quad 0\le z_i,p_i\le2.      \tag{20}
\]
缺位补零。取区间 \([e^{-1+\epsilon/3},e^{-1+2\epsilon/3}]\) 内与全部 \(p_i\) 错开的闭段 \([q-2g,q+2g]\)，\(g\ge c_K\epsilon\)。用 \(z^N\prod_{i\le K}(z-p_i)^2\) 检验，知 \(z_i\ge e^{-1+\epsilon/3}\) 的每份距比较表至多 \(C e^{-c_K\epsilon N}\)。故 \((q-g,q+g)\) 两表均空。

若原表有 \(K+1\) 份大于 \(q\)，取这些及比较表的大点，在其不同位置用次数至多 \(2K\) 的 \(P\) 插值 \(z^{-N/2}\)。由导数差商界有 \(\|P\|_1\le C_K(1+N)^{2K}(q+g)^{-N/2}\)。式 (20) 检验 \(z^N P(z)^2\)，误差至多
\(C_K(1+N)^{4K}e^{-\epsilon N/3+CmX^{2/3}}\)。两表小点各自总量至多
\[
 C_K(1+N)^{4K} e^{CX^{2/3}}(q+g)^{-N}(q-g)^{N-mv}
           \le C e^{-c_K\epsilon N+C'm X^{2/3}}.
\]
增大 \(A\) 即皆指数小，正性迫使 \(K+1\le K+o(1)\)，矛盾。现在取两表全部大点，对 \(z^{(a'-N)/2}\) 取同样插值，\(a'=0,\ldots,K\)，误差仍为 \(O(e^{-c\epsilon N})\)。零次幂给大点重数总数相同。其余幂和用 Newton 公式得到首一多项式系数同阶接近。以一表各点为心取半径为系数误差的 \(1/K\) 次幂乘足够大常数的圆盘并，Rouché 在每个分支给相同重数，故排序根距离至多 \(Ce^{-c'\epsilon N}\)。取对数、恢复低切线外的根，即得 (18)。

特别以 \(\epsilon=1/2,i=1\) 使用 (18)，因 \(B_y(S)\le B_y(S/2)/2\)，有
\[
               B_y(S/2)\le Ce^{-c L X}.                            \tag{21}
\]

### 4.3　非平凡角色与改变方向时的斜率

取 \(\epsilon=A X^{-1/3}\)。若 \(D_i^y(S)\le(1-\epsilon)m\)，则在 \(X\le r\le S\) 用 [#85 R2](../../2026-12-12/physical-thermal85/ROOTS.md) 及 (18)，起点为 \(v=X^{1/3}\)，有
\[
  D_i^y(r)+B_y(v)
    \le \frac{r-v}{S/2-v}\,[D_i^y(S/2)+B_y(v)]
    \le (r/S)D_i^y(S)+C m X^{-1/3}.
\]
末步用 (14)，且 \(D_i^y(S)\ge -C/X\)。因此 \(D_i^y(r)\le D_i^y(S)+C_1m X^{-1/3}\)。任取有限平移群的非平凡角色，其最低偏差随 \(S\) 连续，缺位恒缺，见 #308 Transfer (6)。若从 \(X\) 至 \(2X\) 降穿
\((1-\epsilon)m-2K C_1 m X^{-1/3}\)，依次选首次达到
\((1-\epsilon)m-2j C_1m X^{-1/3},\ j=0,\ldots,K\) 的点。按 (18) 这些点都用前 \(K\) 个普通有序编号，其中两点必用同一编号，违反上一句。每个非零真整数都被某个有限群检出。故在 (17) 的条件下，\([X,2X]\) 内非平凡角色与第 \(K+1\) 份起的全部根均有 \(D_i^y(S)\ge m(1-C_2 X^{-1/3})\)。

核实 (17) 的启动。若 \(y\le X\)，则在 \(X/16\le r\le X\) 上，\(r\ge y\) 时直接用归纳。若 \(r<y\)，须将已知的 \(D_i^r(y)\) 换成 \(D_i^y(r)\)，损失至多 \(yq(r)\)。对全部 \(r\in[X/16,X],\ y\le2X\) 有
\[
                 y q(r)\le C X^{-1/3}.
\]
确实 \(X\le 8U\) 时用 \(32\delta\)，更大时用 (13) 在 \(X/16\) 处的 \(q\) 界和 (6)。所以只付 \(C X^{-1/3}\) 即有 (17)。先对所有 \(y\le X\) 延到 \([X,2X]\)。再对 \(X<y\le2X\)，(17) 中每个 \(r\) 都小于 \(y\)，刚才第一批已给 \(D_i^r(y)\)，同一换向费用即可启动第二次延长。

两次共用 (14)–(15)，不预用本步的 (21)。现由 (21) 更新 (13) 至 \(s\in[X/2,X]\)。新间隔可取 \(m_{2X}=m_X(1-C_3 X^{-1/3})\)。因为
\(\sum_{j\ge0}(2^j U)^{-1/3}=O(U^{-1/3})\)，总间隔始终至少 \(c_0L/2\)，用来定 (13) 的指数常数可在开始时固定。这样完成同层归纳，证明 (2)，且 (13) 成立至无穷。没有对个别物理层先做无穷多个原格操作。

## 5　反读短边，得到压强 (3)

先证同旁观边的两点谱比较。对 \(U\le r\le s\le C_* r,\ 1\le y\le C_* r\)，有
\[
 \min(D_i^y(r),D_i^y(s))\le c_* L
 \quad\Longrightarrow\quad
 |D_i^y(s)-(s/r)D_i^y(r)|\le C e^{-c Lr}\qquad(i\le K).             \tag{22}
\]
常数可依赖固定的 \(C_*\)。当 \(y>r\)，把 (2) 的 \(D_i^r(y)\) 换成 \(D_i^y(r)\) 的损失至多 \(yq(r)\le Ce^{-cLr}\)。并且 \(B_y(r)\le Ce^{-cLr}\)，后者在 \(y>2r\) 时先由单调改成 \(g(r,2r)/(2r^2)\) 的压强上端，再用 (13)。同理适用于所有固定倍的空间。对于 \(1\le j\le K\)，在热时 \(r\)、空间 \(js\) 插 \(1/j\) 周，等于热时 \(s\)、空间 \(jr\) 的逆元缝。去缝及换轴后用 (16) 截断，得
\[
    \left|\sum_{i\le K} e^{-jsD_i^y(r)}
              -\sum_{i\le K}e^{-jrD_i^y(s)}\right|
                     \le C e^{-c Lr}.
\]
两组节点有界，前 \(K\) 阶幂和给出按序计重的指数精度，如 (20) 后的根比较。若某一端在充分小的 \(c_*L\) 以下，节点的下端大过误差的平方根，取对数即得 (22)。

对 \(1\le t\le U/2,\ 1\le y\le 2t\)，选
\[
                    X=R/(4y),\quad S=jX,\quad 1\le j\le K+1 .
\]
此处 \(X\gg U\)。在 \(1\le v\le2\)，\(F_y(v,S)\) 有常数上端，因为先用 \(F_v(y,S)\)，按 (10) 的一时和与 (7)，\(yB_v(S)\le C y\delta/S\)，再换归一只付 \(e^{O(Sy\delta)}\)。从一用 (7) 和 (2) 截到前 \(K\) 份。令 \(p_i=e^{-tD_i^y(X)}\)，则
\[
             F_y(t,jX)=\sum_{i\le K}p_i^j
                      +O(e^{-cL(t-1)}).                           \tag{23}
\]
确实两端 \(D_i^y\) 若有一端在 (22) 的低窗内，误差至多 \(Ct e^{-c L X}\)，用 (13) 控制负偏差。若都在低窗外，两项分别付 \(e^{-c_* L t}\)。

另一方面，在空间 \((t,y,1)\) 从 (9) 的紧热时用 (7)，\(X\gg1\)，得
\[
  F_y(t,jX)=\sum z_i^j+O(e^{-cXty}),\qquad
  z_i=e^{-X D_i^y(t)}\quad(\lambda_i(t,y)\ge tyQ(y)/2).
\]
幂和有界。令 \(\eta=e^{-cL(t-1)}\)，\(E_j\) 为初等对称和。由 Newton，
\(|E_j(z)-E_j(p)|\le C\eta\)，特别 \(E_{K+1}(z)\le C\eta\)。对 \(z_1=e^{XB_y(t)}\ge1\)，记 \(z^-\) 为去首份后的节点，则
\[
 \sum_{j=0}^K(-1)^j E_j(z) z_1^{K-j}=(-1)^K E_K(z^-),\qquad
              z_1 E_K(z^-)\le E_{K+1}(z).
\]
故 \(\prod_{i\le K}|z_1-p_i|\le C\eta\)，
\(z_1\le e^{t B_y(X)}+C\eta^{1/K}\)。由 (13)，
\[
 B_y(t)\le C (y/R)e^{-cL(t-1)},\quad
     A(t,y)-Q(y)\le C R^{-1} e^{-cL(t-1)}.                         \tag{24}
\]
当 \(t\ge U/2,\ y\le2t\) 时直接用 (13)，缩小 \(c\) 吸收 \(1/R\)。取 \(y=2t\)，由 \(Q(t)-Q(2t)\ge\tfrac34[Q(t)-p]\) 得到 (3) 第一式。若 \(y>2t\)，单调性给
\[
        A(t,y)-Q(y)\le A(t,2t)-p
                 =[A(t,2t)-Q(2t)]+[Q(2t)-p],
\]
两项已知。亦可将 \(2t\) 换成更接近 \(t\) 的端点，常数相应变化。于是 (3) 证毕。

## 6　三条边共用同一组体积系数

写 \(d_i(x,y)=pxy-\lambda_i(x,y)\)。下文 \(\min(x,y)\ge U\)。先在正方形 \(f_i(s)=d_i(s,s)\) 上选系数。若 \(s\le t\le2s\)，先比较 \((s,s)\) 和 \((t,s)\)，再比较 \((t,s)\) 和 \((t,t)\)。每次在 (22) 两边同扣长度乘以 \(q(\text{旁观边})\)，余差不变，触发条件的改变由 (13) 的 \(q\) 界支付。因此有固定 \(\alpha>0\) 使
\[
 \min(f_i(s),f_i(t))\le 2\alpha L
   \quad\Longrightarrow\quad
 |f_i(t)-(t/s)^2 f_i(s)|\le C e^{-cLs}
                 \qquad(i\le K).                                  \tag{25}
\]
取 \(8\alpha<c_*\) 即可。\(f_i\) 在有限处连续，有限性不随长度改变，见 #85 R2。令
\[
 \sigma_i=\inf\{s\ge U:f_i(s)\ge\alpha L\},\qquad
                  \rho_i=\alpha L/\sigma_i^2
\]
空集按无穷处理。\(f_1\le0\)，故 \(\rho_1=0\)。\(\rho_i\) 非减。若 \(U\le s<\sigma_i\)，把 \(s\) 按至多二倍的步长延至 \(\sigma_i\)，只在末步用非二倍。\(\sigma_i=\infty\) 时一直按二倍。将 (25) 除以较长边的平方，求和并乘回 \(s^2\)，得
\[
             |f_i(s)-s^2\rho_i|\le C e^{-cLs}.
\]
无穷端只需 \(-Ce^{-cLs}\le f_i(s)<\alpha L\)。若 \(s>\sigma_i\) 又有 \(f_i(s)<\alpha L/2\)，从该点按二分回退至 \(\sigma_i\)，每步可用 (25)，误差和为 \(o(1)\)，与 \(f_i(\sigma_i)\ge\alpha L\) 矛盾。此论证包括 \(\sigma_i=U\)。

对 \(s=\min(x,y)\)，\(W=\max(x,y)\) 用 (22) 从 \((s,s)\) 沿一边逐倍至 \((W,s)\)。允许
\[
                      \log(W/s)\le c_3 Ls .                         \tag{26}
\]
此时 \(W q(s)\le C e^{-c Ls}\) 于 \(c_3\) 足够小成立，每一步从 \(D_i^s\) 换成 \(d_i\) 均保持触发余量。若 \(d_i(W,s)\le c_1L\)，从大端回退，每一步的读数至多 \(c_1L+o(1)\)。若 \(Ws\rho_i\le c_1L\)，从小端推进，每一步的预测读数也都不超过 \(c_1L\)。取 \(c_1<\alpha/4\)。前推累计误差上控为 \(C (W/s)e^{-c Ls}\)，回退后按比例推回的误差有同一上端。缩小一次 \(c_3\) 即得 (4)，并覆盖 (26)。

**热迹范围。** 对 \(U\le t,x,y\) 先取最大与最小之比有固定上端。\(G=\min(t,x,y)\)。在 (16) 使用 (2) 的间隔，减去 \(x q(y)\) 时由 (13) 对 \(t x q(y)\) 的控制只损失 \(O(e^{-cLG})\)。由 (4) 与 \(t\asymp G\) 即得 (5)。以下给出更宽的无缝范围。若
\[
                 \log\max(t,x,y)\le c_4 L\min(t,x,y),              \tag{27}
\]
则用无缝换轴，先按 \(u\le v\le w\) 排列三个长度，取 \(w\) 作热时。若 \(u\) 与 \(v\) 相差很大，(16) 的高根初始时间取 \(v^{1/3}\)，空间为 \((v,u,1)\)，不要求 \(u\ge v^{1/3}\)。(15) 在该方向无条件成立。故 (16) 直接延长至 \(w\ge v\)，主误差至多 \(C e^{-c L w}\)，低根积分另有 \(O(e^{-c u v w})\)。转到 \(p\) 归一及代入 (4) 的费用至多 \(C w v e^{-c'Lu}\)，取 \(c_4\) 足够小即得 (5) 无缝版。对这个最大热时的任意时间缝直接用 (8) 与间隔。未把一个方向的时间缝换成另一方向的无缝。

## 7　精确接触与适用边界

若同一合格晚层 \(a=p>0\)，则 (6) 给 \(A(x,y)=Q(y)=p\) 于 \(x,y\ge1\)。可以对同一层每个充分大 \(U\) 取 \(R=U^8\)，(2) 至少给 \(c\log x\) 的间隔，\(x\ge y\ge1\) 时可直接取 \(U=x\)。若 \(\delta>0\)，固定层间隔冻结在 \(c\log(1/\delta)\)，不能按 \(x\) 无限增加。压强 (3) 仍在该层任意远处有效。

若 \(a-p\to0\)，在任何固定 \(x,y>1\) 有 \(A(x,y)-p=o(a-p)\)，且 \(Q(y)-p=o(a-p)\)，沿正差部分理解。这与 #324 C3–4 的有限根层次相容，但 (2)–(5) 还控制两个长空间同时放大后的真实谱。固定形状层极限中由 [Stratum483](Stratum.md) 得到的谱因子没有给出此处的同层无界区间。反向也不能仅由 (2)–(5) 推出 \(b-p\) 必小。即使得到某些空间上所有非平凡角色有正下界，\(K\) 份以内的三维全零根和短边压强本身仍须另查。本稿没有作指定相正隙、单尺度 32 或真实 Wilson 全尾的推断。
