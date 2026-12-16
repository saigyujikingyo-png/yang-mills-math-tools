# 第 115 轮　首指数窗的全部二阶质量与三向无限压强

沿用[第 107 轮 (3)–(6)](../../2026-12-14/physical-mark107/README.md)、[第 108 轮 W17–W20](../../2026-12-14/physical-winding108/SIX.md)及[原相接口](../../2026-12-14/physical-roofaudit100/BRIDGE.md)。在原 Wilson 历史逐个固定有限物理前缀与精度，依原次序加细、扩盒。保留同一实表、全部 Gauss 谱、中心、平移标记、重数与共同四体积减法。以下移动形状只在已形成的实表上使用。全篇反设
\[
                 X_nJ_n=O(1),\qquad b_n\to0,\qquad \text{无严格初值}.
\]
以 \(u_n=2^n u_0\) 作单位，\(\mathcal P_n(\ell)=u_n^4P(u_n\ell)\)。记
\[
\begin{aligned}
 p_n^{(t)}&=\mathcal P_n(\infty,\infty,\infty,t),\quad p_n=p_n^{(1)},\quad
 q_n=\mathcal P_n(\infty,\infty,1,1),\quad b_n=\mathcal P_n(\infty,1,1,1),\\
 a_n(S)&=\operatorname{vol}(S)\mathcal P_n(\infty,S),\quad
 \lambda_{ni}(S)=a_n(S)-w_{ni}(S),\quad 0=w_{n1}\le w_{n2}\le\cdots,\\
 Z_n(T;S)&=\sum_i e^{T\lambda_{ni}(S)}=e^{T a_n(S)}K_n(T;S).
\end{aligned}
\]
省略空间时用 \(S_*=(4,8,32)\)，
\[
 X_n=K_n(1)^2/K_n(2),\quad
 J_n=\log\frac{\sqrt{K_n(1)K_n(32)}}{K_n(33/2)},\quad
 h_n=K_n(1)[K_n(1)/K_n(32)]^{1/31}=X_n+O(1)\to\infty .
\]
沿带标记剩余聚点 \(G=\lim_n(Z_n-h_n)\) 使用
\[
 A_G(S)=\lim_{T\to\infty}G(T;S)/T^2,\quad
 B_G(y,z)=\lim_{x\to\infty}A_G(x,y,z)/x^2,\quad
 C_G(t)=\lim_{z\to\infty}B_G(t,z)/z^2.
\]
原迹二阶谱的零点质量是 \(2A_G\)。[第 114 轮 E1](../physical-energy114/README.md)消去的是另一张质量平方测度中的零原子。

## 结论与适用范围

* **首指数窗。** 沿任一实现 \(G\) 的子列和任一正紧空间盒 \(I\)，
  \[
   \boxed{\quad
    \lim_{M\to\infty}\limsup_n\sup_{S\in I}
     \left|\tfrac12\sum_{|\lambda_{ni}(S)|\le M a_n(S)}
                 \lambda_{ni}(S)^2-A_G(S)\right|=0 .
   \quad}                                                        \tag{P1}
  \]
  同时 \(G\mapsto A_G\) 在紧盒上一致连续，见 §1。此处不要求 \(X_n b_n^2\) 有上界。第 114 轮的真实长轴谱隙用于这一步。
* **三向无限压强。** 对任一趋于无穷、满足左侧条件的层列，
  \[
   \boxed{\qquad X_n q_n^6=O(\log^2(2X_n))
                  \quad\Longrightarrow\quad
                  \liminf_n X_n p_n^2>0 .\qquad}                   \tag{P2}
  \]
  等价地，若沿一列 \(X_n p_n^2\to0\)，则同列 \(X_n q_n^6/\log^2(2X_n)\to\infty\)。因 \(q_n\le b_n\)，只读 \(b_n\) 的同一上端也足够。[第 108 轮 (89)](../../2026-12-14/physical-cusp108/QUADRATIC.md) 的乘积下端仍容许 \(\sqrt{X_n}\,q_n^3\asymp\log X_n,\ \sqrt{X_n}\,p_n\to0\)。§§2–4 通过移动长方体及二阶差消去这一段。P2 用 W17，无需第 114 轮。
* **压强的形状。** 在 P2 左侧且 \(\sqrt{h_n}p_n=O(1)\) 的同一子列上，取 \(G\) 和
  \(d(t)=\lim_n\sqrt{h_n}\,t p_n^{(t)}\) 的共同极限。令 \(v(t)=\sqrt{2C_G(t)}\)。对任意 \(1<\tau<t<t'\)，有
  \[
  \begin{aligned}
   |v(t)-v(t')|&\le
        \frac{t'-t}{t'+t-2\tau}\sqrt{4d(\tau)^2+[v(t)+v(t')]^2},\\
   d(\tau)^2&\ge (t-\tau)^2\,v'(t)^2-v(t)^2 .                    \tag{P3}
  \end{aligned}
  \]
  两式亦可取 \(\tau=1\)，使用同列提取的 \(d(1)\)，见 §4。§5 在全部固定倍长上给出另一条积分型限制。如果 P2 左侧及 \(\sqrt{h_n}p_n=O(1)\) 在全尾成立，写
  \[
       K=\limsup_n\sup_{1\le u\le2}\sqrt{h_n}\,u^4 p_n^{(u)}.
  \]
  则每个共同极限在全部 \(t>0\) 满足
  \[
     \boxed{\quad 2C_G(t)\le 4K\,d(t)t^{-3},\qquad
        K^2\ge \tfrac12\sup_G\sup_{1\le t\le2}t^6 C_G(t).\quad}    \tag{P4}
  \]
  这里连续倍长的上确界不能直接换成二进端点。只读二进层时，§6.4 的 P38–P39 给出
  \(\limsup_n X_n p_n^2\ge(6/19)\sup_G C_G(1)\)，并保留所有相邻层的带权版本。§6 另给出 \(h_n b_n^2=O(1)\) 时的固定形状概率律与两侧比例。

* **取等例。** §7 的 P40 在三向无限后的两方向正谱上达到 P4 的常数。完全单调性用 17 个子区间的整数证书及解析尾界证明。它不具备原 Wilson 历史和真实缝。

这些都是在所引纸面输入下的必要条件。未证明原运行满足费用或压强上端，未排除 \(h_n b_n^2=O(1)\) 的整支，也未得到指定相的共同正隙。

## 1　两次旁观边取限后回到原空间

### 1.1　从第 114 轮取得的两个余项

以下省略 \(G\) 的下标。由[长轴 (10)、(13)](../../2026-12-14/physical-cusp108/README.md)、[单长轴 C15、C21、C25](../physical-cusp114/README.md)和[双长轴 V17](../physical-cone114/README.md)，
\[
\begin{split}
 0\le A(t,y,z)-t^2B(y,z)&=O_{G,y,z}(e^{-\eta t}),\\
 0\le B(t,z)-t^2C(z)&=O_{G,z}(t^{-7/2-\delta})
                         \qquad(t\to\infty) .                    \tag{P5}
\end{split}
\]
其中 \(\eta,\delta>0\) 可依赖固定参数。首行的非零纵标记可用任意小于最低能量极限 \(\gamma(y,z)\) 的正数，再与非零旁观标记下端取小。也可直接用 C21 的 \(\eta\)。第二行只需 \(o(t^{-2})\)，[第 108 轮 (6)](../../2026-12-14/physical-cusp108/README.md) 已足够。两行都在固定聚点上使用。

若 \(G_j\to G\)，按 W19–W20 的证明可再提取使 \(A_{G_j}\to A_*\) 于紧盒，且 \(B_*=B_G\)，
\[
   D=A_G-A_*\ge0,\qquad D(rt,y,z)\ge r^{-2}D(t,y,z)\quad(r\ge1).
\]
因 \(A_{G_j}(t,y,z)\ge t^2B_{G_j}(y,z)\)，故 \(D(rt,y,z)\le O(e^{-\eta rt})\)，令 \(r\to\infty\) 得 \(D=0\)。于是 \(A_G\) 随聚点连续，紧聚点族上即一致连续。没有把 \(\gamma\) 直接用于原物理层的全零标记根。

### 1.2　首指数尺度内的部分

取任意 \(S_n\to S>0\)，以 \(b_*=a_n(S_n)>0\) 为本段窗单位，\(b_*\to0\)。只在坐标逐个不小于一的有理倍率 \(\rho\) 上使用 \(R_n=\rho S_n\) 和 \(R=\rho S\)，各坐标分别相乘。于是 \(a_n(R_n)\le(\prod_i\rho_i)b_*\)。沿任意进一步子列作可数共同提取，令
\[
 A_*(R)=\lim_{M\to\infty}\lim_n
  \tfrac12\sum_{|\lambda_{ni}(R_n)|\le M b_*}\lambda_{ni}(R_n)^2
      \quad(M\text{ 取正整数}),\qquad D=A-A_* .
\]
由[第 111 轮 N3–N9](../physical-noatom111/README.md)和[移动起点复核](../physical-atomaudit111/README.md)，以下三条同时成立。

1. \(0\le A_*\le A\)，且 \(A_*\) 在所取倍率上逐轴凸。确实，对每个固定 \(s>0\)，
   \[
    \frac{b_*^2}{s^2}[Z_n(s/b_*;R_n)-h_n]
       \longrightarrow \int f(sv)\,d\nu_R(v),\quad
       f(v)=\int_0^1(1-u)e^{uv}du .
   \]
   其中 \(\nu_R\) 是 \(\sum_i\lambda_i^2 e^{\lambda_i}\delta_{\lambda_i/b_*}\) 的紧化极限去掉 \(-\infty\) 后的部分，质量 \(2A_*(R)\)。在固定窗端取整数内外夹逼再放开窗即可，不要求每个整数都是连续点。此式来自 N4，左侧逐轴凸，先取层极限再送 \(s\downarrow0\) 即得凸性。固定窄窗的二阶测度收敛给 \(A_*\le A\)。
2. 将任一坐标 \(x\) 乘整数 \(m\ge1\)，有
   \(A_*(x,y,z)\ge m^{-2} A_*(mx,y,z)\)。这一步只需 N3 的终端缝亏量和上式，窗仍用起点的 \(b_*\)。
3. 若 \(x>S_1\)，令 \(r>1\) 为有理数，\(R_r=(rx-S_1)/(x-S_1)\)，则
   \[
               D(x,y,z)\le R_r^2 D(rx,y,z).                       \tag{P6}
   \]
   在 [R2](../../2026-12-12/physical-thermal85/ROOTS.md) 用左端 \(S_{n,1}\)。各修正均为 \(O_{r,R}(b_*)\)。在 \(M b_*<|\lambda_i|\le\epsilon\) 上先把修正除以 \(|\lambda_i|\)，像窗下端为 \((M/R_r-O(1))b_*\)，上端可取 \(2R_r\epsilon\)。先取层极限，再缩外端、放开内端，得到 P6。各坐标可置换。

先取三个倍率均严格大于一。固定 \(x,y,z\)，对 \(A_*(x,y,z)\) 用第 2 条放大 \(y,z\) 为 \(m y,m z\)。对新形状用 P6 将 \(x\) 放到 \(r x\)，再用 \(D\le A\)。除以 \(m^4\)，由 W20 送 \(m\to\infty\)，得到
\[
 A_*(x,y,z)\ge y^2 z^2[C(x)-R_r^2 C(rx)].
\]
由 W17 送 \(r\to\infty\)，故 \(A_*\ge y^2 z^2 C(x)\)，并有两个置换式。

再对 \(D(x,my,z)\) 用 P6。这次在另一端保留刚证的 \(A_*(rx,my,z)\ge (rx)^2 (my)^2 C(z)\)。于是
\[
 0\le\limsup_{m\to\infty}\frac{D(x,my,z)}{(my)^2}
       \le R_r^2[B(rx,z)-(rx)^2 C(z)] .
\]
由 P5 第二行送 \(r\to\infty\)，右端为零。第 2 条随即给 \(A_*(x,y,z)\ge y^2 B(x,z)\)，置换后也有 \(A_*(x,y,z)\ge x^2 B(y,z)\)。最后一次用 P6 和 P5 首行，
\[
       D(x,y,z)\le R_r^2[A(rx,y,z)-(rx)^2B(y,z)]\to0 .
\]
这最后一次取限需要强于 \(O(r^{-2})\) 的余项。只保留第 108 轮的非严格幂次会在这里停住。

在某个倍率恰为一时，以 \(1+\epsilon\) 在 \(1,2\) 间的凸插值给
 \(A_*(1+\epsilon)\le(1-\epsilon)A_*(1)+\epsilon A_*(2)\)，这里仅标倍率。由内部等号、\(A\) 连续及 \(A_*\le A\)，令有理 \(\epsilon\downarrow0\)，即有端点等号。逐轴补回三张边界，得到 \(A_*(S)=A(S)\)。

若 P1 失败，可取 \(M_j\to\infty\) 及反例 \(n_j,S_j\)，并令 \(M_j\sup_I a_{n_j}\to0\)。上偏差由固定小窗收敛排除，下偏差使每个固定整数窗都少掉同一正量，违背上述结论。由同一夹逼，任意 \(M_n\to\infty\) 且 \(M_n\sup_I a_n\to0\) 时也有 P1 的一致收敛。沿全尾还得到
\[
 \lim_{\epsilon\downarrow0}\lim_{M\to\infty}\limsup_n
   \sup_{S\in I}\sum_{M a_n(S)<|\lambda_i|\le\epsilon}\lambda_i^2=0 .
                                                                    \tag{P7}
\]
反之可取两端同时内缩的反例，再提取一个共同聚点即得矛盾。

## 2　把三长轴的曲率送到热秩尺度

本节至 §4 独立于 §1。固定满足
\[
      \sqrt{h_n}\,p_n=O(1),\qquad
      \sqrt{h_n}\,q_n^3=O(\log h_n)                                \tag{P8}
\]
的任一层列，提取 \(G\)。以下省略层号，设 \(L\) 为不超过 \(h^{1/6}\) 的最大二进幂，
\[
 \alpha=\sqrt h/L^3\in[1,8),\quad Q=qL,\quad
 R_j=2^j L,\quad v_j=8^j,\quad s_j=R_j^3/\sqrt h=v_j/\alpha .
\]
可再设 \(\alpha\to\alpha_*\in[1,8]\)，并分 \(Q=O(1)\) 或 \(Q\to\infty\)。P8 给 \(pL^3=O(1)\) 和 \(Q^3=O(\log h)\)。对每个固定 \(t>1\)，定义
\[
 \begin{split}
 Z_t(R)&= Z_n(t;R,R,R),\qquad N=441/8,\\
 D_j(t)&=\frac{Z_t(2R_j)-9Z_t(R_j)+8Z_t(R_j/2)}{N R_j^6},\\
 F_n(s,t)&=h^{-1} Z_n(s\alpha L;t,L,L).
 \end{split}
\]
本节目标是
\[
       \boxed{\qquad
        \lim_{J\to-\infty}\limsup_n |D_J(t)-C_G(t)|=0 .
       \qquad}                                                    \tag{P9}
\]
这里 \(J\) 是立方边的整数档号。即使 \(qL\) 无界，仍先固定 \(J\) 取层极限。

### 2.1　原有的小体积段

在 \(P_R=pR^3+qR\le1\) 时，[第 108 轮 (90)–(96)](../../2026-12-14/physical-cusp108/QUADRATIC.md) 给
\[
    |D_j(t)|\le C_t,\qquad
    |D_{j+1}(t)-D_j(t)|\le C_t[P_{R_j}^{1/4}+R_j^{-1/4}]
                            \quad(R_j\ge1).                      \tag{P10}
\]
核对短边由 2 换为 \(t>1\) 的细节。[分解 (53)](../../2026-12-14/physical-cusp108/BOOTSTRAP.md) 中首指数的上端只多固定因子 \(t\)。在 (94) 以 1 为左端，从 \(t\) 改到 \(rt\)，倍率 \((rt-1)/(t-1)\le c_t r\)。把该式新中心时间 \(R/(8r)\) 改为 \(R/(D r)\)，其中 \(D\ge8\) 是充分大的固定八进幂。原式的正根比较成为 \(v/(C_t r^2)\le v^*\le v\) 于 \(v>K_t r^2\Delta_R\)，直接由 R2 的两向界及 \(R a_n(rt,R,R)\le C_t r\Delta_R\) 得出。换层后同体积边 \(R/(D^{1/3}r^{4/3})\) 仍为二进数，\(p'S_0^3+q'S_0\) 的上端只减小。(95) 中 \(r^{-8}\) 和误差的幂不变，三份中间时间同乘固定数。因此 (96) 的求和仍成立。固定小 \(R\) 用紧盒界。

固定大二进起点，先在起点取层极限，再用 W20 及其同时伸长版送起点到无穷。由 P10 的几何求和，当 \(R_j\to\infty\) 且 \(P_{R_j}\le1\) 时，
\[
    \limsup_n |D_j(t)-C_G(t)|\le C_t\limsup_n P_{R_j}^{1/4}.
                                                                    \tag{P11}
\]
这已处理 \(Q=O(1)\) 下的 P9。任一固定正或负档上，在 \(Q=O(1)\) 时 \(Z_t(R_j)=O_{t,j}(h)\)，由固定起点向上使用[(55)](../../2026-12-14/physical-cusp108/BOOTSTRAP.md)，指数费用之和为 \(O_{t,j}(1)\)。

### 2.2　长宽比增长时保留两份缝

以下用 \(S\) 表示两根可比长边的量级。若 \(V,W\asymp S,\ U\le C_0 S\)，且 \(U\) 充分大，把 \(V\) 减半、\(U\) 加倍的同体积换轴满足
\[
\begin{split}
 &|Z_n(U;t,V,W)- Z_n(2U;t,V/2,W)|\\
 &\qquad\le C (S^2/U)^{9/4}
            \exp\{C[p S^3+q S^2/U+b/U]\}.                        \tag{P12}
\end{split}
\]
常数可依赖 \(t,C_0\) 和上述可比常数。这里没有要求指数有界。给出从[第 108 轮 (57)–(58)](../../2026-12-14/physical-cusp108/BOOTSTRAP.md)及[(93)–(95)](../../2026-12-14/physical-cusp108/QUADRATIC.md)恢复指数的步骤。

* 按[真实半缝](../../2026-12-13/physical-shear86/SEAM.md)，第一份费用至多为两倍 \(M_n(U;t,V,W)\)，\(M_n\) 计全部三维非零标记的原热权。沿 (58) 同步缩短两边至 \(S/\sqrt U\) 的固定倍，时间降至至少一。取 \(A_0\le U/4^m<4A_0\)，固定 \(A_0\) 足够大以保短端至少一。第 \(k\) 轮的短端上端 \(C2^k(q+b4^k/S^2)\)，乘当轮时间后总费用的对数至多 \(C(qU+bU^{3/2}/S^2)\)。恢复原首因子另付 \(C U(pS^2+q+b/S^2)\)。末空间按 (57) 用参数 \(S^2/U\)，给 \(C(S^2/U)^{9/4}\exp(CqS^2/U)\)。其中两处含 \(b\) 的有界项吸入常数即可。短边 \(t\) 固定，在 (57) 的递推用 \(a_n(v,w,t)\le 2t(wq+b/w)\) 于 \(1\le v\le2\)。[带标记比较 (5)](../../2026-12-14/physical-mark107/README.md) 保留所需标记。
* 第二份费用的时间是 \(V/2\)，空间是 \((t,2U,W)\)。若 \(2U\ge V/2\)，三边可比。否则以 \(U\) 为短端把 \(2U\) 配到 \(V\)，倍率 \((V-U)/U\)。归零能量的下端为 \(U w_i(V)/(V-U)-B(U)\)，其中 \(B(U)\le C(W/U)(q+b/W^2)\)。新时间至少 \(U/2\)，原首指数与短端合计
  \[
   (V/2)[a_n(t,2U,W)+B(U)]
                 \le C[p S^3+qS^2/U+b/U].
  \]
  用第一项的热权上端于 \(U/2,V,W\) 即得 P12。这里仅用 (53)、[逐轴压强](../../2026-12-12/physical-thermal85/PRESSURE.md)及两向配对，未在原物理层调用极限光锥。

### 2.3　曲率比较所用的长方体

以下设 \(Q\to\infty\)。取固定 \(0<\delta<1/4\)，令 \(j_0\) 使 \(R_{j_0}\) 是不超过 \(\delta/q\) 的最大二进幂。因此
\[
        R_{j_0}\to\infty,\qquad
        (\delta/(2Q))^3<v_{j_0}\le(\delta/Q)^3 .
\]
每个固定 \(i\le0\)，由 P11 得
 \(\limsup_n |D_{j_0+i}(t)-C_G(t)|\le C_t\delta^{1/4}\)。
先固定有限个短边 \(t>1\)、整数 \(k\ge1\) 和最高档 \(J_1\)，可任取这些参数。对 \(j_0\le j\le J_1\)，取二进幂 \(m_j\) 和公共空间边 \(S_j\) 使
\[
    \tfrac14 cQ\sqrt{v_j}<m_j^2\le cQ\sqrt{v_j},\qquad S_j=m_j L ,
                                                                    \tag{P13}
\]
其中 \(c>0\) 充分小且固定。允许 \(m_j<1\)。对所有 \(|\ell-j|\le k+2\)，从 \((U_\ell;t,S_j,S_j)\) 出发，
\[
     U_\ell=\frac{R_\ell^3}{S_j^2}=\frac{s_\ell\alpha L}{m_j^2}.
\]
有 \(S_j/R_\ell\gtrsim_{k,c}\sqrt Q\,v_j^{-1/12}\to\infty\) 一致成立。交替将两根空间边减半至 \(R_\ell\)，时间始终不长于当前最长边，各步适用 P12。起点给出各步的共同上端
\[
\begin{split}
 U_\ell&\gtrsim_{\delta,k,c} L Q^{-5/2}\to\infty,\qquad
 S_j^2/U_\ell\le 8^{k+2}c^2 LQ^2,\\
 qS_j^2/U_\ell&\le 8^{k+2} c^2 Q^3,\qquad
 pS_j^3=O_{c,J_1}(Q^{3/2})=o(\log h).
\end{split}
\]
中间两边的可比因子固定，取 \(c\) 使 P12 的 \(q\) 项乘上其常数后至多 \((\log h)/16\)。这是使用 \(Q^3=O(\log h)\) 的地方。每次的多项式因子为 \(h^{3/8+o(1)}\) 的上端，至多 \(O_{\delta,k,c,J_1}(1+\log Q)\) 步，而 \(R_\ell^6\gtrsim_{\delta,k}h/Q^6\)。故在这些档上，一致有
\[
     R_\ell^{-6}|Z_n(U_\ell;t,S_j,S_j)-Z_t(R_\ell)|
                            =O(h^{-1/3}).                          \tag{P14}
\]
同一 \(j\) 的全部 \(\ell\) 用同一个空间。若 \(c\) 因后文的 \(k,t'\) 取小，不会改变左侧所比较的立方读数。

### 2.4　逐档损失在另一根短边上望远镜相消

对固定 \(j\)，写 \(\xi_i=\alpha L\,\lambda_{ni}(t,S_j,S_j)/m_j^2\)，定义
\[
\begin{split}
 K_2(v)&=\frac{e^{8v}-9e^v+8e^{v/8}}{N v^2}
          =\frac1N\int_{1/8}^8 e^{uv}k_0(u)\,du,\qquad K_2(0)=1/2,\\
 D^{[j]}_\ell(t)&=h^{-1}\sum_i \xi_i^2 K_2(s_\ell \xi_i).
\end{split}
\]
这里 \(k_0=8(u-1/8)\) 于左半段 \([1/8,1]\)，在 \([1,8]\) 为 \(8-u\)。所以 \(K_2\) 正且非减。P14 给
\[
                D^{[j]}_\ell(t)=D_\ell(t)+O(h^{-1/3})
                              \quad(|\ell-j|\le k+1).             \tag{P15}
\]
把 (53) 的第一根短边留在 \(t\ge1\) 重新逐轴放开，得到
 \(\mathcal P_n(\infty,t,S,S)\le p_n^{(t)}+2q/S^2+b/S^4\)。
这里两项误差分别在 \(\mathcal P_n(\infty,\infty,1,t)\le q\) 和 \(\mathcal P_n(\infty,1,1,t)\le b\) 处使用单调性。再用 P13，
\[
 \xi_i\le \sqrt h\,t p_n^{(t)}
     + C_t(\alpha L/m_j^2)(2q+b/S_j^2)
     \le C v_j^{-1/2}.                                            \tag{P16}
\]
这里 \(p_n^{(t)}\le p\)，\(v_j\) 有固定上端，而 \(L b/(m_j^2S_j^2)=O(b/(LQ^2 v_j))\)。由 \(K_2(8v)\le e^{56v_+}K_2(v)\)，
\[
    D_{j+1}(t)\le e^{C\sqrt{v_j}}D_j(t)+O(h^{-1/3}).
\]
从 \(j_0\) 相加给出直到固定最高档的一致上端和 P9 的上偏差控制。具体地，对 \(J\le0\)，先送 \(n\to\infty\) 后
 \(\limsup_n D_J(t)\le e^{C\sqrt{v_J}}[C_G(t)+C_t\delta^{1/4}]\)。
常数 \(C\) 可固定于 \(J_1=0\)，独立于 \(\delta,J\)。最低档附近的 \(b\) 项只需相应增加层号门槛。

为控制下偏差，固定 \(t'>t>1\)，取 \(\tau=1,\ r=(t'-1)/(t-1)\)，\(k=\lceil\log_8(2r)\rceil\)。取 \(J_1=0\)，P13 的 \(c\) 同时适用于 \(t,t'\) 和这个 \(k\)。同序号的 \(\xi_i'\) 读取短边 \(t'\)。由[第 111 轮 N19–N20](../physical-noatom111/PRESSURE.md)中 R2 的代数部分，令 \(W=S_j^2\mathcal P_n(\infty,\infty,S_j,S_j)\)，则
\[
 \begin{split}
  \beta(u)&=\alpha L[m_j^{-2}a_n(\tau,S_j,S_j)
                               +m_j^{-2}(u-\tau)W],\\
   r^{-1}[\beta(t)-\xi_i]&\le\beta(t')-\xi'_i\le r[\beta(t)-\xi_i].
 \end{split}                                                      \tag{P17}
\]
逐轴压强给 \(W\le p+q\)，先放一根 \(S_j\)，再用 \(S_j^2p_n^{(S_j)}\le p\)。因此两个 \(\beta\) 均为 \(O(v_j^{-1/2})\)。若 \(\xi_i<-K_0 v_j^{-1/2}\)，\(K_0\) 为充分大的固定数，则
\[
             0<|\xi_i|/(2r)\le-\xi_i'\le 2r|\xi_i|.
\]
该项的核损失不超过
\[
      K_2(s_{j-k}\xi_i')-K_2(s_{j+k+1}\xi_i').
\]
其余负根的损失至多 \(C\sqrt{v_j}K_2(s_j\xi_i)\)，正根没有正损失。把配对端扩到全部编号时须补回正根的负差，由 P16 在 \(t'\) 的上端，这笔费用至多为 \(C\sqrt{v_j}D^{[j]}_{j-k}(t')\)。合并 P15 和一致上端得
\[
 D_j(t)-D_{j+1}(t)
    \le 4r^2[D_{j-k}(t')-D_{j+k+1}(t')]
         + C_{t,t',c}\sqrt{v_j}+O(h^{-1/3}).                     \tag{P18}
\]
这里的大括号在每一档内用同空间的两份差比较，再由 P15 换回立方。若把每一档的第二项直接丢掉，总费用会多一个发散的档数。

从 \(j_0\) 到 \(J-1\) 相加，正边界最多 \(2k+1\) 项，初始档 \(j_0-k,\ldots,j_0+k\) 在送 \(n\to\infty\) 后可用 P11 的 \(C_G(t')+C_{t',k}\delta^{1/4}\) 上端，先要求 \(2^k\delta\) 充分小。末端由 P15 下界为 \(-O(h^{-1/3})\)。总步数 \(O_\delta(1+\log Q)\)。依次送层号到无穷、\(\delta\downarrow0\)、\(J\to-\infty\)，得到
\[
   \liminf_{J\to-\infty}\liminf_n D_J(t)
       \ge C_G(t)-4r^2(2k+1) C_G(t').
\]
最后固定 \(t\) 令 \(t'\to\infty\)，W17 使末项趋零，P9 得证。这些极限中 \(c\) 只需在固定 \(t,t'\) 后选择一次。

## 3　从移动立方读出一族中心概率律

按[逐轴压强 P3](../../2026-12-12/physical-thermal85/PRESSURE.md)，\(d_n(t)=\sqrt h\,t p_n^{(t)}\) 非负、凸且 \(t d_n(t)\) 非增。凸性也可由该页 R1 的 \(B\) 放开其余两边得到。P8 下可提取 \(d_n(1)\to d(1)\) 及 \(d_n\to d\) 于 \(1<t<\infty\) 的各紧段。暂不要求 \(d(1+)=d(1)\)。

### 3.1　两变元极限和二阶矩

先证明 \(F_n\) 在 \(s>0,t>1\) 局部一致有界。对每个固定短边及任意固定最高档 \(J_1\)，有
\[
       |Z_t(R_j)-h|\le C_{t,J_1} R_j^6
                   \qquad(1\le R_j\le 2^{J_1} L).                 \tag{P19}
\]
当 \(Q\to\infty\) 时，P10 和 §2.4 的上递推、P15 的非负近似给此段 \(|D_j|\) 一致上端。用
 \(Z_t(2R)-Z_t(R)=8[Z_t(R)-Z_t(R/2)]+N R^6 D_j\)
从固定起点两次几何求和，因 \(8<64\)，即得 P19。当 \(Q=O(1)\)，低于某个固定档用 P10，余下有限档用 §2.1 的 \(O_{t,j}(h)\)。

固定任意整数 \(j\)，比较 \((s_j\alpha L;t,L,L)\) 与三边 \(R_j\) 的立方，固定次数的半移使二者差为 \(o(h)\)。实际上全部长度为 \(L\) 的固定倍，P12 指数 \(O_{j,t}(1+Q)=o(\log h)\)。结合 P19，在 \(s\) 的相邻档之间用凸插值，再于任一紧段两端沿 \(t\) 凸插值，得到局部一致上端。下端由正性给出。逐轴割线给等度连续性，因此可提取 \(F_n\to F\) 局部一致。由 P19
\[
         F(8^j/\alpha_*,t)=1+O_t(8^{2j})\quad(j\le0),
         \qquad F(0+,t)=1,\quad F_s(0+,t)=0.                     \tag{P20}
\]
后两项用凸性。固定实 \(s>0\) 把 \(t\) 当热时间，普通热迹在右半平面的模由实部处的值控制，正规族及唯一性给
 \[
        F(s,z)\ \text{于 }\Re z>1\text{ 全纯},\qquad
        |F(s,z)|\le F(s,\Re z).                                  \tag{P21}
 \]

在空间 \((t,L,L)\) 按 \(h^{-1}\) 计数，变量 \(\xi=\alpha L\lambda_i\)。有 \(F_n(s,t)=h^{-1}\sum e^{s\xi}\)。用 \(s/2,2s\) 的上端控制两侧热尾，局部弱极限 \(\mu_t\) 满足
\[
 F(s,t)=\int e^{s\xi}\,d\mu_t,\qquad
 \mu_t(\mathbb R)=1,\qquad \int \xi\,d\mu_t=0,\qquad
 \boxed{\int \xi^2\,d\mu_t=2C_G(t).}                             \tag{P22}
\]
确实，双侧 Laplace 变换在任一开区间的值唯一确定测度，乘内点的指数权后可用 Fourier 唯一性。P20 先给总质量，再由负半轴上 \((1-e^{s\xi})/s\uparrow-\xi\) 和正半轴的指数矩给有限一阶矩和中心性。固定 \(j\) 后在 P9 三点上用 \(F\) 的积分表示，所得极限为 \(\int \xi^2 K_2(8^j\xi/\alpha_*)\,d\mu_t\)。负半轴用单调收敛，正半轴用固定指数矩，最后送 \(j\to-\infty\) 即为 P22。此处原计数测度可有无穷总质量，只在极限中得到概率律。

### 3.2　移到更宽的两根旁观边，只在大热时间先作比较

对于每个固定 \(M\ge1\)，选二进幂 \(m\) 使
\[
 \tfrac14 M^2\max(1,Q)<m^2\le M^2\max(1,Q),\quad
 S=mL,\qquad \xi_i^{(m)}(t)=\frac{\alpha L}{m^2}\lambda_{ni}(t,S,S).
\]
有
\[
  \xi_i^{(m)}(t)\le d_n(t)+C_t/M^2+o(1) .                        \tag{P23}
\]
对 \(Q\to\infty\) 的分支，未必可在每个固定 \(s>0\) 直接使用 P12。取足够大的固定开区间 \(s_0<s<2s_0\)，其中 \(s_0\) 可依赖 \(M,t\) 和 P8 的常数。由 \(U=s\alpha L/m^2\)，
\[
   p S^3=O_M(1+Q^{3/2}),\quad q S^2/U\le M^4 Q\max(1,Q)^2/s,\quad
                  S^2/U\lesssim_{M,s_0}L(1+Q)^2 .
\]
从两根 \(S\) 交替缩到 \(L\) 的过程中，时间还不长于两边时，P12 的可比常数取绝对常数，\(s_0\) 可大到使指数中 \(q\) 项至多 \((\log h)/16\)。时间超过其中一边以后，余下三根长边皆与 \(L\) 固定可比，仅须固定步数，指数为 \(O_{M,s_0,t}(1+Q)=o(\log h)\)。总步数 \(O_M(1+\log(2+Q))\)，故
\[
          h^{-1}\sum_i e^{s\xi_i^{(m)}(t)}=F_n(s,t)+o(1)
                        \qquad(s_0<s<2s_0).
\]
在该开区间内用左右近邻的热矩去尾，局部弱极限已由唯一性认回 \(\mu_t\)。\(Q=O(1)\) 时全程只需固定可比。故 P23 再送 \(M\to\infty\) 得
\[
                         \sup\operatorname{supp}\mu_t\le d(t).
                                                                    \tag{P24}
\]

取任意固定 \(1\le\tau<t<t'\)，\(r=(t'-\tau)/(t-\tau)\)。在上段同一个 \(m\) 上将两种短边按同序号配对。P17 中把 \(m_j,S_j\) 改为 \(m,S\)，则
\[
    d_n(\tau)\le\beta(u)\le d_n(\tau)+C_{\tau,t,t'}/M^2+o(1)
                                      \quad(u=t,t') .
\]
这是 (53) 与 \(W\le p+q\) 的直接后果，短端可恰为一。两边各自局部弱收敛到概率律，且 P17 使任一坐标落在固定紧窗的配对都留在某个固定紧矩形内。故按 \(h^{-1}\) 取配对的局部弱极限，边缘分别是 \(\mu_t,\mu_{t'}\)，没有丢失有限窗的伙伴。再按 \(M\to\infty\) 提取耦合，得到同一概率空间上的 \(\xi_t,\xi_{t'}\)，
\[
 \boxed{\quad
 r^{-1}(d(\tau)-\xi_t)\le d(\tau)-\xi_{t'}
                \le r(d(\tau)-\xi_t)\quad\text{几乎处处} .
 \quad}                                                         \tag{P25}
\]
任意有限个固定短边和允许的左端可用同一个联合提取。若各端共同使用分位数耦合，P25 也保留，因为两向仿射比较的斜率均为正。不需要沿形状给每一根指定解析编号。

## 4　压强的割线、导数和相邻物理层

### 4.1　割线的两个端点都保留方差

令 \(X=d(\tau)-\xi_t,\ Y=d(\tau)-\xi_{t'}\)。P25 等价于
 \(|X-Y|\le\frac{r-1}{r+1}(X+Y)\)。取二次均方根，左边至少为 \(|v(t)-v(t')|\)。右边用中心性和三角不等式，
\[
       \|X+Y\|_2^2=4d(\tau)^2+\|\xi_t+\xi_{t'}\|_2^2
                           \le4d(\tau)^2+[v(t)+v(t')]^2 .
\]
即得 P3 首行，送 \(t'\downarrow t\) 即得次行。两行都适用于 \(\tau=1\) 而用已提取的 \(d(1)\)。若 \(d(1)=0\)，则 \(d(t)=0\) 于 \(t>1\)，P22、P24 与 W17 立刻矛盾。因任何违反 P2 的子列均可进一步有 \(\sqrt h\,p_n\to0\)，故 P2 成立。

还可给 P2 一个独立于所选列上 \(O(\log^2(2X_n))\) 常数的下端。设 W17 的统一常数为 \(0<c_-\le t^6C_G(t)\le c_+\)，取 \(T=4(c_+/c_-)^{1/4}\)。在 P3 取 \(\tau=1,t=2,t'=T,r=T-1\)。则 \(r v(T)\le v(2)/2\)，故
\[
    d(1)^2\ge\frac{r[v(2)-r v(T)][v(2)-v(T)/r]}{(r-1)^2}
         \ge\frac{c_-}{128T}.
\]
在 P2 左侧的任一列，若 \(X_n p_n^2\) 下极限有限，则沿达到下极限的子列使用 P8，得到 \(\liminf_n X_n p_n^2\ge c_-/(128T)\)。若下极限无穷则自动满足。

在 P8 下还保留[第 111 轮 N21](../physical-noatom111/PRESSURE.md)的产品约束
\[
       d(t)d(\tau)\ge [C_G(t)-r^2 C_G(t')]/(r-1).                  \tag{P26}
\]
确实 \(D=\xi_t-r\xi_{t'}+(r-1)d(\tau)\ge0\)，且 \(\mathbb E D=(r-1)d(\tau)\)。
 \(\xi_t^2-r^2\xi_{t'}^2\le2\xi_t[D-(r-1)d(\tau)]\) 取期望即得。这里 P8 允许 \(h b^2\) 发散。P3 和 P26 可同时取用。

以 \(C_G(t)=c t^{-6}\) 测试，在 \(t=9\tau/5\) 上 P3 给
\[
     d(\tau)^2\ge \tfrac{14}{9}(5/9)^6 c\tau^{-6}.
\]
该值是 N22 在同一点的导数下端 \(\frac23(5/9)^5 c\tau^{-6}\) 的 \(35/27\) 倍。未假定真实的 \(C_G\) 有此精确形状。

### 4.2　所有固定倍长上的量词

若 P8 仅在所选列成立，上面先得 \(t>1\) 的结论。若更早的每个固定层移 \(n-k\) 也有 P8，允许常数依赖 \(k\)，则同一结论扩至 \(t>0\)。以下核对归一。写 \(r=2^k\)，同一物理尺寸在早层读为 \(rt\)，有
\[
  d_{n-k}(rt)=r^{-3}\sqrt{h_{n-k}/h_n}\,d_n(t),\qquad
  C_{G_{-k}}(rt)=r^{-6}C_G(t).
\]
原形状和新形状的 \(Z\) 完全相同，\(h_{n-k}-h_n=O_k(1)\)。在早层使用 \(rL\) 作基准边，其与 \(h_{n-k}^{1/6}\) 的比对固定 \(k\) 在固定正紧段内。§§2–3 只用 \(L\) 二进且 \(\sqrt h/L^3\) 有正紧段上、下端，故相同证明适用。新 \(s\) 为 \(r^3\sqrt{h_n/h_{n-k}}\,s\)，极限的谱变量乘 \(r^{-3}\)。对可数个 \(k\) 共同提取，内紧段一致收敛使重叠部分相容。于是 P21–P26 对一张 \(t>0\) 的表同时成立。

若全尾满足 P8，则 \(K<\infty\)。对任一固定 \(t=2^j u\)，\(1\le u<2\)，
\[
   t^3 d_n(t)=\sqrt{h_n/h_{n+j}}\,u^3 d_{n+j}(u).
\]
所以 \(d(t)\le Kt^{-3}\)。等价地，所有共同聚点的 \(\sup_{t>0}t^3 d(t)\) 的上确界就是 \(K\)，因为 \([1,2]\) 上的函数族在全尾等度连续，可在达到上极限的移动点再提取。沿单列只有 \(d_n(1)\) 有界，不能据此在任意远的固定层移上宣称同一个三次幂上端。

## 5　利用全部固定倍长的三次幂压强上端

本节只需 P21–P25 在 \(t>a_0\) 上成立，\(a_0\ge0\)，以及
\[
       C_G(t)\lesssim t^{-6},\qquad 0\le d(t)\le Kt^{-3}
                                 \quad(t>a_0),\quad K<\infty .
\]
可取 \(a_0=1\) 而只要求所选列的极限压强满足这个上端。§4.2 的全尾条件下取 \(a_0=0\)。对任意 \(a_0<a<t\) 有
\[
 \boxed{\quad
 -\inf\operatorname{supp}\mu_t\le
 \mathcal L_a(t):=\frac{4}{\pi(t-a)^2}
          \int_0^\infty \frac{u^5 d(a+u/\sqrt2)}{(t-a)^4+u^4}\,du
       \le \frac{4K}{(t-a)^3}.
 \quad}                                                         \tag{P27}
\]
中心性和 \((d(t)-\xi)(\xi+\mathcal L_a(t))\ge0\) 因而给
\[
               2C_G(t)\le d(t)\mathcal L_a(t).                    \tag{P28}
\]
可送 \(a\downarrow a_0\)，被积函数用三次幂上端支配。\(a_0=0\) 即给 P4。若所有固定倍长都恰满足 \(d(t)=K t^{-3}\)、\(C_G(t)=c t^{-6}\)，则要求 \(K^2\ge c/2\)。P27 的积分在一般情形保留整条压强曲线。

### 5.1　先给两侧支撑一个粗界

在 P25 用 \(\tau=t/2,\ t'=2t\)，于 \(t>2a_0\) 得
\[
               \xi_t\ge 3\xi_{2t}-16K t^{-3}.
\]
按共同分位数迭代，\(3^j \xi_{2^jt}\to0\) 于二次均方根，由 W17 和 P22 即得。故
 \(\xi_t\ge-(128/5)K t^{-3}\) 几乎处处。对 \(a\le t\le 2a_0\) 若此段非空，可取固定左端 \((a+a_0)/2\)，末端 \(3a\)，用 P25 配回。合并 P24，得到
\[
           \operatorname{supp}\mu_t\subset[-C_a t^{-3},Kt^{-3}]
                                     \quad(t\ge a).               \tag{P29}
\]

这里用到[第 111 轮扇形引理 §1](../physical-noatom111/SECTOR.md)的局部延拓步骤。给出所需一致性的核对。对任意 \(\sigma>0\)，取
 \(H_\sigma(s,w)=e^{-8Ks}F(\sigma^3 s,a+\sigma w)\)。
于实 \(s>0,\ \Re w>1/2\)，由 P21、P24 一致有 \(|H_\sigma|\le1\)。在实 \(w>1/2\)，它是支撑在 \([0,8(K+C_a)]\) 上的概率测度的 Laplace 变换，变量为 \(8K-\sigma^3\xi_{a+\sigma w}\)。因此在每个复紧集 \(E\Subset\{\Re w>1/2\}\) 上有
\[
     |F(\sigma^3 s,a+\sigma w)|\le C_E e^{D_E|s|}
              \quad(s\in\mathbb C,\ w\in E),                     \tag{P30}
\]
且联合全纯，常数不依赖 \(\sigma\)。

具体作 \(J(v,w)=\int_0^\infty e^{-s/v}H_\sigma(s,w)\,ds/v\)。在 \(\Re v>0\) 上 \(|J|\le |v|/\Re v\)，实 \(w\) 处 \(J\) 是 \((1+vu)^{-1}\) 的平均，在 \(v=0\) 有统一圆盘。于小正数 \(d_0\) 展开，系数在全矩形有 \(C(2/d_0)^j\) 上端，在实径有 \(C D^j\) 上端。上下半矩形的两常数估计将内紧集的上端改为 \(C(2/d_0)^{j(1-\theta)} D^{j\theta}\)，\(\theta>0\) 与 \(d_0,\sigma\) 无关。取 \(d_0\) 小即可延过零点，得到各矩的局部一致指数上端。以矩除以阶乘复原整函数即 P30。此步只用统一紧支撑，没有使用该引理最后的单侧消失结论。

### 5.2　开角 \(\pi/4\) 的扇形边界费用

取 \(0<\arg z<\pi/4\)。定义
\[
   f_a(y)=y^{1/2}d(a+y^{1/4}/\sqrt2),\qquad
   \Phi(z)=-\frac1\pi\int_0^\infty\frac{f_a(y)}{y+z^4}\,dy .
\]
实径 \(z>0\) 上 \(\Phi\) 为实非正。因 \(a>0\)，\(f_a(y)=O_a(y^{1/2})\) 于零端，\(O_K(y^{-1/4})\) 于无穷端。扇形内 \(\Im\Phi\ge0\)，正是 \(z^4\) 上半平面中负实轴数据 \(f_a(-x)\) 的 Poisson 积分，正实轴数据为零。故上射线 \(z=\rho e^{i\pi/4}\) 上的虚部边值为 \(\rho^2 d(a+\rho/\sqrt2)\)。这也可用连续性和 Poisson 核的单位积分直接取限。

对任意实 \(r\ge0\)，有
\[
          |e^{ir\Phi(z)}F(-ir z^2,a+z)|\le1 .                     \tag{P31}
\]
在实径这是特征函数的上端。在上射线，\(-ir z^2=r\rho^2\) 为正实，P21、P24 正好由虚部边值支付。内点在 P30 取 \(\sigma=|z|,\ w=z/|z|\)，得对数模上端 \(C+D r/|z|\)。在对数上减去
 \(\epsilon\Re(e^{-i\pi/4}z^2+e^{i\pi/4}z^{-2})\)，其实部因子至少为 \((|z|^2+|z|^{-2})/\sqrt2\)。在两端截断，最大值原理后送 \(\epsilon\downarrow0\) 即得 P31。

### 5.3　从边界函数读回负侧支撑

写 \(x=t-a\)。要证
\[
                   \Phi(x)-x^2\xi_{a+x}\le0
                        \quad \mu_{a+x}\text{ 几乎处处}.           \tag{P32}
\]
这一转换只用实点测度，避免假设单根在扇形内解析。固定 \(0<l<x<b\) 和 \(\epsilon>0\)，充分放大常数 \(H\) 使
 \[
    U_y=H+\epsilon y+\Phi(y)-y^2\xi_{a+y}\ge0
                       \quad(l/2\le y\le 2b).
 \]
令 \(\Sigma\) 为 \(l\le y\le b\) 上这些概率律对 \(dy\) 的积分。实点各矩连续且局部紧支撑，故实点概率律弱连续。在两端 \(l/2\le y\le2l\) 或 \(b/2\le y\le 2b\) 有
\[
              0\le U_y\le L_0:=H+2\epsilon b+C'_a(l^2+1/b)
\]
由 P29 及 \(\Phi\le0\) 得到。将证 \(\sup\operatorname{supp}\Sigma\le L_0\)。

任取 \(L_1>L_0\)。在 \(\Im w<0\) 的 Cauchy 变换是
\[
   \int\frac{d\Sigma(u)}{w-u}
     =i\int_0^\infty e^{-irw}
        \int_l^b e^{ir[H+\epsilon z+\Phi(z)]}
                         F(-ir z^2,a+z)\,dz\,dr .                 \tag{P33}
\]
对每个固定 \(r\) 将内路改成扇形中由 \(l\) 到 \(b\) 的折线，除端点外虚部严格正。按 P31，内积分的被积函数模至多 \(e^{-\epsilon r\Im z}\)。在两端以外的闭段上给出穿过实轴的全纯延拓。

两小端段用矩级数。内被积函数在 \(r\) 上以 \((ir)^j/j!\) 展开的系数 \(m_j(z)\) 在实径为 \(\mathbb E U_z^j\)，在局部复紧集有 \(C D^j\) 上端，由 P30 和 Cauchy 估计得到。两端的实邻域上有 \(L_0^j\) 上端。用上下半矩形的两常数估计，在足够小的两端邻域有 \(|m_j(z)|\le C L_2^j\)，其中 \(L_0<L_2<L_1\)。理由是实径内点处底边的调和测度趋一，如[第 111 轮 N25](../physical-noatom111/SECTOR.md)。所以这两段可对 \(\sum_{j\ge0}m_j(z)w^{-j-1}\) 积分，在 \(|w|>L_1\) 延拓。先在 \(-\Im w\) 足够大处逐项积分核对，再用唯一性。

因此 Cauchy 变换从下半平面延过 \((L_1,\infty)\)。在这条射线上其虚部实解析，在足够大的实点恒零，故整条射线上为零。用 \(\Im(w-u)^{-1}\) 在 \(w=x-i\eta\) 的正 Poisson 核并令 \(\eta\downarrow0\)，即有 \(\Sigma((L_1,\infty))=0\)。送 \(L_1\downarrow L_0\)。由弱连续性及正性，每个内点的整个支撑都在 \(L_0\) 以下。消去 \(H\)，依次送 \(\epsilon\downarrow0,\ l\downarrow0,\ b\uparrow\infty\) 得 P32。

实轴上以 \(y=u^4\) 代入，\(-\Phi(x)/x^2=\mathcal L_a(t)\)。再用 \(d(a+u/\sqrt2)\le 2^{3/2}K/u^3\) 和
 \(\int_0^\infty u^2/(u^4+x^4)\,du=\pi/(2\sqrt2 x)\)，即得 P27。最后这个积分可由分母的两个实二次因子部分分式求出。

## 6　正负近零群在固定空间和移动空间的读法

### 6.1　固定形状

现在只在一列上加 \(h b^2=O(1)\)。固定 \(S_i\ge1\)，有 \(\sqrt h\,a_n(S)=O_S(1)\)。按子列取
\[
        \rho_S=\lim_n h^{-1}
               \sum_i e^{\lambda_i}\delta_{\sqrt h\,\lambda_i}.
\]
在时间一读 \(Z,Z',Z''\)，总质量 \(1+O_S(h^{-1})\)，一阶矩 \(O_S(h^{-1/2})\)，二阶矩一致有界。因此有弱聚点，任一聚点均为中心概率律。由 P1，
\[
     \boxed{\quad
       \int z^2\,d\rho_S(z)=2 A_G(S),\qquad
       \lim_n h^{-1}Z_n(u\sqrt h;S)=\int e^{uz}\,d\rho_S(z)
                                 \quad(u>0).
     \quad}                                                       \tag{P34}
\]
确实，固定 \(z\) 窗的二阶和上端由原指数的任意固定小窗给出，再缩原窗。反向任给固定 \(M\)，P1 所用 \(M a_n(S)\) 窗落在某个固定 \(z\) 窗内。以连续截断夹逼，最后放开 \(M\) 即得下端。第二式由正侧统一上端和 \(u-h^{-1/2}\to u\) 得到。这里没有说未截断的时间一二阶矩一致可积，固定非零能量在 \(z\) 轴会逃往无穷。P34 也适用于 \(S_n\to S\) 且 \(\sqrt h\,a_n(S_n)\) 有界。正负侧各自的二阶质量在这些窗内按 \((z_\pm)^2\) 读取。

### 6.2　两个旁观长度可分别选择

在同一临界列提取 §3 的 \(F,\mu_t\)。固定 \(s>0,\ t>1\)，令 \(V_0=\min(Y,Z,s\sqrt h/(YZ))\)，有
\[
 \boxed{\quad
 \left|h^{-1} Z_n\left(\frac{s\sqrt h}{YZ};t,Y,Z\right)
                     -F_n(s,t)\right|
     \le \frac{C}{V_0^4}+o(1)\qquad (V_0\ge8).
 \quad}                                                         \tag{P35}
\]
误差在所写长度和 \(s,t\) 的内紧段一致。两根旁观边不要求可比，且不要求为二进数。

先记一个紧盒向外的上端。固定 \(t\) 在 \([1,\infty)\) 的紧段，\(A,B,D\ge1\)，\(ABD\le C_0\sqrt h\)，则
\[
        |Z_n(A;t,B,D)-h|\le C_{C_0} (ABD)^2 .
\]
逐轴从 1 到 2 的固定区间使用[第 106 轮伸长界 (3)](../../2026-12-14/physical-hotrisk106/README.md)。每步至多付长度倍率的平方和一个有界指数因子，因为首指数至多为其余三边之积乘 \(b\)，且 \(\sqrt h\,b=O(1)\)。恢复未伸长的锚点最多只多固定因子。特别由[三角比较 T9](../../2026-12-14/physical-flataudit103/TRIANGLE.md)，
 \(M_n(1;t,B,D)\lesssim (BD)^2\) 当 \(BD\lesssim\sqrt h\)。

将 \(Y,Z,s\sqrt h/(YZ)\) 排为 \(V\le W\le U\)。只要 \(U>4V\)，在普通迹中以 \(U\) 作时间，将 \(V\) 加倍、\(U\) 减半，然后按三边重新排序。每次半缝费用分为
\[
           2M_n(U/2;t,2V,W)+2M_n(V;t,U,W).
\]
第一项至多 \(C(VW)^2\)，用时间一的上端，恢复首因子只付 \(\exp(O(s\sqrt h\, b))\)。由于 \(U\ge(s\sqrt h)^{1/3}\)，有 \(VW\lesssim L^2\)，且 \(U/2\to\infty\) 一致。对第二项把空间 \(U\) 配回 \(X=4U/V\)，短端 \(2U/V\)，倍率 \(V/2-1\)。新时间至少二，短端代价与首指数满足
\[
 V[B(2U/V)+a_n(t,U,W)]
                 \le C V[(2U/V)W b+UW b]\le C' .
\]
故第二项至多 \(C(XW)^2\le C h/V^4\)。这里 \(XW=4s\sqrt h/V^2\)，适用时间一上端。最短边至多经两步便至少加倍或过程已停止，因为 \(U/2>2V\)，只有未动的 \(W\) 可能小于 \(2V\)。最短边不超过 \((s\sqrt h)^{1/3}\)，总共只需 \(O(1+\log h)\) 步。相加并除以 \(h\)，两份总费用至多 \(C[h^{-1/3}(1+\log h)+V_0^{-4}]\)。

末端形状与 \(L\) 的比值落在固定正紧盒。将三根长边除以 \(L\)，配分除以 \(h\)，刚证的三轴上端和凸性给稍小紧盒上的等度连续性。对任一固定有理倍率 \(r=a/b'>0\)，先把一边除以 \(b'\)，再乘 \(a\)，时间取逆倍率。[真实有理换轴](../../2026-12-13/physical-shear86/SEAM.md) 的两端非零标记热权均为 \(O_r(L^4)=o(h)\)，用时间一的上端与有界首因子即可。故可将两边的倍率各自在有限有理网格逼近，再放细网格，将末端统一换成 \(L,L\)，时间恰为 \(s\alpha L\)。得 P35。

对任意 \(Y=Y(n),Z=Z(n)\) 且 \(\min(Y,Z)\to\infty,\ YZ=o(\sqrt h)\)，P35 和 Laplace 唯一性于是给
\[
      h^{-1}\sum_i \delta_{\sqrt h\,\lambda_i(t,Y,Z)/(YZ)}
                        \ \longrightarrow\ \mu_t
                    \qquad\text{于每个紧支撑连续测试}.           \tag{P36}
\]
左右热尾用 \(s/2,2s\) 控制。任一这样的固定紧窗，非零平移标记最多 \(O((YZ)^2)=o(h)\) 根，由 \(M_n(1;t,Y,Z)\) 的上端可见。对固定 \(Y,Z\) 先取 P34 的极限，再送两边到无穷，也得到相同的 \(\mu_t\)。只需所用可数形状共同提取。后一次极限的方差趋于 \(2C_G(t)\) 由 W20 和 P34 得到。这里没有把 P36 的紧窗弱收敛换成全部负尾的裸二次矩收敛。

### 6.3　读数和三阶矩

对 §§3–5 的移动律，不要求 \(h b^2\) 有界。记 \(V=2C_G(t)>0,\ d=d(t)\)，若已有 P27，取 \(B=\mathcal L_a(t)\) 或其 \(a\downarrow a_0\) 的极限。则
\[
\begin{split}
  \mu_t((0,\infty))&\ge\frac{V}{d(d+B)},&
  \mu_t((-\infty,0))&\ge\frac{V}{B(d+B)},\\
       -BV+V^2/B&\le\int\xi^3\,d\mu_t
                               \le dV-V^2/d .                    \tag{P37}
\end{split}
\]
第一行用正负一阶绝对矩相等，公共值至少 \(V/(d+B)\)。第二行展开
 \((d-\xi)(\xi+V/d)^2\) 和 \((\xi+B)(\xi-V/B)^2\) 的期望。若 \(V=Bd\)，支撑只能在两端，概率由中心性固定。全尾三次幂版本中若在某个点取到 \(V=4K^2t^{-6}\)，则该点的正端 \(K t^{-3}\) 占 \(4/5\)，负端 \(-4K t^{-3}\) 占 \(1/5\)。P27 的积分核严格正，等号还强制整条曲线 \(d(u)=K u^{-3}\) 于 \(u>0\)。

原实表的读法必须先在固定的有限窗取层极限，在连续端点将内窗缩至零、外窗放到支撑以外。P22 的基本移动空间用 \(Y=Z=L\)，P36 另外容许两根独立增长的旁观边。P37 的相应正负比例下端都可以任意小的余量在固定窗实现。即使没有 P27，P22 的中心性和正方差也使两侧都有严格正的极限比例。对 P22 的 \(Y=Z=L\) 仅在 P8 下，非零标记热权仍是 \(o(h)\)，直接在 P12 的第一份上端用时间 \(s\alpha L\) 即得。

### 6.4　只读相邻二进层的压强

此段假定全尾 P8，不加入 \(h b^2=O(1)\)。令
\[
 D_\infty=\limsup_n\sqrt{h_n}\,p_n,\qquad
 D_j^*=\lim_n\sqrt{h_{n+j}}\,p_{n+j}=2^{3j}d(2^j)
              \quad(j\in\mathbb Z).
\]
第二个极限沿实现 \(G,d\) 的共同子列。用 \(v\in[1,2]\) 在相邻两点上作凸插值，
\[
 d(2^j v)\le2^{-3j}[(2-v)D_j^*+(v-1)D_{j+1}^*/8].
\]
把它用于 P27 的 \(a\downarrow0\)，作代换 \(u=\sqrt2\,2^j v\)，得完全只用相邻层的上端
\[
 \boxed{\quad
 \frac{2C_G(t)}{d(t)}
 \le \frac8{\pi t^2}\sum_{j\in\mathbb Z}2^{3j}
     \int_1^2\frac{v^5[(2-v)D_j^*+(v-1)D_{j+1}^*/8]}
                         {2^{4j}v^4+t^4/4}\,dv
 \le \frac{19D_\infty}{3t^3}.
 \quad}                                                         \tag{P38}
\]
若只要二进点的压强乘积，取 \(t=1\) 即可。对 \(j<-m\) 和 \(j>m\) 两段，分别用分母 \(t^4/4\) 和 \(2^{4j}v^4\) 取下端，尾费合计至多
\[
        \frac{8D_\infty}{\pi t^2}
              \left(\frac{6}{t^4}\,2^{-3m}+\frac32\,2^{-m}\right)
                \quad(m\ge0).
\]
这里用 \(\int_1^2 v^5\,dv=21/2\)，以及 \((2-v)+(v-1)/8\le1\)。先在固定前缀提取，再取无穷尾界，不要求 \(h_{n+j}/h_n\) 对无界 \(j\) 一致趋一。

证明 P38 的常数。把所有 \(D_j^*\) 放大成 \(D_\infty\)，则对应的 \(u^3d(u)\) 上端为 \(D_\infty f(\log u)\)，其中 \(f\) 周期为 \(\log2\)，在 \(1\le v\le2\) 上 \(f(\log v)=v^3(15-7v)/8\)。均值为 \(35/(32\log2)\)。令
\[
     w(y)=\frac{2\sqrt2}{\pi}\frac{e^{3y}}{1+e^{4y}},\qquad
     \omega_m=2\pi m/\log2 .
\]
在 P27 再作 \(u=t e^y\)，放大后的右端即
 \(4D_\infty t^{-3}\int_{\mathbb R}w(y)f(y+\log(t/\sqrt2))\,dy\)。
核积分为一。其 Fourier 系数满足
\[
  \left|\int_{\mathbb R} w(y)e^{i\omega_m y}dy\right|
     =[\cosh(\pi\omega_m/2)]^{-1/2}
     \le \sqrt2 e^{-\pi^2|m|/(2\log2)}\qquad(m\ne0).
\]
确实对 \(\omega\ge0\) 将积分线上移 \(i\pi/2\)，上沿相对下沿的解析乘数为 \(-i e^{-\pi\omega/2}\)，内部仅有极点 \(i\pi/4\)，留数相对 \(\omega=0\) 乘 \(e^{-\pi\omega/4}\)。两竖边指数衰减。取模并用共轭性即得。核的周期化绝对收敛，Fourier 级数也绝对收敛，故可逐项与有界的 \(f\) 积分。因 \(f\ge0\)，其各系数模不超过均值。用 \(0.693<\log2<0.694,\ \pi>3.14\)，有 \(e^{-\pi^2/(2\log2)}<1/1152\)，于是
\[
       \frac{35}{8\log2}\left(1+\frac{2\sqrt2}{1151}\right)
          < \frac{19}{3}.
\]
这比把整个积分中的周期函数一律取最大值更紧。令 \(t=1\)，并在全部共同聚点上取上、下端，得到
\[
 \boxed{\quad
     \limsup_n X_n p_n^2\ge \frac6{19}\sup_G C_G(1),\qquad
     D_\infty\liminf_n\sqrt{X_n}\,p_n
                    \ge\frac6{19}\inf_G C_G(1)>0 .
 \quad}                                                         \tag{P39}
\]

## 7　常数 4 在压强与中心概率律上的取等例

给定 \(K>0\)，取
\[
   d(t)=K t^{-3},\quad C(t)=2K^2 t^{-6},\quad
   \mu_t=\tfrac45\delta_{K t^{-3}}+\tfrac15\delta_{-4K t^{-3}},
   \qquad F(s,t)=\frac{4e^{sK/t^3}+e^{-4sK/t^3}}5 .                \tag{P40}
\]
P22、P24 直接成立，P27 在 \(a\downarrow0\) 时、P28 和 P4 的相应上端都取等号。按同号配对，P25 对所有左端同时成立。确实，写 \(u=\tau/t\in(0,1)\)，
 \(3(1-u)\le u^{-3}-1,\ 12(1-u)\le u^{-3}+4\)，
第二式等价于 \(1-8u^3+12u^4\ge0\)，左边最小值 \(3/4\)。故两支 \(d(\tau)-\xi_t\) 的对数导数绝对值不超过 \(1/(t-\tau)\)，积分即得。

此例还有较强的正性。**对每个固定 \(s>0\)，\(F(s,t)-1\) 关于 \(t>0\) 完全单调。** 因此 P21 的复模上端也成立。下面给出带有限整数证书的证明。这解释了仅凭两方向正谱、P25 和精确三次幂形状为何仍可达到常数 4。例子只给三向无限后的数据，缺少四轴 Wilson 实表、原整数谱和真实缝，也未给出 \(\gamma\) 的物理反例。

置
\[
       Q_0(x)=\sum_{j\ge1}\frac{x^j}{j!(3j-1)!},\qquad
       T(x)=4Q_0(x)+Q_0(-4x).
\]
逐项积分给 \(F(s,t)-1=\int_0^\infty e^{-ty}T(sK y^3)\,dy/(5y)\)，绝对值级数也可积。因此只须证 \(T(x)\ge0\) 于 \(x\ge0\)。

### 7.1　有限段的整数证书

令 \(X=150^4/3=168750000,\ n=129\)。在 \(0\le x\le X\) 截至 \(j=n\)，其后从偶数 \(j=130\) 起两项一组，负项绝对值与前一正项之比不超过
 \(4X/[(j+1)(3j)(3j+1)(3j+2)]<1\)。
将截断式乘 \(n!(3n-1)!\)，以 \(x=Xv,\ 0\le v\le1\) 写成 Bernstein 基 \({n\choose i}v^i(1-v)^{n-i}\)。系数为整数
\[
        b_i=\sum_{j=1}^i {i\choose j}(4+(-4)^j)X^j
                         (n-j)!\frac{(3n-1)!}{(3j-1)!}.
\]
只对有负系数的区间从中点二分。第 \(m\) 行将相邻两项相加，取首末两项各乘 \(2^{n-m}\)。分别按行序和逆行序收集给左右两半的系数，各放大共同因子 \(2^n\)。所附脚本用整数完成此递归，共 17 个终段，最大深度 14，所有终段系数非负。每个基函数在段内非负，故有限段成立。

### 7.2　无穷段的两个实积分估计

任意 \(r>0\)，由取常数项，
\[
   Q_0(z)=\frac r{2\pi}\int_{-\pi}^{\pi}
       e^{i\theta}\exp(r e^{i\theta}+z r^{-3}e^{-3i\theta})\,d\theta .
\]
取 \(R=(3x)^{1/4}\ge150,\ I=\sqrt{\pi/(2R)},\ H=R e^{4R/3}/(2\pi)\)。
对 \(z=-4x\) 取 \(r=\sqrt2R\)，模上端为 \(\sqrt2 H\int e^{-RA(\theta)}d\theta\)，其中
\[
       A(\theta)=4/3-\sqrt2(\cos\theta-\tfrac13\cos3\theta).
\]
在 \([0,\pi]\) 的唯一最小点 \(\theta_0=\pi/4\) 处，\(A=A'=0,\ A''=4\)。因 \(|A'''|\le10\sqrt2<15\)，在 \(|\theta-\theta_0|\le1/5\) 有 \(A\ge(3/2)(\theta-\theta_0)^2\)。余下区间检查两端及另一驻点 \(3\pi/4\)，有 \(A\ge3/50\)。用偶性，
\[
    \frac{|Q_0(-4x)|}{H I}\le
       2\sqrt2\,\sqrt{4/3}+4\sqrt{\pi R}\,e^{-3R/50}<3.4.
\]

对 \(z=x\) 取 \(r=R\)，
\[
 Q_0(x)/H=\int_{-\pi}^{\pi}e^{-RB(\theta)}
               \cos(\theta+\tfrac43 R\sin^3\theta)\,d\theta,\qquad
 B(\theta)=\tfrac43(1-\cos^3\theta).
\]
在 \(|\theta|\le1/5\)，由 \(B''(0)=4,\ |B^{(4)}|\le28\)，有
 \((3/2)\theta^2\le B(\theta)\le 2\theta^2\)，上端也由 \(1-\cos v\le v^2/2\) 直接得到。段外 \(B\ge3/50\)。段内保留 \(e^{-2R\theta^2}\)，余弦误差至多
\[
   \tfrac12\int_{\mathbb R} e^{-3R\theta^2/2}
        [|\theta|+(4/3)R|\theta|^3]^2\,d\theta
     =\frac{I}{2R}\sqrt{\frac43}
                \left(\frac13+\frac89+\frac{80}{81}\right)<2I/R .
\]
两侧被删的高斯尾至多 \(5e^{-2R/25}/(2R)\)。于是
\[
     \frac{Q_0(x)}{HI}
       \ge 1-2/R-(2\pi+5/(2R))e^{-3R/50}/I>0.95 .
\]
两处数值使用 \(\sqrt R\,e^{-3R/50}\) 在 \(R\ge150\) 非增，\(3<\pi<4,\ e^9>8000\)。所以 \(4Q_0(x)>|Q_0(-4x)|\)，证明完成。

## 8　审计边界及复算

独立审计建议优先复核四处。P6 的第三次使用必须先保住完整的 \(B\)，才可用长轴谱隙。P18 需要比较同一空间上的多档差，并为配对端的正侧负差付费。P23 的任意 \(M\) 只在足够大的固定 \(s\) 区间直接去缝，之后用唯一性恢复原测度。P27 则需核对内路两端的矩界和 Cauchy 变换的半平面方向。

从项目根运行只读标准库程序

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-pressure115/check.py
~~~

程序检查有理形状、两份转轴时间、曲率核与伸长档的抵消、压强和支撑常数、负根回配、概率律及反向对照。P40 的有限段由程序精确认证，其无穷段仍用 §7.2 的积分证明。程序不验证 Wilson 历史、上游数学输入、无穷极限、全纯延拓或物理费用假设。
