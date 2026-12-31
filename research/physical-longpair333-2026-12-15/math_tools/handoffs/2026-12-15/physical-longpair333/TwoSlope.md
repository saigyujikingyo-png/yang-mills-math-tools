# 两根长空间边上的面积展开、压强指数和逐阶计数门槛

2026-12-31。接 [Transfer486](Transfer.md) 与 [Classes (28)](Classes.md)。只在同一张合格的普通实表上取有限质量支。应用于四维各向同性基本表示 \(SU(2)\) Wilson 时，沿用普通 S1 全尾、原史、完整 Gauss 迹、通量、指定支撑相、真实时间键、概率 Haar、正向面一次、逆向边取逆、真实平移、正核、整数重数及实际四体积乘同一密度的减法。每个有限几何前缀、分母、整步与精度先定，沿原提取加细扩盒，取得相容实表后再改变长度。本页 \(R,L,h\) 及表均已固定，所有常数和起效长度允许依赖该表。全文用**含平台的全迹**。

## 1　结论

剩余一边固定为一。沿用 \(p=P(\infty,\infty,\infty,1)>0\)，
\[
 q(s)=s[Q(s)-p]>0,\qquad Q(s)=P(\infty,\infty,s,1),\qquad
 d_i(x,y)=p x y-\lambda_i(x,y),\quad P=xy .
\]
单字母 \(P\) 表示两长边的面积，带四个参数的 \(P(\cdot)\) 表示压强。取 Classes (28) 的 \(J,M\) 及 (30)–(31) 的 \(f_i(s)=q(s)-\beta_i(s)\)，故
\(f_1=q\ge f_2\ge\cdots\ge f_J\)。令
\[
 A_k(s)=\frac1{k!}\sum_{i\le J} f_i(s)^k,\quad
 N_{x,y}(s)=\sum_{i>J}e^{-s d_i(x,y)},\quad
 \mathcal N_{x,y}(g)=\sum_{i>J}g(d_i(x,y)).
\]
不把 \(f_i\) 当成原始短盒的热根。它是第二次放长时取出的单位长度系数。

**压强。** 有真正的极限和有序的逐份极限
\[
 \boxed{\quad
 \mu=\lim_{s\to\infty}\frac{-\log q(s)}s\in[M/2,M],\qquad
 e^{\mu s} f_i(s)\longrightarrow z_i\in\mathbb R,\qquad
 q(s)\le C e^{-\mu s}.\quad}                                      \tag{1}
\]
\(z_1\ge\cdots\ge z_J\)，所有整数 \(k\ge1\) 的 \(\sum z_i^k\ge0\)。允许 \(z_1=0\)。对每个固定 \(H\) 有
\[
 \boxed{\quad
 \sup_{|a|\le H}\max_{i\le J}
 \frac{|f_i(s+a)-e^{-\mu a}f_i(s)|}{q(s)}\to0,\qquad
 \frac{-q'_\pm(s)}{q(s)}\longrightarrow\mu,\qquad
 \frac{-s q'_\pm(s)}{q(s)\log(1/q(s))}\longrightarrow1.\quad}       \tag{2}
\]
[定量版](Rate.md) 给出移动步长、碰撞根及偶数能窗的误差。特别当 \(\mu=M\) 时，(2) 两侧导数的两项误差均为 \(O(\log s/s)\)。当 \(\mu<M\) 时有 \(J\ge2\) 且 \(A_1(s)=o(q(s))\)。若 \(M<2\mu\)，则 \(A_1(s)>0\) 于晚端成立，且 \(-s^{-1}\log A_1(s)\to M\)。[对照](Model.md) 保留四维热谱、格换基、全平移和整重数，允许任意 \(M/2<\mu<M\)，这不构成 Wilson 原场例。

**整个有界能段。** 有唯一一列实分布 \(\mathcal A_k\) 定义在 \((0,\infty)\)，满足
\[
 \begin{aligned}
 \operatorname{supp}\mathcal A_k&\subset[\max(M,k\mu),\infty),\\
 \mathcal A_k|_{(0,(k+1)\mu)}&\text{ 是非负局部有限测度},\\
 \boxed{\displaystyle
 \mathcal N_{x,y}(g)=\sum_{k\ge1} P^k\mathcal A_k(g)+O_{g,\epsilon,N}(P^{-N})}
 &\quad(g\in C_c^\infty(0,\infty),\ \min(x,y)\ge P^\epsilon).
 \end{aligned}                                                     \tag{3}
\]
这里和下文的 \(k\) 总是正整数。任意固定 \(0<\epsilon<1/2\)，任意 \(N\ge1\)，全体这类长方形共用同样的系数，求和对每个 \(g\) 只有有限项。对给定紧支撑范围，误差系数至多是某有限阶 \(C^l\) 范数的常数倍。对任意固定 \(k\) 和 \(0<b<\mu\)，有
\[
 \boxed{\quad A_k(s)=
 \int_{[k\mu,k\mu+b]}e^{-sE}\,d\mathcal A_k(E)
                   +O_{k,b}(e^{-(k\mu+b)s}).\quad}                  \tag{4}
\]
故逐份极限的 \(k\) 阶幂和正好是 \(k!\mathcal A_k(\{k\mu\})\)。在 (4) 的积分区间外，一般没有断言整个分布是非负测度。

**有重数的计数。** 写 \(C_{x,y}(E)=\#\{i>J:d_i(x,y)\le E\}\)，令 \(s_k=\inf\operatorname{supp}\mathcal A_k\)，空支撑取无穷。定义
\[
             T_k=\min\{s_k,(k+1)\mu\}.
\]
则
\[
 \boxed{\quad
 T_1=M,\qquad T_{2j}=2j\mu,\qquad
 \begin{cases}
 C_{x,y}(E)\le C_E P^{k-1}&(E<T_k),\\
 C_{x,y}(E)\ge c_E P^k    &(E>T_k)
 \end{cases} \quad (\min(x,y)\ge P^\epsilon).\quad}                 \tag{5}
\]
下端在 \(T_k< E<T_{k+1}\) 配合上端就是 \(\asymp_E P^k\)。端点自身不参与判定。于是 \(2\mu\) 是从一次面积升到至少二次面积计数的确切门槛。特别当 \(M<2\mu\) 时，任意固定 \(M<E<2\mu\) 上 \(C_{x,y}(E)\asymp_E P\)。即使在这个区间内另有孤立能量，也没有介于一和二的计数幂次。[全角色](Fourier.md) 对任意整数模数给出逐个联合余类的版本及 \(d\) 倍时间绕数的修正项。

(1)–(2) 不限制任何另选的长边。式 (3)、(5) 中的完整误差和双端计数只在各长边至少为面积某正幂时使用。第 5 节在更宽的 \(\min(x,y)\ge C\log P\) 下给出匹配热时的结果。未把这些结论外推到 \(x\) 远大于 \(e^{C y}\) 的区间。在那里必须保留 [Transfer (2)](Transfer.md) 的真实基准 \(xyQ(y)\)。

## 2　把首簇的有号系数带到指数面积

Classes (30)–(36)、(42) 给出
\[
 |A_1(s)|+A_2(s)\le s^C e^{-Ms},\quad
 s^{-C}e^{-Ms}\le q(s)\le s^C e^{-Ms/2},\quad
 d_{J+1}(X,X)\to M>0 .
                                                                    \tag{6}
\]
先证 \(D_s^*=\max_{i\le J}|f_i(s)|\le C_J q(s)\)。取 \(X=Ks\)，\(K\) 为充分大的固定数。在 Classes (34) 中有
\[
 H_s(X^2)=\sum_{i\le J}(e^{X^2 f_i(s)}-1)
       \ge e^{-s d_{J+1}(X,X)}-C e^{-c X}>0 .
\]
这里 \(X^2 D_s^*=o(1)\) 由 (6) 给出。所有负项的绝对值之和由 \(J(e^{X^2 q(s)}-1)\) 上控，得所称结论。特别 \(A_2(s)\asymp q(s)^2\)。

以下常数可随一个固定的 \(D>0\) 改变。设 \(x\ge y\ge s\gg1\)，\(P q(s)\le D\)。由于 \(y\beta_i(s)\le C y q(s)\le C D/x\)，Classes (31) 对空间 \((y,s,1)\) 前 \(J\) 份都在未截断段，故
\[
  d_i(y,s)=-y f_i(s)+O(e^{-cy}),\qquad
  d_{J+1}(y,s)\ge c_1-y q(s).
\]
读热时 \(x\) 时，余迹用 Transfer (15)、(7) 从 \(y^{1/3}\) 起延长，费用为
\(O(e^{-c_2 x+C y^{2/3}})\)，固定平台的 \(h e^{-pxys}\) 也可计入。由整张表的三向交换，
\[
 F(s,x,y)=e^{-p s x y}Z(s,x,y,1)
      =\sum_{i\le J}e^{P f_i(s)}+O_D(xe^{-cy}+e^{-c x})
                                                                    \tag{7}
\]
只要 \(x e^{-cy}\le1\)，可先缩小 \(c\)。原空间 \((x,y,1)\) 的前 \(J\) 份由 (30)–(31) 同理给 \(|d_i(x,y)|\le C x e^{-cy}\)，当 \(P^2e^{-cy}\le1\) 且 \(c\) 取得足够小时全部角色平凡。其余有 \(d_i\ge c_3>0\)。遂有
\[
 \boxed{\quad
 N_{x,y}(s)=H_s(P)+O_D(P^2e^{-c\min(x,y)}),\qquad
 H_s(P)=\sum_{k\ge1}P^k A_k(s).
 \quad}                                                           \tag{8}
\]
足够的条件是 \(\min(x,y)\ge\max(s,C_0\log P)\)，\(P q(s)\le D\)，其中 \(C_0\) 可先增大。误差指数常数与 \(D\) 无关，阈值可依赖 \(D\)。这一步避免把 Classes (34) 所需的 \(s\ge C\log x\) 按原式套到 \(P\asymp 1/q(s)\)。

## 3　从整数热时取得每一阶面积系数

先令
\[
                m=\liminf_{s\to\infty}\frac{-\log q(s)}s
                         \in[M/2,M].
\]
以下至第 4 节证明结束前，所有涉及支撑的 \(\mu\) 暂用 \(m\)。若 \(\min(x,y)\ge P^\epsilon\)，则对每个 \(0<r<m\)，在 \(v=(\log P)/r\) 有 \(Pq(v)=o(1)\)。由 (7)–(8)，
\[
               N_{x,y}(v)\le C_r,\qquad
               C_{x,y}(E)\le C_r P^{E/r}.                         \tag{9}
\]
另有尾部统一下端 \(d_i\ge c_3\) 于 \(i>J\) 成立。

### 3.1　对任意紧支撑同时消掉小热权

固定 \(g\) 的支撑在 \([a,B]\subset(0,\infty)\)。记 \(z=e^{-E}\)，\(G(z)=g(-\log z)\) 在 \([0,1]\) 两端以零补齐。取正整数 \(n\)，令
\[
 R_n(z)=\sum_{l=0}^{Hn}{n+l-1\choose l}(1-z)^l,\qquad
 D_n(z)=z^n R_n(z).
\]
取整数 \(H\) 充分大，仅依赖 \(B\)。在 \([0,1]\) 有 \(0\le D_n\le1\)，且
\[
 1-D_n(z)\le C e^{-c n}\quad(z\ge e^{-B}),\qquad
            \|R_n\|_{\mathrm{coef}}\le e^{C_B n}.                  \tag{10}
\]
这里 \(\|\cdot\|_{\mathrm{coef}}\) 是幂基系数绝对和。第一式取 \(w=1-e^{-B}<w'<1\)，负二项式尾由
\((w/w')^{Hn}(1-w')^{-n}\) 上控，第二式直接按二项式上界求和。

将 \(G((1+\cos\theta)/2)\) 展开余弦，截到次数 \(n\)，记所得关于 \(z\) 的多项式为 \(P_{n,g}\)。分部积分和 \(T_j(2z-1)\) 的递推给
\[
 \|P_{n,g}-G\|_\infty\le C_l n^{1-l}\|g\|_{C^l},\qquad
 \|R_nP_{n,g}\|_{\mathrm{coef}}\le e^{C'_B n}\|g\|_\infty
                      \qquad(l\ge2).                              \tag{11}
\]
设 \(P\asymp W\to\infty\)，取 \(n=\lfloor W^{\epsilon/2}\rfloor\)。
按 (9) 对 \(E\le 2C'_B+10\) 计数，余部用
\(D_n(e^{-E})\le e^{C'_B n-nE}\) 从 \(v\) 延长，故 \(\sum_{i>J}D_n(e^{-d_i})\le C W^{C''_B}\)。这里可预先增大 \(C'_B\)。于是用
\[
 D_n(z)P_{n,g}(z)=\sum_{j=n}^{(H+2)n} b_j z^j
\]
替换 \(g(E)\)，对全部尾根求和的误差至多 \(C_{B,l} W^{C''_B}(n^{1-l}+e^{-cn})\|g\|_{C^l}\)。这可比任意预定的 \(W^{-N}\) 小。与 [Mass488 §§4–5](../physical-nearband331/Mass.md) 的端点检验相比，此处 \(H\) 可随能段增大，后续用更高阶的面积项支付系数费用。

### 3.2　多项式的次数由能段决定

固定 \(0<r_0<M/2\)，则 \(D_j^*\le C e^{-r_0 j}\)。对 (11) 所用全部整数热时 \(j\)，有 \(Pq(j)\le1\) 及 \(j\ll\min(x,y)\)。由 (8) 展开到 \(K\) 阶，
\[
 N_{x,y}(j)=\sum_{k=1}^K P^k A_k(j)
  + O_K\!\left((CP)^{K+1}e^{-(K+1)r_0 j}\right)
  +O(P^2 e^{-c\min(x,y)}).
\]
先取 \((K+1)r_0>C'_B+2\)，以后还可任意增大 \(K\)。乘 \(b_j\) 求和后两项都比任意负幂小，得到
\[
 \mathcal N_{x,y}(g)=\sum_{k=1}^K P^k L_{k,W}(g)
           +O_{B,\epsilon,N}(W^{-N}\|g\|_{C^l}),\qquad
 L_{k,W}(g)=\sum_j b_j A_k(j).                                     \tag{12}
\]
在 \(W/2\le P\le4W\) 上共用一套 \(b_j\)，故所有 \(L_{k,W}\) 均与目标长方形无关。

在相邻的二幂段 \(W,2W\) 共用的 \(K\) 个不同面积 \(P=u_a W\)，\(1\le u_a\le2\)，各取正方形。矩阵 \((u_a^k)_{a,k=1}^K\) 可逆，故
\[
 W^k|(L_{k,W}-L_{k,2W})(g)|\le C W^{-N}\|g\|_{C^l}.
\]
沿二幂求和，给出极限分布 \(\mathcal A_k\) 和 (3) 的误差。在不同 \(K\)、支撑段和 \(\epsilon\) 的重叠处，用正方形上的多项式唯一性可知所得系数相同，多出的项精确为零。因此它们在整个开正轴上相容，且每个固定紧集上只有有限个非零阶。

取支撑上端 \(B<km\)，在 (9) 取 \(r<m\) 使 \(B/r<k\)，就排除了该段上所有次数至少 \(k\) 的系数。对 \(B<M\) 用正方形的 \(d_{J+1}\to M\) 同样排除全部阶。故支撑下端为 (3) 所示。若 \(g\ge0\)，支撑上端小于 \((k+1)m\)，则 \(\mathcal A_k(g)\) 是非负计数除以 \(P^k\) 的极限，因而非负。正分布在每个紧集上均由一只覆盖它的非负检验乘以上确界范数控制，故是局部有限正测度。在更高能段，低阶系数未必有此性质。

## 4　读回有号幂和，确定真极限

**反读引理。** 给定任意固定 \(k\ge1\) 和 \(A>0\)，取 \(B>2A+2\) 充分大。对固定的光滑紧支撑 \(0\le\chi_B\le1\)，其在 \([\min(c_3,M)/2,B]\) 上等于一，有
\[
       A_k(s)=\mathcal A_k(\chi_B(E)e^{-sE})+O_{A,k,B}(e^{-A s}).
                                                                    \tag{13}
\]
证明如下。固定 \(0<r<M/4\)，取 \(W=e^{rs}\)。令 \(K\ge k\) 同时大于 \(\sup\operatorname{supp}(\chi_B)/m\)，并使 \((K+1)(r_0-r)>A+1\)，这里可选 \(r<r_0<M/2\)。取 \(K\) 个不同的固定 \(u_a\in[1,2]\)，取面积为 \(u_a W\) 的正方形。由 (8) 在 \(s/2\) 的上端，可把 \(N_{x,y}(s)\) 改成 \(\mathcal N_{x,y}(\chi_B e^{-sE})\)，费用至多 \(C e^{-Bs/2}\)。将 (3) 用在这个移动检验，\(C^l\) 范数只长固定多项式，先取 \(N r>A+1\) 即可。另一边按 (8) 展开到 \(K\) 阶，两组 \(P\) 的多项式在所选点误差均为 \(O(e^{-A s})\)。再用 \((u_a^j)\) 的逆矩阵逐阶读出，得到 (13)。没有对未知符号的余项取对数。

取 \(0<b<b'<m\)，在 (13) 用 \(A>km+b'\)，并把 \(B\) 再取得大于 \(km+b'\)。在 \([km,km+b']\) 上 \(\mathcal A_k\) 是正测度。一只光滑截断在 \([km,km+b]\) 为一、在 \(km+b'\) 之前降至零，可把余部从任一 \(km+b''\)、\(b<b''<b'\) 起按有限阶分布估计为 \(O((1+s)^l e^{-(km+b'')s})\)。这里取截断在 \(km+b''\) 后才开始下降，先减去正测度中 \((km+b,km+b']\) 的受截断部分，其贡献至多 \(C e^{-(km+b)s}\)。这证明 (4) 的 \(m\) 版本。

**确定下极限。** 有 \(A_2(s)\asymp q(s)^2\)，故 \(\liminf -s^{-1}\log A_2(s)=2m\)。若 \(s_2>2m\)，在 (4) 取小的 \(b>0\) 避开支撑，立即矛盾。故 \(s_2=2m\)。任意 \(0<a<b<m\) 上 \(\mathcal A_2([2m,2m+a])>0\)，(4) 于是给
\[
     c_a e^{-(2m+a)s}\le A_2(s)\le C e^{-2ms}.
\]
这对所有充分大的 \(s\) 成立，证明 (1) 中 \(\mu=m\) 的真极限和无多项式损失的上端。所有正偶数 \(k\) 有 \(A_k(s)\asymp q(s)^k\)，相同论证给 \(s_k=k\mu\)。若 \(\mu<M\)，由 (6) 给 \(A_1=o(q)\)，故 \(J\ge2\)。

**有序极限与平移。** 由 (4) 的正测度部分和支配收敛，\(e^{k\mu s} A_k(s)\to\mathcal A_k(\{k\mu\})\)。前 \(J\) 阶幂和及有序实根唯一性给 (1) 的逐份结论，重根允许重复。设 \(k\) 固定。若 \(s_k>k\mu\)，则 \(A_k(s+a)=o(q(s)^k)\) 局部一致。若 \(s_k=k\mu\)，(4) 的积分除以其总值后，概率测度集中到 \(k\mu\)。确实任一固定远段与近它一半的正质量比较，呈指数下降。因此 \(A_k(s+a)/A_k(s)\to e^{-k\mu a}\) 对有界实 \(a\) 一致。这两种情形均给
\[
         e^{k\mu a}A_k(s+a)-A_k(s)=o(q(s)^k).
\]
二次式先给 \(f_i(s+a)/q(s)\) 一致有界，再以同样的前 \(J\) 阶幂和论证得到 (2) 第一项。每个 \(f_i/q\) 的共同极限子列 \((u_i)\) 满足 \(u_1=1\)，\(\sum_i u_i^k\ge0\) 对所有 \(k\ge1\) 成立，由 (4) 中指数小的负部即得。取大奇数可知 \(u_J\ge-1\)，且 \(-1\) 的重数不超过 \(1\) 的重数。特别 \(D_s^*/q(s)\to1\)。

由沿 \(s\) 的普通对数热迹凸性、相继送另外两轴无穷、再减 \(ps\)，有 \(q\) 凸。用 \(s\pm a\) 两条割线夹两侧导数，先送 \(s\to\infty\)，再送 \(a\downarrow0\)，得到 (2) 余式。

**计数门槛。** \(E<T_k\) 时取上端仍小于 \(T_k\) 的非负光滑检验，覆盖 \([c_3,E]\)。由 (3) 至多剩下 \(k-1\) 次，给 (5) 上端。若 \(T_k<(k+1)\mu\)，在 \((0,\min(E,(k+1)\mu))\) 内取 \(0\le g\le1\) 使 \(\mathcal A_k(g)>0\)，得 (5) 下端。若 \(T_k=(k+1)\mu\)，则 \(k\) 为奇数，在 \((0,\min(E,(k+2)\mu))\) 对 \(k+1\) 取正测度检验即可。由正方形的 \(d_{J+1}\to M\) 得 \(T_1=M\)。若 \(M<2\mu\)，则 \(s_1=M\)，在 (4) 中取 \(\mu+b>M\) 立得第 1 节所列 \(A_1\) 结论。

## 5　匹配热时与每个偶数窗

这一节只要求 \(\min(x,y)\ge C_0\log P\)，其中 \(C_0\) 取充分大。取 \(s=s(P)\) 使 \(P q(s)=1\)。由正性、连续性、单调性和 (1) 可取，且 \(s=(1/\mu+o(1))\log P\)。令
\[
          \Pi_{x,y}=\sum_{i>J} e^{-s d_i(x,y)}\delta_{d_i(x,y)} .
\]
任意 \(P\to\infty\) 的序列有共同子列使 \(f_i(s)/q(s)\to u_i\)。则有
\[
 \boxed{\qquad
 \Pi_{x,y}\Longrightarrow\sum_{k\ge1}\frac{\sum_i u_i^k}{k!}\,
                                   \delta_{k\mu} .\qquad}          \tag{14}
\]
确实 (8)、(2) 在每个固定实步 \(a\) 给 Laplace 变换极限 \(\sum_i(e^{u_i e^{-\mu a}}-1)\)。取 \(a=-1\) 得无穷端紧性，非负整数 \(a\) 给 \(e^{-E}\in[0,1]\) 的全部矩，故弱极限唯一。对每个正偶数 \(k\)，原子质量至少 \(1/k!\)，于是有某个 \(\eta_k(P)\downarrow0\) 使
\[
     \#\{i>J:|d_i-k\mu|<\eta_k(P)\}=P^{k+o(1)} .
\]
取固定小窗后再按可数序列推迟起点即可，[Rate (26)](Rate.md) 另给明确上证窗宽。对 \(\min(x,y)\ge C_0\log P\)，真归首能量与 \(d_i\) 的差为 \(O(Pe^{-c\min(x,y)})\)。在 (14) 及缩窗中可换成真能量，在 (3) 的正幂长边范围内这项还小过任意负幂，故 (3)、(5) 同样成立。

## 6　限序与核查

本文沿用 [Finite487](../physical-rates330/Finite.md) 和 [Shift](../physical-rates330/Shift.md) 的指数面积选择及匹配热时问题。[FinAudit492 Powers](../physical-rates330/Powers.md) 的一长轴方法以有号矩取出各阶，本页改用 (12)–(13) 在任意固定能段同时取所有相关阶。与单长轴的 [#330 Count](../physical-rates330/Count.md) 对照，本页从压强率的下极限先用 (9) 确定支撑，再由局部正测度反证真极限，无需先有逐份极限或有号分布的反演。证明只需 Classes 的同层估计。没有用不同提取下的 \(J\) 互相替换，也没有把 (2) 的同层导数系数一给 [#327 P1](../physical-secondlog327/Pressure.md) 的逐层移动正紧端点。原峰的 \(T\) 未必已进入任何一个起效范围。

* 在固定耦合的紧 Maxwell 对照里，长边 \(x\) 的非零光子动量可给真能量 \(2\pi/x\)。它不满足 Transfer (2) 在全部长边上统一排开非零标记的前件。固定物理盒先加细的平坦角发散问题另见 [#167 §13](../physical-replica167/README.md)。本页不从普通正性推出这种排除。
* Banks–Zaks 或热边界 \(\mathcal N=4\) 的固定形状共形谱本身不给 Transfer (1) 的正压强接触及 (2) 的初始间隔。物质、费米边界和换轴正性须按各自表核查，本页不排除逆长度能级。
* 固定 \(Z_c=1/T_c\) 的解禁闭临界盒沿物理层有 \(Z_c/u_n\to0\)。这里单位旁观边固定在该层，未取上述短边塌缩极限，因而没有控制三维临界模。

普通热表的中间率对照见 [Model](Model.md)，真换轴及联合余类的全部细节见 [Fourier](Fourier.md)。在本目录执行 `python3 -IB twoslopecheck.py`。只核查有限代数、截断与角和，不核验无穷极限、物理前件或 Wilson 质量隙。
