# 保持全部空间平移的单片近等分硬号

2026-12-17。DK97–105。合并 [DK76–79](SLICE.md)、[DK85–87](HARD.md) 及 [DK91–94](BIANCHI.md)。现取 \(r=\lfloor\beta^{1/10}\rfloor,\ M=o(\sqrt r)\)。仍在 DK53 的同一批好壳上，例外壳概率至多 \(Ce^{-cV^{1/8}}\)。

**结论。** 任取固定 \(0<\epsilon<1/8\)。有一组预定的 \(M\) 个硬号 \(A^{\rm sp}\)，只读原 \(-L/8\) 空间片，点规、中心及**片内全部空间平移**不变。它在同一张典型壳上的两份读数满足
\[
 \boxed{\begin{aligned}
 &\Pr_E(A^{\rm sp}(U)=i,\ A^{\rm sp}(U')=j)
                         \in[(1-\epsilon)/M^2,(1+\epsilon)/M^2],\\
 &1-\Gamma^{\rm sp}_m\le C_\epsilon[(m M^2/r)^{1/3}+r^{-1/2}],\\
 &\dim\mathbf1_{(0,\,C_\epsilon M^2/r]}(I-T)\big|_{\rm 反对称}\ge cM^2 .
 \end{aligned}}\tag{DK97}
\]
第二行按原双律的边缘概率归一，含换序负票。第三行仍有 DK87 的共同硬号系数重叠。这个版本把 DK90 的对数费用改回 \(M^2\)，换来了全部空间平移对称。与原真号仍有时间平移及留存时长的差别。

## 1　切向导数集中

记 \(N=L^3,\ K_0=\sqrt{Nr^3}\)。沿用 DK76 的 \(H_s=K_0^{-1}\sum_y\psi(G_y)\)，\(Y=K_0^{-1}\sum_xY_x\)，\(Y_x=\sum_a F_{x,a} Z_{x,a}\)，\(Z_{x,a}=Q_x' V_{x,a}-F_{x,a} R'_x\)。其中每个 \(R'_x\) 只动一个时间边。设
\[
 D=Y^*1,\quad J_s=YH_s,\qquad
 \theta_y=\operatorname{tr}\nabla^2\psi(G_y),\qquad
 c_r=\frac{18}{r^3}\sum_y\alpha_{0y}^2
     \int_0^\infty\frac{3+2\sigma^2 u^2}{(1+\sigma^2u^2)^{3/2}}p(u)du .
\]
\(\sigma,p\) 来自 DK81。由格化剖面的重叠及 \(0<c\le\sigma\le C\)，有 \(0<c\le c_r\le C\)。要用的加强为
\[
                  \|D\|_{2,E}\le C,\qquad
                  \|J_s-c_r\|_{2,E}\le C/\sqrt r .
 \tag{DK98}
\]
第一式已由 DK76 的不交正交得到。对第二式，定义
\[
 A_{xy}=Y_x\psi(G_y),\qquad
 B_{xy}=A_{xy}-18\alpha_{xy}^2\theta_y .
\]
只有两小盒连余量相交时这两项才可能非零，记为 \(x\sim y\)。每个第一指标只有 \(Cr^3\) 个这样的第二指标。DK53、69、77 的估计给 \(\|B_{xy}\|_{4,E}\le C\)。具体地，\(Q_x'\) 有八范上端，\(F_{x,a},V_{x,a}G_y\) 有十六范上端。后一项的直接块和路径旋转用 DK53 的面距十六范，二阶的 \(V_{x,a}^2G_y\) 可用 DK77 的逐场界。

若另一对 \(u\sim v\) 的小盒连余量全部避开首对，则
\[
         |E_E B_{xy}B_{uv}|
                \le C(V^{-1/8}+\beta^{-1}+r^2/\sqrt\beta).
 \tag{DK99}
\]
需核对的是 \(B_{uv}\) 也含第二份场。为此取第一份稠密时间边组 \(\bar R,\bar Q,\bar H\) 避开所有横跨的小盒，按 DK42 只多至多 \(O(V^4)\) 种选择。对不读这些时间边及第二份单根 \(R_x'\) 的测试 \(f\)，切向场
\(\bar Q R_x'-Q_x'\bar R\) 的分部给
\[
       E_E Q_x'\bar H f=E_E\bar Q H_x' f.
\]
于是 \(|E_E(Q_x'-18)f|\le C(V^{-1/8}+\beta^{-1})\|f\|_{2,E}\)，因为 \(\bar H-18\) 逐场小，\(\|H_x'-18\|_{2,E}\le C/\beta\)，其余用 DK41–42。这里选
\(f=\sum_a F_{x,a}V_{x,a}\psi(G_y) B_{uv}\)，它二范有界。之后重复 DK77 的稠密储备分部，取第二份储备避开各盒，\(V_{x,a}\) 也不动 \(B_{uv}\)。二阶链式展开中 \(\nabla^2\psi\) 有界，第一式的两个导数误差均至多 \(Cr^2/\sqrt\beta\)。这给 DK99。

对 \(K_0^{-2}\sum_{x\sim y} B_{xy}\) 求平方，四盒里前后两对相交的指标至多 \(CNr^9\) 个，其余用 DK99。因此平方期望至多 \(C(r^3/N+V^{-1/8}+\beta^{-1}+r^2/\sqrt\beta)\)。剩下的是 \(N^{-1}\sum_y\theta_y\) 乘确定的 \(18r^{-3}\sum_y\alpha_{0y}^2\)。\(\theta_y\) 是 DK85 所控制的有界径向函数。若两个盒心距超过 \(Cr^3\)，第二个读数只在第一个的 \(\Xi\) 内，所以任意这种两点的中心乘积期望绝对值至多 \(C/r\)，中心取 \(c_r\) 定义中的积分。较近的至多 \(CNr^9\) 对按常数计，该平均的平方误差至多 \(C(r^9/N+1/r)\)。合并即得 DK98。

## 2　两份相位的区间精度

用撇号表示副本对换。\(Y H_s'=Y'H_s=0\) 精确成立。还要
\[
                         \|Y'D\|_{1,E}\le C .\tag{DK100}
\]
展开 \(D=K_0^{-1}\sum_x(H'_x s_x-Q'_x m_x)\)，其中 \(m_x=\operatorname{tr} M_x\)。只有相交的 \(CNr^3\) 对 \(Y_y'\) 与该括号非零。每个导数项一范有界。确实 \(V_{y,a}'\) 作用在一根 \(H_x'\) 或 \(Q_x'\) 上只读有限度数，\(Dg\) 有界，\(\|w_y\|_\infty\le C/r\)。单时间边 \(R_y\) 作用在 \(s_x,m_x\) 上的四范由 DK49、57 的逐根导数版本及 Hölder 控制。具体地单根 \(D_i F_x\) 的八范至多 \(C\)，直接块为有限项，树项至多 \(C r/\sqrt\beta\) 由 DK48。单根 \(D_i m_x\) 逐场至多 \(C(r+r^{-2})/\sqrt\beta\)，由 DK57 的迹交叉计数。其余 \(Q_y,s_y',F_y'\) 用 DK53。相加后除 \(K_0^2\) 即证。

选固定频率 \(t\ge1\)，\(\Theta=tH_s\bmod 1\)。对圆上长 \(a\) 的区间 \(I\)，取 \(g_I=\mathbf1_I-a\) 的一周期原函数 \(G_I\)，使 \(\|G_I\|_\infty\le 2a\)。由切向分部，对 \(Y\) 不动的任意有界 \(f\)，
\[
         E_E J_s g_I(\Theta) f=t^{-1}E_E D G_I(\Theta) f .
 \tag{DK101}
\]
用到的 \(f\) 均为另一份空间片或第一份远片的读数。可先光滑逼近片读数。区间指示按有界光滑逼近，使端点也按指定的半开约定取极限，原函数一致有界。这样的逼近先在一维圆上作，故不必预设相位无原子。以下 \(L_0=|D|\)，对 \(Y'\) 用乘积法则时可先用 \(\sqrt{D^2+\delta^2}\) 后令 \(\delta\downarrow0\)。

记 \(\eta=C/\sqrt r\) 为 DK98 误差。由 DK101 取 \(f=1\)，有
\[
  |\Pr_E(\Theta\in I)-a|\le C(a/t+\eta),\quad
  E_E L_0{\bf1}_{\Theta'\in I}\le C(a+\eta).
 \tag{DK102}
\]
第二式直接在第二份对 \(L_0 G_I(\Theta')\) 用 \(Y'\) 分部，右端出现 \(D' L_0-Y' L_0\)，由 DK98、100 控制一范。把 \(J_s'\) 换成 \(c_r\) 只损失 \(C\eta\)。

取 \(a=1/M\)，对任意两个这样长的区间 \(I,J\)，写 \(b=\Pr_E(\Theta\in I,\Theta'\in J)\)，\(b'=\Pr_E(\Theta'\in J)\)。用 DK101 取 \(f={\bf1}_{\Theta'\in J}\)，得
\[
   |b-a b'|\le C\{(a/t)(a+\eta)
                      +\eta(\sqrt b+a\sqrt{b'})\}.
 \tag{DK103}
\]
这里 \(J_s-c_r\) 与区间乘积按二范配对。因 \(\eta/a=o(1)\)，由 DK102 得 \(b'\le Ca\)，再将 \(\eta\sqrt b\) 先按 \(b/2+C\eta^2\) 吸收得 \(b\le Ca^2\)。带回有 \(|b-a^2|\le C a^2/t+o(a^2)\)。故取固定充分大的 \(t=t(\epsilon)\) 后，按 \(A^{\rm sp}=1+\lfloor M\Theta\rfloor\) 得 DK97 第一行。

## 3　时间与反查

每个基本更新至多影响 \(Cr^3\) 个小盒。由 DK70、76 与 SC17，
\(\langle H_s,(1-T)H_s\rangle_E\le C/r\)。起点距内部或绕回切点小于 \(\delta\) 的壳概率至多 \(CM\delta+C\eta\)。此处对整个切点邻域的并集一次用 DK101，均值为至多 \(2M\delta\)，零均值原函数上端至多两倍该长度。故
\[
 \Pr_E(A^{\rm sp}(U_m)\ne A^{\rm sp}(U_0))
        \le C[M\delta+\eta+t^2m/(r\delta^2)] .\tag{DK104}
\]
取 \(\delta=(t^2m/(Mr))^{1/3}\)。DK97 第一行给 \(p_j^{\rm sp}\asymp1/M\) 及壳上各楔积列平方范数的共同正下端。按 DK87 取 \(m=\lfloor c_\epsilon r/M^2\rfloor\) 并用 SC4 扣固定，得余下两行。

对另一对片 \(\mathcal S'\) 的任意预测 \(\widehat A\)，DK101 还可让区间由 \(\widehat A\) 选取，因 \(Y\) 不动该对片。逐个指示加总，原函数仍至多 \(2/M\)，故
\[
  |\Pr_E(A^{\rm sp}=\widehat A)-1/M|
                  \le C/(tM)+C/\sqrt r .\tag{DK105}
\]
因此即使保留原单片可见性、全部空间平移、近等分、典型壳内成对近独立和大量共同正慢谱，仍可能与原号的时间平移性质完全不合。这里 \(t\) 只控制读数的周期，不是物理时长或辅助步数。
