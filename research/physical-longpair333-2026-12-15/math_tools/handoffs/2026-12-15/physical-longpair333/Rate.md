# 从局部正测度到逐份平移和两侧导数的定量界

2026-12-31。接 [TwoSlope (1)–(4)](TwoSlope.md)。仍固定同一张实表，保留该页所有物理前件和限序，允许首簇有任意重数。取常数 \(C_0\ge1\) 使长端 \(0<B_s=e^{\mu s}q(s)\le C_0\)，定义
\[
          \tau_s=\frac{1+\log(C_0/B_s)}{s}\ge 1/s,\qquad \tau_s\to0.
\]
则有表依赖的 \(c,C>0\) 使
\[
 \boxed{\quad
 \max_{i\le J}|e^{\mu a} f_i(s+a)-f_i(s)|
 \le C q(s)(\tau_s |a|+e^{-cs})\qquad(|a|\le1/(4\tau_s)).
 \quad}                                                          \tag{23}
\]
特别
\[
 \boxed{\quad
 \left|\frac{-q'_\pm(s)}{q(s)}-\mu\right|
  +\left|\frac{-s q'_\pm(s)}{q(s)\log(1/q(s))}-1\right|
                      \le C\tau_s.\quad}                         \tag{24}
\]
当 \(\mu=M\)，[Classes (46)](Classes.md) 给 \(\tau_s=O(\log s/s)\)。当 \(z_1>0\) 有 \(\tau_s=O(1/s)\)。一般中间率且 \(z_1=0\) 时不预定 \(\tau_s\) 的多项式速度。这里导数是固定表上的两侧导数，没有改用移动正紧点的逐层极限。

## 1　对允许碰撞的有序实根作估计

给定 \(n\) 和 \(L\)。设 \(-1\le t\le1\) 上有 \(n\) 个排序的实数 \(X_i(t)\)，对 \(1\le k\le n\) 各有 \(C^n\) 函数 \(g_k\) 满足
\[
 \|g_k\|_{C^n}\le L,\qquad
 \left|g_k(t)-\sum_i X_i(t)^k\right|\le\varepsilon,\qquad
                 0<\varepsilon\le1.
\]
则
\[
       \max_i|X_i(t)-X_i(0)|\le C_{n,L}(|t|+\varepsilon^{1/n}).
                                                                    \tag{25}
\]
无需假设实际根光滑。以下给出归纳证明。

单根由均值定理成立。设 \(n\ge2\)，各根由平方和一致有界。先减真实均值，使根为 \(Y_i\)，均值变化至多 \(C(|t|+\varepsilon)\)。由二项式，每阶中心幂和仍有 \(C^n\) 上端为常数、误差 \(C\varepsilon\) 的逼近，记为 \(h_k\)。写 \(R^2=\sum_i Y_i(0)^2\)。则 \(h_2+C\varepsilon\ge0\)，且
\[
        |h_2'(0)|\le C(R+\sqrt\varepsilon),\qquad
        \max_i|Y_i(t)|\le C(R+\sqrt\varepsilon+|t|).
\]
第一式将二阶 Taylor 式按导数反向取步 \(\min(1,R+\sqrt\varepsilon)\)，用非负性。第二式再用同一 Taylor 式。若 \(R\le K(|t|+\varepsilon^{1/n})\)，即得 (25)。常数 \(K\) 在后面固定足够大。

否则令 \(r=c_0R\)，\(c_0>0\) 只依赖 \(n,L\)，使 \(r\le1\)。在 \(|u|\le1\) 看 \(Z_i(u)=Y_i(ru)/R\)，以及 \(G_k(u)=R^{-k}h_k(ru)\)。各 \(Z_i\) 有界，故 \(G_k\) 有界，幂和逼近误差至多 \(C\varepsilon/R^n\le C/K^n\)。各 \(G_k^{(n)}\) 有统一上端，因为 \(r^n/R^k\le C\)。低阶导数也有统一上端。在中心按 \(n-1\) 次 Taylor 展开，以区间内 \(n\) 个固定不同节点的值和有界余项求出各 Taylor 系数，再对各导数积分即可。

在 \(u=0\) 有 \(\sum Z_i=0,\ \sum Z_i^2=1\)，故相邻两根中至少有一对相距 \(c_n>0\) 或更多。依此分成两组。在有界实区间外加固定余量作矩形，两组之间以缝隙中垂线分隔，矩形高度上下各一。两条矩形边界到每个实际零点的距离有固定正下端。把 \(G_1,\ldots,G_n\) 代入 Newton 公式作首一多项式 \(H(u,z)\)。系数的 \(C^n\) 范数有界，距真实多项式系数至多 \(C\varepsilon/R^n\)。先令 \(K\) 足够大再取固定小 \(u_0>0\)，在 \(|u|\le u_0\) 的两条边界上，\(H(u,\cdot)\) 与真实多项式均与 \(u=0\) 的真实多项式足够近，模长有固定下端，所围根数不变。这里仅用同一围道上的多项式连续变形，实际根本身无需随 \(u\) 连续。

对任一组取相应矩形边界 \(\Gamma\)，以下实函数
\[
             \frac1{2\pi\mathrm i}\int_\Gamma
                     z^j\frac{\partial_z H(u,z)}{H(u,z)}\,dz
\]
的 \(C^n\) 范数一致有界，换成真实多项式时误差至多 \(C\varepsilon/R^n\)，而后者恰为本组真实 \(j\) 阶幂和。若组大小为 \(b<n\)，将 \([-u_0,u_0]\) 放至单位段后归纳，取 \(K\) 使 \(|t|/r\le u_0\)，本组有序 \(Z_i\) 的变化至多
\[
          C\big(|t|/r+(\varepsilon/R^n)^{1/b}\big).
\]
乘回 \(R\)，用 \((\varepsilon/R^n)^{1/b}\le(\varepsilon/R^n)^{1/n}\)，得 (25)。各组在原排序占固定的连续编号，故重根也已覆盖。

## 2　用正测度控制同一个放大区间

令 \(a=t/(4\tau_s)\)，\(|t|\le1\)，取
\[
 X_i(t)=e^{\mu a}f_i(s+a)/q(s).
\]
固定 \(b\in(0,\mu)\)。将主稿 (4) 的测度平移到 \([0,b]\)，记为 \(\nu_k\)。对 \(1\le k\le J\)，实际幂和与
\[
       g_k(t)=\frac{k!}{B_s^k}
              \int_{[0,b]}e^{-(s+t/(4\tau_s))v}\,d\nu_k(v)
\]
相差 \(O(e^{-c s})\)，因为 \(s+a\ge3s/4\) 且 \(\log B_s=o(s)\)。

这些函数在单位段有统一 \(C^J\) 上端。取 \(K>2J+2\)。在 \(v\le K\tau_s\) 上，各阶导数的绝对值均只多固定常数乘 \(g_k(0)\)，由正性和主稿 \(\max |f_i|\le C q\) 知有界。在其余部分，用 \(s\tau_s\ge1\) 得
\[
 (v/\tau_s)^j e^{-3sv/4}\le C_j e^{-sv/2}\le C_j e^{-Ks\tau_s/2},
 \qquad B_s^{-k}=C_0^{-k}e^{k(s\tau_s-1)} .
\]
有限测度的积分仍有界。故 (25) 直接给 (23)，只需缩小一次指数常数。对第一份以 \(a=\pm e^{-cs/2}\) 的两条割线夹住 \(q'_\pm\)，再用 \(e^{-\mu a}=1-\mu a+O(a^2)\)，即得 (24) 第一项。第二项用 \(s^{-1}\log(1/q(s))=\mu+O(\tau_s)\)，分母有正下端。此证明没有把有号一次幂和的导数当成压强的导数。

## 3　各个偶数窗可取明确宽度

沿 [Fourier §5](Fourier.md) 的匹配热时 \(Pq(s)=1\)，联合余类 \(\mathcal I\) 包括 \(Q_1=Q_2=1\) 的整张表。取 \(\min(x/Q_1,y/Q_2)\ge C_*\log P\)，常数充分大。**每个固定正偶数** \(k\) 都有常数 \(L_k,c_k,C_k>0\)，使
\[
 \boxed{\quad
 c_k\le Q_1Q_2\sum_{\substack{i\in\mathcal I\\|d_i-k\mu|\le L_k\tau_s}}
                            e^{-s d_i}\le C_k,\qquad
 \left|\log\!\left(\frac{Q_1Q_2}{P^k}
     \#\{i\in\mathcal I:|d_i-k\mu|\le L_k\tau_s\}\right)\right|
                      \le C_k s\tau_s .\quad}                     \tag{26}
\]
因而当 \(\mu=M\) 时可以取宽度 \(O_k(\log\log P/\log P)\)，计数误差至多对数的固定幂。若 \(z_1>0\)，则窗宽可取 \(O_k(1/\log P)\)，计数为 \(\asymp_k P^k/(Q_1Q_2)\)。这里的 \(z_1\) 指主稿 (1) 的第一份极限。真归首能量也成立，必要时放大窗宽常数。以下给出证明。

将
\[
       Q_1 Q_2\sum_{i\in\mathcal I} e^{-s d_i}\delta_{e^{-d_i}}
                 =\pi
\]
视为 \([0,1]\) 上正测度。对全部整数 \(0\le l\le s\)，[Fourier (21)](Fourier.md) 与主稿 (8) 一致给出
\[
        \int z^l\,d\pi(z)=H_{s+l}(P)+O(e^{-c_1s}).                 \tag{27}
\]
这里在 Fourier §3、5 中用 \(s\le t=s+l\le2s\)，所有 \(U\ge2t\) 的小时间上端只用 \(q(U)\le q(2s)\)。当 \(D\) 在固定小段时，预先将 \(C_*\) 加倍可保证 \(D t\le\min(x',y')\)。大时间上端只需各长度至少为充分大常数乘 \(\log P\)，所以误差仍为 \(P^{-1+o(1)}\)。主稿 (8) 用 \(P q(s+l)\le1\)。在 \(l=0\) 由 (27) 得 \(\pi([0,1])\le C\)。

固定 \(b=\mu/3\)。对每个正整数 \(j\)，定义正测度 \(\sigma_j\) 为
\[
 P^j e^{-sE}\,\mathcal A_j|_{[j\mu,j\mu+b]}(dE)
          \quad\text{经}\quad E\mapsto z=e^{-E}\quad\text{的像}.
\]
由 (4) 和第 2 节的同一分段估计有
\[
 \begin{split}
 \int z^l\,d\sigma_j(z)&=P^j A_j(s+l)+O_j(e^{-b s/2}),\\
 \|\sigma_j\|&\le C_j,\qquad
     \int (z-e^{-j\mu})^2 d\sigma_j(z)\le C_j\tau_s^2 .
 \end{split}                                                       \tag{28}
\]
首式用 \(P^j e^{-j\mu s}=B_s^{-j}=e^{o(s)}\)，误差对 \(l\ge0\) 一致。末式用 \(|z-e^{-j\mu}|\le E-j\mu\)，在 \(E-j\mu\le K\tau_s\) 上直接支付，其余用第 2 节的二阶估计，取 \(K>2j+2\) 即可。偶数 \(k\) 时 \(\|\sigma_k\|\ge1/k!-o(1)\)，由 \(P f_1(s)=1\) 即得。

置 \(z_*=e^{-k\mu}\in(0,1)\)，\(n=\lfloor c_2/\tau_s\rfloor\)，\(m=\lfloor n z_*\rfloor\)，其中 \(c_2>0\) 固定充分小。考虑实多项式
\[
            W(z)= (z/z_*)^m ((1-z)/(1-z_*))^{n-m}.
\]
在 \([0,1]\) 上有 \(0\le W\le2\) 于大 \(n\) 成立，任一固定远离 \(z_*\) 的闭集上 \(W\le C e^{-c n}\)，且对每个固定 \(D>0\)，在 \(|z-z_*|\le D\tau_s\) 上 \(W\to1\) 一致。确实 \(\log W\) 在 \(m/n\) 达最大，距 \(z_*\) 至多 \(1/n\)，在 \(z_*\) 处值为零、导数有界，二阶导在该点固定邻域为 \(O_k(n)\) 且全开段至多 \(-c_k n\)。\(W\) 与 \((z-z_*)^2W\) 两者的幂基系数和均至多 \(e^{C'_k n}\)，最低次数至少 \(m\ge n z_*/2\)。

对这两只多项式 \(V\)，有
\[
          \int V\,d\pi=\int V\,d\sigma_k+O_k(e^{-c_3 n}).           \tag{29}
\]
先令 \(c_2\) 足够小使 \(n+2\le s\)，且 \(e^{C'_k n}\) 能由 (27) 和 (28) 中的指数支付。主稿 (2) 在固定步一及 \(q\) 单调性给
\[
         P\max_i|f_i(s+l)|\le C e^{-\mu l/2}\qquad(l\ge0).
\]
故在 (27) 的 \(H_{s+l}\) 中只留 \(j\le K_0\) 次，余项费用至多 \(C_{K_0} e^{-(K_0+1)\mu m/2}\) 于 \(l\ge m\)，取固定的 \(K_0\ge k\) 充分大仍能支付系数和。按 (28) 各阶换成 \(\sigma_j\)。当 \(j\ne k\) 时各支撑均离 \(z_*\) 有固定正距离，故其积分至多 \(C e^{-c_3 n}\)。这证明 (29)，没有对无限多阶统一使用 (4)。

先用 (28) 的二次矩和偶数质量下端，取固定 \(D\) 充分大，\(\sigma_k\) 在 \(|z-z_*|\le D\tau_s\) 至少有固定正质量。因此由 (29)
\[
        \int W\,d\pi\ge c_k>0,\qquad
        \int (z-z_*)^2 W\,d\pi\le C_k\tau_s^2,
\]
其中 \(e^{-c_3 n}=o(\tau_s^2)\)。取更大的固定 \(D'\)，则 \(W d\pi\) 在 \(|z-z_*|\le D'\tau_s\) 上仍有固定正质量。用 \(W\le2\)，再在该段取对数，得 (26) 第一式。窗内单份热权为 \(e^{-k\mu s+O_k(s\tau_s)}\)，而 \(\mu s=\log P+\log B_s\)，\(|\log B_s|\le C s\tau_s\)，故第二式亦成立。

## 4　单长轴的同一估计

在 [#330 Count](../physical-rates330/Count.md) 的一根长轴、两根固定旁观边的正支上，把 \(q(s), f_i(s), P\) 分别替换为该文的 \(B(s),-d_i(s),t\)，字母 \(B_s\) 在本页仍指乘 \(e^{\mu s}\) 后的量。该文 (C4) 及 §4 的最高次系数正性，按主稿 (13) 后的光滑截断直接给 (4)。因此 (23)–(24) 逐字适用。特别 \(\mu=M\) 时由 [#329 Real (C)](../physical-propagate329/Real.md) 得同一 \(O(\log s/s)\) 的两侧导数精度。

单长轴的无角色总和也有 (26)，将 \(Q_1Q_2\) 替为一。此时 (27) 直接来自 #330 Count (C3)，因为 \(s\asymp\log t\)。进一步允许任意固定或增长的纵模数 \(Q\le t/(C_*\log t)\)，取 [#329 Mass (36)](../physical-propagate329/Mass.md) 的任一纵余类，(26) 的 \(Q_1Q_2\) 可替为 \(Q\)。为核对 (27)，对非零插入约分为阶 \(d\)，按 #329 Mass §4 读普通空间 \(d(s+l)\)、热时 \(t/d\) 的余缝。若 \(d\ge D_0\) 固定充分大、\(C_*\) 充分大，按 #329 Mass (40) 的证明，两长轴均超过充分大常数乘 \(\log t\)，插入读数距 \(J\) 至多 \(O(t^{-4})\)。若 \(2\le d<D_0\)，新空间 \(v=d(s+l)\)，其首簇平凡，且
\[
       (t/d)\max_{i\le J}|d_i(v)|\le C t e^{-\mu v}
                                      \le t^{1-d+o(1)}.
\]
普通余部由 #329 Mass (34) 和有界对角迹从 \(v\) 延至 \(t/d\)，只有 \(O(e^{-c t})\)。原空间的前 \(J\) 份平凡，距离 \(J\) 的总误差也指数小。每个小阶至多有 \(d\) 个角，联合反演给 (27)。若带 #329 Mass 的有理双横空间缝，换基后仍只有普通空间的一道时间缝。零次插入与普通空间的误差至多是另一方向普通尾的两倍，同样从 \(s+l\) 延至 \(t\) 即可。该推论仍只用于单层固定表。
