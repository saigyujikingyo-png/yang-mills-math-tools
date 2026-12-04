# 第 29 轮　隔一格的双磁面，整张时间表同时响应

固定普通四维各向同性纯 SU(2) Wilson，有限 \(\beta\ge2\)，先在普通偶空间盒取时间真空，再扩三个空间周期，取任一所得局域聚点。沿用[时间表下端](seed26-explore.md)及[扇形配对](../radial-contrast/SECTOR.md)。以下新步骤只在真实空间面上删一张作用面，给定它四条边以外的全部原链接。没有时间预测或新增抽样。

## 1　固定布局与共同下端

记 B 为原点 yz 面半迹，\(B'=\tau_z^2B\)。用
\[
 F(v)=v\quad\text{或}\quad v+T_{12}(v)/44,
 \qquad C=1\quad\text{或}\quad 45/44.
\]
两面之间留一格。令 U 为 x 平移，P 为正规化时间转移，\(h\ge1\)。任取有限非空时间集合 \(I\subset\mathbb N_0\)，\(k=|I|,\ n=\max I\)，允许最早时刻严格为正。令
\[
 v_h=(U^h-U^{-h})F(B),\qquad
 Wp=\sum_{j\in I}p_jP^jv_h,\qquad
 Lp=\frac12\sum_{j\in I}p_j (U^{h+j}-U^{-h-j})F(B).
\]
用[第 28 轮证明 (3)、(6)](seed28-proof.md)的 \(A_0,\gamma,\rho,N\)，置
\[
 \lambda=\frac{\gamma^4(1-\rho^4)\rho^{4n}}{2A_0^6},\qquad
 \epsilon_*=\min\left(\frac1{2\sqrt k},\frac{\lambda}{8C k A_0\beta}\right).
\]
第 2 节给出两种可预选的实多项式 H。两种都只需一把
\[
 Y=F(B)H(B'),\qquad
 Gp=\tfrac12\sum_{j\in I}p_j(U^{h+j}-U^{-h-j})Y .
\]
第一种 H 严格没有零次绕行，第二种同时没有平凡 SU(2) 角色。F 在两种展开中也都无常数。因此用非零绕行展开并把两个基点用空间路径连接，半迹乘法公式只产生各自经过两张面的闭路。次数随时间表增加，z 支架始终为 \([0,3]\)。

令 T 为第 2 节给出的系数代价，第一种恒为 1。取整数 \(b\ge\beta\)，记
\[
 M=\frac{\sqrt{N/2}}{\beta}
       + C\left(\sqrt{3/2}\,3^{7b}T+\tfrac12\right).
\]
对所有实或复系数，同时有
\[
 \boxed{\quad
 \Re\langle Wp,Gp\rangle\ge\frac{\|Wp\|^2}{4\sqrt2},\qquad
 \|Gp\|\le M|p|_2,\qquad
 \frac{\|\Pi_{\mathrm{ran}G}Wp\|^2}{\|Wp\|^2}
 \ge\frac{\lambda}{32\beta^2 M^2} .\quad}                    \tag{1}
\]
最后一式取 \(p\ne0\)。例如 \(I=\{D,D+a,\ldots,D+da\}\) 且 \(D\ge1\)，同一张预选空间表适用于所有慢 Ritz 方向及其任意线性组合，压缩步长随意。用的是 k 列共同投影，每个方向可在表中按自身系数组合。未要求一根固定向量对二维子空间处处非零。

## 2　把常数一放到第二张真实面上

设 \(\chi_j=U_j\) 为维数 \(j+1\) 的 SU(2) 角色，这里的 \(U_j\) 为第二类 Chebyshev 多项式。取偶整数 \(m\ge\max(2,2b)\)，令
\[
 E(v)=\sum_{i=0}^{2m}\frac{(-\beta v)^i}{i!},\quad
 P_j(v)=\chi_j(v)E(v),\quad
 a_j=\int_0^\pi P_j(\cos\theta)\frac{d\theta}{\pi},\quad
 d_j=\int_0^\pi P_j(\cos\theta)\frac{2\sin^2\theta\,d\theta}{\pi}.
\]
只用 \(j=m,m+2\)。写 \(Z_j=P_j/a_j,\ u_j=d_j/a_j\)。
因 \(\chi_j(\cos\theta)=1+2\sum_{i=1}^{j/2}\cos(2i\theta)\)，每个偶幂 \(v^{2r}\) 对 \(a_j\) 的贡献在零与一之间，且随 j 非减。奇幂没有贡献。于是
\[
 1\le a_m\le a_{m+2}\le 3^b,\qquad
 d_j=(j+1)\sum_{r=0}^{\lfloor(2m-j)/2\rfloor}
    \frac{(\beta/2)^{j+2r}}{r!(j+r+1)!}.
\]
后式可用 \(2\sin^2\theta\,\chi_j=\cos(j\theta)-\cos((j+2)\theta)\) 直接积分。P 的偶频系数非负，故 \(d_j\le a_j\)。按相同 r 比较两行，
\[
 0<u_{m+2}\le\frac{(\beta/2)^2}{(m+1)(m+2)}u_m\le u_m/16,
 \qquad u_m\ge(\beta/2)^m/(3^b m!).
\]
以下都是有限多项式，次数至多 \(3m+2\)。

* **只用非零绕行**，取 \(H=1-Z_m,\ T=1\)。在 \(T_i\) 展开中常数严格消失。其 Haar 均值为 \(1-u_m\)，保留了平凡角色。
* **同时消掉平凡角色**，取
  \[
    t=\frac{1-u_{m+2}}{u_m-u_{m+2}},\qquad
    H=1-t Z_m-(1-t)Z_{m+2},\qquad
    T=4\cdot3^b m!(2/\beta)^m .
  \]
  两种平均都为零。因 \(1\le t\le 2/u_m\)，有 \(|t|+|1-t|\le T\)。F 的相应断言来自 \(2T_{12}=\chi_{12}-\chi_{10}\)。

令
\[
 D_j=3^b(j+1)\left\{\left[\frac{(5b/2)^j}{(j+1)!}\right]^4
                +\frac{b^{2m+1}}{(2m+1)!}\right\},\qquad
 \epsilon=T\max(D_m,D_{m+2}).
\]
在所选版本中递增偶 m，直到 \(\epsilon\le\epsilon_*\)。固定 b 时即使第二版乘上 \(m!(2/\beta)^m\)，两项仍趋零，故必停。可把选阶式中的 \(2/\beta\) 换成 1、\(\epsilon_*\) 中的 \(\beta\) 换成 b，得到紧区间共同阶数。多项式系数仍按实际耦合计算。

**表长费用。** 固定 b 及 F，由阶乘上下界，
\(\log D_j\le-2m\log m+O_b(m)\)，第二版也有 \(\log T\le m\log m+O_b(m)\)。
因 \(k\le n+1\)，\(\log(1/\epsilon_*)=O_{b,F}(n+1)\)。
故所需偶数 \(m=O_{b,F}((n+1)/\log(n+2))\)，两版 (1) 的平方下端都至少为 \(\exp[-O_{b,F}(n+1)]\)。
例如基本面、\(\beta=2,b=3\)，时刻 \(1,2,3\) 的两版分别可取 \(m=40,68\)，次数至多 120、206。三个时刻都已离开零层。

**非接触估计。** 令 \(\mathcal E'\) 为 B' 四条边以外的全部原边。对上述两种 H 都有
\[
 \boxed{\qquad \|E[1-H(B')\mid\mathcal E']\|_\infty\le\epsilon .\qquad}        \tag{2}
\]
给定外部，删去 B' 的作用后四边独立，各边密度正比于 \(e^{h w\cdot u}\)，\(0\le h\le5\beta\)。因为除被删面之外，没有作用面能同时触及这四边中的两根。每边的 j 次表示平均为一个酉矩阵乘标量，标量模至多 \((h/2)^j/(j+1)!\)，由 \(I_{j+1}(h)/I_1(h)\) 的正级数逐项比较即可，见[删面计算](seed16-explore.md)。因此
\[
 |E[e^{-\beta B'}\chi_j(B')\mid\mathcal E']|
 \le e^\beta(j+1)\left[\frac{(5\beta/2)^j}{(j+1)!}\right]^4 .
\]
前因子来自删面归一比。用指数余项
\(\|E(v)-e^{-\beta v}\|_\infty\le 3^b b^{2m+1}/(2m+1)!\)，除以 \(a_j\ge1\)，按系数绝对和即得 (2)。整步可在大普通圆上作条件积分，亦可直接用极限态的局域 Gibbs 条件律。这里“非接触”只要求被配对原词不读取第二张面四边。第一张面没有删掉。

## 3　同一组空间列覆盖全部时间方向

把 \(Lp=\sum_x c_x U^xF(B)\) 写开。各位置不同，\(\|c\|_2^2=|p|_2^2/2\)，\(\|c\|_1\le\sqrt k|p|_2\)。令 \(R_p=\sum_j p_j\tau_t^j v_h\) 为原场臂，则
\[
 \|R_p\|_2\le\sqrt{2k}A_0|p|_2/\beta,\qquad
 E[R_p\mid X_0]=Wp,\qquad
 \|Wp\|^2\ge\lambda |p|_2^2/\beta^2 .
\]
第一项用 x 正转移及 \(F(B)-F(1)\) 的二矩，末项由时间表下端补零。每个 x 上，\(R_p\) 与 \(U^xF(B)\) 都不读取 \(U^xB'\) 四边，故由 (2)
\[
 |\langle Wp,Gp-Lp\rangle|
 \le C\epsilon\|c\|_1\|R_p\|_2
 \le\frac{\lambda}{4\sqrt2\,\beta^2}|p|_2^2 .
\]
用[扇形配对 (1)](../radial-contrast/SECTOR.md)的
\(\Re\langle Wp,Lp\rangle\ge\|Wp\|^2/(2\sqrt2)\) 即得 (1) 的第一项。特别是每个时间系数都可以避开零时刻。这里先退回真实的 \(R_p\) 才用 (2)，不曾假设其条件期望 Wp 仍具有相同支架。

**费用。** 记 \(Z=1-H\)。给定一根边以外的一切，该边密度相对 Haar 至多 \(e^{12\beta}\)，因其只读六面。用 \(\int\chi_j^2=1\)，有 \(\|Z(B')\|_2\le3^{7b}T\)。对不同 x 的 \(U^x(FZ)\)，当 \(|x-x'|\ge2\) 时，两张第二面的四边集合不共享作用面。给定两组之外的一切，两组独立，各自适用 (2)，两张第一面已固定。因此交叉绝对值至多 \(C^2\epsilon^2\)。其余每行三项按普通 Cauchy。由此
\[
 \|Gp-Lp\|^2\le C^2(3\cdot3^{14b}T^2\|c\|_2^2+\epsilon^2\|c\|_1^2).
\]
再用[整线费用](seed27-explore.md)给出的 \(\|Lp\|\le\sqrt{N/2}|p|_2/\beta\)，得到 M。第一版的这个上端与 m、k 及 n 都无关。对 (1) 第一项作 Cauchy 并用时间表下端即得投影式。若用[旧半墙校正](seed27-proof.md)，在 x 奇表上把 \(r=\sqrt\lambda/(4\sqrt2\beta M)\) 换成 \([r-2^{-q-1}]_+/\sqrt2\) 即给 q 阶校正后平方份额的平方根下端。

## 4　与全部单面加性表严格分离

记 \(\mathcal A\) 为时零所有位置、方向的单个基本面函数与常数的闭线性包。两种 H 都满足
\[
 \boxed{\quad
 \|(1-\Pi_{\mathcal A})Gp\|^2\ge
 \frac{\gamma e^{-12\beta}}{4\beta^2}
      \operatorname{Var}_{\rm Haar}(H)\,|p|_2^2 .\quad}               \tag{3}
\]
这里 Haar 作用于一个 SU(2) 半迹。H 为非常数，第一版从最高项可见，第二版还可由 Haar 均值零和 (2) 得到。

在所有 x 中只取系数平方和较大的一个奇偶类。每个选中 x 取第一、第二面各自起点的 z 边。不同 x 至少相距二，同 x 的两根 z 边沿 z 相隔二，没有作用面能碰两根选边。给定其余全部原边后，选边条件独立。任一单面函数至多依赖一根选边。对每个选中 x，把两个因子各减去自己的条件均值后相乘，这些乘积互相正交，也与所有单面函数正交。它们在 Gp 中的系数正是对应的 \(c_x\)。第二因子的条件方差至少为 \(e^{-12\beta}\operatorname{Var}_{\rm Haar}(H)\)，由单边密度下端及方差的常数极小化。第一因子的条件方差取平均至少为 \(\gamma/\beta^2\)，见[私边下端](seed26-explore.md) §2–3。最后 \(\sum_{x\text{ 选中}}|c_x|^2\ge |p|_2^2/4\)，故得 (3)。

(3) 排除整张双面表只是单面线性重写的可能。(1) 仍然是未扣单面旧表的响应。两式不能推出扣净 \(\mathcal A\) 后的配对下端，尤其当目标本身就在旧表中时。若目标已经与某旧表正交，扣去该表保持配对且只减小成本。这里没有表长一致的正份额、物理质量下端或有限周期起效阈值。对任意固定有限表，未校正的严格余量可通过局域矩连续性传回充分大的普通真空柱。

[独立有理复算](seed29-explore.py)用两种基底核验平均、消元、费用、删面表示界、选阶、几何及条件正交。程序只用标准库，无写入。有限核算不代替原格反射与真空极限。
