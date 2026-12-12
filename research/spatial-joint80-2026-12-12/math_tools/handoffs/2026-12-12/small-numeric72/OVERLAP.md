# 首个五重态的中性 Wilson 读数

## 1　约化谱的真矩阵元

沿用 [INDEX (1)](INDEX.md) 的单位叉积算子 \(h\)，本页的 \(X\) 是原始标量坐标。取实对称无迹矩阵 \(W\)，\(\operatorname{tr}W^2=1\)。令
\[
 C=\operatorname{adj}(X^{\mathsf T}X),\qquad
 V=C-qI/3,\qquad A_W=\operatorname{tr}(W V).
\]
写 \(g_*\) 为归一真基态，\(P_*\) 为第一激发五维投影。下列量不依赖 \(W\)，并有
\[
 \begin{split}
 M&=\|P_* A_Wg_*\|\in(0.5857,0.5864),\\
 S&=\|A_Wg_*\|\in(1.12699,1.12708),\\
 D&=\|(q-\langle q\rangle_{g_*})g_*\|\in(2.6070,2.6074).
 \end{split}                                                        \tag{25}
\]
这些区间由 [check.py](check.py) 的 overlap 复核。逐步证明如下。

令 \(g,t_W\) 为 [MOMENTS](MOMENTS.md) 的归一试探波，后一项为 \(\operatorname{tr}(W T)\) 的归一版本。令 \(t_{*,W}\) 为 \(P_*t_W\) 的归一化。由五维不可约性，映射 \(W\mapsto P_* A_Wg_*\) 是 \(W\mapsto t_{*,W}\) 的实常数倍。确实实自伴部分为标量，实反自伴部分在奇数维有非零核，亦须为零。故
\(M=|\langle t_{*,W},A_Wg_*\rangle|\)，而 \(A_Wg_*\) 与标量子空间正交。

记 (19) 的两个整数多项式部分为 \(P_g,P_t\)，内积沿用 (23) 的三倍张量约定，令 \(G=(P_g,P_g),\ T_0=(P_t,P_t)\)，\(b=7/2\)。在 \(Y=\sqrt b\,X\) 坐标内构造
\(P_V=V(Y)P_g,\ P_q=q(Y)P_g\)。三个试探读数的平方分别是
\[
 M_0^2=\frac{(P_t,P_V)^2}{15 b^4 GT_0},\quad
 S_0^2=\frac{(P_V,P_V)}{15 b^4 G},\quad
 D_0^2=\frac{(P_q,P_q)}{b^4G}-\left(\frac{(P_g,P_q)}{b^2G}\right)^2 .   \tag{26}
\]
其中 \(M_0=|\langle t_W,A_Wg\rangle|\)，\(S_0,D_0\) 按 (25) 将真基态改为试探。因子 15 由五个等范数分量及 (23) 的三倍约定而来，\(b^4\) 来自两个四次量。算得
\[
 0.58604<M_0<0.58605,\quad 1.12703<S_0<1.12704,\quad
 2.60718<D_0<2.60719.
\]

**无界乘子的容差。** 令 \(u=g-g_*\)，按归一投影选择真态符号。若一个单位试探波在本征簇外的谱全在 \(b_*\) 以上，则归一投影与试探波之差的范数平方至多
\(2\sigma^2/(b_*-\mu)^2\)，由谱定理和 \(1-c\le1-c^2\ (0\le c\le1)\) 得到。取基态的 \(b_*=6.38\)，张量的 \(b_*=6.4\)，由 (24) 后的表得
\[
 \|u\|<5\cdot10^{-6},\qquad \|t_W-t_{*,W}\|<0.000231,\qquad
 \|hu\|<3\cdot10^{-5}.                                             \tag{27}
\]
末项用 \(\|(h-E_0)g\|^2=\sigma_g^2+(\mu_g-E_0)^2\)，再加 \(E_0\|u\|\)。

取 \(R=\sqrt{1+r^2}\)。由 [small-valley71 (17)](../small-valley71/SPECTRUM.md) 的 \(\gamma=\sqrt2\) 情形，\(h\succeq3r/2\)。测试 \(\sqrt R\,u\)，用 \(|\nabla\sqrt R|^2\le1/4\) 得
\[
 \tfrac32\|Ru\|^2\le\|Ru\|\|hu\|+\tfrac{13}8\|u\|^2,
 \qquad \|Ru\|<2.2\cdot10^{-5}.
\]
这里 \(R^2\le1+rR\)。令 \(Q=q/2\)。展开 \(\|hu\|^2\)，积分分部，保留混合项中的 \(-\frac12\Delta Q=-2r^2\)，舍弃非负项，得
\[
 \|Q u\|^2\le\|hu\|^2+2\|ru\|^2,\qquad
 \|A_Wu\|^2=\tfrac15\int |V|_F^2 |u|^2\le\tfrac8{15}\|Qu\|^2.          \tag{28}
\]
上述积分可先对紧支函数做，再用真态的指数矩和本征方程截断通过，见 [AGMON](../small-valley71/AGMON.md)。第二式使用 \(u\) 的旋转不变性及
\(|V|_F^2=2q^2/3-2sd\)。

于是 \(\|A_W u\|<0.000032,\ \|qu\|<0.00009\)。
有 \(|M-M_0|\le0.000231 S_0+0.000032\)，\(|S-S_0|<0.000032\)。
由 \(D=\inf_c\|(q-c)g_*\|\)，两端最优 \(c\) 皆非负且至多 \(2\mu_g\)，故 \(|D-D_0|<0.00014\)。这就证明 (25)。

## 2　从二次点积降到一条原环

进入 [spatial-well71 (18)](../spatial-well71/SPECTRUM.md) 的基本 \(SU(2)\) 坐标，记该算子为 \(H\)。循环取 \((i,j,k)\)，写
\(B_i=[x_j,x_k]=2x_j\times x_k\)。原坐标矩阵记为 \(X_H\)。
叉乘给余子矩阵的三列，故
\[
 (B_i\cdot B_l)_{il}=4\operatorname{adj}(X_H^{\mathsf T}X_H).
\]
按 \(X=2^{1/3}X_H\) 化到 (1)，该矩阵等于 \(2^{2/3}C(X)\)。因此
\[
 0.9297<\left\|P_{H,*}\Big(\sum_{i,l}W_{il}\,B_i\cdot B_l\Big)
                   g_{H,*}\right\|=2^{2/3}M<0.9309 .                \tag{29}
\]

以下严格沿用 [第 71 轮小盒条件](../spatial-well71/README.md)，
\(4\le L_i\le\beta^{1/100},\ \kappa=(\beta L_1 L_2 L_3)^{-1/3}\)。
在同一基点取直绕整轴的三条 holonomy \(H_i\)，令
\[
 Z_i=H_jH_kH_j^{-1}H_k^{-1},\quad a_i=L_jL_k\kappa^2,\quad
 b_i=\frac{Z_i-Z_i^{-1}}{2a_i},\quad
 F_{\beta,W}=\sum_{i,l}W_{il}\, b_i\cdot b_l,\quad
 R_{\beta,i}=\frac{1-\operatorname{Tr}(Z_i)/2}{a_i^2}.                \tag{30}
\]
全是严格中心中性词。\(b_i\) 正是 [READOUT (34)](../spatial-well71/READOUT.md) 的循环取向版本，且
\[
 b_i\cdot b_l=\frac{\operatorname{Tr}(Z_i Z_l^{-1})-
                          \operatorname{Tr}(Z_i Z_l)}{4a_i a_l}.
\]
故 \(F\) 是有限条同伦平凡原环的线性组合，\(R\) 只需一条交换子原环。它们仍跨越整个小空间周期。

在 [READOUT (35)–(36)](../spatial-well71/READOUT.md) 的低谱矩阵元和平方范数中，\(F\) 读出 (29) 的乘子，\(R\) 读出 \(|B_i|^2/2\)。对后者可直接保留 (35) 证明中投影前的 \((Z_i-I)/a_i\)，所有固定矩收敛到 \(B_i\)。确实交换子恒等式右端中两根中心归一绕圈差商均有该收敛，逆矩阵乘子有界且去中心后趋于单位矩阵。取归一实 Hilbert–Schmidt 范数平方的一半即得 \(R\)。截断外 \(a_i^{-2}\) 至多多项式增长，可用同一指数尾。

## 3　原转移上的归一相关

在真实中性扇区，设 \(P_\beta\) 为从真空后开始的五维谱簇投影。对实乘子 \(O\) 定义
\[
 f_\beta(O)=\frac{(O-\langle O\rangle_\Omega)\Omega}
                     {\|(O-\langle O\rangle_\Omega)\Omega\|},
 \qquad p_\beta(O)=\|P_\beta f_\beta(O)\|^2 .
\]
[谱极限 (19)、(22)–(23)](../spatial-well71/SPECTRUM.md) 和上述读数给
\[
 \begin{split}
 p_\beta(F_{\beta,W})&\longrightarrow M^2/S^2\in(0.270,0.271),\\
 p_\beta(R_{\beta,i})&\longrightarrow
              6M^2/(6S^2+D^2)\in(0.142,0.144). 
 \end{split}                                                        \tag{31}
\]
确实 \(C_{ii}=\operatorname{tr}((e_i e_i^{\mathsf T}-I/3)V)+q/3\)，无迹系数的平方范数为 \(2/3\)，标量的去均值方差单独计入。两式的公共尺度在商中消去。第二式对单独的半迹 \(\operatorname{Tr}Z_i/2\) 完全相同。正分母保证充分大 \(\beta\) 时均有定义。有限维极化使第一式对整个单位 \(W\) 球面一致，任意谱簇取基得到相同的投影模方。

具体地，记 \(\delta_{j,\beta}=-\log(\lambda_{j,1}/\lambda_{0,1})\)。对充分大 \(\beta\)，同时对每个整数 \(n\ge0\) 有
\[
 c\,e^{-n\delta_{5,\beta}}
 \ \le\ \langle f_\beta(O),(T_\beta/\lambda_{0,1})^n f_\beta(O)\rangle
 \ \le\ e^{-n\delta_{1,\beta}},                                     \tag{32}
\]
\(F\) 取 \(c=0.270\)，单环取 \(c=0.142\)。下端只保留前五项，其余项因 Wilson 转移非负而可舍弃。两端的 \(\delta_{j,\beta}/\kappa\) 均趋于 (18) 乘 \(2^{2/3}\)。没有在无界 \(n\) 下把两个指数直接等同。

更进一步，\(W\mapsto P_\beta (F_{\beta,W}-\langle F_{\beta,W}\rangle)\Omega\) 在充分大 \(\beta\) 时是实五维同构，因为 (29) 和极化给出其最小奇异值趋于 \(2^{2/3}M>0\)。选随 \(\beta\) 变化的单位 \(W\)，令像平行于真实第一激发的某个实本征向量，(32) 左端即可把 \(\delta_{5,\beta}\) 严格换成 \(\delta_{1,\beta}\)。任意固定单环只使用原五维簇结论，不要求真格恰有五重简并。
