# 工具卡二：首返矩的误差、可检出的低能质量和无界阶的充分条件

固定同一真空相、正物理时距 \(h\)、缓冲和去真空的归一源 \(v\)。令 \(T=e^{-hH}\)、\(c_j=\langle v,T^jv\rangle\)、\(c_0=1\)。写 \(C(z)=\sum_{j\ge0}c_jz^j\)、\(U(z)=1-1/C(z)=\sum_{j\ge1}u_jz^j\)。在源的循环空间设 \(Q=I-vv^*\)、\(b=QTv\)、\(D=QTQ|_{v^\perp}\)。则 \(u_1=c_1,\ u_{j+2}=\langle b,D^jb\rangle\ge0\)，\(\sum u_j\le1\)。项目已给出在 \(\chi=C(1)<\infty\) 时，存在首返指数矩与该源有隙的等价性。Ward 逆能矩是取得 \(\sigma=1/\chi>0\) 的一种方法。[既有首返定理](../../../../scalar/shear_renewal_transfer.md) · [单份原矩与有限次反例](../../../../scalar/shear_renewal_single_copy.md)

Chat 侧对首返稳定常数的锐性给出了第三阶构造；此处用另一族有理四原子谱复得比值趋于 4，并把原截面可支付的损失接到压缩判据。[来稿复核与复算](CHAT-REVIEW.md) · [原场截面的相对界](STAR.md)

**正向衔接。** 两份合法正谱的前 \(N\) 个矩各自归一。取 \(R>1\)，设 \(P_N(R)=\sum_{j=1}^Nu_j R^j\)，撇号指第二份谱。作为形式级数有

\[
 U-U'=(1-U)(C-C')(1-U').
\]

取前 \(N\) 个卷积系数，非负首返给

\[
 \max_{j\le N}|u_j-u'_j|\le(1+P_N(1))(1+P'_N(1))\max_{j\le N}|c_j-c'_j|
 \le4\max_{j\le N}|c_j-c'_j|.
\]

带权绝对和给 \(|P_N(R)-P'_N(R)|\le (1+P_N(R))(1+P'_N(R))\sum_{j=1}^NR^j|c_j-c'_j|\)。因此，**\(1/(1+P_N(R))\) 的误差至多是 \(\sum R^j\epsilon_j\)**。这个量可以直接和原 Wilson 配对的联合绝对误差比较。程序先对输入的精确矩做截断 Hausdorff 正性检验。拟合的合法代表与真矩的误差须由使用者所选的同相联合界给出。

若在无界子列 \(N_i\) 上，每次扣除有权误差后这个倒数都有共同下界 \(d>0\)，单调性给 \(U(R)\le M=1/d-1\)。设 \(U(1)\le1-\sigma\) 且 \(\sigma>0\)。则

\[
 \sup\operatorname{supp}\mu_T\le\frac1{R_*},\qquad
 R_*=\begin{cases}R,&M\le1,\\
 1+\sigma(R-1)/(M-1+\sigma),&M>1 .
 \end{cases}
\]

证明是用非负系数的 \(U\) 在 \([1,R]\) 的弦界。在 \(1<r<R_*\) 有 \(U(r)<1\)，所以更新方程的非负级数给 \(C(r)=(1-U(r))^{-1}<\infty\)。令 \(r\uparrow R_*\) 即得源阈值 \((\log R_*)/h\)。当 \(U(R)>1\) 时，单原子 \(x\) 的 \(U(z)=xz\) 使弦界取等。原格仍需提供无界阶的共同 \(d\)。若要推出全谱，再经同一相的应力匹配和剪切阈值传递。[剪切到全谱的假设及推导](../../../../scalar/shear_gap_transfer.md)

**反向检验。** 一个有限次数即可支付开窗谱权。将未知真谱中的 \(x=e^{-hE}\) 压到 \(\min(x,1/R)\)，压后必有 \(P_N^{\rm cap}(R)\le1\)，由 \(r\uparrow R\) 的正级数界可见。每个矩移动至多 \(\mu(x>1/R)(1-R^{-j})\)。给定合法观测前缀的 \(P_N\) 和联合控制的矩误差，

\[
 \mu(x>1/R)\ge
 \left[\frac{\frac12-\frac1{1+P_N(R)}-\sum_{j=1}^NR^j\epsilon_j}
 {\sum_{j=1}^N(R^j-1)}\right]_+ .
\]

归一源已去真空时该开窗为 \(0<E<(\log R)/h\)。若某个 \(x_0>1/R\) 上方至少有质量 \(w>0\)，则 \(w(Rx_0)^N>1\) 的任一 \(N\) 都有 \(P_N(R)>1\)。否则从第一阶起用 \(R^nc_n=\sum_{i=1}^nR^iu_i R^{n-i}c_{n-i}\) 可归纳得 \(R^Nc_N\le1\)，矛盾。故精确的有限检验最终能检出每个真有权的开窗，所需阶数依赖其质量及离端点的距离。对于 \((\delta_{1/4}+\delta_{3/4})/2\)、\(R=3/2\)，前四个 \(R^jc_j\) 各自都小于一，而 \(P_4=1101/1024\)，给出严格质量下端 \(616/278375\)。真实窗权为 \(1/2\)。

**怀疑派核查与对照。** 普通系数的 4 倍上界与带 \(R^j\) 的尾预算要分别付。取能量律 \((1-\varepsilon)\delta_1+\varepsilon\,6 E^5{\bf1}_{(0,1)}\,dE\)。五阶逆能矩为 \(1+5\varepsilon\)，\(\sigma>0\)，任意 \(R>1\) 的返回指数和却发散，否则上述弦界会排除其已知无隙支撑。Chat Pro 的另一种对照给 \(m=m_0+y\)，\(y>0\) 密度正比于 \(e^{-y-1/y}\)，\(m_0>0\)。用 \(\int e^{-(s+1)y-1/y}dy=2K_1(2\sqrt{s+1})/\sqrt{s+1}\) 可得倍时重叠 \(c(2s)/c(s)^2\sim{\rm const}\ s^{3/4}\exp[(4-2\sqrt2)\sqrt s]\)。择 \(h=1,m_0=\log2\) 则 \(\|D\|\le1/2\)，所有 \(1<R<2\) 返回指数和有限。极薄阈值排除把多项式倍时重叠当成有隙的必要条件。

**原场复算。** 取 \(4^3\) 原各向同性盒、\(\beta=2.299188\)，固定裸剪切的 \(b=n=h=1\) 与 \(v_0=0\)。24、48 层热圆的同源读数在整链上先做差，以 16 个单侧端点共享尾预算 0.035，短圆纯度事件占 0.015。这是统计工作模型。八层热纯度 \(\pi_8=Z(16a)/Z(8a)^2\ge0.583473\)，同盒立方双重态给源谱端 \(\rho\le0.803729\)。两个周期归一到同一空间真空后，\(u_1\in[0.02594053,0.04125985]\)，\(u_2\le0.00306704,\ u_3\le0.00107654\)。结合 \(u_{j+2}\le\rho^ju_2\) 和同样平移一次的尾界，可复得 \(U(6/5)<0.106293\)。这个全阶数沿用同盒已有谱端。更大盒、格距细化和该相连续应力的无界阶 \(d\) 仍待控制。[原数表](return-box.json) · [双周期真空配对](../../../../scalar/thermal_two_period_identification.md) · [双重态及纯度](../../../../scalar/shear_doublet_tent.md)

~~~bash
D=math_tools/handoffs/2026-12-02/wilson-return-review
python3 -B "$D/returns.py" check
python3 -B "$D/returns.py" prefix --radius 3/2 --errors 0 0 0 0
python3 -B "$D/returns.py" bridge --radius 3/2 --slack 1/4 --reciprocal-floor 8/17
python3 -B "$D/returns.py" thin
OPENBLAS_NUM_THREADS=1 python3 -B "$D/returns.py" box
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.isotropic_purity_doubling
~~~
