# 第 88 轮　原真空平移荷与慢剪切尾

**共同正隙仍未证明。** 同一十月普通 Wilson 提取上，若一个原相的纵向应力尾没有快过所有逆对数幂，该相的正质量静止自旋二谱必须在一列长距读数上达到至少一份无质量实标量的量级。这个代价有显式常数，也适用于某些没有零质量原子的连续谱。若改看未选相表，四点平移平均给出相间涨落的修正。真实平移荷还可直接控制任一固定紧支撑场词在非零光锥邻域的谱量。以下均为纸面推导，适用于十月构造所覆盖的任一紧单群。

## 原表和记号

固定 [WilsonExistence 的同一运行、阶次和加细](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)。用欧氏标签 \(D=J_{11}-J_{22}\)，令 \(C(t)=S(D(0)D(te_0)),\ H(t)=t^6 C(t)\)。在同一次重构中，\(s=p^2\) 为质量平方，\(\sigma\) 是正质量静止 \(T_{12}\) 谱，\(\rho\) 是迹谱，\(c\) 是非零光锥上的纵向应力系数。采用 \(d^3p/((2\pi)^3\,2E)\) 的单壳归一。定义
\[
 \begin{split}
 d\beta&=c\delta_0+s^{-2}\big(\tfrac43d\sigma+\tfrac19d\rho\big),&
 b_R&=\beta([0,R^{-2}]),\\
 F_N(R)&=R^6\int_{(0,\infty)}(1+R\sqrt s)^{-N}d\sigma(s),&
 f_N&=\frac{2\,\mathrm B(6,N-6)}{1920\pi^2}.
 \end{split}
\]
\(N>6\) 时 \(F_N\) 有限。\(f_8=1/(40320\pi^2)\)。每个符号可带原相下标 \(\xi\)，线性的谱读数也可取原混合表。物理正隙的目标仍是证明混合 \(C\) 的能量下端 \(m_D>0\)。按 [原剪切传递](../physical-shear86/READER.md) 即有全部支撑相 \(\Delta_\xi\ge m_D/2\)。

## 一　可直接使用的不等式

**最短的全谱传递见 [VERTICAL (V1)–(V6)](VERTICAL.md)。** 对任一固定光滑紧支撑场词 \(A\)，其真空向量能量谱为 \(\nu_A\)。对 \(N>6,\ 0<\gamma<1\)，在 \(0\le M\le M_0\) 的固定有界段内有
\[
 \int E e^{-RE}\,d\nu_A
       \le C R^2\sqrt{\sigma((0,M^2])}
                  + C R^{-1} e^{-\gamma RM/2}\sqrt{F_N(R)}.
\]
此式对各相一致并适用于未选相表。若 \(M\) 严格低于静止自旋二质量下端，右边只剩指数项。由紧支撑场词稠密性直接恢复 \(\Delta_\xi\ge m_{2,\xi}/2\)。证明在实旋转平均后选择特定的虚时间与实 boost，使角核值恰为一且沿指定方向的导数为零。实边界的两项导数交给原荷，半平面 Poisson 界保留完整指数率。这里不需复 boost 或楔区定理。

* [BOOST (B1)、(B2)](BOOST.md) 逐相一致并适用于原混合表。对 \(d>2,\ m\ge N\ge10,\ k\ge2\) 为固定参数，置 \(B_m(R)=\int(1+R\sqrt s)^{-m}d\beta\)。则
\[
 H(dR)^2\lesssim F_N(R) B_m(R)^{1-1/k},\qquad
 B_m(R)\lesssim F_N(R)^{k/(k+1)} .
\]
  与第 87 轮的 [CHARGE (57)](../physical-stress87/CHARGE.md) 比较，首式静止剪切积分前只需 \(R^6\)。[WINDOWS (W1)–(W4)](WINDOWS.md) 给出质量窗和逆矩。若 \(H\) 慢变，任意 \(\delta>0\) 时，充分小 \(S\) 上 \(\sigma((S^{3/2+\delta},S))\ge S^{3+\delta}\)。
* [CONE (C1)](CONE.md) 给任一固定原局域紧支撑场词 \(A\) 和固定 \(0<a<b<\infty\) 的
\[
 \nu_A\{a\le E\le b,\ 0\le p^2\le R^{-2}\}
                  \lesssim_{A,a,b,N,\epsilon} F_N(R)^{1-\epsilon}
                         \quad (N\ge10,\ 0<\epsilon<1).
\]
  若某列 \(F_N\to0\)，该相全部非零光锥谱投影为零。混合量有同一前提时只断言几乎处处原相。若单相 \(F_N=O(R^{-2\alpha})\)，\(\alpha>0\)，则 [MULTISCALE](MULTISCALE.md) 与 [WEIGHTED](WEIGHTED.md) 把该窗和 \(H(R)\) 都压到 \(O_\epsilon(R^{-\max(1+\alpha,2\alpha)+\epsilon})\)。
* [SHORT (K1)、(K2)](SHORT.md) 在 \(x=\log R,\ C_0\log x\le w\le x/2\) 上给逐相一致的
\[
 b_R\le C(x/w)^P\sqrt{F_N(R)}
                       \left(b_{Re^{-2w}}+e^{-w/2}\right)
\]
  对某个固定有限 \(P\) 成立。[RATES (K7)–(K10)](RATES.md) 给出非幂律传递。例如 \(0<\alpha<1,\ a>0\) 时，若 \(\limsup x^{-\alpha}\log F_N(e^x)\le-a\)，则
\[
 \limsup_{x\to\infty}x^{-(1+\alpha)/2}\log(H(e^x)+b_{e^x})
                           \le-\sqrt{a/(1+\alpha)} .
\]
  若仅有 \(F_N(e^x)\lesssim x^{-a}\)，也有 \(H(e^x)\lesssim\exp[-c_1 x^\gamma]\)，其中 \(\gamma=\min(1/2,a/(2P))\)，\(c_1>0\)。[LABELS (G3)](LABELS.md) 将这些结论传到给定有限等级中任一**单个**原场的非零光锥邻域读数。

## 二　一个自由实标量的精确门槛

[DICHOTOMY (Q1)–(Q3)](DICHOTOMY.md) 是不需预设慢变或正则变化的单相判据。对 \(6<N\le10\)，若 \(\limsup F_N<f_N\)，则
\[
       c=0,\qquad H(R)+b_R=o((\log R)^{-A})
                                      \quad\hbox{对所有 }A>0 .
\]
还可对下表任选一项 \(X\)，只要存在固定 \(\lambda>1\) 使
\[
 \limsup_{T\to\infty}\frac1{(\lambda-1)\log T}
                   \int_T^{T^\lambda}X(t)\frac{dt}t<X_0 .
\]

| 原读数 \(X(t)\) | \(X_0\) |
|---|---|
| \(t^5\Xi(t)\)，\(\Xi\) 为静止非对角剪切的全空间积分 | \(1/(80\pi^2)\) |
| \(-2t^6\Xi'(t)\) | \(1/(8\pi^2)\) |
| \(t^6\sigma((0,t^{-2}])\) | \(1/(5760\pi^2)\) |
| \(t^8 W(t)\)，\(W\) 由 [第 87 轮 LIFT (1)](../physical-stress87/LIFT.md) 仅用 \(C\) 构造 | \(2/(5\pi^4)\) |
| \(F_N(t)\) | \(f_N\) |

反向的强式见 [TANGENT (S3)](TANGENT.md)。若 \(c>0\)，或沿所考察列满足 [LOGPLANE (L1)](LOGPLANE.md)，例如 \(b_R\sim C(\log R)^{-\gamma}\)，则每个有界 \(F_N(R)\) 列上的局部弱极限都满足
\[
              d\sigma_*(s)\ge |P(s)|^2\,\frac{s^2ds}{1920\pi^2},
 \qquad \sigma_R(I)=R^6\sigma(I/R^2),\quad
        |P(0)|=1,\quad P\in\mathbb R[s],\quad 6+4\deg P<N .
\]
\(N\le10\) 时 \(P\) 只能是常数，因而 \(\liminf F_N\ge f_N\)。若再有低端 \(\sigma((0,S])=O(S^3)\)，则每个 \(0\le a<b<\infty\) 满足
\(\liminf_{S\downarrow0} S^{-3}\sigma((aS,bS))\ge(b^3-a^3)/(5760\pi^2)\)
于相应列。对 (L1) 在整条半轴成立的情形，[EUCLIDEAN (E2)](EUCLIDEAN.md) 无需这项上界即给表中前四项的对数平均下极限。若其中任一项最终有界，则四项均有逐点下极限门槛。

[RIGID (Z1)–(Z3)](RIGID.md) 列明达到门槛后哪些量也确定。若沿该列 \(F_N\to f_N\)，每个固定相对质量窗及 \(M\ge N\) 的 \(F_M(uR)\) 都有一个实标量的精确极限。空间积分剪切 \(U\) 的零端仍须单独验证，该页有正谱反向对照。

**不同极化的计数。** [SPECIES](SPECIES.md) 按有限批对称张量的共同 Gram 秩计数。[HELICITY](HELICITY.md) 与 [PHOTON (J6)](PHOTON.md) 在增加楔区定理后，给非零光锥实际谱投影中全部有限螺旋度的计数。若标量有 \(m_0\) 份，共轭的螺旋度一有 \(m_1\) 对，则 \(\liminf F_N\ge(m_0+12m_1)f_N\)。若出现 \(|j|\ge2\)，任意 \(N>6\) 的 \(F_N\) 均趋于无穷。[POLAR (G4)、(G5)](POLAR.md) 对单个原标签的最高 boost 权方向给出对应的连续谱结论。这里的 12 来自两个实偏振的有序两体矩阵元，且一个相反螺旋度对只计一次。未验证正交的不同标签不能重复相加。

## 三　未选相表与可证伪的高点

在混合 \(b_R\) 满足 (L1) 的半径列上，由 [MIXED (Y1)–(Y6)](MIXED.md) 对 \(6<N\le10\) 有
\[
             \liminf_R F_{N,\rm mix}(R)
               \frac{\int b_{\xi,R}^2\,d\mu}{b_R^2}\ge f_N,
       \qquad
          \max_\xi c_\xi\ge f_N\limsup_R b_R/F_{N,\rm mix}(R).
\]
分子的相内平方可直接从原混合四点平移平均读出。后一式可能检出零测支撑相。证明允许每个半径的主贡献相不同。若忽略相间涨落，单相门槛和较强的幂次结论在一般混合表上都会失败。

[FIXED (I2)、(I3)](FIXED.md) 给 (L1) 下固定形状的高阶光线导数测试。满足所列类空盒条件的归一 \(T_{nn}\) 四点趋于实标量 Wick 配对。如果 \(F_{10}\) 有界，则真双旋度与这两份归一测试的三点也有自由标量矩阵元极限。此处有实际的高点限制，未对任意重合点或无序未涂抹场假设缩放极限。

## 四　证明顺序与尚缺的输入

1. [AUDIT](AUDIT.md) 单独复查第 87 轮的 [正方形](../physical-stress87/SQUARE.md) 和 [矩形](../physical-stress87/RECTANGLE.md)。保留其率与常数。只对固定双槽的副本间距使用对数凸性。轴对齐点若要引用一般位置定理，先作小扰动，固定半径下同格距校准，先细化再沿原提取扩盒，随后移回四角，最后才取大半径。
2. [TRANSVERSE](TRANSVERSE.md) 从真实局域交换和正能谱得到横向平均的固定阶矩，[BOOST](BOOST.md) 以同一原场的双旋度荷消去正质量标量和纵向光锥。[TWOSCALE](TWOSCALE.md)、[CLUSTER](CLUSTER.md)、[MULTISCALE](MULTISCALE.md) 控制两尺度与多尺度的平方词。所有相内聚类均在取混合之前完成。
3. [PLANE](PLANE.md) 和 [LOGPLANE](LOGPLANE.md) 从原探针的有序矩构造所需的一、二粒子子空间。后一页必须先固定幂指数 \(\theta<1\) 过半径极限，再令 \(\theta\uparrow1\)。[TANGENT](TANGENT.md) 用类空支撑迫使二粒子乘子为多项式，再用真荷固定其常数项。没有预设红外共形、渐近完备或整个理论的自由缩放极限。
4. [BOUNDARY](BOUNDARY.md) 给达到门槛的线性改善自由标量、移动质量的相混合及只匹配应力 UV 首项的对照。这些对照不具备十月的全部原场商、运行迹及 Wilson 来源。当前仍缺该次普通 Wilson 提取的实际长距控制。即使已经压掉所有逆对数幂尾或整个非零光锥投影，仍允许正质量谱逼近零。没有把这些限制读成开隙。

## 复算和来源

从项目根目录运行下列命令。只需 Python 标准库，不读写样本、不联网、不写文件。

~~~bash
python3 -I -B math_tools/handoffs/2026-12-13/physical-vacuum88/check.py
~~~

[独立脚本](check.py) 用有理数和有限矩阵核查旋转归一、非凸对照、四阶交换子、至八阶有序配对、相空间和角系数、光子系数、尺度计数、混合修正及 \(N>10\) 的多项式极小值。球面积分的特别检验在两个相等的有理参数上逐阶展开到十四次，独立检查 (V5) 的零向量消去和切向导数。另有浮点积分与复极化检查。运行通过仅说明这些有限检验通过，不能代替无限维论证、Lean 核验或真实格点证书。[来源与适用范围](SOURCES.md) 逐项列出十月原接口、后续纸面证明及外部文献。
