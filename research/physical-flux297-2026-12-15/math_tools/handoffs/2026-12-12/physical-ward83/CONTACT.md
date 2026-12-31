# 原 Wilson 剪切的普通谱在每个开动量盒发散

下文的谱是格场当作平稳随机变量的**普通四维协方差谱**。它与加过正时间缓冲的 OS 正能谱不同。所证发散由短距和接触生出，因而即使有物理质量隙也会发生。

## 结论

在 [同一十月见证](ULTRAVIOLET.md) 中选 \(T_{12}\) 的任一四级参考代表，取实部，按各坐标轴的格反射奇偶投影为时间及第 3 轴偶、第 1、2 轴奇。锚点平移得到实格场 \(B\)。可更一般地固定不全零的复系数 \(b_{ij}\)，取三个分别投影的空间剪切的线性组合 \(B=\sum_{1\le i<j\le3} b_{ij}T_{ij}\)。在物理周期 \(P\)、格距 \(a\) 的原四维环面上令
\[
 \widehat B(p)=a^4\sum_x e^{-ipx}B(x),\qquad
 dM_{a,P}=P^{-8}\sum_{p\in\mathcal B_{a,P}}\mathbb E|\widehat B(p)|^2\,\delta_p,
 \quad \mathcal B_{a,P}=(2\pi/P)\mathbb Z^4\cap[-\pi/a,\pi/a)^4 .
\]
这里 \(x\) 取物理坐标，各剪切按反射奇性均值恰为零。对任意非空开集 \(O\subset\mathbb R^4\) 有
\[
 \boxed{\displaystyle
 \liminf_{P\to\infty}\ \liminf_{a\downarrow0} M_{a,P}(O)=+\infty .}        \tag{C1}
\]
\(P\) 沿所给体积子列，内极限为每个固定周期的全格距序列。特别是，对于任意非零联合时空测试 \(\Phi\in C^\infty_c(\mathbb R^4;\mathbb C)\)，
\[
 \liminf_{P\to\infty}\ \liminf_{a\downarrow0}
          \mathbb E\left|a^4\sum_x\Phi(x)B(x)\right|^2=+\infty .           \tag{C2}
\]
在此使用整个时间和，允许跨时支架重叠的各项有符号。该结论对上述做过奇偶投影的真实格场成立。仅在物理商中相同、微观反射作用不同的代表，须另验下文所用的近邻界。

## 微观输入与两次奇反射

[四级应力的实性、张量性及格对称在商上的作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L31-L70) 表明该投影仍代表原剪切。原格上的反射带共轭，见 [reflectedK](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L17-L19)。平移锚点、取实部和有限个符号平均均可直接在配置上做，变换后的每一项都是固定标签。故它们的分离混合极限为物理剪切的相应配对。原构造给固定格步宽度 \(2s_0\) 及对任意 \(\epsilon>0\) 的全配置界
\[
       |B|\le C_\epsilon a^{-4-\epsilon}.                               \tag{C3}
\]
这一点对所论全部单群成立。[固定标签给 Coin](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L127-L153)，[Stencil 和 Tucked.up](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Hits.lean#L29-L75) 的群参数只要求 simple。用 [weight](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/Matching.lean#L26) 乘 \(a^4\) 后，[clothed 的最后一项](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/RawTop.lean#L23-L29) 逐配置给界，[Sluggish](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L12-L38) 的格距阈值先于周期选择。把 \(s_0\) 取得略大，使所有支架及所用的边都在相应开带内部。

沿任一格轴把周期切成带和两条空弧。Wilson 电核是正算子。确切地，在一条边上将表示矩阵作实向量，电因子是正标量乘 \(\exp(\gamma\langle X,Y\rangle_{\mathbb R})\)，\(\gamma>0\)，展开各张量幂即见正定。张量积、端点规平均投影与对称乘磁半权保正。令原转移为 \(T\)，\(n_P=P/a\)。对同一带插入 \(Y\)，若反射轴奇偶为 \(\varepsilon=\pm1\)，在 \(2s_0<l<n_P-2s_0\) 有
\[
 \varepsilon\,\mathbb E[\bar Y_0Y_l]
 =\frac{\operatorname{Tr}(T^{l-2s_0}D T^{n_P-l-2s_0}D^*)}
        {\operatorname{Tr}T^{n_P}}\ \ge0 .                              \tag{C4}
\]
\(D\) 为该带两端固定后的积分核。翻转带并取共轭正是取伴随，故一侧的共轭插入多出 \(\varepsilon\)。此式包含奇数格距，不只过站点的镜面。参见[同一双弧的本征展开](../../../../scalar/thermal_spectral.md)。右侧是两端本征值各自乘幂的非负和，对 \(l\) 凸。无共轭的空间或时间反射将 \(l\) 换成 \(n_P-l\)，故它关于中点对称，直到半周期单调不增。

取 \(f(x)=\prod_{j=1}^3 f_j(x_j)\) 为 Schwartz 函数，\(f_P\) 为周期化。令
\[
 Y_l=a^3\sum_{\mathbf x}f_P(\mathbf x)B(al,\mathbf x),\qquad
 C_{a,P}(al)=\mathbb E\bar Y_0Y_l.
\]
以下对格上实距取距原点最近的周期代表。两次空间切割给
\[
       C_{a,P}(0)\le C_{\epsilon,f}a^{-6-2\epsilon},
       \qquad |C_{a,P}(al)|\le C_{a,P}(0).                               \tag{C5}
\]
先只取 \(T_{12}\)。把第 1 轴的权分为实虚部的正负四片，在一片上权 \(w\ge0\)。若 \(Z_j\) 是将其余方向涂抹后固定第 1 坐标的量，则 (C4) 对轴 1 给所有远位配对非正。近位用 Cauchy–Schwarz，得到
\[
 \mathbb E\left|a\sum_j w_j Z_j\right|^2
 \le (4s_0+1)a\left(a\sum_j |w_j|^2\right)\mathbb E|Z_0|^2.
\]
在 \(Z_0\) 继续沿第 2 轴用相同估计。第 3 轴只需绝对和。周期化 Schwartz 函数的离散 \(L^1,L^2\) 范数在 \(P\ge1,\ a\le1\) 一致有界，两次节省 \(a\) 配合 (C3) 即得 (C5)。其余剪切轮换坐标，最后用三角不等式。沿时间轴，所有这些剪切同为偶，故 \(C_{a,P}(t)\) 实偶，过重叠带后非负且直到半周期单调不增。

## 固定正分离和任意盒的截取

对任意 \(0<d<D<\infty\)，在 \(d\le |t|\le D\) 上按原次序有一致极限
\[
 C(t)=\int d^3x\,d^3y\,\bar f(x)f(y)
                \langle\bar B(0,x)B(t,y)\rangle_{\rm mix}.
\]
先限制 \(x,y\) 在固定紧集，使用 [PositionsUV](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36) 和[原次序](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L83-L90)的分离点极限。为去掉空间截断，对每个 \(t>2as_0\) 的同一距离核在任意空间权上应用 (C4)。正半定性将空间错位核绝对值压在零错位核上。后者到 \(P/2\) 一直不增，故 \(|t|\ge d\) 的全部尾只付固定分离的点值上界和 Schwartz 尾。此论证中的一致有界均指先取 \(P\) 充分大，再取 \(a\) 充分小，允许格距门槛依赖 \(P\)。由 [真剪切的短距首项](ULTRAVIOLET.md) 得
\[
 C(t)\sim c_f |t|^{-5},\qquad
 c_f=\frac{3g}{20\pi^2}\|f\|_2^2\sum_{i<j}|b_{ij}|^2>0.                 \tag{C6}
\]

给定 \(O\)，在其中选择一个有余量的开矩形。取上述 \(f_j\) 和一维 \(h\) 均非零，令其 Fourier 变换光滑、紧支撑，并让乘积的频支撑在矩形的反射中，负号取自不带共轭的涂抹。取 \(\delta>0\) 小，\(\delta_P\in(2\pi/P)\mathbb Z\) 满足 \(|\delta_P-\delta|\le\pi/P\)。矩形余量容纳 \(\pm2\delta_P\) 的时间平移。令
\[
 F_l=\mathbb E\left|a\sum_m e^{il\delta_P am}h_P(am)Y_m\right|^2,
 \quad H_{a,P}(t)=a\sum_m\overline{h_P(am)}h_P(am+t).
\]
离散 Fourier 展开及原场平移不变性给
\[
 0\le F_l\le C_{h,f}M_{a,P}(O)\qquad (|l|\le2).                         \tag{C7}
\]
确切地，归一逆变换为 \(P^{-4}\sum_p e^{ipx}\widehat B(p)\)。周期化权在格上采样的系数是原 Fourier 值按 \(2\pi/a\) 周期相加。固定紧频支撑在充分小的 \(a\) 没有混叠。\(H_{a,P}\) 的离散 \(L^1\) 范数和上确界一致有界，并在每个固定紧区间上趋于 \(H(t)=\int\overline{h(u)}h(u+t)du\)。所以某个固定 \(d_0>0\) 内有 \(\Re H_{a,P}(t)\ge\|h\|_2^2/2\)。

## 消去所有低于六阶的近邻误差

对整数 \(N\ge3\) 令 \(u=1-\cos x\)，
\[
 D_N(x)=1-N^2u+\frac{N^2(N^2-1)}6u^2-\cos Nx .
\]
有
\[
 0\le D_N\le C N^4,\qquad D_N(x)=O_N(|x|^6),\qquad
 D_N(x)\ge c N^4 x^4\quad(16/N\le |x|\le1).                            \tag{C8}
\]
首个下界可由
\[
 \frac{1-\cos Nx}{1-\cos x}
   =N+2\sum_{j=1}^{N-1}(N-j)\cos jx
   \ge N^2-2u\sum_{j=1}^{N-1}(N-j)j^2
\]
及 \(\sum(N-j)j^2=N^2(N^2-1)/12\) 得到。Taylor 展开给六阶消失。最后一式用 \(u\ge x^2/4\) 使二次项压过 \(N^2u\)。

作真实方差的线性组合
\[
 \begin{split}
 Q_N&=a\sum_t C_{a,P}(t)\Re H_{a,P}(t)D_N(\delta_P t)\\
 &=\left(1-N^2+\tfrac14N^2(N^2-1)\right)F_0
   +\left(N^2-\tfrac13N^2(N^2-1)\right)\frac{F_1+F_{-1}}2\\
 &\qquad+\tfrac1{12}N^2(N^2-1)\frac{F_2+F_{-2}}2
          -\frac{F_N+F_{-N}}2
 \ \le C N^4 M_{a,P}(O).                                                \tag{C9}
 \end{split}
\]
求和中 \(t\) 走一周期的物理格时。最后两项中的高频 \(F_{\pm N}\) 只用了非负性。

先固定 \(N\)。在 \(|t|\le2s_0a\)，(C5) 与 (C8) 将绝对总和界为 \(C_N a^{1-2\epsilon}\)，取 \(0<\epsilon<1/2\) 消失。在 \(2s_0a<|t|\le d_0\) 上被积项非负。在 \(|t|>d_0\) 上仅需 (C4) 在固定正分离后的上界和 \(\|H_{a,P}\|_1\)，总损失至多 \(C N^4\)，常数独立于 \(N\)。缩小 \(d_0\) 使 \(\delta d_0<1\) 且 (C6) 给 \(C(t)\ge c_f |t|^{-5}/2\)。只保留 \(16/(N\delta)\le t\le d_0\)，对固定 \(N\) 使用分离极限，得
\[
 \liminf_{P\to\infty}\liminf_{a\downarrow0} Q_N
 \ \ge c' N^4\int_{16/(N\delta)}^{d_0}\frac{dt}{t}-C N^4 .
\]
合并 (C9)，再让 \(N\to\infty\) 即证 (C1)。没有令测试频率随格距增大。对 (C2)，非零 \(\Phi\) 的 Fourier 变换在某个小开盒上模长有正下界，离散 Riemann 和在此盒上一致逼近。用同一 Fourier 展开在反射盒上取下界即可。

## 含义与边界

式 (C1) 也排除了只靠任意固定、在某个频盒不消失的平移卷积把这种代表变成普通方差有界的场。它没有排除随格距变动的非线性代表、另加局部噪声抵消，或只保持分离 OS 配对而改变重合区的场。若把 (C6) 换成迹通道的 \(t^{-5}/\log^2(1/t)\)，同一积分变成收敛积分，且两轴奇性也消失。该证明不能给迹通道相同结论。
