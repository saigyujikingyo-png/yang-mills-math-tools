# 原低能和的方向、差分臂的误差与倍距检验

本页使用主控 [DYNAMICS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/collective-cut/DYNAMICS.md) 和[单层截断](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/scalar/shear_collective_cut.md)的原记号。我们在给定截断误差及[指定极限输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/star-deletion/SOURCE.md)的条件下核验。后两节给不用对角化的进攻目标。有限圆可单独用原 T 做全部有符号配对。**没有证明原 Wilson 模型满足最后的统一上界。**

## 1　一次参考配对的两种方向

\(T\ge K\ge0,\ \|T-K\|_N\le\varepsilon_a\|T\|_N\)，\(Z=\operatorname{Tr}T^N\)。N 为四的倍数，\(L=N/2\)。F 的带核 B 长 \(N/4\)，有核模上界 \(|B|\le M T^{N/4}\)，\(M=\|F\|_\infty\)，右侧为原非负积分核。展开 \(\operatorname{Tr}(BB^*)^2\) 的四份积分取绝对值得 \(\|B\|_4\le M Z^{1/4}\)。对两个臂 B,D 及 \(0<n<L\)，定义
\[
 C_X(B,D;n)=Z^{-1}\operatorname{Tr}(X^n B X^{L-n}D^*),\qquad X=T,K .
\]
每次将一个 T 换成 K，Schatten Hölder 的指数和为 \(1/4+1/4+L/N=1\)。K 的 N 范数由有序本征值支配。于是
\[
 |C_T(B,D;n)-C_K(B,D;n)|\le L\varepsilon_a M_B M_D.                  \tag{1}
\]
同法处理 N 个空步给 \(0\le1-\operatorname{Tr}K^N/Z\le N\varepsilon_a\)。未更换原 Z，未用 K 坐标核逐点非负，也未假定 \(T^n\ge K^n\)。

在参考 \(n=n_0\) 令 \(X(B)=K^{n/2}B K^{(L-n)/2}/\sqrt Z\)。正谱上
\[
 w_{ij}=|X(B)_{ij}|^2,\quad E_{ij}=a^{-1}\log(\kappa_j/\kappa_i),
 \quad x_{ij}=e^{-ap E_{ij}}=(\kappa_i/\kappa_j)^p .
\]
固定正整数 p 和 \(n+2p<L\)，记 \(C_j=C_K(B,B;n+jp)\)。则 \(C_j=\sum w_{ij'}x_{ij'}^j\)，其中求和的第二指标与时距 j 无关。两侧均留正步才可舍去零本征值。i 在内弧，正能差 \(E>0\) 给 \(0<x<1\)，负能差给 \(x>1\)。即使 B 非自伴也成立。特别取 K 对角为 \(1,1/2\)，只保留一个由列 1 到行 2 的矩阵元，p=1 读出 \(1/2\)，转置后读出 2。不能由一个方向推算另一个。

令 \(q=e^{-apr}\)，\(S=\sum_{x\ge q} w\)。在事件上 \(x\ge q\)，在补集上 \(x<q\)，故
\[
 qS\le C_1,\qquad C_1\le q(C_0-S)+\sqrt{S C_2}.                     \tag{2}
\]
原文第二式还可保留第一项的 \(-qS\)。反向、等能、阈值原子全计。若 \(C_0>0\)，令 \(D=C_1-qC_0,\ V=C_0C_2-C_1^2\)。将单侧二次式配方，或条件于事件与补集分解方差得
\[
 D>0:\quad S\ge C_0D^2/(V+D^2),\qquad
 D<0:\quad S\le C_0V/(V+D^2).
\]
当 \(D=V=0\) 全权在阈值上，闭窗应取 \(S=C_0\)。浮点近奇异时不以点估约分。

正向取 \(ap\to h>0\)，周期先大到 \(n+2p<L\)，而后按原次序细化和扩盒。若物理谱支撑在 \([m,\infty)\)，由 (1)–(2) 得 \(\limsup S\le e^{-(m-r)h}C(t_0)\)。对固定 \(r<m\) 最后才放大 h。反向若每个有理 \(0<r<m\) 的 S 按上述两层上极限趋零，则 \(\sqrt{SC_2}\) 在每个固定 h 消失，\(C(t_0+h)\le e^{-rh}C(t_0)\)。正谱测度在任一更低紧能窗上的正质量与此矛盾。故原文两向成立。直接去掉 \(E\le0\) 再用 (2) 通常错误。

## 2　原差分臂在 K 上的零能差残余

\(A\) 为长度 \(N/4-p\) 的原臂核，时间两端留下支架余量，\(H=A T^p,\ J=T^p A,\ B=H-J\)。p 为真实的同一词平移量。每个完整臂 H 和 J 的模按同一 M 计。用两个记号区分差分。实际换掉两条空弧后得到 \(X(B)\)，把同一 H 的谱系数逐项乘 \(1-x\) 得理想差分 \(X_*\)。

在原 T 上，由迹循环和同一 T 的幂，严格有
\[
 C_T(J,J;n)=C_T(J,H;n+p)=C_T(H,H;n+2p).
\]
因此
\[
 \begin{split}
 \|X(B)-X_*\|_2^2
 &=\|X(J)-xX(H)\|_2^2\\
 &= C_K(J,J;n)-2\operatorname{Re} C_K(J,H;n+p)+ C_K(H,H;n+2p)\\
 &\le 4L\varepsilon_a M^2.                                         \tag{3}
 \end{split}
\]
这里 \(\|\cdot\|_2\) 是 Hilbert–Schmidt 范数，x 表示正谱矩阵元乘子。无须用 \(K^{-1}\)，也不必让 A 与 K 对易。只替换空步，保留 H、J 原样。若实际词还需站点面到键心的校准，先用整数平移代表做 (3)，再按上游测试半范数单独付校准差。

对任意一组矩阵元，实际质量与理想质量的**平方根**之差不超过 \(2M\sqrt{L\varepsilon_a}\)。在等能块（含全部简并项）理想权恰为零，实际权至多 \(4L\varepsilon_a M^2\)。原 T 自身做这项检验时可取零误差。这个论证允许秩快速增长。

设 \(s\ge2\) 是整数，\(n+sp<L\)。由 \(x\ge1\) 上 \((x-1)^2/x^s\) 的最大值，得
\[
 \boxed{\quad
 \sqrt{\sum_{E\le0}|X(B)_{ij}|^2}
 \ \le\ 2M\sqrt{L\varepsilon_a}
 +\sqrt{c_s C_K(H,H;n+sp)},\qquad
 c_s=\frac{4(s-2)^{s-2}}{s^s}.
 \quad}                                                            \tag{4}
\]
\(c_2=1\)，\(s>2\) 时在 \(x=s/(s-2)\) 取等。固定 \(ap\to\ell>0\) 后，对每个固定 s 取原两层极限，右侧平方上端至多 \(c_s C_v(t_0)\)，故最后令 s 趋于无穷即可。这一步不要求 v 已有质量间隙，允许 v 存在不变分量。对 \(0<E\le r\) 理想质量另至多为 \((1-e^{-apr})^2 C_K(H,H;n)\)。这两个小量仍允许正能谱连续贴近零。对原文的单差分源，(4) 证明了反向的费用如何消掉，有限圆上仍需先计。

## 3　用同一个正平方聚焦内部能窗

令
\[
 g(x)=\tfrac92 x(1-x),\qquad
 Y_d(n,p)=\sum_{ij} w_{ij}g(x_{ij})^{2d},\quad d\ge1 .
\]
此节的 B 可直接取未差分原臂，对应原 v。选 \(n+8dp<L\)。两种计算式均只使用非负整数次传播（若 n 为奇数，平方根写法用正半次幂，配对式仍为整数）。
\[
 Y_d=(9/2)^{2d}\sum_{i=0}^{2d}(-1)^i\binom{2d}{i} C_K(B,B;n+(2d+i)p).
                                                                        \tag{5}
\]
设 \(\mathcal D A=A K^p-K^p A\)。则
\[
 Y_d=\frac{(9/2)^{2d}}Z
 \|K^{n/2+dp}\mathcal D^d(B)K^{(L-n)/2-2dp}\|_2^2.                  \tag{6}
\]
在谱基中，\(\mathcal D^d\) 逐项乘 \((\kappa_j^p-\kappa_i^p)^d\)。故这次等能块在有限格就恰好消失，连同简并部分。K 版用 K 的交换子，原 T 版用 T 的交换子，不能把两者混在同一个平方里。两版的 (5) 差至多 \(81^d L\varepsilon_a M^2\)。原 T 版也可在原半圆将同一物理源分别平移 \((d+i)p\)，系数取 \((9/2)^d(-1)^i\binom di\)，先加总再与反射臂配对。要求支架和余量都在允许的周期内。这个读法可接[上一轮共同起点两支上端](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/421317404019c76a8456c02d880d45f31b9d707e/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/SOURCE-PAIR.md)第 4 节，权 w 必须在两支生成以前冻结。

**反向上界及尖点。** 对 \(x\ge1\) 有
\[
 \tfrac23x^3-\tfrac92(x-1)=\tfrac16(x+3)(2x-3)^2\ge0.
\]
故
\[
 0\le Y_d^{\rm rev}\le (4/9)^d C_K(B,B;n+8dp).                        \tag{7}
\]
在 \(x=3/2\) 标量系数取等。这里给的是一个更晚**原配对**的系数，不能单凭系数就称有限热圆反向权已经很小。若用原 T 读数代 K，要同时传播 (1) 的误差。

**正向读法。** 对 \(0<x\le1\)，\(g(x)>1\) 恰当 \(1/3<x<2/3\)，且最大值为 \(9/8\)。写 W 为这条开窗的质量，\(R=(4/9)^d C_K(B,B;n+8dp)\)。于是
\[
 W\ge\frac{[Y_d-C_0-R]_+}{(9/8)^{2d}-1}.
\]
任取 \(1/3<u\le v<2/3\)，闭子窗质量至多
\(Y_d/\min(g(u),g(v))^{2d}\)。阈值本身不增长。此处的开窗是单个正能带，并非原 S 的全部。

## 4　倍距覆盖所有低正能量

给定待证 \(m>0\)，取 \(h_j=2^j\log(3)/m,\ j\ge0\)。每次让 \(ap\to h_j\)，\(an\to t_0>0\)。**每个固定的 j,d** 先在足够大的固定物理周期用式 (5)，再沿所选序列细化、扩盒。得到
\[
 Y_d(h_j)=\int e^{-t_0 E}g(e^{-h_j E})^{2d}\,d\mu_v(E).
\]
只用了有限多个物理时距的匹配。数值系数随 d 增长，所以没有把 d 或 j 随细化一起放大。这给出不必对角化或除源范数的等价条件
\[
 \boxed{\begin{split}
 \mu_v((0,m))=0
 &\iff \text{每个 } j,d\text{ 均有 }Y_d(h_j)\le C_v(t_0)\\
 &\iff \text{每个 }j\text{ 均有 }\limsup_{d\to\infty}Y_d(h_j)^{1/(2d)}\le1 .
 \end{split}}                                                       \tag{8}
\]
证明。若能量为零，g 取零。能量至少为 m 时 \(x\le1/3\)，g 至多为一。反之，\(0<E<m\) 时 \(x_0=3^{-E/m}\) 在 \((1/3,1)\) 内。若 \(x_j\ge2/3\)，下一项 \(x_{j+1}=x_j^2\ge4/9>1/3\)，而且总有首次严格低于 \(2/3\) 的 j。故可数个开窗覆盖 \((0,m)\)，包括某一窗的边界只要该能量严格低于 m。任何低正能谱权都会在某个 j、某个 \(g\ge1+\delta\) 的紧子窗中留下正权，迫使根极限大于 1。m 处的原子允许保留。

还有一个可相加的检验。若已经有隙，则对任意固定 d，
\[
 \sum_{j\ge0}Y_d(h_j)\le\tfrac32 C_v(t_0),
\]
因为 \(g^{2d}\le g\)，正能量上 \(\sum_jg(x_j)=\tfrac92 x_0\le3/2\)。反向若任意无界 d 子列上有统一的此类上界，同样由 (8) 排除低谱。对稠密源共同 m 以及混合到指定相的传递，仍需上游的满支撑、连续性和 OS 稠密性。只对一个 v 检验不够。

**证伪能力与成本。** 已知真实连续极限的某个 \(Y_d>C_v(t_0)\) 能否定该 v 的候选 m。有限圆原始超标还需扣 (7)，且既不能排除更小的 m，也不能直接外推到连续。举例，参考配对在 \(x=1/4\) 放 \(999/1000\)，在 \(x=1/2\) 放 \(1/1000\)。第 1 至 29 阶全部通过这一尺度的检验，第 30 阶才超标。每个有限前缀都可隐藏更小的慢权。式 (5) 的系数绝对和 \(81^d\)，只比较带独立误差的旧列极易失效。首选 (6) 或同帧先做臂差，并支付完整有符号交叉成本。式 (8) 把缺口写成不含低谱对角化的动力学目标，尚无适用于原各向同性格族的一致估计。

[整数矩阵核验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/bands.py)用 N=160、奇异 K 的正谱比 6、4、4、3、2，另有一个零本征值。原 \(T=K+\mathbf1\mathbf1^\top\) 与 K 不对易。36 个带符号臂均在 (3) 检出正的等能泄漏，直接矩阵乘法、有理谱和、截断成本及反向界全部核对。该模型只检验算子推理。[有理行编译器](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/hard-window-2026-12-03/research/hard-window-2026-12-03/math_tools/handoffs/2026-12-03/hard-window/row.py)输入同一事件的整数或分数区间，正负系数分别取端点，输出开窗下端和闭子窗上端。核验没有新增原作用外链。
