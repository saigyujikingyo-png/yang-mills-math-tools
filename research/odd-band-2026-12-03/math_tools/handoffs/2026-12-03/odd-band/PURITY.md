# 同一横截面的两次热迹

本页是有限格的充分判据和一个有条件的物理极限传递。尚未取得原四维 Wilson 的起始纯度。

## 原始输入

取普通周期正转移，固定格距、耦合、边界、Haar 归一和全部物理态。每个方向 i 都要有
\(Z(\ell)=\operatorname{Tr}T_i(\ell_{\perp i})^{\ell_i}\)，同一横截面时转移与被测长度无关。可取原 Wilson 的半磁权、正电卷积、顶点规范投影、半磁权。由周期中插入投影的积分及幂等性得到全迹。需要使用同一个 Z，不能对各个盒先分别除掉未知的基态能量再作矩形比较。只在单个比值内部可消去公因子。任一额外扭转、删扇区或非齐次改动要重证全部迹关系。

记 \(D_i\) 将第 i 边翻倍，\(F=\log Z,\ p_i=2F-F\circ D_i\)。则
\[
 p_i(D_j\ell)=2p_i(\ell)-2p_j(\ell)+p_j(D_i\ell),\qquad p_i\ge0.
\]
[二维 O(4) 的有限体积稿](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex) 的矩形论证给出二维系数 44。用户转来的 6 PRO 讨论把它推到四维。核算如下。沿每一条单调翻倍路径，\(\Delta_d=2^d F(n^d)-F((2n)^d)\) 是各方向 p 按 \(2^{d-1},\ldots,1\) 加权的和。每条旧边都不超过它。被测方向长 n，横向有 k 个 4n、其余 n 或 2n，最大 p 记为 \(A_k\)。同向倍增给 \(B_k\le4A_k^2\) 当 \(A_k\le1/4\)，由下文更精确的纯度式亦可得。把一个 4n 还原为 2n，矩形恒等式给 \(A_k\le2A_{k-1}+B_{k-1}\)。故 \(3^{d-1}\Delta_d\le1/4\) 时
\[
 \Delta_d(2n)\le4\sum_{k=0}^{d-1}2^{d-1-k}9^k\Delta_d(n)^2.
\]
四维系数 3740，起点 \(1/7480\) 足够。

## 改用最后一个方向

在 \(n\times(2n)^3\) 的短方向只读
\[
 Q(n)=\frac{Z((2n)^4)}{Z(n,2n,2n,2n)^2}
     =\frac{\operatorname{Tr}T^{2n}}{(\operatorname{Tr}T^n)^2}.
\]
各向异性时取四个方向的最小 Q。令 \(u_i=e^{p_i}-1,\ u(n)=1/Q(n)-1\)。各向同性只要一组数据。

把被测方向转移的 \(\lambda_i^n\) 归一成降序概率 \(w_i\)。记 \(s=\sum w_i^2\)，则
\[
 s^2-\sum w_i^4=2\sum_{i<j}(w_iw_j)^2
 \le 2\left(\sum_{i<j}w_iw_j\right)^2=(1-s)^2/2.
\]
故 \(u=1/s-1<\sqrt2\) 时，同向倍增后的 u 至多
\(f(u)=u^2/(2-u^2)\)。两点谱取等。又 \(w_0\ge s\)，所以
\(\sum_{i>0}(\lambda_i/\lambda_0)^n\le u\)。

横向只需处理长 n 的被测轴、k 个长 4n 横轴和其余长 2n 的横轴。将一个长 2n 的 j 轴翻倍。矩形恒等式去掉 \(-2p_j\) 后，第一项由旧层上端 u 支付。最后一项 \(p_j(D_i\ell)\) 是在原 i 轴已长 2n 时，沿 j 轴从 n 到 2n 倍增后的 p，仍从旧层上端出发。同层未知量没有回到右侧。于是
\[
 g(u)=(1+u)^2(1+f(u))-1=\frac{4u+3u^2}{2-u^2},\qquad
 u(2n)\le \mathcal D(u(n)),\quad\mathcal D=f\circ g\circ g\circ g.
\]
因 \(g(u)/u,f(u)/u^2\) 都递增，\(\mathcal D(u)/u^2\) 递增。以下端点的中间值都在 [0,1) 内。右两列使用严格有理比较。

| 最低 Q | u 的上端 b | \(\mathcal D(b)/b<\theta\) | 格能量下端 |
|---|---|---|---|
| 75/76 | 1/75 | 1/2 | \(\log(2)/n\) |
| 43/44 | 1/43 | 99/100 | \(\log(100/99)/n\) |

令 \(r=2^k n,\ u_k=u(r)\)。归纳得到 \(u_k\le (b/\theta)\theta^{2^k}\)，覆盖横截面边长 **2r**。以顶本征值归一后，\(\operatorname{Tr}_{\perp}T^r\le u_k\)，故每个激发本征值都至多 \(\theta^{1/n}\)，顶本征值单重。若只知旧 \(\Delta_4(n)\)，用 \(Q\ge e^{-\Delta_4}\ge1-\Delta_4\) 即可，第一档只须 \(\Delta_4\le1/76\)。这是充分门槛的放宽，不说明实际格族离门槛有多近。

## 固定周期先去截止

避免在连续极限使用可能发散的局部词上确界。取 \(N=2r\) 的全立方热圆，顶本征值归一为 1，\(Z_N=\operatorname{Tr}T^N\)，\(Q_0=I-|\Omega\rangle\langle\Omega|\)。令宽 w 的插入 B 已按热均值中心化，\(\operatorname{Tr}T^{N-w}B=0\)。用它和反射伴随形成
\[
 C_N(t)=\operatorname{Tr}(T^{N-t-w} B T^{t-w}B^*)/Z_N,\quad w<s\le t,\quad4t\le N.
\]
取 \(D=B T^{t-w}B^*\)，四点量
\(F_N(t)=\operatorname{Tr}(D T^{t-w}D T^{N-3t-w})/Z_N\)。这些插入在 \(0,t,2t,3t\)，各自与邻居分离。则
\[
 \boxed{C_N(t)\le(\theta^{(t-s)/n}+u_k^2)C_N(s)+u_k\sqrt{F_N(t)}.}
\]

逐项证明。外弧真空、内弧激发的各项取出 \(\theta^{(t-s)/n}\)。双真空项用中心化关系和 Cauchy 得
\(|B_{00}|^2\le \operatorname{Tr}(Q_0T^N)\sum_{i>0}\lambda_i^{N-2w}|B_{ii}|^2\le u_k^2 Z_N C_N(s)\)。
对外弧激发，写 \(A=T^{(r-t-w)/2}D T^{(r-t-w)/2}\)。Hilbert–Schmidt 不等式给
\(\operatorname{Tr}(Q_0T^r A)/Z_N\le u_k\sqrt{\operatorname{Tr}A^2/Z_N}\)，用了 \(Z_N\ge1\)。把 \(D_{ij}\) 与 \(D_{ji}\) 配对，两个指数的和固定，平分时最小，由几何平均得 \(\operatorname{Tr}A^2/Z_N\le F_N(t)\)。此项保留了反向传播和非真空等能差。

若同一格族 \(an(a)\) 有正的固定物理参考尺度且上端 \(\ell_*\)，周期 \(2^{k+1}n(a)\) 与指定提取相容，固定物理 s,t 的已校准两点、四点在先细化再扩盒时匹配且有界，则两误差消失。得到对应向量的物理指数至少 \(-\log\theta/\ell_*\)。还要对稠密局域向量成立并核对相的选择才有全谱结论。此处不交换极限，不从某个方便的圆柱另选一个真空。

## 接有限秩压缩

若一个固定正压缩 K 满足 \(\operatorname{Tr}K^{2n}\le\operatorname{Tr}T^{2n}\) 且
\(\operatorname{Tr}K^n\ge(1-\delta_n)\operatorname{Tr}T^n\)，只须以
\((1-\delta_n)^2\operatorname{Tr}K^{2n}/(\operatorname{Tr}K^n)^2\)
作 Q 下端。短圆的遗漏必须有上界。此处 K 只做一次保守读数，后续矩形恒等式都回到原作用。见 [原有限秩研究](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/collective-cut)。早期小盒的扇区纯度不能充当本页全态 Q。

[复算](purity.py)包含 494 组谱、44 个两点等号例、216 组非对称插入及两个门槛。
