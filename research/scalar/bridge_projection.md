# 把方环传播一个物理时间步后，再测桥内涨落

对同一个四维 Wilson 方环 \(F=W\)，先消去真空常数，再作欧氏时间传播。这样会提高低能谱权的相对份额。在 \(aT_c=1/4\) 的周期盒上，即使传播一个物理步 \(\ell=1/(2T_c)\)，用两个独立方法估计后，仍得到正的桥方差比例下界。在较细的两个格距，第一组联合区间给零。记录保留了这个差异，并给出独立的线性检验。[原始 Wilson 双副本实验](bridge_measurements.md) · [新反射样本](bridges/filter/)

## 有限圆上可测的希尔伯特空间夹角

令圆周 \(P=8\ell\)，定义
\[
 A_\pm=F(X_{\pm k\ell})-F(X_{\pm(k+h)\ell}),\quad
 f=\mathbb E(A_+\mid X_0),\quad
 U=C(2k\ell)-2C((2k+h)\ell)+C((2k+2h)\ell).
\]
以下 \(h=1,\ 0\le k\ell\le(k+h)\ell\le P/2\)。\(X_0\) 是整个空间切片，\(C\) 可用未减均值的两点函数。固定 \(X_0,X_{P/2}\) 后，两半历程独立且由时间反射互换。因此
\[
 U=\mathbb E[A_+A_-]=\|\mathbb E(A_+\mid X_0,X_{P/2})\|^2\ge\|f\|^2 .
\]
给定一个可测的等时代理 \(g(X_0)=W(X_0)-c\)，\(S=\langle g,g\rangle\)，有 \(D=\langle f,g\rangle=C(k\ell)-C((k+h)\ell)\)。所以 \(r=|D|/\sqrt{SU}\) 是实际夹角余弦的下界。在真空时间极限，\(f=T^k(I-T^h)W\)，\(T=e^{-\ell H}\)，并有 \(U=\|f\|^2\)。在有限周期直接使用上述条件均值。[Wilson 时间反射正性](https://doi.org/10.1016/0003-4916(78)90039-8) · [反射半区核的独立枚举](../test_bridges.py)

把共享外构型的 \(m\) 扫双副本半平方差写为中心切片空间上的正二次型 \(B\)。从精确的条件方差关系得 \(0\le B\le I\)。若 \(B(g)\ge\kappa S\)，则
\[
 B(f)/\|f\|^2\ \ge\
 \left[\sqrt{\kappa}\,r-\sqrt{1-\kappa}\sqrt{1-r^2}\right]_+^2. \tag{1}
\]
证明只需在单位向量上把 \(\langle f,g\rangle\) 分成 \(B\) 和 \(I-B\) 两项，各用一次 Cauchy–Schwarz。写成两个角的和可得 (1)；二维空间的秩一正交投影能达到这个界。要得到正数，两个输入的平方重叠与涨落比例需要满足 \(r^2+\kappa>1\)。第二幅图画出这个界面。图中点使用联合下界。

![实际双副本格点测量与等时代理对滤波向量的夹角检验](bridge-results.png)

## 两种抽样估计同一个反射范数

第一种在同一实际周期 Wilson 样本上冻结对跖的两张空间切片。在各半区做四十次条件全扫，对 \(A_+,A_-\) 分别求平均，再把两半的平均相乘。平衡外构型在给定这两端后已有两个条件独立的内部历程，每个条件扫保持平稳，两半的平均可以相乘。一个半区内的连续更新可以相关。两个端点都用作原点，并轮换切分位置。每个格距有十六条冷热起点均分的独立链、1024 次预热、20 批、每批 16 次外扫、每四扫测量一次。第二种用阶段十八的独立数据：\(D=D_k,\ U=D_{2k}-D_{2k+1}\)，其中 \(D_n=C(n\ell)-C((n+1)\ell)\)。粗格使用独立长链，其余两个格距使用原主样本。[两个时间半区的原始批次](bridges/filter/) · [先前独立链](matched/) · [分层算法的原论文](https://arxiv.org/abs/hep-lat/0108014)

对每个几何用独立的十六链双副本复测估计 \(B_8/S\) 和 \(S\)，每个格距、每个 \(k=0,1\) 用两种方法估计 \(D,U\)。全部 36 项采用 Bonferroni 单侧校正，取 \(D\) 下限的最大值和 \(U\) 上限的最小值。用 Fieller 法给 \(\kappa\) 下界，其余单项采用整链均值的 \(t\) 区间。代入 (1) 给出下表的名义联合 95% 统计下限。两个桥半宽上使用同一个时间滤波，零表示当前区间尚不能区分出正数。[全部输入、区间与未裁剪点估计](bridges/filter/projection.csv) · [复算](bridge_projection.py)

| \(N_t\) | \(k=0,\ d=\ell\) | \(k=0,\ d=2\ell\) | \(k=1,\ d=\ell\) | \(k=1,\ d=2\ell\) |
|---:|---:|---:|---:|---:|
| 4 | 0.6251 | 0.5269 | 0.0493 | 0.0223 |
| 6 | 0.4123 | 0.3603 | 0 | 0 |
| 8 | 0.3398 | 0.3673 | 0 | 0 |

最细格 \(k=1\) 的直接反射范数点估计为 \(-3.08\times10^{-6}\)。理论真值非负，两半乘积的单样本有符号。这里保留原估计，统计下界使用其上置信端点。

## 对两个细格的独立定向检验

矩形区间会丢失 \(D,U\) 和 \(S,B\) 各自的相关性。为检验同一有限周期 \(d=\ell,\ k=h=1\)，另开全新种子的两组测量。选定代理系数 \(t=4\)、\(\alpha=1/40\)、候选下界 \(\eta=0.01\)。若 \(B(f)\le\eta\|f\|^2\)，对 \(B\) 及 \(I-B\) 分别用带参数的 Young 不等式，必有
\[
 L=2tD-\big[1+(\alpha^{-1}-1)\eta\big]t^2 U-S+(1-\alpha)B(g)\ \le 0 . \tag{2}
\]
具体地，\(2t|\langle f,Bg\rangle|\le (t^2/\alpha)B(f)+\alpha B(g)\)，另一项至多为 \(t^2(\|f\|^2-B(f))+S-B(g)\)。故只要一个**线性**期望严格为正，便检出了滤波向量的涨落比例。选定的数值给 \(L=8D-22.24U-S+0.975B_{16}(g)\)。独立复测直接保留矩之间的协方差，不需要除以噪声占比较高的 \(U\)。

每个格距各取十六条方环时间差链，1280 扫预热、28 批、每批 48 扫、每四扫测量、24 次条件更新；另取十六条独立双副本链，1024 扫预热、16 批、每批 24 扫、每六扫测量、每个副本 16 次更新。按复本号配对，各对独立；两个格距各作单侧 Bonferroni 校正。种子与前面的测量分开。[预先固定的线性检验代码](bridge_contrast.py) · [独立的全部原始批次](bridges/filter-confirmation/)

| \(N_t\) | \(L\) 样本均值 | 两个格距联合的名义 95% 单侧下限 | 对 1% 下界的结果 |
|---:|---:|---:|---|
| 6 | 0.00025700 | −0.00003616 | 区间跨零 |
| 8 | 0.00018313 | ＋0.00002151 | 下限为正 |

独立复测在最细的这个有限盒上检出了 1% 的桥内涨落比例。中间格的点估计较大，链间波动也较大，现有样本不能在选定置信水平给出同一下界。两个格距的冷热起点分组均值之差及未舍入数据一并保存。这里的判断仍限于给定时间圆、一个传播步和这一方环。[固定对比的完整结果](bridges/filter-confirmation/contrast.csv)

## 去往真空谱的条件

在真空中，若同一 \(\ell\) 上沿无界 \(k\) 子列有 \(B(f_k)\ge\eta\|f_k\|^2\)，则 \(W\) 可见的严格正能谱底至少为 \(\operatorname{artanh}(\eta)/d\)。因为 \(v_d(f_k)\le\langle f_k,\tanh(dH)f_k\rangle\)，而归一化的时间滤波谱平均会集中到该谱的下边缘。固定维代理有自己的极限：当最低能只是连续谱边缘时，归一化滤波态对每个固定代理都可趋于正交。广义自由场和双粒子例给出了随传播时间改变探针内部尺度的具体做法；对已取零空间动量的方环，再平均整体位置不能改变其内部波函数。原模型还需控制增长的传播时间、减小格距、扩大物理盒及实际重整化场。局域虚拟更新提供另一种不依赖这个等时代理的单路径检验。[单份路径证书](filtered_bridge.md) · [可变空间尺度的控制模型](adaptive_scalar.md) · [传到选定相的谱条件](phase_words.md)

~~~bash
python3 -B -m scalar.matched_sample /tmp/ym-wilson-bridge --filter --seed 28112641 --replicates 16 --blocks 20 --batch 16 --stride 4 --inner 40 --burn 1024 --workers 14
python3 -B -m scalar.bridge_projection
python3 -B -m scalar.bridge_figure
python3 -B -m scalar.matched_sample /tmp/ym-wilson-bridge --nt 6 8 --out scalar/bridges/filter-confirmation --seed 28112642 --replicates 16 --burn 1280 --blocks 28 --batch 48 --stride 4 --inner 24 --workers 14
python3 -B -m scalar.bridge_sample /tmp/ym-wilson-bridge --nt 6 8 --widths 1 --out scalar/bridges/filter-confirmation/clones --seed 28112643 --replicates 16 --burn 1024 --blocks 16 --batch 24 --stride 6 --depth 16 --workers 6
python3 -B -m scalar.bridge_contrast
~~~
