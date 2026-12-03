# 核对轴向奇旋度、径向恒等式和指定相

核对对象为主控 [26d4ff55](../../../../scalar/shear_odd_curl.md) 式 (3)–(6)、[809c9b9d](../../../../scalar/shear_parabolic_slab.md) 式 (1)–(5) 及其[原格截面](../odd-curl/WILSON.md)。下述逐相传递以项目既有全谱比较的假设为准。对十月 [3456e5e7 的原构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)逐项查阅 12 份源码，按原仓 SOURCES.sha256 校验并保留[路径与散列](october.sha256)。没有重新编译该构造。

## 原 Wilson 场及校准

1. [Polynomial 第 174–186 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Polynomial.lean#L174-L186) 的四个实参数中，只有索引 3 进入非对角位置，乘 \(L_{ij}=\sum_k p_{ik,jk}\)。用同一非零颜色让 \(F_{ik},F_{jk}\) 相同、其余独立曲率为零，就有 \(L_{ij}\ne0\)。[FreeTests 的满射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/FreeTests.lean#L219-L231) 和 [Lift 的张量提升](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Lift.lean#L88-L93)保证可对整个实对称协变张量作这一操作。若实际系数为零，真实空间剪切场为零，与非平凡 Ward 应力及旋转协变不相容。
2. [原插入](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L73-L114) 为终端逆校准接阈值缩放，再接固定截面及 \(a^{-4}\)。达到参考层时，终端的 realForm、orients 和[坐标缩放](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L64-L117)使整个变换为可逆实等变映射。对只开第 4 个参数的张量逐分量作用，仍得到这种张量。于是 12、13 两项在同格同周期乘**共同非零实数**。实测试的两项沿用光滑导数值，原锚点反射由 [reflectedK](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L14-L19)给出。只有整行齐次时可以直接消去这个倍数。若零片见证另有单位，需随之重标。
3. [PublicWilson.Converges](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L73-L91)先固定合适物理周期取格距极限，再按所选增长序列提取无限体积。取 h 使每个固定行的半时距与所用切片可对齐。每一对测点的支架都须分离。先固定 n 或 j，不允许同一推导里把它们与格距一起放大。原 16 份场的显式方环测试不提供该截面的确认。

## 轴向证明逐项核查

* 式 (3) 在相距 \(2h\) 的中面作空间反射。旋度关于第三轴为奇，给负号。对任意谱分割 \(E_i\)，有 \(\sum_i|\langle v,E_i Uv\rangle|\le(\sum_i\|E_i v\|^2\sum_i\|E_i Uv\|^2)^{1/2}=K\)。不必给每一个带符号谱块单独指定正号。
* 式 (4) 用 \(-r,0<r<1\) 的几何级数，核 \(r/(1+rx)\) 一致有界。逐部分和权的余项准确带 \(1/(1+x)\)。因此可用[上轮的带权优化](../odd-seam/WINDOW.md)取代未加权版本。沿轴的有限周期要保留倒序项。
* 式 (5) 以矢量 \((0,p_3,-p_2)\) 收缩剪切。其与第一轴以及 p 正交。标量的 \(p_i p_j\) 和纵向零质量项均消失。投影到静止正质量壳后，两个长度平方为 \(p_2^2+p_3^2\) 和 \(1+p_1^2/s\)。角向因子为非负。把动量限制在足够小、\(p_1 p_3\ne0\) 的固定紧块，涂抹振幅实部严格正，从已知有限配对可推出原点附近 \(\int d\sigma/s<\infty\)。大 s 处的多项式增长还需温和正谱，不能单从一次正时配对推出。
* 式 (6) 在最低奇平面 \(|p_3|=\pi/(2h)\) 处，测试支架给 \(\cos(p_3 x_3)>0\)。壳内密度对 \(p_3\) 在该点附近连续，正时缓冲使各周期像的和局部一致收敛。按圆上 Poisson 积分取 Abel 极限，\(dp_3/(2\pi)\) 换为 \((2h)^{-1}\sum\)。每个质量底邻域都有权，包括底部无原子时。H 与 G 的指数分别为 \(hm_2\) 和 \(\sqrt{(hm_2)^2+\pi^2/4}\)。取逆否，原相对行只在 \(hm_2<(\pi^2/4-\log^24)/(2\log4)\) 的区间内需要误差比 \(4^{-n}H_n\) 小。不能对任意大质量声称这种相对误差一致成立。

## 径向恒等式与单带条件

径向测试的指数变换在每个质量平方壳 s 上等于 \(\Phi(s)\)，可由旋转不变的偶次矩逐项复延拓。令 \(D=r^{-1}\partial_r\)，\(Y_s\) 为四维自由 Euclid 核。在 \(x_1=0\) 平面，\(1+p_1^2/s\) 变为 \(1-D/s\)。先作这个替换，再在 \(x_2=0,x_3=z\) 取 \(-(\partial_2^2+\partial_3^2)\)。故在积分后的径向 F 上有
\[
 H=-2DF,\qquad C=-2DF-z^2D^2 F=H(r)+\frac{z^2}{2r}H'(r).
\]
\(t>2R_0\) 保证求导时仍有缓冲。该式也由[有质量标量的真实 Wick 应力](MASSIVE.md)独立核对。对正谱 \(H\)，\(\mu_t=-H'/H\downarrow m_2\)。改写 \(C/H(t)=e^{-\int_t^r\mu_sds}(1-z^2\mu_r/(2r))\)，即得两种极限。m₂=0 时，固定距离损失乘 t 仍趋零。

空间带式 (5) 的几何条件是站点反射能分开前 M 个平移带，允许共用固定面。前 M 项的异项均非正，余块按范数累加，得到 \((1-q^2)(1-q^M)/(1+q^M)\) 的因子。扩盒后先固定 q，再优化。若 \(c=C/H>0\)，最小化 \((1+q^2-2qc)/(1-q^2)\) 得 \(\sqrt{1-c^2}\)。若 \(c\le0\) 则取 \(q\downarrow0\)。**这是单向的充分条件。** 例如 [有隙标量](MASSIVE.md)在固定带内的最佳平方份额也会远低于 \(1/j\)。

## 从混合传到指定相

[原相测度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L78-L90)给每个非空开集正质量。[Barycenter](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Barycenter.lean#L48-L76)及 [Extension](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L54-L80)提供固定 Schwartz 词的连续性与平均公式。可直接对本旋度做这一步。取 \(0<s_1<s_2<m_{\mathrm{mix}}^2\)，用紧支光滑测试把正能动量限制在该开壳段和 \(p_3\ne0\) 的小块内，平方范数是同一固定 Schwartz 两点测试。混合为零，逐相连续且非负，故所有字符上为零。块内极化因子严格正，穷尽开区间即可覆盖零测的指定字符。没有把非线性比值或带符号有限行按相取平均。

从各相剪切阈值到全谱仍用[原项目的局域荷与楔比较](../../../../scalar/shear_gap_transfer.md)，其输入包括[每相真实平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L80-L99)和[共同场域的 Wightman 条款](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L51-L81)。该比较没有在本包重做全篇形式化。若每个正质量邻域已知的仅是小而非零的混合权，连续性和满支撑都不给指定相一致的小误差。参见[失效对照](../../../../scalar/ward_shear_phase_audit.md)。
