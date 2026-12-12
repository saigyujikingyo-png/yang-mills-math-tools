# 第 62 轮独立复核记录

原件为 [主控固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12)及[工具侧固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96657f01d69b27e65110445c3e5c5822c7a2d363/research/strip-continuation-2026-12-12)。本次重点为 F16、D4、LAYER (28)。上游的真空构造与带源覆盖只按其列明的假设接入。未发现下述步骤中足以否定条件结论的错误。

## 一　两长度的共同分母

按 [MOTION](MOTION.md) 的记号。固定近端 \(l\)，补端 \(c=R-\sigma-l\)。整余弧积分是 \(W_c\)，两边都要用 \(N Z_*\)。给 \((x,y')\) 后，把 \(f_l W_l\) 的两个分子分别卷积 \(C_a\)，除以 \(W_{l+a}\)，得到 \(f_{l+a}(x,y')\)。故
\[
 E_{\omega_l}\left|f_l(x,y)-f_{l+a}(x,y')\right|^2=A_l-A_{l+a}.
\]
若在同一坐标上比较 \(f_l(x,y')\) 与 \(f_{l+a}(x,y')\)，就需要另收 \(O_R(a/\sigma)\) 的范数。由正实谱的包络取得核及其两阶导数后，降向取 \(\sqrt{D/G}\) 的格点步长，截在正余量内，才有 F9 的核平方根界。未假定非整格谱幂有正密度。

把 \(W_l\) 求导，梯形公式上端为 \(C_R\sigma^2\) 乘 \(\sqrt{Z_*}\)。\(f_l\) 的幅界是 \(2/\sigma\)。远臂同时缩短产生的交叉是
\[
 V_\sigma=\frac{z'(\sigma)-z'(-\sigma)}{2\sigma N}.
\]
前置正号来自短臂的 \(A_l\)，负号来自补臂的 \(-V_\sigma\)。两者差乘 \(a\) 给 \(\delta_l\)，误差 \(O_R(a\sigma+a^2/\sigma)\)。共同二阶位移为 \(B=(z(\sigma)-2+z(-\sigma))/(\sigma^2N)\)，二者差为 \(O_R(\sigma^2)\)。这两处看似相同的分式一个用导数、一个用差商，不可提前设相等。

缩小 \(v_l=A_l-V_\sigma-C_R(\sigma+a/\sigma)\)，若末端为正则所有前项为正。由反对称差与 Cauchy，F14 中第一项是 \(\sum_l(v_l-v_{l+a})/v_l^2\)，逐项至多 \(1/v_{l+a}-1/v_l\)。长度 \(h\) 时得到
\[
 v_{\rm end}\le\mathcal D/h^2+O_R(\sqrt{a\mathcal D/h}/\sigma).
\]
末端非正时直接使用定义。于是 F16 成立。选择 \(\sigma=a\) 不适用。若想同时细化，可取 \(a^{1/4}\) 按格对齐，先逐固定 \(R\) 控住 \(J_R(t)\) 和所有包络。

## 二　双带响应

在两个空隙上把 \(C_b,C_{b+\sigma},C_d,C_{d+\sigma}\) 简写为 \(A,B,C,D\)。两个正交叉分支各长 \(R\)，其余分支各长 \(R-\sigma,R+\sigma\)。得分差乘两核给
\[
       ((B-A)(C+D)-(A+B)(D-C))/(2\sigma)=(BC-AD)/\sigma.
\]
所以信号回到原圆，归一仍有因子 \(N\)。积分两个得分乘积则是 \(B_\sigma\)，因为四项按 \(+,-,-,+\) 组合。D3 比较近邻圆的分布时须把未变化空隙与带一起积分后再用 Hilbert–Schmidt 界。不能直接拿居中之后的单步算子范数。

D4 对任一有界两带读数成立。近带时间延后时，远带内两个副本的内部时间差保持不变。若连两个副本相应的一端也动，D7 的响应可能归零。用这一方法避开[整标签信息的反例](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8967893435dcc6d33f8c2ef8308bee9376305269/research/three-ring-drift-2026-12-12/math_tools/handoffs/2026-12-12/three-ring-drift/RED.md)是合法的。它没有给反例中全部标签的条件互信息设上限。要把位移信号扩成三维计数，仍须原空间方差或斜向形状控制。本包不把单条带的增益重复乘以体积。

## 三　删片与双绝对矩

[LAYER (28)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/arc-pressure62/LAYER.md) 的第一项取正，因为对 \(-\beta/s\) 求导。第二项取负，因为对 \(-s\beta\) 求导。第一项的单边常数由层核的正规化减掉。实际时间键乘积、像群和两端半磁价见 [BOUNDED](BOUNDED.md)。参数两端的热律不同。[工具侧 SEWING](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/96657f01d69b27e65110445c3e5c5822c7a2d363/research/strip-continuation-2026-12-12/math_tools/handoffs/2026-12-12/strip-continuation/SEWING.md) 的方向位使用另一混合律，其开关概率不能在原样本上直接照抄。

BAND 的两个 Schatten 范数使用 \(1/\alpha,p/2\)，其中 \(\alpha=1-2/p\)。跃迁权 \(c'_{ij}=c_{ij}\exp[-\alpha R\omega_{ij}]\) 的上端索引在 \(j\)。换向读 \(t>R\) 时宜交换 \(i,j\)，小分母取 \(R\)。原两片距离与谱距离相等需要保留**全部**对径空间片。仅观测部分函数者只有下界。LAYER (29) 的路径速度平方在同一参数 \(s\) 下非负，(27) 的不同参数交乘须保留符号。极限 \(a^{-2}\) 的量级由 [TORUS](TORUS.md) 以一条空间圈独立核对。

## 四　方法与新近来源

* [NIST DLMF §10.32](https://dlmf.nist.gov/10.32) 和 [§10.40](https://dlmf.nist.gov/10.40) 对照了球面积分与 Bessel 比的大参数极限。[SHARP](SHARP.md) 的常数由单变量方差分部积分推出。
* [Lemoine、Nohra 的二维平行输运场研究](https://arxiv.org/abs/2608.15923)给出格作用的紧群状态求和及连续普适性参照。本文对两层独立插值的混合导数另作尾界。[Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014) 的多层方法提示保留共同边界与分开的条件估计，不为本文的四维细化提供上端。
* GitHub 另核 [二维教学实现](https://github.com/EdwardWardell02/Pure-SU-2-Lattice-Gauge-Theory) 和[四维 SU(2) GPU 生成器](https://github.com/AIdevsmartdata/su2-heatbath-gpu)。前者为二维尺度与小盒对照，后者用于识别可能的取样路径。二者均未作为本次样本或程序输入。
* [Anthropic 公开的二次型说明](https://www.anthropic.com/research/riemann-zeta)提示在合并前保留非对角项。[OpenAI 公开的独立复核约定](https://openai.com/index/building-scientific-understanding-with-academic-communities/)用于区分原作者结论和独立核对。这里采用的可复检处理是两臂四项共同消去以及 (14) 的边界项。没有把公开过程当作模型内部状态记录，也未据此引入质量假设。
