# 固定物理块的微步方差：首阶重复、两端平均与截断预算

2026 年 12 月 3 日讨论补记。整色刷新释放一个中央时间片，完整外部包含 \(X_{-a},X_a\)。在同一平稳可逆真空、\(P=e^{-aH}\ge0\) 下，整色条件方差 \(B_{\mathcal C,a}\) 满足
\[
B_{\mathcal C,a}(f)\le V_a(f)\le \langle f,(1-P^2)(1+P^2)^{-1}f\rangle.
\]
固定连续态时右端以支配收敛趋零。变格族以归一物理能谱一致紧为充分条件，共同一阶能量矩进一步给出 \(O(a)\) 的上界。裸磁的两档绝对常数与已匹配物理态的相对读数使用不同的归一。[原格方差行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7ed54ac3888694e3f9e3a48dc1cd822dfe5ac322/research/math_tools/handoffs/2026-12-02/midpoint-gap-tools/PROOF.md) · [整色与锐截断](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/color-participation-2026-12-03)

## 同一源的首两个微步投影

设 \(h=4da,\ T=P^{4d},\ w'=(I-T)v\ne0,\ z_n=(I-\Pi_{w'})T^n v\)。本卡各式用同一相、同一输入 \(z_n\) 和分母 \(\|z_n\|^2\)。因为 \(Tv=v-w'\)，有 \(z_0=z_1\)，且 \(z_2-z_1=-(I-\Pi_{w'})Tw'\)。前两次读数相等是实现的严格自检。写 \(W_j=\langle v,P^jv\rangle\)，在 \(d=1\) 有
\[
\|z_0\|^2=\|z_1\|^2=\frac{W_0W_8-W_4^2}{W_0-2W_4+W_8}.
\]
在两盒 288 层归档中，15 个纯时间矩的工作区间均严格容纳 \(W_j=(11/200)(13/500)^j\)。这一单谱点给分子零、分母正。因此这些区间单独使用时，无法认证该输入范数有正下端。这里只比较纯时间列。可直接估计齐次目标 \(4d B_{\mathcal C,a}(P^d z_n)-\kappa\|z_n\|^2\)，避开小数相除。若确知某一源只有一个正能，则其源谱底可直接从转移乘子读取。[原档与工作事件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/22afb8cc7623a637b383d9ed42aee04e87c871b1/research/spatial-word-gram-2026-12-03/math_tools/handoffs/2026-12-03/source-bridge/README.md)

## 三个时间矩付出的端片上界

取 \(f=P^d z\) 及预测 \(\Phi=(f(X_{-a})+f(X_a))/2\)。记 \(U_{\rm av}\) 为该预测的总体均方误差，\(U_{\rm add}\) 为所有两端加性预测的最小误差。由平稳性和可逆性，\(U_{\rm av}\) 的乘子是 \((3-4x+x^2)/2\)，\(x\) 是 \(P\) 的谱变量。\(U_{\rm add}\) 的乘子为 \((1-x^2)/(1+x^2)\)，由正规方程 \((I+P^2)b=Pf\) 得到。两者相减恰为 \((1-x)^4/[2(1+x^2)]\)。于是对于任意输入、各阶及有限空间体积，
\[
0\le 4d[U_{\rm av}(P^d z)-U_{\rm add}(P^d z)]
\le \delta_d\|z\|^2,\qquad
\delta_d=2d\left(\frac d{d+2}\right)^{2d}\left(\frac2{d+2}\right)^4.
\]
上界用 \(x^{2d}(1-x)^4\) 在 \(x=d/(d+2)\) 的最大值得到，量级为 \(d^{-3}\)。在 \(d=8,64\) 分别小于 \(0.000721,0.000002102\)。实际最优非加性预测可以进一步降低误差。对于预先固定或有独立误差预算的预测器，若其相对两端平均的归一改善严格大于 \(\delta_d\)，则它也优于所有加性预测。有限采样仍须证明改善的下端以及所需三片混合期望。

记 \(C_j(z)=\langle z,P^jz\rangle\)。归一前的上端是 \(2d[3C_{2d}(z)-4C_{2d+1}(z)+C_{2d+2}(z)]\)。对 \(z_n\) 展开后只需原源的时间矩。在 \(d=1,n=2\)，同一两盒现有 15 个时距中，直接计算该式与分母共缺 \(W_{15},W_{16},W_{19},W_{20}\)。补齐这些列只补足表达式。若作统计认证，还要把 \(W_j\)、投影系数和归一放入同一工作事件。物理桥接口 \(g_n=(I-\Pi_{(1-P^{2d})v})P^d T^nv\) 有另一组时距与投影。

## 锐截断可再用一个共同常数

令 \(R_{\mathcal C,a}\) 为条件残差，\(\mathcal B=\sqrt{4d}\,R_{\mathcal C,a}P^d\)。对每个能量 \(E\) 有
\[
4d e^{-hE/2}\tanh(aE)\le hE e^{-hE/2}\le 2/e <3/4 .
\]
因此在锐角度截断公式中可用 \(\|\mathcal B\|^2\le M=3/4\)，或用 \(M=2/e\)。若输入按同一真空内积正交截断，误差至多为原范数的 \(\epsilon\) 倍，截断输入上的平方测量份额至少为 \(\eta_J\)，整输入上的份额至少为
\[
\left[\sqrt{\eta_J(1-\epsilon^2)}-\epsilon\sqrt{M-\eta_J}\right]_+^2 .
\]
这由对 \(\mathcal B/\sqrt M\) 应用原式即得。正号条件为 \(\epsilon^2<\eta_J/M\)。在假设的 \(\eta_J=1/4,\epsilon=12/25\) 上，原界约为 \(0.00052634\)，用有理 \(M=3/4\) 得严格下端 \(0.00984520\)。这些数用来标定工具，实际各向同性长距源的 \(\eta_J\) 仍须由原场取得。

## 对照、极限和复算

- 两模有隙高斯桥在 \(d=64\) 给出未重标单片份额 \(0.00499705\)、固定物理桥份额 \(0.30557330\)、正确投影的重标份额 \(0.65153373\)。三者由代码重新用分数计算。
- 同谱有限链已在后续公开固定版本给出。对 \(u=10^{-6}\) 运行得到晚阶真实桥份额 \(0.6\) 和 \(1.9999985000045\,10^{-6}\)。两条链具有相同的谱；这个差异发生在端片对中片的预测能力。[构造与程序](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/52a9443731ce34d05236802b82dcc74865b1bc3b/research/whole-slice-bridge-2026-12-03/scalar/shear_blind_edge.py)
- 固定空间格、\(\beta_t=N,\ \beta_s=\sigma/N,\ 0\le\sigma\le1/500,\ a_t=\tau/N\) 上的物理半臂 \(16\tau\) 有全片下端 \(0.84255136\)。这个正检验涵盖任意空间体积和时间细化；各向同性的空间去截止仍待证明。[固定空间格证书](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/52a9443731ce34d05236802b82dcc74865b1bc3b/research/whole-slice-bridge-2026-12-03/README.md)
- 共同母样本将全部单边及成对影响写成 \(N+1\) 个函数值的交积。它适合分析跨位移的参与；对带内路径噪声的波函数需要两组条件独立、条件无偏的读数。由部分刷新得到的 \(8/9\) 保留率只控制已存在的整色方差。[Owen 的双线性估计](https://arxiv.org/abs/1205.1774)

在解包目录运行下列命令，只用 Python 标准库。程序核对固定来源的 SHA256，再以有理数比较原矩、三个尺度读数、端片平均差和截断示例。若从另一份检出运行，可用参数传入同一公开版的数据文件。[固定原矩文件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/22afb8cc7623a637b383d9ed42aee04e87c871b1/research/spatial-word-gram-2026-12-03/math_tools/handoffs/2026-12-03/source-bridge/sources.json)

~~~sh
python3 -B math_tools/handoffs/2026-12-03/microstep-review/check.py
~~~
