# 第 311 轮　两条旁观轴任意慢增及借道短圈的相对热核

2026-12-30。普通四维纯基本表示 \(SU(2)\) 周期 Wilson 律，正边概率 Haar，权 \(e^{-\beta\sum_p(1-\operatorname{ReTr}U_p/2)}\)，每正面一次。原纵轴 \(x\) 周长 \(N\)，借道轴 \(y\) 周长 \(Y\)，另两轴周长 \(Z,W\)，三横周排序为 \(n_0\le n_1\le n_2\)。令 \(\beta\) 和四周期都趋于无穷，允许奇周。下面两种充分条件分别可用。

1. [B1–12](math_tools/handoffs/2026-12-15/physical-thinclock311/Bypass.md) 给
\[
             Y^3\min(Y,Z)\min(Y,W)\gg\sqrt\beta.
\]
这里 \(\gg\) 表示比值趋于无穷。特别 \(Y\gtrsim\beta^{1/6}\) 时，两条旁观轴都可任意慢增长。例 \(Y=\lceil\beta^{1/6}\rceil,\ Z=W=\lceil\log\log(3+\beta)\rceil\)。只需借道轴没有落入局部提升的绕圈范围。B5 以逆读后的两个整圈交换控制真实 Haar 散度，B8 以相邻树段的差支付一阶修正，B12 对每个滞后重选半径。此路不使用 [HT1](math_tools/handoffs/2026-12-15/physical-liftclock306/Torus.md)。[独立复核](math_tools/handoffs/2026-12-15/physical-thinclock311/Slow.md) 另给两条旁观轴有共同下界 \(n\le\beta^{1/16}\) 时的定量界。[反例](math_tools/handoffs/2026-12-15/physical-thinclock311/Pointwise.md) 说明 \(D_1\) 可逐场发散，B6 仅在原律的每个固定有限阶矩成立。
2. **任一横轴作借道。** 令 \(H=1+\log\beta\)。无须指定轴长排序关系，只需 \(n_0\gg\beta^{1/18}H^{7/18}\)。若 \(n_1\ge c\beta^{9/34}H^{-6/17}\)，\(c>0\) 固定，最短轴可缩至 \(n_0\gg\beta^{1/34}H^{5/17}\)。完整中间条件见 [临界表](math_tools/handoffs/2026-12-15/physical-thinclock311/LogProof.md) 和 [U1](math_tools/handoffs/2026-12-15/physical-thinclock311/Curve.md)。[M1–3](math_tools/handoffs/2026-12-15/physical-thinclock311/Mirror.md) 中单独的短借道轴留下奇部分，不能用两个旁观轴的互逆配对消去它。[独立核查](math_tools/handoffs/2026-12-15/physical-thinclock311/Audit.md) 分开处理面、角与截面估计。

## 传出的量

在 \(k\le N\) 个连续不重复的纵步上，原边与负、正侧固定横距 \(h,h'\ge1\) 的绕道积按侧序记 \(X_2,X_1,X_3\)。设 \(A=X_1X_2^{-1}, B=X_3X_2^{-1}\)，两次序为 \(ABX_2,BAX_2\)。按两张预定号表 \(\sigma,\tau\) 读取同场有序积 \(G_\sigma,G_\tau\)。取 \(s_a=(\sigma_a-\tau_a)/2,\ d=\sum s_a^2\)。由 [#304 的格林流行列式](math_tools/handoffs/2026-12-15/physical-alternating304/Alternating.md) 得 \(\mathcal D=\sum_{a,b}s_as_b\delta_{|a-b|}\)。上列任一条件都给每个固定最高权 \(i\ge1\)
\[
           \frac{E\chi_i(G_\sigma G_\tau^{-1})}{i+1}
                    =\exp[-4i(i+2)\mathcal D/\beta^2]+o(1)
\]
且对号表一致。若 \(\liminf d/\beta^2>0\)，相对与联合概率密度分别与 \(k_{4\mathcal D/\beta^2}(x)\)、\(k_{4\mathcal D/\beta^2}(xy^{-1})\) 一致相差 \(o(1)\)，热核用概率 Haar 及单位三球。若 \(d=o(\beta^2)\) 则相对元依概率趋一。趋 Haar 的充要条件为 \(d/\beta^2\to\infty\)，包括满周。沿 [SP1](math_tools/handoffs/2026-12-15/physical-sequence305/Sparse.md) 与 [C1](math_tools/handoffs/2026-12-15/physical-sequence305/Capacity.md) 得原量词的预定码本最优值。不能取读场后选表、增长横距或随格增长的表示阶。

## 短借道路线的复核顺序

* [矩形 R1–13](math_tools/handoffs/2026-12-15/physical-thinclock311/Rect.md) 给同一原圆任意重复片内路径 \(P\) 的 \(a\) 格宽矩形尾 \(C\exp(-c\beta u^2/(a\sum d_e^2))\)，\(d_e\) 计正逆总次数。允许每片同一非负磁权。保留真实余程投影。由此得到局部坐标的两短轴上端。
* [局部图](math_tools/handoffs/2026-12-15/physical-thinclock311/Local.md)、[两段点规](math_tools/handoffs/2026-12-15/physical-thinclock311/Hybrid.md)、[二阶核查](math_tools/handoffs/2026-12-15/physical-thinclock311/Gauge.md) 接 [带源压强](math_tools/handoffs/2026-12-15/physical-thinclock311/Strip.md)。S7 以分部求和处理曲率交叉项，S9–11 给截断行列式的低根补行与均值场余项。
* [宽带](math_tools/handoffs/2026-12-15/physical-thinclock311/Wide.md)、[单短轴](math_tools/handoffs/2026-12-15/physical-thinclock311/Shape.md)、[平方磁源](math_tools/handoffs/2026-12-15/physical-thinclock311/Magnetic.md) 逐步分开多绕数和小角单绕数。前者用排序总费用，后者在单个短轴取全色平方源。两法都在真实热圆上比较，保留分母。

## 反向边界与复算

本轮移除了时钟对两条旁观轴的额外增长条件。未把微观相对元代换成物理热周期上的低温费用。紧致 \(U(1)\) 及三色 Maxwell 的群积在交换次序下逐场相同。自由纵模 \(2\pi/x\) 在 \(x=Y\) 和固定 \(Y,\ x\to\infty\) 时的 \(Y E\) 分别为 \(2\pi\) 和零。Banks–Zaks 与热边界 \(\mathcal N=4\) 的物质权不具备此处原单边六钉条件律；只凭非交换性也无法排除共形窗口。固定物理厚度 \(Z_c=1/T_c\) 的三维 Ising 临界行为不由短圈混合控制。没有证明相间统一正隙或有限纵长 32。

执行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。15 个脚本含有理散度 360 对、1,764 个树路差分、289 个奇偶反例、103,162 次尺度和 40,896 次支撑检查，另有连续核区间、351,384 个散度标签、几何计数及有限维浮点矩阵对照。Lean 4.32 的 32 条标量只核尺度、分解与部分幂次。均不代替原积分与极限证明。无新生产场。公开资料沿用 12 月 30 日来源扫描及 [OpenAI 数学库固定版本](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)，未引入外部结论替代原推导。
