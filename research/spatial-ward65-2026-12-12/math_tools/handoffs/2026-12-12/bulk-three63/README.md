# 第 63 轮　真实多层粗化的全图信息量与两条时间带的压力响应

[来源](SOURCE.md) 记录指定提交和前两轮的依赖。[AUDIT](AUDIT.md) 及 [AUDIT2](AUDIT2.md) 逐段核查 [variance62](../variance62/README.md) 的长方形压力链 (1)–(110)。核查范围内没有发现使该链失效的缺口。该链的已知短轴在物理单位下仍趋零。

## 现有上端

在同一固定物理盒上，写 \(\varepsilon\) 为原格距，\(\beta\asymp\log(1/\varepsilon)\)，\(\ell=\log(2+\beta)\)。所有条件概率均在真实联合律中计算。以下两个结论使用不同的局部读数。

1. **实际粗化。** 对十月构造的非平凡紧连通简单矩阵群与同一 Run，走 \(r\ge1\) 步，累计倍率 \(T=\prod_{i=1}^r L_i\le\beta^{1/3}\ell^{-5}\)，最后卷积次数 \(K=J_r\)，最终周期 \(n_r\)。原 Wilson 场 \(U_0\)、最后一步的实际预测 \(P\) 与输出 \(W\) 满足 [DENSITY (411)](DENSITY.md)
   \[
      \frac{I([U_0];[W])}{n_r^4}
      \asymp\frac{I(P;[W])}{n_r^4}
      \asymp \frac{(\log K)^3}{K^2}.
   \]
   取满足条件的最大步数时，\(r\to\infty,\ \log T/\log\beta\to1/3\)。周期边全部计入。结论确定增长阶，尚未确定极限常数。
2. **时间带。** 给定同一空间周期 \(R\)、同一裸作用的三个真实圆 \(t,R,2R-t\)，\(0<t<R\)，\(t/2,R-t/2\) 对齐原整步。设 \(F\) 是原对数配分，\(J=F(t)+F(2R-t)-2F(R)\)。用 [REPORT (459)](REPORT.md) 在两条时间带上生成同一规则的有限报告，定义 \(H_z\) 为 \(t\) 圆和 \(2R-t\) 圆报告律的负二倍对数亲和度。取 \(s=\lfloor\beta^{1/10}\ell^{-2}\rfloor,\ m=\lceil\varepsilon^{-1/2}\rceil\)，令 \(\lambda=C(s^5\ell^6+s+1)/m\to0\)。由 [TWO (466)](TWO.md)
   \[
      J\le\min\{2H_z+2\log(1+2\lambda),\
             H_z+4\operatorname{arsinh}(C\sqrt\lambda e^{H_z/4})\}.
   \]
   无需假设热迹曲率已有一致上端。若稍宽的 \(J_R(t-\eta)\) 在该盒上有界，[REVERSE (475)](REVERSE.md) 给 \(H_z=J+o_R(1)\)。在任意精度下，两条完整带还有 \(H_z^{\rm full}=J+H_r^{\rm full}\)，其中 \(H_r\) 比较同一 \(R\) 圆上的两个间隔。压缩后的同圆相减误差见 (473)。

在第二项中，每条带的时间半宽为 \((s+1)\varepsilon\)，从原对径位置向指定臂内各移动 \(j\varepsilon\)，\(j\) 在 \(m,\dots,2m-1\) 中均匀并报告。每个臂标签分支的 Shannon 熵除以一张**原格**缝体积 \(V=(R/\varepsilon)^3\)，至多为
\(C\beta^{-1/10}\ell^4+C\log(2+Vm)/V\)。没有传递连续的侧墙、时间端帽或失败盒原变量。此报告是新构造的局部观察，未证明只保留指定 Run 的粗化输出也有同样的方差保证。

## 证明次序和检查重点

| 页 | 可使用的部分 |
|---|---|
| [COVARIANCE](COVARIANCE.md)、[MEAN](MEAN.md) | 固定墙 Coulomb 切片内逐边协方差近似，双调和方程消除压力梯度，两步内点近似后只需 \(O(\ell^5)\) 自然对数单位编码均值。 |
| [PREDICTION](PREDICTION.md)、[DENSITY](DENSITY.md) | 真实站点规的二次 Taylor 系数逐对绝对和，半单性消去颜色标量收缩。各胞在同一原样本上分开选坐标，熵上端只对单胞边缘积分。 |
| [FISHER](FISHER.md)、[BRIDGE](BRIDGE.md)、[SHIFT](SHIFT.md) | 对径两缝完整曲率，真实三圆混合的两个臂长标签，内移平移后的后验二次矩预算。 |
| [POISSON](POISSON.md) | 同时对任意多个固定墙盒作对偶散度测试。加权边界、切片微分和测试稠密性给统一的 \(Cs^5\ell^6\) 条件方差费用。 |
| [TRACE](TRACE.md)、[REJECTION](REJECTION.md)、[REPORT](REPORT.md) | 缝迹最小提升和低维子空间，精确拒绝子密度消除外框架及墙均值，失败盒用正因子分解作有限编码。每盒失败概率只进入熵。 |
| [TWO](TWO.md)、[REVERSE](REVERSE.md) | 用同一份报告估两标签，未读协方差控制四分支乘积之差。两圆上端 (466) 加强了 (442)、(459)，不再需要 \(2\log2\) 或同圆附加项。 |
| [RESPONSE](RESPONSE.md)、[LIMITS](LIMITS.md) | 按同一切向周期和粗化平移取局部条件概率的单臂交叉比，精确消去真空和截距。三个转移例检验单片、低熵或不交支撑的推论边界。 |

目前仍缺 [RESPONSE (465)](RESPONSE.md) 或其他物理尺度上端。特别需要控制真实条件下改变臂长造成的局部概率比，且须满足 [innovations62](../innovations62/README.md) 的方差要求，才能按该路线推出正质量隙。全图信息量与 Shannon 熵的结果不能直接填补这一步。

## 复算

在项目根执行

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/bulk-three63/check.py

脚本核对 (391)–(475) 共 85 个连续式号及相对链接。七态正转移的 Fisher 积分与谱曲率均为 \(0.2752472256846\)，四端原带混入十六格报告后 (472) 的最大误差小于 \(2\times10^{-15}\)。另用 [geometry_check.py](geometry_check.py) 在 81 个内顶点、432 根活动边及 864 个活动面的四维盒上对照直接逆、反射 Fourier 逆、缝最小提升和条件 Gaussian 计算。还有 SU(2) 站点、带权分部、正因子细分及离散计数测试。复算不联网、不改动原始数据。数值只用于有限恒等式的核验。
