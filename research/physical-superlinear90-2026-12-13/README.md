# 第 90 轮　普通热迹的超线性上端与整数动量

**主结果是一个充分条件。** 令 \(m=T/s\)，\(K(s,T)\) 为同一真实提取的第二层形状表
上空间 \(T^3\)、时长 \(s\) 的完整普通真空归一热迹。沿用[物理与数学输入](math_tools/handoffs/2026-12-13/physical-superlinear90/SOURCES.md)。
若在一个充分大的有限 \(m\) 上有
\[
                              K(s,T)\le m^{17/16},
\]
则该提取上每个指定支撑相都有共同正质量下端。也可用普通热纯度
\(\mathscr Z(2s;T^3)/K(s,T)^2\ge m^{-17/16}\)。
这里尚未给出有实用意义的数值起点，显式判据仍见
[第 89 轮 (1)](math_tools/handoffs/2026-12-13/physical-seed89/LINEAR.md)。
**四维各向同性 Wilson 运行的低温热迹上端仍未证得。**
没有把同一有限盒的正隙、短距离压力或中心荷试验当作指定相的质量隙。

## 最短的论证路径

1. [MODULAR (M1)–(M5)](math_tools/handoffs/2026-12-13/physical-superlinear90/MODULAR.md) 把 \(E\lesssim m\log m\) 内的非零整数动量排除。
   先把所有投影方向与横线比较，再把小频率按横线自身的热权估计。每个三维余类只计一次。
2. [CONTOUR (C1)–(C7)](math_tools/handoffs/2026-12-13/physical-superlinear90/CONTOUR.md) 从热权放大的误差反求一条复积分路径。
   不完全 Beta 积分给单叶参数，曲线上检验函数的实部等于允许的边界代价，
   另加无穷远衰减项得到严格余量。一次正滤子同时处理所有重数。
3. [RAISE (R1)–(R6)](math_tools/handoffs/2026-12-13/physical-superlinear90/RAISE.md) 先伸长一根边，再放大两根和三根。
   若某只最小体积的盒碰到上端，模动量熵要求沿最长边的平均指数超过 \(0.6\)，
   谱滤子却给至多 \(1/2+o(1)\)。排除接触后重启这一过程，
   固定有限次即进入显式线性判据，最后才传回各支撑相。
4. [FRONTIER (R7)–(R9)](math_tools/handoffs/2026-12-13/physical-superlinear90/FRONTIER.md) 换算成压力或末层噪声读数。
   例如 \(u=u_0e^x,\ b(x)=u^4P(\infty,u,u,u)\)，若
   \(b(x)\le x^{-1+o(1)}\) 且 \(\liminf\int_0^X b(x)\,dx/\log X<3/4+10^{-17}\)，
   则有共同正隙，依赖[压力平均](math_tools/handoffs/2026-12-13/physical-uniform90/AVERAGE.md)
   和[去速率证明](math_tools/handoffs/2026-12-13/physical-uniform90/ENVELOPE.md)。

## 检查和互补路径

| 文稿 | 作用 |
|---|---|
| [SUPPORT](math_tools/handoffs/2026-12-13/physical-superlinear90/SUPPORT.md)、[SWAP](math_tools/handoffs/2026-12-13/physical-superlinear90/SWAP.md)、[SIEVE](math_tools/handoffs/2026-12-13/physical-superlinear90/SIEVE.md)、[WINDOW](math_tools/handoffs/2026-12-13/physical-superlinear90/WINDOW.md) | 实支回送、整数投影、剩余相位及两种平均 |
| [SUPER](math_tools/handoffs/2026-12-13/physical-superlinear90/SUPER.md)、[DISSIPATION](math_tools/handoffs/2026-12-13/physical-superlinear90/DISSIPATION.md)、[THERMOMETER](math_tools/handoffs/2026-12-13/physical-superlinear90/THERMOMETER.md) | 检验较小幂次的假设与误差，用斜角正差分压高频 |
| [独立放大证明](math_tools/handoffs/2026-12-13/physical-soft90/README.md)、[独立复核](math_tools/handoffs/2026-12-13/physical-uniform90/README.md) | 竖线、有限段曲线及九项滤子，另一条 \(m^{1.06}\) 路径，含导数界反向检测 |
| [SCALE](math_tools/handoffs/2026-12-13/physical-superlinear90/SCALE.md)、[CURVATURE](math_tools/handoffs/2026-12-13/physical-superlinear90/CURVATURE.md) | 追踪接近临界的热根速度，用实形状的五阶差排除极端变形 |
| [POSTERIOR](math_tools/handoffs/2026-12-13/physical-superlinear90/POSTERIOR.md) | 同层已读胞和相隔两端的读锥，原片与粗带的奇异值比较，另给每个闭迹阶数的对数误差 |
| [NEON](math_tools/handoffs/2026-12-13/physical-superlinear90/NEON.md)、[CENTRE](math_tools/handoffs/2026-12-13/physical-superlinear90/CENTRE.md)、[SEVEN](math_tools/handoffs/2026-12-13/physical-superlinear90/SEVEN.md) | 六问审计、周期有限格的七个 SU(2) 中心扇区。每个非平凡荷的一步能量上端为 \(3L_A/(2\beta)+O_{L_A}(\beta^{-2})\) |
| [短圆热压](math_tools/handoffs/2026-12-13/physical-infra90/README.md) | [HOT](math_tools/handoffs/2026-12-13/physical-infra90/HOT.md) 在指定高层调参、坏盒与局部化等纸面输入下推出 \(t^4p_0(t)\to \dim G\,\pi^2/45\) 的短时首项。长时上端仍待证。另见[高能计数](math_tools/handoffs/2026-12-13/physical-infra90/WEYL.md)、[重复粗场与稀有事件](math_tools/handoffs/2026-12-13/physical-infra90/ONE.md)和[拼接与色散的复核](math_tools/handoffs/2026-12-13/physical-superlinear90/DISPERSION.md) |

## 复算入口

从项目根目录运行，Python 3.11 或更新版，需 NumPy、SciPy 和 mpmath。原脚本只作本地读数和算术。
不需访问外部服务，无新增生产链。

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-superlinear90/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-soft90/check.py
python3 -B math_tools/handoffs/2026-12-13/physical-uniform90/check.py
python3 -B math_tools/handoffs/2026-12-13/physical-infra90/check.py
~~~

* [arithmetic.py](math_tools/handoffs/2026-12-13/physical-superlinear90/arithmetic.py) 和 [restart.py](math_tools/handoffs/2026-12-13/physical-superlinear90/restart.py) 核对有限指数余量、6912 组模逆、
  6732 组倍率及五阶差分下端。
* [beta_map.py](math_tools/handoffs/2026-12-13/physical-superlinear90/beta_map.py) 给反求端点严格有理包围，另用数值检验斜率、边界与 Cauchy 反演。
  解析域整体依赖文稿证明。独立九项滤子由 23674 个区间整数复算，另以 8774 个区间核查加权导数。
* [band.py](math_tools/handoffs/2026-12-13/physical-superlinear90/band.py) 检验 864 组有限带和末噪声采样，含真实报告加权费用。
  [centre.py](math_tools/handoffs/2026-12-13/physical-superlinear90/centre.py)、[seven.py](math_tools/handoffs/2026-12-13/physical-superlinear90/seven.py) 检验小复形计数、自由反例、四元数矩与纯电例。
* [dispersion.py](math_tools/handoffs/2026-12-13/physical-superlinear90/dispersion.py) 验算 250 对熵关系、800 个绕相位和五档自由色散。
* 各入口的通过不代表四维生产点的不等式已认证。没有把这些解析证明整体翻译成 Lean。
