# 时间表的最窄可见带与旋转源合计

2026 年 12 月 3 日，资料侧对 [mirror-prefix](../mirror-prefix/README.md) 第十三轮的复核及扩展。两条推导的输入不同。固定格距部分在充分小的正耦合下使用已给的局域低带展开。物理尺度部分是对原旋转稠密源的条件判据。**原各向同性物理族的晚时正下端仍开放。**

## 优先给主控的三项

1. **时间差允许增阶。** [DIFFERENCES (14)–(18)](DIFFERENCES.md) 用 q 个相干旋转，\(T/q=O(1)\)。正负两臂对所有标签各做相同 d 次固定物理时间差，\(d=o(\sqrt T)\) 时，归一位移 \(s\sqrt T\) 的极限仍是 \(\exp(-\Delta s^2/2)\)。无需证明绝对值代价有界。若新带镜像行的份额达到 \(\eta\)，则 \(\Delta\ge-\log(1-\eta^2)/s^2\)。临界 \(d/\sqrt T\to c\) 可改用 \(2cs<\pi/2,\ \eta>\sin(2cs)\) 的充分门槛。四维无质量自由标量保留真实横向差分给反例，\(c=s=h=1\) 时空间比趋 .65309666，延时比仍趋一。
2. **分开合计时间与标签。** [ROTATED (7)–(11)](ROTATED.md) 将所有角度交叉留在原臂内，对各标签使用同一半正定的时间矩阵 W。允许相消成本 \(\Gamma\) 次指数增长。附加 \(I=\sum W_{ij}(T/u_{ij})D_q(u_{ij})/\sum W_{ij}D_q(u_{ij})\) 有界即可用二阶空间矩。时间延迟的标量读数只需前者。核心步骤是离散旋转的多重精确零点将复盘内的局部微分误差压至指数小。
3. **固定 K 后全带极限和尖锐常数。** [SLAB (1)–(3)](SLAB.md) 从完整热圆重建近片，旧坐标先钉、新带再比较。[WIDTH (4)–(6)](WIDTH.md) 比较指数空间的所有压缩特征值。居中带宽 \(s\sqrt T\)，K 个时距在 \([n,2n]\)，\(T=2n\)。所有时间方向的最差表为全部节点并至 \(2n\)。完整带的最小份额固定 s 时渐近 \(3s/(8\sqrt{2\kappa K})\)。若 \(s/\sqrt{\kappa K}\to u\)，极限是 \(f(u/(4\sqrt2))\)，\(f(r)=(3r-r^3)/2\) 在 1 处起截为 1。需先送 T 再送 K，不能把该精确值套在同时增长的任意病态矩阵上。

[正权时间表与原 8⁴ 数据](WEIGHTS.md)给另一种量词。小耦合下对逐元非负的半正定 W，任意增长的时间表都保留至少 \(\operatorname{erf}(s/(2\sqrt{2\kappa}))\)。旧 \(\beta=2.299188\) 档的单词、近片双时距在 x=1,2 分别越过 \(1/24,1/18\) 的回溯工作门槛。两位置不合并，未使用尚在进行的其它新链。未分层数据的第二时距仍跨零。数值仅为后续设计。

## 复算

Python 3、NumPy、SciPy、mpmath、项目 Lean 工具链。可选重放需要 g++，按原浮点环境比较。以下从包根运行。检查程序不改动正式输出，编译在临时目录中完成。

~~~sh
d=math_tools/handoffs/2026-12-03/mirror-aperture
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --replay --jobs 2
python3 -B "$d/width.py" --k 8 --s 1 --kappa 1
python3 -B "$d/contrast.py" --td 65536 256
~~~

[width.json](width.json) 用 130 组按时点与特征值计的单调检查及 987 个有理递推系数。[contrast.json](contrast.json) 以有理交乘保留相消，展示值四舍五入。[rows.json](rows.json) 给原八层表的全部有理系数、回溯整链误差、无隙及角求积诊断。[核查和来源](AUDIT.md) 记录原包散列、文献与并行结论边界。新增两卡 `wilson-mirror-aperture`、`wilson-rotated-difference`。

下一项真正的验收是在同一原格代表、相同角度和全分母上，为 [式 (8)](ROTATED.md) 取得不消失的镜像净响应。时间差可以消除慢变背景，但它也可能放大相消噪声。必须用相同原臂先形成时间差，再跨两臂相乘，不能用差分前的总量归一。
