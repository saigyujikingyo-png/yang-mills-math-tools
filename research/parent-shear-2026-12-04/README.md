# 两个固定物理时距的母波下界与四格旧价格

在普通各向同性 SU(2) 热圆，母波取局部磁剪切分别传播 \(h,2h\)，单侧新带读取其同一个非零位移 \(R=h\) 的奇差。用全表最弱方向检验 \(T\eta/R^2\)，测量层 \(T=2h,\ a=h,\ \beta=2.299188\)。这里 \(\eta\) 是投影平方除未平移母波平方，两个时距里的全部相消组合都计入。

| 结论 | 范围 |
|---|---|
| 四格独立复验 \(\eta>.0000603699\)，六格首批 \(\eta>.0000523442\) | 各自整链工作事件，四格首批下端 0。两盒合报保守名义覆盖至少 90%。 |
| \(\eta\ge.00182\) | 继承原格固定模板二矩比较，充分大 \(\beta\) 的一格与两格时距。Maxwell 极限按有理游走重算。 |
| \(\liminf_T\inf_c T\eta(c)/R^2>.306m\) | 四维有质量自由单粒子，两把显式单侧试词。无质量对照该量趋零。 |
| 四格零动量 \(0\le H\le 1.427835\times10^{-5}\) | 两条原门槛 \(8.8717\times10^{-6},5.7183\times10^{-6}\) 均未决，真实旧预测和指定镜像尺规分别计算。 |

空间旧面上的奇差预测严格为零，真双时间墙给母波范数。零动量的价格在另一批原场上测。4608 帧已全部从种子重建。要得到指定物理真空的质量下界，仍需沿匹配的格族细化、扩盒，再在无界 \(T\) 上支付同源的归一响应。

- [母波矩阵、悬边、物理尺度与反例](math_tools/handoffs/2026-12-04/parent-shear/MOTHER.md)
- [整链端点、校正项、四格独立复验及零动量旧价](math_tools/handoffs/2026-12-04/parent-shear/DATA.md)
- [有质量标量的两种空间形状及误差](math_tools/handoffs/2026-12-04/parent-shear/FREE.md)
- [首批合同](math_tools/handoffs/2026-12-04/parent-shear/DESIGN.md) · [四格复验合同](math_tools/handoffs/2026-12-04/parent-shear/CONFIRM.md) · [来源](math_tools/handoffs/2026-12-04/parent-shear/SOURCES.md) · [逐项机器报告](math_tools/handoffs/2026-12-04/parent-shear/report.json)

从解压目录运行下列命令。Python 3、NumPy、SciPy 用于读取原始列与数值诊断。Lean 使用随附版本，G++ 构建可复现的热浴观察器。脚本默认只读发布文件，在临时目录构建和写中间数组。

~~~bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/parent-shear/check.py --lean --anchor --spot --jobs 2
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/parent-shear/check.py --replay --jobs 6
~~~

[首批公开固定提交](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/504f823ff7e8c4bee2d336fd3d6b2326c4fbcd78) · [四格复验公开固定提交](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/2547ee3502d0015c70e36dcdc1b654ef4fd693aa)
