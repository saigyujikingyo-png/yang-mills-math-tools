# 三个时间源的同帧响应与旧层成本

在 \(4^3\) 与 \(6^3\) 两个普通 Wilson 热圆上，第三把纯切向矩形 \(P\) 对训练盲方向的有符号响应区间均含零。预先用两把旧词校正矩形后，仍只得到 \(V/D\ge0\)。两盒的源分母在同一工作事件上均可用有限热圆的反向弧严格排除零。这一判断把需要提高精度的量定位到第三把词对同一波的响应。[统计原表](math_tools/handoffs/2026-12-04/third-shear-gate/report.json) · [热圆不等式与精确对照](math_tools/handoffs/2026-12-04/third-shear-gate/MATH.md)

普通各向同性纯 SU(2)，\(\beta=2.299188\)，时间周长 288。\(Y=(X_t,X_{t+144})\) 为两张完整切向墙，旧域 \(A\) 读两墙起点在 \(z=0\) 的正空间边，\(J\) 再加起点在 \(z=1,2\) 的边。令 \(m_i=E[M_{\rm vol}(t+i)\mid Y]\)，\(M_{\rm vol}=\sum(B_{xz}-B_{yz})/\sqrt{L^3}\)。对 \(m_c=\sum_{i=1}^3c_i m_i\)，分母为 \(D_c=\|m_c\|^2\)，新增空间方差为 \(V_c=\|(P_J-P_A)m_c\|^2\)。[上游几何与两列结果](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/16cdf696721b5c8638ff876937740597cf3ee3fa/research/transverse-mode-2026-12-04/math_tools/handoffs/2026-12-04/transverse-mode/REVIEW.md)

## 训练及独立验收

训练使用较早的每盒 32 条源链。\(M,B\) 两行的叉积以末系数为一归一化并舍入。四格取 \((13,-842,4096)/4096\)，六格取 \((17,-659,4096)/4096\)。舍入亦保留于验收和精确对照。为降低旧层成本，用历史异臂 Gram 单独拟合 \(g=P+uB+vM\)，两盒 \((u,v)\) 分别为 \((-50,-354)/1024\)、\((129,250)/1024\)。[公开冻结的系数、种子与验收规则](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c85b8432f22d4420659010bf35a71b54beb3e2c1/research/third-shear-gate-2026-12-04/math_tools/handoffs/2026-12-04/third-shear-gate/DESIGN.md)

确认使用主控 physical39 第一批每盒 24 条外链、每链 24 帧的源读数。我们在这 1,152 个相同的外帧上新测旧层成本。每帧四个切口，各以四份条件独立内臂读取两层薄带的 \(P,B,M\)，全横向平面求和后做全部异臂交乘。两份记录的场指纹逐帧相等。源档的每个体积响应除以 \(\sqrt L\) 成为层词响应，\(D\) 保留体积母波的归一。对给定 \(g\)，\(C=\langle g,m_c\rangle\)，\(H_g=\|Kg\|^2\) 上控旧预测 \(\|P_Ag\|^2\)，\(W_g=\|g\|^2\)。原分支核从同一起点抽取且保持旧域。六个成本分量和六个裸 Gram 分量都保留符号。[成本源码](math_tools/handoffs/2026-12-04/third-shear-gate/cost.cpp) · [配对与误差计算](math_tools/handoffs/2026-12-04/third-shear-gate/analyze.py)

| 空间盒与预置读者 | \(10^6 C\) 联合工作区间 | \(10^{10}(C^2-D_c H_g)\) 联合工作区间 | 按分母及成本上端计，所需 \(10^6|C|\) |
|---|---:|---:|---:|
| \(4^3,\ P\) | [−5.725, 3.451] | [−7.865, .328] | 28.044 |
| \(4^3,\ g\) | [−3.612, 4.463] | [−7.456, .200] | 27.306 |
| \(6^3,\ P\) | [−3.711, 1.221] | [−5.303, .138] | 23.027 |
| \(6^3,\ g\) | [−5.155, 2.580] | [−4.674, .266] | 21.618 |

单看第三时间列，四格 \(10^6 C_{P3}\) 的区间下端为 .186，\(B,M\) 两项也有正下端。六格在 \(B,M\) 两项有正下端。冻结相消方向将三个时距带符号地相加，第三列本身可测与这个剩余方向可测是两项不同的判断。

每盒 33 个双侧边际，分别保存三读者乘三时间的九个 \(C_{gi}\)、时距 2 至 6 的五个源矩、六个 \(H\)、六个 \(W\)，以及在每条链上合成的七个冻结标量。两盒同一并集事件的名义失败上端 .05，使用整链 Student 模型、\(t_{23}\) 向上取 3.879962、每原矩 \(10^{-9}\) 数值垫。表中端点向外取整。训练及确认的独立性来自外种子分离。源与成本来自同一批确认外链。旧两列表的 .037575 以及热圆时间矩阵的 .045264 各属之前的事件。[原源批设计](math_tools/handoffs/2026-12-04/third-shear-gate/../physical39-measure/BRANCH_DESIGN.md) · [两列事件原始分项](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/16cdf696721b5c8638ff876937740597cf3ee3fa/research/transverse-mode-2026-12-04/math_tools/handoffs/2026-12-04/physical38-measure/README.md)

直接反射积 \(10^6D_c\) 的工作区间为四格 [−5.036,30.611]、六格 [−30.968,27.097]。用同批 \(W_1,W_2\) 和原正转移的反向弧，分别有 \(D_c>2.39\times10^{-209}\)、\(D_c>6.02\times10^{-259}\)。两个数只用于确认固定方向的分母非零。保留全部九个响应的区间奇异值检验也容许零。程序保存 24 个整链向量、\(33\times33\) 均值协方差、冷热与删链诊断。内臂的全部 31,104 个归档值已从种子逐值重放。源程序另外从两个原种子校准帧和四条整链重建了 96 个确认帧。[有理核验](math_tools/handoffs/2026-12-04/third-shear-gate/controls.py) · [完整工作事件](math_tools/handoffs/2026-12-04/third-shear-gate/report.json)

## 哪条追加测量能区分两种结果

在正的 288 层高斯热圆上，每盒造出一对模型，两个模型都严格落在该盒全部 33 个工作区间内。原三列分母 Gram 正定，两个旧响应行、全部成本、全部裸 Gram 和第三读者的前两项响应逐项相同。只改变第三读者在第三时间列的层响应，四格改 \(0.50\times10^{-6}\)，六格改 \(10^{-6}/\sqrt6\)。这个变化使冻结方向的门槛从负变正，原三行响应矩阵的秩从二变三。保留整张原表和相同分母，在该方向直接测量相消后的第三响应，可以区分这两个对照。对照检验的是工作区间的辨识力，原 Wilson 动力学另有约束。[精确构造](math_tools/handoffs/2026-12-04/third-shear-gate/MATH.md) · [逐一核对 132 个区间归属](math_tools/handoffs/2026-12-04/third-shear-gate/controls.py)

还用相同原帧计算了 \(\sum_i c_i(C_{g,i}-C_{g,i+2})\)，作为对接真空时间损失的回顾性读数。四格的 \(P,g\) 分别为 \((-2.564\pm1.548,\ .919\pm1.624)10^{-6}\)，六格分别为 \((-1.291\pm1.033,\ -.759\pm1.288)10^{-6}\)，误差为一整链标准误。在真空平稳链上这类差值恰好配对一步条件创新。传递还需同源真空匹配、见证的时间成本和三时间分母。四、六格的空间增量及短热圆矩阵结果各自在原几何内使用。[条件比较的等式](math_tools/handoffs/2026-12-04/third-shear-gate/MATH.md)

## 复算

从包根目录运行。第一条只读原档，第二条在新的临时目录独立重建全部成本。Python 需要 NumPy、SciPy 和 SymPy，重演成本需要 C++17，Lean 标量使用包内版本。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/third-shear-gate/verify.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/third-shear-gate/replay.py /tmp/third-shear-cost-replay --jobs 4
~~~

成本覆盖的是固定热圆与冻结的两个时间组合（三列中每盒一条），统计区间依赖平衡和整链近似。所用数值垫覆盖读数的预置精度口径，整条浮点热浴轨迹的严格误差另属未证问题。完整 Wilson 分析的量词还包括固定物理时间、细化、扩盒和指定真空。Lean 检查 11 条标量恒等式、符号与计数，区间对照和正矩阵用有理运算核查。[Lean 原件](math_tools/handoffs/2026-12-04/third-shear-gate/ThirdGate.lean)
