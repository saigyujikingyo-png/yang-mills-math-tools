# 两种局域磁面在同一剪切时间表上的净响应

普通各向同性 \(SU(2)\) Wilson，\(\beta=2.299188\)，空间 \(4^3\) 和 \(6^3\)。在同盒时间真空，给定旧有向面和两张远时间片后，新增一层基本面的平均差对 \(PM\) 自身平方的工作下端升至 **6.7889% 和 3.5207%**。两盒的极弱源 \(f_\star\) 净响应区间都跨零。六格还检出冻结弱读者的零法向动量幅度超过原逼近门槛。参见 [带符号完整表](math_tools/handoffs/2026-12-04/face-filter-matrix/TABLES.md)、[数学推导](math_tools/handoffs/2026-12-04/face-filter-matrix/MATH.md)及[数值与预算](math_tools/handoffs/2026-12-04/face-filter-matrix/calibration.json)。

| 同盒验收 | \(4^3\) | \(6^3\) |
|---|---:|---:|
| 本轮实测单布局成本给 \(PM\) 的新增份额 | >6.3728% | >3.4505% |
| 再用本盒 \(W_0\) 上端 | >6.7889% | >3.5207% |
| 两个原局域读者扣旧后的成本矩阵最小本征值 | >.0016211 | >.0045916 |
| \(f_\star\) 及完整两时间表的共同份额工作下端 | 0 | 0 |
| 冻结弱读者扣旧后的零动量强度下端 / 允许上端 | .2881 | 6.0307 |

第一行和第二行均对 \(\ell\ge6\) 的每对真实时间端片适用，因此也覆盖主控的 \(\ell\ge14\) 布局。第一行的每盒名义工作风险小于 .045005，第二行小于 .045007，两盒同时使用第二行小于 .090013。这些端点复用第 49 轮的 24 组时间矩，新确认档提供旧预测和单布局交叉成本。新确认档本身在 \(\ell\ge96\) 的完整矩阵内也检出了 \(PM\) 净响应，四格至少 .21325%，六格至少 .08907%，各盒 .045。[原第 49 轮标定](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/946190d622748abfec4055559618339f0e83fca9/research/winding-channel-2026-12-04/math_tools/handoffs/2026-12-04/winding-channel/FACE.md)

## 六格弱方向

\(F=(PM,f_\star)\)，\(f_\star=(P-44P^2+256P^3)M/256\)。两种原局域读者分别在新带读取 \(p_{xz}-p_{yz}\) 与 \(p_{xz}^2-p_{yz}^2\)，先在实际层内求和。用旧面矩形 \(O\) 校正后，以独立训练冻结的第二列 \(g\) 拟合 \(\alpha f_\star\)，\(\alpha=1/\sqrt L\)。\(\Delta\) 表示给定旧面和真时间端片后添新带的条件投影增量，\(\mathcal P\) 沿整个法向取平移平均。

六格本轮确认给 \(\|\mathcal Pg\|^2>3.14288\,10^{-6}\)，远端片与旧面共同预测的平方 \(<2.46730\,10^{-7}\)。在此工作事件上 \(\|\mathcal P\Delta g\|^2>1.62843\,10^{-6}\)。重算六格原分母 \(A_\star<4.050350\,10^{-7}\)，原尺度允许的 \(4A_\star/L<2.70024\,10^{-7}\)。因此在六格单独的 .0575 事件上，原尺度的相对误差 \(\|\alpha f_\star-\mathcal P\Delta g\|/(\alpha\|f_\star\|)>3.9115\)。任意重标 \(\lambda\) 若欲使相对误差小于一，必须 \(|\lambda|<.40721\)。该必要条件只筛这一列的尺度；调低幅度之后仍须验 \(f_\star\) 的净响应。四格同一筛选容许原尺度。两盒的旧分母分别来自以本盒零动量剪切、同三项系数生成的独立时间档。[六格原分母](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/six-strip-response-2026-12-04) · [四格原分母](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1c06172c5d96b23a743ce01b3b9af533bafcf940/research/translated-strip-2026-12-04)

## 原数据与复算

每盒 8 条训练链及随后 32 条新确认链。每张中央片保留两取向的原半迹及平方、各层的旧词、前后各三时距各两份独立内流，以及旧面钉住后的两支原场。相反时间臂合成母波 Gram。真空同源净矩阵由有限扫上界与有符号接触包围。每盒 3072 个确认切口，共 896 个不同训练与确认父场。全部 80 条链均已从种子逐值重放。完整确认矩阵的两盒各付 .045，其中 .015 为同盒继承的普通短圆纯度。数值端点依赖热浴平衡与整链误差模型。[事前设计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/def9223e1c2c73fb7ccedb31aa988679918873e2) · [确认前冻结的系数和模拟源码](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/ae51d5f9292c3f842ae53fecf8d1c162417c9184) · [矩阵原数](math_tools/handoffs/2026-12-04/face-filter-matrix/report.json)

从离线包根目录运行，依赖 Python、NumPy、SciPy、G++ 及 Lean 4.32。默认模式只复核数据；编译和短梯重放使用临时目录。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/face-filter-matrix/verify.py --lean --fixture --upstream
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/face-filter-matrix/verify.py --seeds --jobs 8
~~~

[16 个 Lean 有理标量命题](math_tools/handoffs/2026-12-04/face-filter-matrix/FaceFilter.lean)覆盖滤子展开、带符号交叉与若干算术门槛。另有 16 态严格正可逆对照，同一母源及同一时间滤子有正定分母，两读者扣旧成本亦正定，而 \(f_\star\) 整行的真实配对恰为零。工作结果限于各自的空间盒、裸耦合、切口及格时距。物理时间步固定、扩盒与细化后指定真空的全源动力学下端仍开放。[反例与球面积分](math_tools/handoffs/2026-12-04/face-filter-matrix/controls.py)

