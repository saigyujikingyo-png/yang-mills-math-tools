# 带源慢窗、各向异性压力与空间平移和

2026 年 12 月 3 日。卡 `wilson-slow-source` 和 `wilson-transverse-response`。核查 [collective-cut](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/scalar/shear_collective_cut.md) 与 [charged-inverse](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/0b51eb5f4e4d975c12b92c34388e688a3a2ad070/research/propagated-inner-arms-2026-12-03/scalar/shear_charged_inverse.md)。在两篇主稿的假设内未发现所查步骤的反例。以下为独立的手写推导与有限核验。无四维共同质量下界。

## 主要收获

1. [压力和同向面复制](PRESSURE.md)保留真实周期律作熵比较，以一格宽窄条估计弦四矩。固定物理周期时，每格压力余项得到 \(\eta=O(\beta^{-1/6}(\log\beta)^{2/3})\)。原截断盒长可配 \(\beta^{-1/50}\) 的宽度。较短周期另付边界项。
2. [空弧替换和低能窗](WINDOW.md)以左右复幂直接比较原转移 T 与保留矩阵 K。保留任意固定正幂格距的阈值余量，误差小于每个格距幂，不含最小本征值的倒数。忽略阈值余量有严格二态反例。等能和反向全部计入，差分源给出单独的反向预算。
3. [带源慢跃迁](SOURCE.md)给真实电面和磁面、时间平均及一次差的裸源上端。精确的反射 Gram 下，任意非负时间滤子有更好的相邻两项滤子。宽滤子仍可降低普通路径二矩和估计噪声。原 E、M 组合差分的同盒慢权比例，在 q=15/16 下回溯三倍整链标准误上端约 .001482、.001641。
4. [体积代价](VOLUME.md)复核带荷逆一步 (3)–(7)。一般表的近顶和热窗估计只在压力余项付一范数。沿垂直于磁面的空间轴作差，整圆零频响应严格至多为原系数平方和的 104 倍。时间差有保留全部反向的平方和上端。对普通零动量给出同一剪切响应 \(\chi_G\) 和各取向压力 Hessian 的判据。旧两盒实测 \(\chi_{\beta M}\) 约 .9514、.9606。这个量和第 3 项的分母不同。

**边界。** 原格压缩允许用 T 的带源窗控制 K，但它不能让两者共同含有的慢跃迁自动消失。普通空间总和的零频项、固定物理尺度的差商及重整化源系数仍有独立的费用。两组回溯未作新的联合置信声明。没有把有界裸词的消失推广到匹配后的应力张量。

## 复算

在包根执行。默认检查所有离线输入，不联网、不重新生成旧链。可省略 `--lean`。开启 `--fetch` 时核对三个固定公开 ZIP。`--replay sample` 在临时目录各重建一条链，`full` 重建两盒全部旧链。程序使用 8e742267 确认几何、旧种子与前轮观测器，仅读取原面，分层更新流不参加统计。其余文稿中的上游相标签、几何和连续极限仍沿用各自原合同。

~~~sh
sha256sum --quiet -c SHA256SUMS
d=math_tools/handoffs/2026-12-03/slow-source
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --fetch --replay sample --jobs 2
~~~

- 上游 [固定表](upstream.json)和 [74 份去重输入](inputs.sha256)覆盖 30 项 collective-cut、48 项 charged-inverse 和 7 个 arm-plaquette 观测器依赖。含 12³×6 旧十六场、原第 265 阶段逐根表。上游两个检查分别复核 10、15 条 Lean 标量，本轮另有 [20 条](Slow.lean)，无连续算子证明的形式化声明。
- [独立核查](audit.py)覆盖四盒 96 项取向行列式、600 项非交换复幂、480 项带源特征函数、1,728 项双向谱窗与 1,440 项有理滤子比较。前四类为数值回归，含共同零空间、近零和有方向的非自伴插入。用有理数另示范阈值原子。
- [同源时间差](circles.py)和[磁剪切](magnetic.py)在 64×96 帧上分别处理两个分母。后者核验 1,275 个 Fourier 算例、300 个正反合并和 3,670 个有理反向预算。`magnetic.npz` 是首四列，`magnetic-matched.npz` 另加六个去接触读数。全部原始流按 SHA256 校验，两轮重建各自对应相同报告。
- 测试环境为 Linux x86-64、Python 3.12、NumPy 1.26.4、SciPy 1.11.4、GCC 13.3 及 Lean 4.32.0。其他浮点实现可能改变末位或原流字节。

## 公开方法对照

- [Chatterjee 的弱耦合自由能论文](https://arxiv.org/abs/1602.01222)和 [Brennecke 的 Maxwell 行列式](https://arxiv.org/abs/2511.07297)提供树盒与线性化背景。[Faria da Veiga 与 O’Carroll](https://arxiv.org/abs/2205.07376)展示了有源配分和面场生成函数的做法。三项均不直接提供这里所需的周期 SU(2) 非均匀系数、同源慢窗或真空间隙。独立检查用自由盒与钉扎盒共用相对森林，数值验证长方盒每张面的投影对角元至少为 1/2。
- [Misumi，2026 年 12 月 1 日预印本，第 13 页](https://arxiv.org/pdf/2612.00849#page=13)研究带磁性 ’t Hooft 通量的 \(\mathbb R^2\times T^2\)，紧方向格点数固定。通量移去自由零模，作者在该页列出把端点作用和观测量传回细格时需要的一致性。本项目可借用同时追踪保留动力学和原源重叠的检查方法。最小反查是给原矩阵张量一个带翻转源的低能旁观因子，再测试阈值原子。不能移用有扭曲的自由隙到普通各向同性周期格。
- 12 月 3 日运行 `python3 -B math_tools/tool.py feeds`，GitHub、arXiv、INSPIRE 及公司公开数学资料仍沿用[同日的两日覆盖](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d5dc179b6c87feb3d76469bc31d24b6dc8e9a6d5/research/innovation-strata-2026-12-03/math_tools/handoffs/2026-12-03/innovation-strata/SOURCES.md)，结果 SHA256 为 `3693c829c432bb9e0561abfc8d3cce43e2c61654dc9afeb8d878934399a0d915`。未加入其他未经复核的间隙断言。
