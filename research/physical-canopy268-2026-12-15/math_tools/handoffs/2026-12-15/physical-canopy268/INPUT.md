# 第 268 轮输入、范围与复算

2026-12-28，接[第 267 轮](../physical-ribbon267/README.md)的[固定公开原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/75eb941b470eaf320b3ef975c584b069915c35d5/research/physical-ribbon267-2026-12-15)。沿同一基本表示、普通 Gauss 热迹、真实原场及指定相。全尾有界支上另加正峰与开窗信号消失处逐节说明。短圈部分只用所列单面条件与普通圆输入。

* [主文](README.md) 由 FRG15 重做权重一致估计，以缺口内的 RFL3 强实现比较两份预报，交事件不用条件独立。[程序](check.py) 核对 19,683 份有理截断、672 组非等权合并列热核与 12,096 份预报、288 份共同扣除。峰值分量用 [AX1–2](../physical-axes202/README.md) 的左导数和最长段一次共同检验。未测量该导数。
* [SH1–7](Column.md) 沿 [EA3–7](../physical-arms204/README.md) 的同一横首列标记，[SEC11–17](../physical-sectors238/README.md) 的限制型及 [PVT60 后](../physical-pivot263/README.md) 的实格保正投影。独核了端点空程、测度中确实可动的变量与联合试验。配套 [64 张表](column_check.py) 按有限单步复算。
* [CY1–18](CYCLES.md) 用 [DX8](../physical-defect159/README.md)、[NT43–48](../physical-torsion223/README.md) 的原圆输入接[多钉森林](../physical-ribbon267/FOREST.md)。独核了二次分割、树干点规与远段长度。[有限图核查](cycles_check.py) 覆盖 387 根弦、6,012 条树约束、1,188 根下降段边。未用浮点结果设置误差常数。
* 在此目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。主程序调用全部配套复算。[Lean 4.32](Audit.lean) 检查 36 条有限引理及各自公理。星限、物理热空间和原作用上的推导为纸面证明。未开生产链，三座底库只读，未证四维正隙。

核对十一组登记源、[公开六分支](../physical-incidence258/INPUT.md)和 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)，同第 267 轮，未新增外部定理输入。
