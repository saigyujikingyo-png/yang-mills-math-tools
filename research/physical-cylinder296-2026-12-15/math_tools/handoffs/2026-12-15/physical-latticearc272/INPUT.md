# 第 272 轮输入与复算

2026-12-29，接[第 271 轮](../physical-lantern271/README.md)及[固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/76eebaac52ba04b7a677dba76492fc49bc863109/research/physical-lantern271-2026-12-15)。普通全尾有界支和 DAP10、BU28 等按[主文](README.md)。不需要先假定 SH2 漏列，LAC11、14 另用 LAC9。

在本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。同一[脚本](check.py) 复核下列有限步骤。

* LAC6–8 的 576 组长方形条件表与 35 个单侧秩一对照。只对非负列使用 Gram 乘积上界。
* [LCV10、17](Cover.md) 的 1280 组圆窗计数用整数及分数。LCV6–9 的 99 组压缩预解式用 60 位十进制数。
* [LLP4](Gaps.md) 的 272 组双侧差分符号。[LSP7、3](Spectrum.md) 的 5371 个圆弧系数及 140 项有限维二次热导。浮点仅作校验。
* [Lean 4.32](Audit.lean) 复编 41 条标量及有限和引理，逐条查公理清单。无限算子、真实条件秩、两次转轴和谱的极限均属纸面证明。没有新生产采样或改动冻结库。

复查十一组登记源、[六条公开反馈线](../physical-incidence258/INPUT.md)与 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)，未引入新外部定理。
