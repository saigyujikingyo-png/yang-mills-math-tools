# 第 274 轮输入及独立复算

2026-12-29，承接 [第 273 轮](../physical-crossmesh273/README.md) 及其[固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/20d332a1ba45f277563d836895adbf18bc3b8208/research/physical-crossmesh273-2026-12-15)。沿用 [CNL §1](README.md) 假设。单行压缩和两向密网保留活动范围，原热权与限制热权分列，回程不重归一。

* [CWL1–12](Wall.md) 的[有限桥程序](wall_check.py) 以正整数矩阵和有理数核 960 组标志合并与回程换权。漏掉回程权有 900 组改变，120 个错位布局均改变读数。这里只检验端点换权代数。
* [CHG1–8](Charge.md)、[CCV1–5](Cover.md) 和 [CDN1–7](Dense.md) 的[有限程序](charge_check.py) 将指数积分与独立 112 点求积比对 2048 次，核 14489 个短弧位置及 40 个柱表对偶范数。另用五万层谱求和对照点容量，没有据此判断无穷和是否收敛。
* [CNL1–15](README.md) 的[总入口](check.py) 另核 80 个预解式型距离和 1200 组主项截尾、一阶消去。有限表含对角杀率和支集限制，仅检验比较与投影，不模拟两域在连续极限中二范闭包相同的情形。

本目录执行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。由 [Lean 4.32](Audit.lean) 核 43 条有限和或标量引理与相应标准公理。无原场模拟，未对两轴极限、正势及型域稠密性作 Lean 机证。未开生产链或改三套冻结库。

复查十一组登记来源、[六条公开反馈](../physical-incidence258/INPUT.md)与 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。无新外部定理输入。
