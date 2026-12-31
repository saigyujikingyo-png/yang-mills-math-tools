# 第 267 轮输入、范围与交叉核对

2026-12-28。接[第 266 轮](../physical-gallery266/README.md) 的[公开原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f97e1bf6809a4cb77400f29969f24596c2a8ddb6/research/physical-gallery266-2026-12-15)。沿同史和指定相，普通全尾 S1 取有界支，额外合取逐节列出。

* [FRG](README.md) 以共同不交分箱核对整组循环密度，先在同一格上开根，再取物理张量投影。对两底另用 GLR30–31 的单臂核独立比较。跨多个时刻时回程核按实际中间片积分，首尾两条正隙保留。[主程序](check.py) 用分数核验 81 块、243 个圆、92,664 项，另有 1,536 份经验开根试验及 1,080 份限制热步。
* [单底](Single.md) 逐项核过带交线的 S13–14、S17 的聚点唯一性、同址检验、S20–24 的限制型。实际两端墙绕满时间。[单底程序](single_check.py) 含 60 份后验、1,680 个截断、640 组带交线测试及 120 个半群。
* [多钉森林](FOREST.md) 用 [DL2–4](../physical-shift213/README.md)、[NT51](../physical-torsion223/README.md)、[EC4–5](../physical-gap208/README.md)。删链先在给全场补部时估计路积，再退到其余记录用点规解开整链。[单路反例](PATH.md) 保持两轴普通全迹为一。[有限核查](path_forest_check.py) 含 32,912 张图及 256 个框架测试。
* [逐底反射](RP.md) 全程保留私侧邻键，镜像读法固定同一底参数。未断言用中央墙一张就达到相同误差。[数值核查](rp_check.py) 含 91 档角密度与 4,000 项单钉改变。
* 在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。主入口调用全部三个配套程序。[Lean 4.32](Audit.lean) 验证 32 条有限引理，检查声明及公理。极限、条件核、支集与原格几何论证仍是纸面证明。未运行生产格，未写三座冻结库，未证明物理正隙。

核对十一组登记源与[公开分支](../physical-incidence258/INPUT.md)，沿用 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 和[方法比较](../physical-relay228/WATCH.md)。无新增外部定理输入。
