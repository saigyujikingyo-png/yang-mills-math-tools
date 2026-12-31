# 第 273 轮依赖和复算范围

2026-12-29，接[第 272 轮](../physical-latticearc272/README.md)和[固定原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/eabf53f8e7aceee0eaa7e2558fcd83d024fa2679/research/physical-latticearc272-2026-12-15)。沿用原史及各文首节假设。第二次加密在 \(RP\ne0\) 下考察活动部分。最低能量提取用全表。

* [XMA1–19](Axes.md) 复核有限网、热迹和支集判零。[独立入口](axes_check.py) 用整数查 237 组同一布局，另有 360 组二进逼近、13824 组支集和 288 组分裂检验。45 组单向移位错误被识别。
* [XTH1–17](Thin.md) 的 [复算](thin_check.py) 核 2728 组布尔表、22 组限制、95 组正隙、84 组相位、768 组邻域、255 组点集、1020 个 Abel 和及 768 组树容量计算。
* [XLM1–29](Lowest.md) 的 [程序](lowest_check.py) 核 4608 个空弧积分、480 次复热步、216 次相位上端和 81 个筛选回程，另核首列与整数频率有限部分。
* [XMS1–18](README.md) 的[总入口](check.py) 核 1440 组共宽有限交、1600 项限制谱及 6 组错误热权，调用上述三个独立入口。二阶对照中，大域能量为 \(0,2q\)，小域为 \((1,1)\) 张成的直线，\(q=4,8,16,32,64,128\)。小域唯一的能量为 \(q\)。在原热概率下投到此方向的质量恰为 \(1/2\)，若错误地使用限制热权除原分母就会得到至多 \(1.2\cdot10^{-7}\)。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。[Lean 4.32](Audit.lean) 核 43 条有限和及标量引理和各自的公理清单。没有把连续缩宽、可测选择和解析延拓称为机证。各数值表仅复核有限步骤。未开原链或改三套冻结库。

复查十一组登记来源、[公开六条反馈](../physical-incidence258/INPUT.md)与 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)。本轮无新外部定理输入。
