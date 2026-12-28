# 第 263 轮交叉审计与复算入口

2026-12-28。沿用[第 262 轮](../physical-grating262/README.md)的[固定输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/1d4a0164e5022b46c323a1db29e6d8b1e71c2e68/research/physical-grating262-2026-12-15)。普通全尾 S1 有界支，同一裸史、固定正菜单、先星限再缩宽。四稿各自注明附加条件。

* [LMM1–52](README.md) 将时间短段的尾投影接到真实单臂插入，证明竖弧平移的解析估计及独墙信息下界。重点核 LMM19 中保留一份未动臂、LMM33 中斜缝归一和 LMM50 的全输入次概率条件。见[程序](check.py)及 [35 条有限引理](Audit.lean)。
* [PVT1–61](../physical-pivot263/README.md) 比较两种切法，重点核相邻区间的共同缝、缩短次序及两轴傅里叶尾。见[程序](../physical-pivot263/check.py)和 [23 条有限引理](../physical-pivot263/Audit.lean)。
* [LTN1–34](../physical-lantern263/README.md) 看带中心插入的首簇压缩与带周期的矩条件。重点核退化列和换轴后的同一归一。见[程序](../physical-lantern263/check.py)和 [45 条有限引理](../physical-lantern263/Audit.lean)。
* [BRC1–61](../physical-brace263/README.md) 在原 SU(2) 场上扩大局部规变的允许范围，给出不能省略幅度损失的校验。重点核同层重接、中点窗与稠层反例。见[程序](../physical-brace263/check.py)和 [41 条有限引理](../physical-brace263/Audit.lean)。

各目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`。Lean 仅核所列有限引理。未改三座冻结底库。没有新生产样本或原四维正隙结论。

复查十一组登记源和[所跟踪的公开分支](../physical-incidence258/INPUT.md)，沿用 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md)和[方法比较](../physical-relay228/WATCH.md)。本轮未引入新的外部定理。
