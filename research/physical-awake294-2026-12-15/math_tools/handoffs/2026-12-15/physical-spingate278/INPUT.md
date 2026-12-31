# 第 278 轮输入与复算

2026-12-29，继[第 277 轮](../physical-peakrelay277/README.md)及其[公开版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d4d4049318ef4150db71e050a9a18bc9388d4284/research/physical-peakrelay277-2026-12-15)。本轮返回真正四维 Wilson 作用，检查两片公共号能否依赖大批颜色方向。未假定上一轮峰态出现，没有给出其方向响应下端。\(L\) 改为 \(\log(2k)\)，\(k\) 是格步密度。沿用 [DX6](../physical-defect159/README.md) 的原普通圆面损失联合上尾和 [KT22](../physical-kinetic162/README.md) 的单方向几何。多位置作用为同一真实原场平移，条件于整个外部积分一批键，另在推导协变谱下端时重新选私边。二者不需要是相同的键。

本稿的两个独立步骤是[整批方向的算子下端](Ordered.md)和[联合输出的条件得分](Variation.md)。归一和热窗使用条件见 [WG1–4](README.md)，[EX1–5](Examples.md) 列明对照边界。没有改动原相提取、底库、裸轨迹或生产样本。

本目录下运行 `OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean`，使用项目现有的 Lean 4.32 与 mathlib 缓存。略去 `--lean` 可仅查 Python 3、NumPy。

* [原几何和报告](spin_check.py) 有 25 组 4233 项有限检查，细目见主稿。没有把有限私键图的最小本征值作真实序列的输入。
* [合并入口](check.py) 在 78 组周期偏移、156 个定向起点下对 40846 张面按原周期坐标查 OR3，187363 次非当前私键读取都指向过去，另查 8362 次首轴避让。包含跨缝、负向面和活动轴并列。整轴偏移的闭环反查仅排除未经切缝的统一先后次序。OR5 在 4080 个有记忆的矩阵结点核迹递推。XP4 在 1104 个有截断的自旋帽上浮点积分，归一最小值约 0.51620643。非一致区间认证。
* [Audit.lean](Audit.lean) 的 34 条声明逐项核对标准公理白名单，涵盖截断、提举、单步迹与迭代、正交和、联合差、中点展开的标量部分。没有形式化矩阵积分、无限谱直和或连续极限。

十一组登记来源同日扫描，核对 [OpenAI 数学历史](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/history.md) 和[六支公开反馈](../physical-incidence258/INPUT.md)。本轮未将新外部结论列为证明前提。
