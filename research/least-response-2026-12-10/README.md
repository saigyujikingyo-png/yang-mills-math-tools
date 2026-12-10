# 第 50 轮 · Chat 长时返回与 Wilson 两时间响应

12 月 10 日。主结论是[压缩误差及短矩验收](math_tools/handoffs/2026-12-10/least-response/PR.md)与[最坏深度证明](math_tools/handoffs/2026-12-10/least-response/SHARP.md)。另有 80 条新 Wilson 外链。固定物理时间下，低荷块的原作用谱收缩仍待证明。

## 长时谱

- [Chat PR #1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 的 12 月 9 日 ETD44-NVLB 接续在独立分支。依据 LC1 的闭返回空间，保留两侧返回量。[原格截断](math_tools/handoffs/2026-12-10/least-response/KINETIC.md)给 $QTQ\le\delta Q$。取 $\delta=1/2$，保留六阶返回空间，用到第 13 阶真实矩。传播一百万步后，完整算子误差小于 .0049，有序归一谱误差小于 .000447。两项均以精确矩为前提。
- [反向星形对照](math_tools/handoffs/2026-12-10/least-response/SHARP.md)给相同假设下有序谱的最坏深度 $\log N/(4\operatorname{arcosh}(1/\sqrt{\delta}))+O(1)$。单真空也有此障碍。低荷慢态仍可原封存在。以上没有用两词时间表代替完整空间荷矩阵。
- 可直接检验的量为第 13 阶组成的未归一块矩铅笔的正方向数。百万步示例还须在实际原格空间上验证压缩第二值与第一值的比不超过 $1-289/10^9$。物理时间固定时应按 $N$ 换预算。空间维数、规范约束、原矩误差及指定相极限均保留。

## 原格新批

[新样本、估计量和有理见证](math_tools/handoffs/2026-12-10/sample50/README.md)使用普通 $\beta=2.299188$，各盒 $40\times32$，热圆 288 层。给定同盒时间真空两张距中央至少 96 格的完整端片。取旧有向层及另两层。通过[两张相邻面反射](math_tools/handoffs/2026-12-10/proof50/README.md)，单独对一步基本面剪切 $PM$ 给出新带预测份额的工作下端。每盒新批名义风险 .045，依赖短梯、整链平衡和抽样模型。新批固定设计仅有本地时间记录。

| 盒 | 新带份额下端 | 旧核响应距离 / 含垫门槛 | 三行两列离秩一的距离 / 含垫门槛 |
|---|---:|---:|---:|
| 四格 | 13.922% | 2.922 / 3.803 | .899 / 4.937 |
| 六格 | 11.798% | 1.535 / 3.807 | 1.286 / 4.934 |

两盒均未排除秩一。修正成本矩阵到同一工作区间内后，反例还满足空间反射的额外必要不等式。六格旧批两行按[最弱方向检验](math_tools/handoffs/2026-12-10/least-response/BATCH.md)事后过线，新批未复现。两批方差差异另列诊断。新增份额只涉及一种格步的裸源，不能用来给出稠密局域源的物理质量下界。

## 外部材料和复算

[近期原文与代码筛查](math_tools/handoffs/2026-12-10/survey50/README.md)及[带源单边条件曲率](math_tools/handoffs/2026-12-10/survey50/RESPONSE.md)讨论二阶对数代价的上界和较低阶反例。对同一物理低能态，仍须另付其权重代价。

解压后从包根运行。需要 Python、NumPy、SciPy、SymPy。四个入口在临时目录离线运行，不更新原档。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
~~~

独立入口为[主核验](math_tools/handoffs/2026-12-10/least-response/check.py)、[有理返回](math_tools/handoffs/2026-12-10/least-response/returns.py)、[旧面反射](math_tools/handoffs/2026-12-10/proof50/check.py)、[新链验收](math_tools/handoffs/2026-12-10/sample50/check.py)与[近期原文核验](math_tools/handoffs/2026-12-10/survey50/check.py)。原链的重新编译和重放另见[设计与重放](math_tools/handoffs/2026-12-10/sample50/README.md)。保留[前批原场方法](math_tools/handoffs/2026-12-04/zero-mode-strip/MEASURE.md)的统计前提。未声称外部工程经本轮重新形式化。
