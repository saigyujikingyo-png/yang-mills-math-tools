# 有限真空隙与钉端收缩仍可丢失到极限

工作稿中的正转移反例

## 假设

工作稿中的显式非 Wilson 张量积转移，按固定周期先细化、再令体积趋无穷。

## 结论

各有限系统的真空隙恒为 1，同时存在统一的桥收缩，所取极限有趋零的正能量。可用来检验省略热权或场匹配的拼接。有质量的独立站模型在扩盒时逐块取模可丢失全部衰减指数，保留前层符号的双臂递推仍有正指数。同样的退化也出现在先细化再扩盒、质量已知的自由相对论标量场上。另一个四维标量对照中，各个有隙相的混合态与单个无隙广义自由场的全部基本场两点函数相同。相平均见证的均值下界 M>0 与同相二阶矩上界 S 给出有低能谱的相所占概率下界 M²/S。

## 适用范围和待证输入

三个对照均需另行核实目标 Wilson 测度上的估计。逐阈值检测时必须固定相分解测度。两团观测独立重抽相所得的二阶数据会抹去相间波动。

## Lean

`YMTools.phase_coverage_atom` · `YMTools.phase_coverage_finite`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [math_tools/tool.py](../math_tools/tool.py)

## 外部参照

- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
- 用正的质量谱测度构造局域自由场叠加，并由 Wick 规则确定其高阶关联。 [Dütsch 与 Rehren，广义自由场](https://arxiv.org/abs/math-ph/0209035)
