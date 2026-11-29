# 把有限电表示的纯度证书传回原转移

工作稿的热迹比较；误差合成已形式化

## 假设

原 SU(2) 各向同性 Wilson 转移，n 为偶数。对同一空间和裸耦合取 T_J=P_J T P_J。相对短圆迹损失 ≤e，截断纯度误差 ≤d，0≤e,d≤1。

## 结论

由 u≥(1−e)²u_J 得 1−u≤d+2e。该合成在任意满足相应实例的线性有序交换环上经 Lean 核验。物理格上 e 可取 12nVₛ exp[−6β I(J/(6β))]。

## 适用范围和待证输入

要把 d 输进预算，需对日益增大的整个有限表示矩阵给出带余量的上界；有限秩本身没有给 d 的值。

## Lean

`YMTools.cutoff_purity_budget` · `YMTools.trace_cutoff_deficit`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/physical_spin_cutoff.py](../scalar/physical_spin_cutoff.py)
- [math_tools/lean/YMTools.lean](../math_tools/lean/YMTools.lean)

## 外部参照

- 正转移的物理时间、规范投影和内积。 [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)
- 先对固定周期细化，再沿提取的物理体积序列取极限。 [十月提交，固定源码的连续极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L36)
