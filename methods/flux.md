# 用中性电通量扇区覆盖局域场

工作稿中的条件定理

## 假设

周期 SU(2) 有八个中心电通量扇区，固定紧支架的局部场词保持通量，同空间同裸耦合。短时 t 与 P−t 均趋无穷。

## 结论

八个正扭曲迹的平均给中性迹。若 1−u₀(n)≤exp(−mt+o(t))，中性热预算和同扇区能级估计可将 (0,m) 中无局域谱传到原相。另一入口用两份独立的同标签插入测 V_F。八项中心化幅度和为零，单项平方 ≤ 总平方的 7/8，给原周期与中性均值差平方 ≤56 V_F。

## 适用范围和待证输入

中性短圆的速率是独立动力学输入。其它群的中心和扇区须重建；直接用全迹纯度会丢掉近简并通量态的信息。

## Lean

`YMTools.eight_sector_projection`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [math_tools/lean/YMTools.lean](../math_tools/lean/YMTools.lean)

## 外部参照

- SU(2) 通量扇区与扭曲配分函数的离散 Fourier 关系。 [de Forcrand、von Smekal，扭曲边界与电通量](https://arxiv.org/abs/hep-lat/0107018)
- 分扇区计算转移谱的外部做法。 [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562)
- 接入四词估计前逐项核对场的支架和分离量词。 [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)
