# 四张真实切片的最坏钉端最大相关

工作稿中的条件定理

## 假设

物理厚度 ab→ℓ>0，对全部端面、全部中间切片函数及所需格距、空间尺寸有统一 c_b≤c<1/2。

## 结论

c_(kb)≤1/[2 cosh(k arcosh(1/(2c)))]。有限空间物理真空隙下界为 arcosh(1/(2c))/ℓ。

## 适用范围和待证输入

原轨迹的统一 c 仍待证明。要到指定相还要 thermal-limit 的热或场输入。

## 可复算代码

- [scalar/bridge_recursion.py](../scalar/bridge_recursion.py)

## 外部参照

- 正转移的物理时间、规范投影和内积。 [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)
- 给定其余站点的两块相关比较和边缘化。将所得静态比较应用于真实 Wilson 时间核才得到项目的拼接。 [Leake、Li，区块动力学定理 3](https://arxiv.org/html/2611.05228v1#S1.SS2)
- 比较独立乘积中的最大相关，对照最坏端面范数。 [Peyre，最大相关的张量化](https://arxiv.org/abs/1004.1602)
