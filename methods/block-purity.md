# 由条件块距离加出全周期纯度误差

工作稿中的条件不等式，常数组合已形式化

## 假设

K=T^(N/2) 是同一空间和裸耦合的对称正密度核，N 偶。两片联合律是 K²/Z_N；δᵢ 比较给定真实旧前缀后，第 i 块看到整张对面片前后的条件分布。H²=1−亲和度。

## 结论

1−u_N ≤ 4 H²(r,r_Xr_Z) ≤ 28 Σᵢδᵢ；逐块对条件变化另得 196 Σᵢⱼεᵢⱼ。

## 适用范围和待证输入

目标轨迹上仍需真实块预算的上界。Lean 只合成两个不等式的系数；F.2 的测度论和 Wilson 两片恒等式见原文。

## Lean

`YMTools.block_purity_budget`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/opposite_slice_purity.py](../scalar/opposite_slice_purity.py)

## 外部参照

- 单侧平方 Hellinger 链式不等式，前缀按第一个联合律采样，常数 7。 [Foster、Han、Qian、Rakhlin，引理 F.2](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28)
- 正转移的物理时间、规范投影和内积。 [Lüscher 1977，Wilson 时间正转移矩阵](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)
