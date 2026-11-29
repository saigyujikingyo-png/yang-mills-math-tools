# 零中心通量下的两条红外检验

工作稿中的组合判据

## 假设

原 SU(2) 裸耦合与偶周期，中性两片正测度，先取固定 P 的连续极限，再沿原子列取大体积；短圆时长 Cℓ log L。

## 结论

可分别检验中性墙条件距离的总和，或同一中心投影下有限表示转移的短圆纯度误差。新整墙分解在两端读累积轨道，对每对新块条件于两端旧轨道，给 1−u₀≤196 Σeᵢⱼ+r。r 是固定物理盒的重建误差。任一入口达 L^(−s+o(1)) 且 s>0，均给局域场 m≥s/(Cℓ)。

## 适用范围和待证输入

两者是可替代的充分输入。原 Wilson 墙的局部条件独立性不能直接套到截断矩阵的核上。

## Lean

`YMTools.wall_pair_budget`

[Source](../math_tools/lean/YMTools.lean)

## 可复算代码

- [scalar/physical_spin_cutoff.py](../scalar/physical_spin_cutoff.py)

## 外部参照

- SU(2) 通量扇区与扭曲配分函数的离散 Fourier 关系。 [de Forcrand、von Smekal，扭曲边界与电通量](https://arxiv.org/abs/hep-lat/0107018)
- 分扇区计算转移谱的外部做法。 [Della Morte、Giusti，对称群投影的格点计算](https://arxiv.org/abs/1012.2562)
- 接入四词估计前逐项核对场的支架和分离量词。 [十月提交，分离插入的统一界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)
- 单侧平方 Hellinger 链式不等式，前缀按第一个联合律采样，常数 7。 [Foster、Han、Qian、Rakhlin，引理 F.2](https://proceedings.neurips.cc/paper_files/paper/2024/file/4b6908c6695009dd84846e273d6c2607-Paper-Conference.pdf#page=28)
