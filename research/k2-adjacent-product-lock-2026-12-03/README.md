# 相邻磁面乘积的保留前冻结

沿用同一 h=a 的 y=P(Pv−J)，J=(M+R)/64。仅重放原 16 条训练链，全部旧 22 列匹配。在原场同层 Gram 上将相邻面乘积得分对旧两词作正交化。冻结系数为 (−1111629,−138648,1048576)/1048576。另开 80 条外链，使用未见过的种子。检验目标和工作风险见[方案](math_tools/handoffs/2026-12-03/k2-adjacent-product/design.json)，原始散列见[冻结表](math_tools/handoffs/2026-12-03/k2-adjacent-product/frozen.json)。本次提交不含新保留链。

在本目录运行 `python3 -B math_tools/handoffs/2026-12-03/k2-adjacent-product/sample.py freeze` 复算冻结系数。
