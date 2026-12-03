# Wilson 空间带的尺度、立方体预测与单臂八角点

[索引及复算](math_tools/handoffs/2026-12-03/slab-scale/README.md) · [同源匹配](math_tools/handoffs/2026-12-03/slab-scale/AUDIT.md) · [有质量自由场](math_tools/handoffs/2026-12-03/slab-scale/MASSIVE.md) · [无质量立方体](math_tools/handoffs/2026-12-03/slab-scale/CUBE.md) · [相对行](math_tools/handoffs/2026-12-03/slab-scale/LOWER.md) · [八角点与投影](math_tools/handoffs/2026-12-03/slab-scale/HYBRID.md)

立方体与无限横带需要不同的阈值。无质量真实标量应力的最优立方体平方份额按 (R/t) 的十次幂衰减。原 Wilson 八角点可与切片预测合成一条下界，另有只读单臂八角点的检验。重放 16 份配置，H 容许零，没有物理晚阶正号或质量间隙结论。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/slab-scale/check.py --lean
~~~
