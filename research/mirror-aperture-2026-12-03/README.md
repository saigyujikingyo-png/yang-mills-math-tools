# 时间表的最窄可见带与旋转源合计

[研究入口](math_tools/handoffs/2026-12-03/mirror-aperture/README.md) · [完整带极限](math_tools/handoffs/2026-12-03/mirror-aperture/SLAB.md) · [临界宽度](math_tools/handoffs/2026-12-03/mirror-aperture/WIDTH.md) · [正权与原档](math_tools/handoffs/2026-12-03/mirror-aperture/WEIGHTS.md) · [旋转镜像行](math_tools/handoffs/2026-12-03/mirror-aperture/ROTATED.md) · [时间差临界反例](math_tools/handoffs/2026-12-03/mirror-aperture/DIFFERENCES.md) · [来源](math_tools/handoffs/2026-12-03/mirror-aperture/AUDIT.md)

第十三轮资料侧的独立复核与扩展。含原 156 项、8448 帧原种子重放入口及 24 条新增 Lean 算术。各向同性物理极限的镜像净响应仍待证明。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mirror-aperture/check.py --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mirror-aperture/check.py --replay --jobs 2
~~~
