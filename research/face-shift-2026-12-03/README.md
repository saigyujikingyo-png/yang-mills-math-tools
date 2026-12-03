# 带符号端片密度、移缝弦长与单片反演

[研究入口](math_tools/handoffs/2026-12-03/face-shift/README.md) · [多边截断](math_tools/handoffs/2026-12-03/face-shift/DENSITY.md) · [移缝插入](math_tools/handoffs/2026-12-03/face-shift/SEAM.md) · [裸磁面](math_tools/handoffs/2026-12-03/face-shift/INVERSE.md) · [同一八层圆](math_tools/handoffs/2026-12-03/face-shift/SAMPLE.md) · [来源与原件](math_tools/handoffs/2026-12-03/face-shift/AUDIT.md)

第十二轮独立复核，含原 face-polynomial 固定稿、旧链 1536 帧逐种子重建入口、22 条新增 Lean 算术。实际物理晚阶共同正号仍未获得。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-shift/check.py --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-shift/check.py --replay --jobs 2
~~~
