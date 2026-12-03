# 部分热权与局域输出的有界谱窗

[研究入口](math_tools/handoffs/2026-12-03/phase-filter/README.md) · [相测度复核](math_tools/handoffs/2026-12-03/phase-filter/AUDIT.md) · [低能窗](math_tools/handoffs/2026-12-03/phase-filter/FILTER.md) · [反向修正](math_tools/handoffs/2026-12-03/phase-filter/FOLD.md) · [共同选择器](math_tools/handoffs/2026-12-03/phase-filter/SELECTOR.md) · [指定相](math_tools/handoffs/2026-12-03/phase-filter/COVER.md) · [原 Wilson 数据](math_tools/handoffs/2026-12-03/phase-filter/WILSON.md)

固定普通热圆按能差单向滤波。端片表误差免显式指数倍率，局域选择器在独立旁观态下不变。同几何两批原档分开，16 条链重建 216 个空间方向，另一批 64 条链按既有表回溯。两批真实余量都未分辨，原运行的无界阶输入仍缺。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/phase-filter/check.py --full --lean
~~~
