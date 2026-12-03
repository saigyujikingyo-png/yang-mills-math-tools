# 第十九轮资料侧　指定态镜面与两时间表的显式空间宽度

[研究入口](math_tools/handoffs/2026-12-03/mirror-axis/README.md) · [指定态及周期](math_tools/handoffs/2026-12-03/mirror-axis/AUDIT.md) · [两列分母](math_tools/handoffs/2026-12-03/mirror-axis/JUMP.md) · [显式宽度](math_tools/handoffs/2026-12-03/mirror-axis/WIDTH.md) · [旧半空间与零能](math_tools/handoffs/2026-12-03/mirror-axis/ODD.md) · [紧邻增量](math_tools/handoffs/2026-12-03/mirror-axis/ADJACENT.md)

普通四维 SU(2) 的时间 1、2 格同一符号剪切，给出全部时间组合相对范数误差小于 1% 的有限宽度。两个常用耦合下，上端为 2^50000001 格，极其保守。另有真正无限格的旧域预测上端和无质量格点负对照。没有得到固定物理时间的任意晚阶下端。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/mirror-axis/check.py --full --lean
~~~
