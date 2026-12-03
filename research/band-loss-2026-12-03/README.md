# 第十五轮资料侧　同一物理时间带的相对收缩与扩表代价

[研究入口](math_tools/handoffs/2026-12-03/band-loss/README.md) · [原格法向模式](math_tools/handoffs/2026-12-03/band-loss/MOMENTUM.md) · [时间扩表与相消费用](math_tools/handoffs/2026-12-03/band-loss/TABLES.md) · [固定物理带的锐闭窗上端](math_tools/handoffs/2026-12-03/band-loss/BAND.md) · [原两盒回溯](math_tools/handoffs/2026-12-03/band-loss/DATA.md) · [来源与审计](math_tools/handoffs/2026-12-03/band-loss/AUDIT.md)

原两包 197 个研究输入、两盒 96 链 4608 帧重放、三份新报告、24 条新增 Lean 算术。固定表的确定性下端、有限盒工作上端和连续极限条件分列。没有得到各向同性连续族的共同物理质量下界。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/band-loss/check.py --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/band-loss/check.py --replay --jobs 2
~~~
