# 第二十一轮资料侧　固定七边与任意时间表的余项校准

[研究入口](math_tools/handoffs/2026-12-03/half-budget/README.md) · [主稿复核](math_tools/handoffs/2026-12-03/half-budget/AUDIT.md) · [有符号时间行](math_tools/handoffs/2026-12-03/half-budget/ROW.md) · [有限七边回拉](math_tools/handoffs/2026-12-03/half-budget/KERNEL.md) · [旧符号校正](math_tools/handoffs/2026-12-03/half-budget/SIGN.md) · [物理时间子表](math_tools/handoffs/2026-12-03/half-budget/GRID.md)

在原 Wilson 时间真空中，按同一表消元的晚列仍可用固定七边读出指数率。旧信息再含符号时，192 个加权频率加强两档固定时刻下端。另用 Müntz 距离校准任意时间子表，给出指定物理真空的条件谱判据和有理单行编译器。未证明共同物理质量隙。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/half-budget/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/half-budget/grid.py --degree 8 --old 0,1,4,6 --q 3/4
~~~
