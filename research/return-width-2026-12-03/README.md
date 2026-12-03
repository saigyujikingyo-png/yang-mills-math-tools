# 第 22–23 轮资料侧　两窗同号检验与空间带宽

[研究入口](math_tools/handoffs/2026-12-03/return-width/README.md) · [普通热圆双窗](math_tools/handoffs/2026-12-03/return-width/CIRCLE.md) · [同一波空间宽度](math_tools/handoffs/2026-12-03/return-width/WIDTH.md) · [有限标签](math_tools/handoffs/2026-12-03/return-width/LABEL.md) · [单球条件常数](math_tools/handoffs/2026-12-03/return-width/SPHERE.md) · [两臂恒等式](math_tools/handoffs/2026-12-03/return-width/ARMS.md) · [推导复核与来源](math_tools/handoffs/2026-12-03/return-width/AUDIT.md)

在同一原 Wilson 热圆上，按共同外部计算端点对间的条件相关，把固定物理细线两窗联合投影的绝对上端改进到 o(a^(3/4))。给出真实时间 Gram 的有理筛查工具。另在有三轴联合锥的无限格时间真空给出空间带宽下限。没有新生产链，没有连续质量间隙结论。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/return-width/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/return-width/windows.py --window 10 --q 1/2 --budget 12 --gram 1 1 5/4 --share 1/4
~~~
