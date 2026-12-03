# 第十八轮资料侧　两时间表的正交校正与物理厚带

[研究入口](math_tools/handoffs/2026-12-03/tilted-cross/README.md) · [同一表的有符号校正](math_tools/handoffs/2026-12-03/tilted-cross/SIGNED.md) · [反射墙外的增量](math_tools/handoffs/2026-12-03/tilted-cross/MIRROR.md) · [第四时距对照](math_tools/handoffs/2026-12-03/tilted-cross/CANCEL.md) · [固定物理版](math_tools/handoffs/2026-12-03/tilted-cross/THICK.md) · [来源及复核](math_tools/handoffs/2026-12-03/tilted-cross/AUDIT.md)

两盒 128 条原外链全部按原种子重放。旧表总体最佳预测后的七模共同工作下端提高到 0.0863882%。补墙后另计墙外词，分母保留整个旧线残差。物理版给出同一应力源的分离配对检验，尚缺真实长距下端。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/tilted-cross/check.py --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/tilted-cross/check.py --replay --jobs 4
~~~
