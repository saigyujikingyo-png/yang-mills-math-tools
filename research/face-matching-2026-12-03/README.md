# 双倍圆的对角预测与长圆二元检验

[完整说明](math_tools/handoffs/2026-12-03/face-matching/README.md) · [短圆夹逼](math_tools/handoffs/2026-12-03/face-matching/SHORT.md) · [长圆检验](math_tools/handoffs/2026-12-03/face-matching/LONG.md) · [同表降温](math_tools/handoffs/2026-12-03/face-matching/COOL.md) · [Wilson 原场](math_tools/handoffs/2026-12-03/face-matching/WILSON.md)

双倍圆相对片的对角标签给短圆预测的两侧估计。长圆只需真实漏判与独立误中的共同预算。附 32 条旧链、3072 帧原观测的等值复核及符号细分。尚缺指定连续提取的联合上端。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-matching/check.py --full --lean
~~~
