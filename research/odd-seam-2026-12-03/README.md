# Wilson 反射奇性、两条对角缝与原场带权测线

[核查范围及复算](math_tools/handoffs/2026-12-03/odd-seam/README.md) · [投影和真空](math_tools/handoffs/2026-12-03/odd-seam/PINS.md) · [对向两面](math_tools/handoffs/2026-12-03/odd-seam/OPPOSITE.md) · [普通周期与远缝](math_tools/handoffs/2026-12-03/odd-seam/SEAM.md) · [空间测线](math_tools/handoffs/2026-12-03/odd-seam/WINDOW.md)

跨向钉在规范投影前已有显式算子下界。整面得分给更强的真空配对分母。空间交替和可控，零动量还需两条对角缝的联合预测。另附同一轴向奇旋度的有理行与 780 阶无隙对照。重放 16 份原场，没有新链或共同物理质量下界。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/odd-seam/check.py --lean
~~~
