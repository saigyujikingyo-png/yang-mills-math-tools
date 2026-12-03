# Wilson 半弧换接与一层邻片的面积障碍

[入口](math_tools/handoffs/2026-12-03/paired-seams/README.md) · [三圆正反式](math_tools/handoffs/2026-12-03/paired-seams/BARKER.md) · [分段误差](math_tools/handoffs/2026-12-03/paired-seams/MIX.md) · [整片运输](math_tools/handoffs/2026-12-03/paired-seams/WHOLE.md) · [面积上界](math_tools/handoffs/2026-12-03/paired-seams/COLLAR.md) · [旧场重放](math_tools/handoffs/2026-12-03/paired-seams/MEASURE.md)

一对半弧换接后正好形成两根普通中圆。正反两种有界功读数的比值给三圆量 X。保留一层邻片及时间键时，即使先按端片做规范配准，接受率仍受面积损失限制。48 条旧链的 2304 对帧仅用于检验选定地图。尚缺指定格族的共同逆幂下端。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/paired-seams/check.py --full --lean
~~~
