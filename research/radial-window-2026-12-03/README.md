# 第 27 轮资料侧　原面交叉成本、Casimir 电矩与多距离低能检验

[研究入口](math_tools/handoffs/2026-12-03/radial-window/README.md) · [三列证明](math_tools/handoffs/2026-12-03/radial-window/WILSON.md) · [电接触](math_tools/handoffs/2026-12-03/radial-window/ELECTRIC.md) · [合并与勘误](math_tools/handoffs/2026-12-03/radial-window/MERGE.md) · [多距离](math_tools/handoffs/2026-12-03/radial-window/SCALES.md) · [无隙校准](math_tools/handoffs/2026-12-03/radial-window/RATE.md) · [核查范围](math_tools/handoffs/2026-12-03/radial-window/AUDIT.md)

固定格距扩盒聚点、2≤β≤3 时，原 Z421 旧漏向单把捕获下端 3.6653×10⁻²⁵。电矩棋盘估计和两格 Casimir 代换另按所有固定耦合的分支记录。匹配后的物理圈表可用三个或五个分离距离，附正平方读法及无质量反例。没有新增生产链，没有推出指定连续真空共同质量隙。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/radial-window/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/radial-window/radial.py --q 2 --m 2 --k 12 --l 3
~~~
