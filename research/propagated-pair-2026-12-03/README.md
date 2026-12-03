# 第二十轮资料侧　两列同时传播的谱矩与旧域校正

[研究入口](math_tools/handoffs/2026-12-03/propagated-pair/README.md) · [原稿核查](math_tools/handoffs/2026-12-03/propagated-pair/AUDIT.md) · [同一七边](math_tools/handoffs/2026-12-03/propagated-pair/RODRIGUES.md) · [前后余项](math_tools/handoffs/2026-12-03/propagated-pair/PREVIOUS.md) · [中央盒](math_tools/handoffs/2026-12-03/propagated-pair/BOX.md) · [斜折叠与首一范数](math_tools/handoffs/2026-12-03/propagated-pair/MONIC.md) · [迹和宽度](math_tools/handoffs/2026-12-03/propagated-pair/RANK.md)

对两列已经传播的原 Wilson 符号剪切给出体积一致的首步响应下端。前后列各扣除中间列后，五时距谱矩可直接对照两余项。固定耦合无限格上，新的斜向论证给出增长时间表的线性压缩迹下端。数值费用极保守，解析证明仍待独立复核，未证明连续质量隙。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/propagated-pair/check.py --full --lean
~~~
