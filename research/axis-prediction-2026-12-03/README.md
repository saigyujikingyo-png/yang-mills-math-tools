# Wilson 普通两片的空间预测、归一费与角点重数

[索引与复算](math_tools/handoffs/2026-12-03/axis-prediction/README.md) · [单侧变分式](math_tools/handoffs/2026-12-03/axis-prediction/PREDICTION.md) · [两片归一费](math_tools/handoffs/2026-12-03/axis-prediction/ROOT.md) · [三重层与角点](math_tools/handoffs/2026-12-03/axis-prediction/MULTIPLICITY.md) · [实格复核](math_tools/handoffs/2026-12-03/axis-prediction/MEASURE.md)

同一正预测可从两支条件振幅中消去。保留普通全迹，按原动量和偶数中心翻转形成不同的重数层。32 条旧链的原验收逐字节复现，新增 16 对链为回溯。未取得改权后真实前缀总量的上端，无连续正隙结论。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/axis-prediction/check.py --lean
~~~
