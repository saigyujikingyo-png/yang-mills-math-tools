# 短圆纯度与遗漏低能方向

固定同一扇区、同一真空。在给定短圆纯度与两个真空压缩矩的前提下，通过四项有理检查排除遗漏空间的指定慢谱。若短圆是目标时间的 3/4，空字典下不需要纯度超过一半。对于保持二重简并的剪切扇区，纯度严格超过 57/169 即可推出物理转移上端 3/4。

[结果与入口](math_tools/handoffs/2026-12-03/slow-bridge-purity/README.md) · [推导与反例](math_tools/handoffs/2026-12-03/slow-bridge-purity/PROOF.md) · [工具卡](math_tools/handoffs/2026-12-03/slow-bridge-purity/card.json) · [首包 32 梯和物理厚桥](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/slow-bridge-transfer-2026-12-03)

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/slow-bridge-purity
python3 -B "$p/check.py" --lean
python3 -B "$p/omitted.py" --bound 187/768 12/5 99/50 24599/34560 --three-quarters 0
~~~

Python 只用标准库。可去掉 --lean，或用 Lean 4.36.0 和 Std 核对八条算术引理。补包读取同一轮首包的固定报告，原 32 梯在首包内。非空字典已检验可逆模型，未在新 Wilson 格上获得联合输入。按随附 MIT 许可开放。
