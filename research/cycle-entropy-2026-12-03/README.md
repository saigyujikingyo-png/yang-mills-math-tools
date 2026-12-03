# 普通 Wilson 矩形的有符号熵与端片尾项

[复算入口](math_tools/handoffs/2026-12-03/cycle-entropy/README.md) · [有符号循环熵](math_tools/handoffs/2026-12-03/cycle-entropy/CYCLES.md) · [末端误差](math_tools/handoffs/2026-12-03/cycle-entropy/TAIL.md) · [单端翻转](math_tools/handoffs/2026-12-03/cycle-entropy/CENTER.md) · [核对记录](math_tools/handoffs/2026-12-03/cycle-entropy/AUDIT.md)

普通长圆等距片相对多条普通短圆的 KL 恰给热 Rényi 熵。对四分之一圆斜切的形状输入保留两负项，按原作用计未读空间弦误差。另有普通长圆单端中心翻转的熵下端及原 80 链 7680 帧的回溯。尚未得到指定连续提取的两项共同上端。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/cycle-entropy/check.py --full --lean
~~~
