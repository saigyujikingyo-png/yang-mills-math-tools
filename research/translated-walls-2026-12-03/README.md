# 曲墙规范、平移墙与共同低能预测

[结论与复算](math_tools/handoffs/2026-12-03/translated-walls/README.md) · [曲墙与时间积分](math_tools/handoffs/2026-12-03/translated-walls/GAUGE.md) · [交替投影及真场代价](math_tools/handoffs/2026-12-03/translated-walls/WALLS.md) · [两盒重放与局部行](math_tools/handoffs/2026-12-03/translated-walls/AUDIT.md) · [工具卡](math_tools/handoffs/2026-12-03/translated-walls/card.json)

在固定物理 h=4da 上，若曲墙记忆能用更短步数控制，旧 4d/n 归一会使方差份额趋零。该障碍扩展到反复换墙。六面恒等规范给 D₀≤40R²E，内时间链接换元后，大 β 的原作用记忆指数可从 200000R⁵ 降至 770R⁵。固定格给出三网格双副本取向行，以及两盒裸磁剪切损失的严格下端。未证明同一传播态的连续统一正号。

~~~sh
sha256sum -c SHA256SUMS
p=math_tools/handoffs/2026-12-03/translated-walls
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay --jobs 6
~~~

快速检查只需 Python 和 NumPy，可省略选项。另附 15 项 Lean 算术。32 条既有外链的首帧从种子重放需 GCC 和相同浮点环境。MIT 许可。
