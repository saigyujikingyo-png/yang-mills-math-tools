# 短圆热熵与逐边条件力

[推导、来源和复算](math_tools/handoffs/2026-12-12/entropy-forces/README.md) · [一圆两片](math_tools/handoffs/2026-12-12/entropy-forces/HEAT.md) · [原时长四片](math_tools/handoffs/2026-12-12/entropy-forces/FOUR.md) · [两支估计与误差](math_tools/handoffs/2026-12-12/entropy-forces/MEASURE.md) · [原作用强耦合比较](math_tools/handoffs/2026-12-12/entropy-forces/STRONG.md) · [旧档与可解对照](math_tools/handoffs/2026-12-12/entropy-forces/RING.md)

每次只扰动一根链接并保留真实前缀。普通短圆的整片互信息由原条件力差平方和上下夹住。四片读法直接夹住同一时长的二阶热熵。基本 SU(2) 单邻边总变差有显式极值。已证明的热迹指数限于强耦合，指定连续格族的低温上端仍缺。

在本目录或独立 ZIP 根目录可复算。第四项匿名读取原公开的十六份构型，不另开链。

~~~sh
export OPENBLAS_NUM_THREADS=1
python3 -B math_tools/handoffs/2026-12-12/entropy-forces/check.py
python3 -B math_tools/handoffs/2026-12-12/entropy-forces/strong.py
python3 -B math_tools/handoffs/2026-12-12/entropy-forces/ring.py
python3 -B math_tools/handoffs/2026-12-12/entropy-forces/fields.py --published
~~~
