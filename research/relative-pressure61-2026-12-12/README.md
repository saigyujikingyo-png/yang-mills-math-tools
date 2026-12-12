# 第 61 轮　由一个开低能窗下控普通周期的热压力

**结论。** 对用户指定的十月 Wilson 构造中的每个紧单群，先按构造固定四维物理边长 \(R\) 并细化，随后依原序列增大 \(R\)。固定长度单位为一。取同一裸作用、三个空间周期和完整 Gauss 投影，用 \(F(t)\) 记普通时间周期 \(t\) 的对数配分函数。在给定构造的任一支撑相，若 \(0<E<g\) 上有谱，则有依赖见证的 \(c_g>0\)，使所有充分大盒、各盒所有充分细的格同时满足
\[
 \boxed{\ F(t)+F(2R-t)-2F(R)
        +\frac{2F(R)-F(2R)}R
             \ \ge\ c_g R^3 e^{-gt},\qquad 0<t\le R/2.\ }
\]
实数时间可按同一正转移作谱插值。在整数格步处左侧直接用四个未归一化的 Wilson 积分。证明见 [PRESSURE (14)–(27)](math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md)。只改变时间长度，不在新矩形上另选裸耦合。

若把左式除以 \(R^3\)，在每个固定 \(t\) 的原极限次序下取上端 \(p(t)\)，则
\[
 \Delta_\xi\ge\limsup_{t\to\infty}\frac{-\log p(t)}t
\]
对每个支撑相分别成立。也可以在 \(t_R\sim C\log R\) 只求一次 \(R^{\delta+o(1)}\) 的**未除体积**上端。若 \(\delta<3\)，就得到 \(\Delta_\xi\ge(3-\delta)/C\)。两条结论都可以用普通双圆 \(2F(t)-F(2t)\) 的上端支付。**各向同性连续轨道上的低温上端仍待证明。**

## 证明路线

1. [INPUT](math_tools/handoffs/2026-12-12/relative-pressure61/INPUT.md) 固定真空、局域代理、极限次序和所用外部资料。与[第 60 轮](math_tools/handoffs/2026-12-12/dual-innovation60/README.md)相比，最后的条件中已消去独立的斜环假设。
2. [SLIT](math_tools/handoffs/2026-12-12/relative-pressure61/SLIT.md) 在原半圈上分别沿坐标和对角方向复移位，借普通时间转移把对角方向的费用压在宽度有限的缝中。[MIRROR](math_tools/handoffs/2026-12-12/relative-pressure61/MIRROR.md) 对每个横向动量保留正性，按距离同时插值时间差的阶数，得三维可求和的四次幂。
3. [PRESSURE](math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md) 将短臂的两片条件信息改写为两个方向的 KL 余项和热自由能二阶差。沿原热圆的近、远两条臂比较，得到短时段的下界。再用单簇和严格的开窗余量处理长时段。[MEASURE](math_tools/handoffs/2026-12-12/relative-pressure61/MEASURE.md) 由两套已存 SU(2) 接缝梯重读一个有限盒双圆组合，另以有限群检查有符号面积分。
4. 同轮还给出[互信息和移动带的核验](math_tools/handoffs/2026-12-12/innovations61/README.md)、[原格短圆压力估计](math_tools/handoffs/2026-12-12/variance61/README.md)及[末步四维轨道的信息密度](math_tools/handoffs/2026-12-12/bulk-loop61/README.md)。短圆裸格步至 \(o(\beta^{1/4}/\log(2+\beta)^{1/3})\) 的主项控制目前只在紫外。小的单位格点信息密度不排除全体积保留许多方向。

## 复算和限制

离线包可运行顶层复算程序。工程根目录可执行

~~~sh
export OPENBLAS_NUM_THREADS=1
for folder in relative-pressure61 innovations61 variance61 bulk-loop61
do
    python3 -B "math_tools/handoffs/2026-12-12/$folder/check.py"
done
~~~

整数和分数恒等式、核密度、有限格和旧档重读各按原口径检查。新增的连续极限论证是纸面证明。两组旧档共 32,768 行；未新增采样，没有用有限盒代替热压力的物理极限。
