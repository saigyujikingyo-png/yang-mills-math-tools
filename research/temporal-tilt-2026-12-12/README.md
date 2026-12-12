# 原 Wilson 的时间差、标记预测和多条长环

[完整说明、公式和复算](math_tools/handoffs/2026-12-12/temporal-tilt/README.md) · [电核双侧分解](math_tools/handoffs/2026-12-12/temporal-tilt/KERNEL.md) · [对跖初始误差](math_tools/handoffs/2026-12-12/temporal-tilt/PREDICTION.md) · [长环反演](math_tools/handoffs/2026-12-12/temporal-tilt/PRIVATE.md) · [闭路平均](math_tools/handoffs/2026-12-12/temporal-tilt/PATHS.md)

本包保留普通原热圆的完整归一。原电核给出不共边的整张空间表的非线性标记后验上端。对紧连通群，另由六钉积分在一组可有共面及公共段的长路径上控制全部表示。时间差的成本与其反射信号分开核算。仍缺指定相上有信号的物理试词及短圆热熵的共同上端。

在解压根目录可直接复算。前两项只用标准库，最后一项用 NumPy 并匿名读取同一固定版十六份原场。

```sh
python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/check.py
python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/paths.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/fields.py --published
```
