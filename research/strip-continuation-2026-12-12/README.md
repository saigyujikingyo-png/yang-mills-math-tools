# Wilson 双臂删片、两切口观测与热谱路径

独立工具卡 `strip-continuation`，2026 年 12 月 12 日。将同一转移的配分差分成两种问题。第一种要从真实圆上的有界观测得到上界。第二种从真低能跃迁推出下界，需要防止多个空间位置共用同一批输出态。

## 最短使用路径

* [SEWING (37)–(41)](math_tools/handoffs/2026-12-12/strip-continuation/SEWING.md) 逐个积分中片及时间键，核对两次删片、归一化速度与任意正配重的标签公式。选一个位置，或按预定分布在所有位置中选一次。在两条臂的共同完整端片上，取标签条件概率的预测方差。
* [UPPER (42)–(44)](math_tools/handoffs/2026-12-12/strip-continuation/UPPER.md) 给上端。记 \(J(h)=S(\tau-h)+S(\tau+h)-2S(\tau)\)，\(S\) 为同一裸空间的对数热迹。将时长 \(\tau+h\) 上的每条臂各缩短 \(h\)，在同一混合律下有标签协方差上端 \(U\) 和异向联合概率下端 \(p>0\) 时，
\[
 \max\{S''(\tau),\,J(a)/a^2\}
       \le h^{-2}\operatorname{arsinh}^2(\sqrt U/p),\qquad 0<a\le h .
\]
  对原长 \(R\) 的一格删除，中心是 \(R-a\)。配置更宽时距要付相应的更长热圆。中心变动有显式反例。分层扣除和总体最小二乘是两个可选上端，不叠加。
* [SPECTRAL (30)–(34)](math_tools/handoffs/2026-12-12/strip-continuation/SPECTRAL.md) 核对单跃迁的两端 Schatten 代价，并将空间交叉压成实际的输出占用。按共同能谱读数，正交的空间源也可能共享一个激发。[PATH (35)–(36)](math_tools/handoffs/2026-12-12/strip-continuation/PATH.md) 给多次递增跃迁的充分条件，保留起点和完整路径的熵费用。

## 几何与同源条件

| 文稿 | 结果与使用限制 |
| --- | --- |
| [STRIP](math_tools/handoffs/2026-12-12/strip-continuation/STRIP.md) 与 [MIRROR](math_tools/handoffs/2026-12-12/strip-continuation/MIRROR.md) | 双整数方向的解析性与实格插值。只在最远镜对付延拓，再以非负动量权插回近处。斜环与有限格几何条件在原文列出。 |
| [DRIFT](math_tools/handoffs/2026-12-12/strip-continuation/DRIFT.md) 与 [CIRCLE](math_tools/handoffs/2026-12-12/strip-continuation/CIRCLE.md) | 三片交换用热迹切线消去对数斜率。近臂条件信息仍含补弧。 |
| [EXAMPLE](math_tools/handoffs/2026-12-12/strip-continuation/EXAMPLE.md) | 正半群的反例。热迹三圆差可以趋零，同时单端条件互信息保持正下端。 |
| [PAIR](math_tools/handoffs/2026-12-12/strip-continuation/PAIR.md) | 对数平均给有符号的两端投影。换成算术平均会留下交互余量。 |
| [FOLD](math_tools/handoffs/2026-12-12/strip-continuation/FOLD.md) | 将两个对跖电步一同折叠。联合高斯电流识别中心化反射的零方向。单缝观测有漏向，联合读数仍要支付跨越半圆的时间距离。 |
| [AUDIT](math_tools/handoffs/2026-12-12/strip-continuation/AUDIT.md) | 八份上游资料、真实 Gauss 投影、扫描次序与方法来源。 |

这些估计没有给出原 Wilson 在指定连续相上的低温统一上端。小图和数值核验均不充当生产点证书。

## 复算

从离线包根目录运行

```bash
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/strip-continuation/verify.py --lean
```

依赖 Python 3、NumPy、mpmath 及本目录所列 Lean 4 版本。省略 `--lean` 可只运行八个 Python 模块。入口核对 [固定报告](math_tools/handoffs/2026-12-12/strip-continuation/report.json)。[Lean 文件](math_tools/handoffs/2026-12-12/strip-continuation/StripContinuation.lean) 的 36 条命题覆盖标量恒等式和常数，解析证明需另行审阅。生产点没有新开链。

[sewing.py](math_tools/handoffs/2026-12-12/strip-continuation/sewing.py) 检验 36 组标签及 432 次速度。[upper.py](math_tools/handoffs/2026-12-12/strip-continuation/upper.py) 用有磁权的周期 \(\mathbb Z_2\) 二维空间格枚举 131072 项，并核验 384 组步长、20 个取等例和六组含交叉的校正。其余模块检查格点几何、条件信息、双电缝与谱流。浮点结果按入口中的容差比较。

[compare_notes.py](math_tools/handoffs/2026-12-12/strip-continuation/compare_notes.py) 单独用 [上游清单](math_tools/handoffs/2026-12-12/strip-continuation/upstream.json) 核对 37 个 Git 文件对象。运行该项须指明已备妥的上游资料父目录，它们没有重复打入本包。
