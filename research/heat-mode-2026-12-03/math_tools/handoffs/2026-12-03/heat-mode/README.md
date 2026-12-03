# 横向热平均与三分量角点

2026 年 12 月 3 日 · 工具卡 heat-mode。复核[两个内臂与原计划](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/3cc8a1a4d8f1608262be18f55e41201cfadceaf9/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/corner-arms)后得到两条同事件加强和一条跨体积比较。**目前只在 \(6^3\times8\) 热圆、β=2.299188、裸旋度、两格步有下列统计输入。**

|量|原端点弦|再用角点和旋度的循环关系|
|---|---:|---:|
|\(Q(2,2)/H\) 工作上端|.050267462|.049969735|
|\(H-Q(2,2)\) 工作下端|.00033308098|.0003339993985|
|\(H/20-Q(2,2)\) 工作下端|未取此行|.0000078403528|

* [三点上平面](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/heat-mode-2026-12-03/research/heat-mode-2026-12-03/math_tools/handoffs/2026-12-03/heat-mode/PLANE.md)保留 H、逆矩 G 和角点 D。逐个动量上的三个分量相加为零。两类单分量反号，合在零和平面后 1728 个有理矩阵证书全部通过。三个接触谱给出推断极限。八格反例说明六格端点弦无法直接外推。
* [按热核平均位移](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/heat-mode-2026-12-03/research/heat-mode-2026-12-03/math_tools/handoffs/2026-12-03/heat-mode/WALK.md)把角点与横向热损失双向比较，常数与格距及体积无关。三轴独立地按热核选择位移，原六格同一事件给 \(\bar D/H>.4226983607,\ \bar D-.4H>.00020919552\)。另在匹配的径向物理源、\(u=\ell t\) 及真 Ward 比较下，无界晚阶同一读数份额若至少 .4，则 \(\ell\Delta>.1786816137\)。实际物理输入待证。
* [统计与符号复核](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/heat-mode-2026-12-03/research/heat-mode-2026-12-03/math_tools/handoffs/2026-12-03/heat-mode/AUDIT.md)从 32×192 全部原帧重算八个冻结端点。逐模原臂独立重放每链首帧，384 个旧读数逐位一致。40320 个交乘中 18087 个为负。保留两侧、全部符号和同帧成本。四格步不作比。没有新增生产链或统计事件。

## 复算

在项目或解压根运行。前三份报告仅需 Python 标准库。--first 使用 NumPy、GCC 13.3.0、C++17 和原种子重建 32 个首帧，编译产物只在临时目录。--lean 使用 Lean 4.32.0 核对 22 条标量算术，未形式化反射正性、统计假设或连续极限。旧程序逐位对齐依赖编译器和平台。

~~~sh
D=math_tools/handoffs/2026-12-03/heat-mode
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --lean --first --jobs 2
python3 -B "$D/modes.py"
python3 -B "$D/walk.py"
~~~

[输入散列](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/heat-mode-2026-12-03/research/heat-mode-2026-12-03/math_tools/handoffs/2026-12-03/heat-mode/inputs.json)共八项。独立核对原手稿和上游 39 项离线包。沿用 12 月 3 日公开来源扫描。随机位移取 [NIST DLMF 10.35](https://dlmf.nist.gov/10.35) 的生成函数，原双臂方法参照 [Lüscher–Weisz](https://arxiv.org/abs/hep-lat/0108014)。本页上平面与位移比较均为本轮推导。没有使用外部模型给出的动力学常数。

下一次在固定物理尺度直接读 \(H-Q\) 与 \(\bar D-d_0H\) 两条未归一差。若只存原 D 与 G，要按新格频率复核平面。原六格上端不随扩盒自动继承。
