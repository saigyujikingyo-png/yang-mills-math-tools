# 分析侧第 87 轮的数学工具卡

复算命令在本包解压目录运行。卡片中的正向结论以各自的输入为前提。

### axis-trials · 同根单轴成功次数与三向重叠

**性质**　概率引理和原场诊断

**所需假设**　三个位移交换，同一根固定轴和符号，每次成功输出次概率受真实目标支配。

**可得结论**　成功次数的下尾给三向真重叠下端，可在相应热表上接入平移判据。

**正向衔接**　将硬移替换为改变内部路径的真实可逆运输。

**怀疑派核查**

- 同根是否重选了轴？
- 报告是否保留真实分母与所有隐路径？

**反例或否证条件**

- 三区块对照单轴平均 2/3 而联合为零。

**复算入口**

- python3 -B axis.py example-counts.json
- python3 -B field.py
- python3 -B gauge.py

**待补或适用边界**　16 个旧场只作几何核对，未得到总体上端。

原稿　[AXIS.md](./AXIS.md) · [FIELD.md](./FIELD.md)

代码与证书　[axis.py](./axis.py) · [field.py](./field.py) · [gauge.py](./gauge.py)

对照　[physical-shear86 REPLAY](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/REPLAY.md) · [physical-shear86 BALANCE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/BALANCE.md)

### eight-stat · 八个磁类的普通两圆检验

**性质**　连续形状条件判据

**所需假设**　同一四轴物理形状、共同真空指数、提升核大小的三次方 K。

**可得结论**　原 p 和零通量事件给出辅助谱真空外总和上端。

**正向衔接**　用谱填充后接连续冷却。

**怀疑派核查**

- 失败质量有无计入？
- 短圆与倍长是否同空间、同裸参数？

**反例或否证条件**

- 同一普通 Z 可以对应六项均匀或集中，辅助归一相差六十四倍。

**复算入口**

- python3 -B flux.py --purity 3/25 --zero 11/640
- python3 -B flux.py --purity .12 --aux-purity .12 --electric .04

**待补或适用边界**　同列生产格的零类概率上端仍缺。

原稿　[EIGHT.md](./EIGHT.md)

代码与证书　[flux.py](./flux.py)

对照　[physical-confinement86 DUAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/DUAL.md) · [physical-confinement86 FORMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/FORMS.md)

### electric-one · 可见中心的单圆检验

**性质**　有限格正核比较和连续条件传递

**所需假设**　非平凡可见中心子群、各轴偶格对径片、同一形状上的单平面插入。

**可得结论**　两类扭曲比和一端独立随机化后的真实前缀费用给辅助总和上端。

**正向衔接**　先测电和磁两个方向，再看整片前缀费用。

**怀疑派核查**

- 隐藏标签是否按后验重算？
- 轴置换是否更改了作用？

**反例或否证条件**

- 不受标签移动影响的公平位可让报告亲和度为一而整片首概率减半。

**复算入口**

- python3 -B quotient.py --test 8 12 .020 .001 .2
- python3 -B quotient.py

**待补或适用边界**　小规范格仅作三维读法测试。

原稿　[QUOTIENT.md](./QUOTIENT.md)

代码与证书　[quotient.py](./quotient.py) · [gauge.py](./gauge.py) · [axis.py](./axis.py)

对照　[physical-shear86 AFFINITY](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/AFFINITY.md) · [physical-confinement86 LIFT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/LIFT.md) · [physical-confinement86 FORMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/FORMS.md)

### flux-cooling · 磁标签内碰撞与十盒递推

**性质**　独立充分条件

**所需假设**　同一四轴表上十种实际矩形的电字符与普通纯度共同上端。

**可得结论**　若 Kε≤.08 则下一层 ε≤10K ε²，逐相 Δ≥−log(10Kε)/s。

**正向衔接**　检验同一盒所有短长轴字符及实际重数。

**怀疑派核查**

- 每次换轴所得矩形是否属于同一组？
- 同标签的两项与异标签是否分开？

**反例或否证条件**

- 若把 K 个等热权全部当成漏项，误差不会收缩。

**复算入口**

- python3 -B flux.py --K 8 --ten .01

**待补或适用边界**　十种物理盒的共同端点未测。

原稿　[FLUX.md](./FLUX.md)

代码与证书　[flux.py](./flux.py)

对照　[physical-confinement86 DUAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/DUAL.md) · [physical-thermal85 PRESSURE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md)

### magnetic-one · 一张短圆的条件电周期与前缀

**性质**　有限格算子不等式和连续条件传递

**所需假设**　原对径整片、零磁类条件电读数、未丢弃后缀的完整条件前缀费用。

**可得结论**　八标签十二倍可用 d≤.15 与条件费用≤.20。

**正向衔接**　比较软倾斜附加 KL 和硬条件费用。

**怀疑派核查**

- 条件事件是否从完整路径取样？
- 两个根是否来自同一条件边缘？

**反例或否证条件**

- K 个相同标签与二值块使 b 因子恰好取等，丢掉二值坐标会误判。

**复算入口**

- python3 -B short.py --m 12 --test 8 .15 .20

**待补或适用边界**　真实条件律的全前缀上端尚缺。

原稿　[SHORT.md](./SHORT.md)

代码与证书　[short.py](./short.py)

对照　[physical-confinement86 DUAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/DUAL.md) · [physical-confinement86 FORMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/FORMS.md)

### parity-cap · 双磁薄片的奇偶格上端

**性质**　条件反射比较和锐标量包络

**所需假设**　真实等边换轴、正谱、中心二阶元素无二阶提升。

**可得结论**　m=9 时无误差的普通纯度至多 .252815545371690。

**正向衔接**　先核群，再决定检验哪种通量。

**怀疑派核查**

- 同号和异号三元组是否共用普通分母？
- 反射与修补规则是否相容？

**反例或否证条件**

- 一个大根及相同的三小根可使标量放宽取等。若群为 SU(2) 则提升矛盾不适用。

**复算入口**

- python3 -B twist.py --m 9
- python3 -B twist.py --m 5/2 --eps 1/1000000

**待补或适用边界**　未构造达到上端的真实作用。

原稿　[TWIST.md](./TWIST.md)

代码与证书　[twist.py](./twist.py)

对照　[physical-shift87 CUBIC](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-shift87/CUBIC.md) · [physical-shift87 REFLECT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1ec64479a0d5f8641035c47e5a52d42e770cbce7/research/physical-shift87-2026-12-13/math_tools/handoffs/2026-12-13/physical-shift87/REFLECT.md)

### small-window · 热动量小窗与四轴压力

**性质**　给定实形状输入的条件推导

**所需假设**　原立方同谱的热动量概率，在 t 约 C₀ log R 时窗口半径 R^(1−α)、质量至少 R^(−d) 允许次幂因子，0≤d<α≤1。

**可得结论**　共同 C₀Δ≥min(2+4(α−d)/3,3−d)。

**正向衔接**　先从单轴紧性或一步位移成本寻找窗口。

**怀疑派核查**

- 整数分母是否相容？
- 未约分倍数及绕回是否保留？

**反例或否证条件**

- 三轴轮流带大动量使边际 2/3 无法推广到联合。

**复算入口**

- python3 -B window.py

**待补或适用边界**　物理热动量矩仍需由原作用上控。

原稿　[PRESSURE.md](./PRESSURE.md) · [WINDOW.md](./WINDOW.md) · [CODE.md](./CODE.md)

代码与证书　[window.py](./window.py)

对照　[physical-shear86 CUBE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/CUBE.md) · [physical-shear86 BALANCE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/BALANCE.md) · [physical-thermal85 PRESSURE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md)

### two-origins · 相同普通热谱的相反通量选择

**性质**　代数反例

**所需假设**　中心列为四阶循环群到二阶循环群的商。

**可得结论**　所有普通热矩均相同，选对辅助谱时实际总和为 5/4，选错时为 80。

**正向衔接**　分别冻结两方向验收，避免事后择优。

**怀疑派核查**

- 是否按所有角色含重数求和？

**反例或否证条件**

- M 和 E 两表反驳仅靠普通热谱选择通量方向。

**复算入口**

- python3 -B mirror.py

**待补或适用边界**　没有声称任一对照来自四维原 Wilson 历史。

原稿　[MIRROR.md](./MIRROR.md)

代码与证书　[mirror.py](./mirror.py)

对照　[physical-confinement86 DUAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/DUAL.md) · [physical-confinement86 FORMS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-confinement86/FORMS.md)

### variable-cool · 保持长圆的变比冷却

**性质**　给定谱输入的形状不等式

**所需假设**　辅助普通正谱在 s=T/4 时首项之外总和至多 1/8，保留所有四轴和共同压强。

**可得结论**　对每个原支撑相 TΔ>3.11。

**正向衔接**　取路径费用并在无限时间压力上读谱。

**怀疑派核查**

- 保持长圆降低 q 时是否确实不损 y？
- 导数上端在整条小步内是否成立？

**反例或否证条件**

- 漏掉升幂时间比或把 q 重复乘到末段都会改变下端。

**复算入口**

- python3 -B cool.py
- python3 -B recheck.py

**待补或适用边界**　形状存在及指定相压力下端是上游纸面前提。

原稿　[COOL.md](./COOL.md)

代码与证书　[cool.py](./cool.py) · [recheck.py](./recheck.py)

对照　[physical-shape83 AXES](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-shape83/AXES.md) · [physical-thermal85 RECTANGLES](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/RECTANGLES.md) · [physical-cone83 CONE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/23298b4fcc064bab4033843230c6a04c2b120d12/research/physical-cone83-2026-12-12/math_tools/handoffs/2026-12-12/physical-cone83/CONE.md)

