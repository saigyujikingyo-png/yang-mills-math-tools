# 第 94 轮　用三片次序检验支撑相中的低谱

**问题。** 在同一条普通 Wilson 热圆上读一张参考片，再读两张排序随机的空间片。
把真实次序记为公平位 \(J\in\{-1,1\}\)。对读数 \(Y\)，令
\(T=\mathbb E|\mathbb E[J\mid Y]|^2\)。预测可用所有可测函数。
把两张片调换时，配分函数及各单片边缘不变。

**本轮结果。** 在 [上游前提](math_tools/handoffs/2026-12-13/physical-speed94/SOURCES.md) 和本轮所列几何、原相传递估计下，
取 \(\ell=C\log R+O(1)\)，空间边长及时间圆长均为 \(R\)。先逐盒在原提取上细化，
再沿无界原盒序列取下极限。以下任一路线若使 \(T\) 的二重下极限为零，
则同一构造的每个指定支撑相都有 \(\Delta_\xi\ge3/(2C)\)。

| 三栏的中心 | 读数与证明 |
|---|---|
| \(0,\ell,R/2\) | [GATE (111)](math_tools/handoffs/2026-12-13/physical-speed94/GATE.md) 给出主证，\(\ell\) 取偶数物理长度。可用原片，或用 [COARSE (101)–(106)](math_tools/handoffs/2026-12-13/physical-speed94/COARSE.md) 的三张粗带 |
| \(0,\ell,-\ell-\delta_R\) | [LOCAL (L1)](math_tools/handoffs/2026-12-13/physical-poweraudit94/LOCAL.md) 把三张带放在 \(O(\log R)\) 内。可取 \(\delta_R=1\) 或一个指定粗格步。相对于第一片的两段距离接近，后两片彼此仍有间隔 |

这些检验在粗层只涉及 \(R^{3+o(1)}\) 个群坐标。尚未在四维各向同性原作用上证明任一路线的 \(T\) 趋零。
第三张片改在 \(\ell+1\) 时见 [NEAR](math_tools/handoffs/2026-12-13/physical-orderaudit94/NEAR.md) 的充分条件。
若只给 \(0,\ell\) 与 \(0,\ell+1\) 各两栏的律，见 [CONTRAST](math_tools/handoffs/2026-12-13/physical-orderaudit94/CONTRAST.md) 中总变差的速率及补充条件。

## 关键推导

1. [SLITS](math_tools/handoffs/2026-12-13/physical-speed94/SLITS.md)、[ROW](math_tools/handoffs/2026-12-13/physical-speed94/ROW.md) 负责带有多向差分的开窗见证及复平移。
   在大盒中取约 \(R^3/\log^3 R\) 个空间锚点，令 \(Y\) 为相距 \(\ell\) 的反射积的空间平均。
   用两次平移分别在负带和正带内部预测 \(Y\)。若 \(Y\) 的正均值集中于概率趋零的构形，
   就把大预测值从每侧自己的源上截去，保持反射配对。固定短距离的正信号仍在，
   对数凸将它推回 \(\ell\)，与截断后的上端矛盾。见 [GATE (112)–(116)](math_tools/handoffs/2026-12-13/physical-speed94/GATE.md)。
2. [QUARTERS](math_tools/handoffs/2026-12-13/physical-speed94/QUARTERS.md)、[BRIDGE](math_tools/handoffs/2026-12-13/physical-poweraudit94/BRIDGE.md)
   把移动整带的可辨认度上控为三片试验的两倍。
   [INCREMENT (N1)](math_tools/handoffs/2026-12-13/physical-poweraudit94/INCREMENT.md) 再用一张普通圆的条件信息差给上端。
   [ANCHOR](math_tools/handoffs/2026-12-13/physical-speed94/ANCHOR.md) 用真实锚点的条件振幅角度给另一上端。
   [独立核查](math_tools/handoffs/2026-12-13/physical-orderaudit94/README.md) 追踪真实中心、读锥与反射位置。
3. [SPARSE](math_tools/handoffs/2026-12-13/physical-speed94/SPARSE.md)、[EXTREMES](math_tools/handoffs/2026-12-13/physical-speed94/EXTREMES.md)、[WALSH](math_tools/handoffs/2026-12-13/physical-speed94/WALSH.md)、
   [TANGENT](math_tools/handoffs/2026-12-13/physical-speed94/TANGENT.md) 给热谱二阶差、单向相对熵及切线的三维必要费用。
   [CONTACT](math_tools/handoffs/2026-12-13/physical-speed94/CONTACT.md)、[TRIPLE](math_tools/handoffs/2026-12-13/physical-speed94/TRIPLE.md)、[HALF](math_tools/handoffs/2026-12-13/physical-speed94/HALF.md)、
   [INFORMATION](math_tools/handoffs/2026-12-13/physical-speed94/INFORMATION.md)、[FORCE](math_tools/handoffs/2026-12-13/physical-speed94/FORCE.md)、[STEPS](math_tools/handoffs/2026-12-13/physical-speed94/STEPS.md)
   在有限格比较真实片、原力与热权的相对熵。
   [BANDS](math_tools/handoffs/2026-12-13/physical-speed94/BANDS.md)、[ONE](math_tools/handoffs/2026-12-13/physical-speed94/ONE.md)、[THREE](math_tools/handoffs/2026-12-13/physical-speed94/THREE.md) 保留布局与两端校正。
   [FIXED](math_tools/handoffs/2026-12-13/physical-speed94/FIXED.md) 用可解例检查阈值。
4. [SPEED](math_tools/handoffs/2026-12-13/physical-speed94/SPEED.md)、[POWER](math_tools/handoffs/2026-12-13/physical-speed94/POWER.md) 对真实场空间的扩散作谱比较。
   [独立扩充](math_tools/handoffs/2026-12-13/physical-poweraudit94/README.md) 证明增长的乘积表能保住空间重数。
   [FIBER](math_tools/handoffs/2026-12-13/physical-dir94/FIBER.md) 只用一个预选的四维动量。
   例如给定 \(\lambda>0\)，若这一动量的归一配置扩散在
   \([0,\lambda^2]\) 内至多有 \(O(R^b)\) 个方向，取固定偶数 \(k\ge4,\ 4k-4>b\)，
   即足以给出每相 \(\lambda/\sqrt{k}\) 的隙。该根数上端仍缺。
   这里的配置扩散谱与物理时间谱分别计。
5. [小场替换](math_tools/handoffs/2026-12-13/physical-infra94/README.md) 说明何种有限秩正核可以替换原作用。
   请用 [FOREST](math_tools/handoffs/2026-12-13/physical-infra94/FOREST.md) 的跨层控制，保留边缘估计的适用范围。
   [旧场与第 265 阶段](math_tools/handoffs/2026-12-13/physical-speed94/LEGACY.md) 是独立回溯，原每弦工作上端约为对应预算的 20.91 倍。
   该口径没有验收第 265 阶段。三位空间绕圈的后验只提供完整后验的下界。

## 复算

在项目根运行下列命令。发行物另附从干净目录调用各附卷的 replay-all.py。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-13/physical-speed94/check.py
~~~

[结果](math_tools/handoffs/2026-12-13/physical-speed94/results.json) 由十个模块核对，包含第 265 阶段的 24 条签名行和两张旧圆共 3072 帧。
各附卷独立复算。算例没有把连续极限、相间覆盖或全场动力学形式化。
