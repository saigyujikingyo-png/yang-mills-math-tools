# 第 280 轮　四处低阶检验控制任意多处的颜色方向

2026-12-29。[整表引理](math_tools/handoffs/2026-12-15/physical-allspin280/Uniform.md) · [三项递推](math_tools/handoffs/2026-12-15/physical-allspin280/Three.md) · [原场估计](math_tools/handoffs/2026-12-15/physical-allspin280/Local.md) · [轨道与连续读数](math_tools/handoffs/2026-12-15/physical-allspin280/Orbit.md) · [二项递推](math_tools/handoffs/2026-12-15/physical-allspin280/Compression.md) · [有理证书](math_tools/handoffs/2026-12-15/physical-allspin280/Matrix.md) · [复核](math_tools/handoffs/2026-12-15/physical-allspin280/Audit.md) · [输入与复算](math_tools/handoffs/2026-12-15/physical-allspin280/INPUT.md)

本轮去掉 [#278](math_tools/handoffs/2026-12-15/physical-spingate278/README.md) 同步移动时对位置数、切缝空档及多项式自旋上限的限制。原场上只需检查每次**至多四个不同位置**的固定低阶旋转。结论对看完场后选择的全部互异位置同时成立。整张表可以铺满所查子环，甚至用到四维盒的每个点。

## 1　一个原场事件

四维各向同性基本表示 \(SU(2)\) Wilson 普通圆，每张正面计一次，概率 Haar，时间键全部积分。记每单位长度 \(k\) 步、\(B=1+\beta=O(\log k),\ \beta\to\infty,\ L=\log(2k)\)，总体积 \(k^{O(1)}\)。在 \(D=2,3,4\) 个活动方向的任意平行片上，给定基点 \(x\)，各位置为 \(x+d_i\)。按 [WSP1](math_tools/handoffs/2026-12-15/physical-spingate278/Spin.md) 用同一原键的平移组成
\(W_{xy}=\bigotimes_i\pi_{j_i}(U_{x+d_i,y+d_i})\)。自旋 \(j_i>0\) 可为半整数或整数。令
\[
 H=B+L^{2/D},\quad J=\sum_i j_i(j_i+1),\quad
 \xi^3=\xi^2+\xi+1,\quad \xi>1,\qquad
 \gamma=2\log2/\log\xi<2.275.
\]
固定 \(P>0\)，活动周期至少 \(C_P L^{1/D}\)。在概率至少 \(1-O(k^{-P})\) 的一个原场事件上，一切上述选择和任意向量列都有
\[
 \boxed{\displaystyle
 \sum_x\|v_x\|^2\le C_P H\log^\gamma(2+J)
      \sum_{xy}\|v_x-W_{xy}v_y\|^2 .}                              \tag{AS1}
\]
正基边各一次，向量可有任意重数。对固定小表取与 WSP、XP、OR 各自适用上端的最小值。这里 \(J\) 是表示的 Casimir 和，与前稿两圆的亲和度费用 \(J_n\) 无关。

1. [A1–2](math_tools/handoffs/2026-12-15/physical-allspin280/Local.md) 只沿一轴减面权，给出联合上尾。固定低阶表，从至多四个位置里选一根私键即可。每盒取正密度互不冲突的检验点，逐盒能量倒数为 \(O(H)\)。不活动方向允许只有一格。
2. [U12–14](math_tools/handoffs/2026-12-15/physical-allspin280/Uniform.md) 先按惰性路的真实终点律取终点，再取**给同一终点**的两条独立路径。回路在整表上形成一只对称群元律，单槽整数自旋至六、多槽总整数自旋至四的非平凡平均算子范数都不超过 \(1/4096\)。无需不同位置的旋转独立。
3. [U5–11](math_tools/handoffs/2026-12-15/physical-allspin280/Uniform.md) 先用共同群字把总旋转量压到小于常数而有正下端，再用同一次随机共轭的二阶、四阶矩检验整张量积的位移。普通交换子树给对数四次。[T2–5](math_tools/handoffs/2026-12-15/physical-allspin280/Three.md) 用三项递推，把缩小和保住信号同时证明，得 AS1。各条字长方案彼此替代，指数不相加。

## 2　对原判决的含义

在 [WB1–9](math_tools/handoffs/2026-12-15/physical-spingate278/Batch.md) 真实联合条件律内，取所有指定方向的实际总平方角梯度至多 \(k^{O(1)}\)。保持角度，只把各不同点的方向作各自类平均。对任意固定 \(N\)，取相应活动长度条件，有
\[
   M\le C_N H L^\gamma D_{\rm syn}+O(k^{-N}).                      \tag{AS2}
\]
\(M\) 为类平均前后 Hellinger 平方均值，\(D_{\rm syn}\) 为方向沿原键同移时正基边 Hellinger 平方和除以基点数。因此若读方向有固定正优势，同步边差至少为 \(c/(HL^\gamma)\)。仅要求该联合律成立，允许所有输出相互依赖。每个判决分别能换元不能代替同一联合换元。

[O1–3](math_tools/handoffs/2026-12-15/physical-allspin280/Orbit.md) 可用角谱对数矩或另付实测的输入小转动误差。还允许任意槽图及平行边。同一点的多次出现必须先作共同点规分解。自环留下类函数，平行边留下相对量。单靠同步微移不能消去这些残余；只有在森林上，所有独立边参数才自动变成 Haar 平均。

## 3　本轮排除的分支

若读数在原场上具有多项式角预算且同步边差按任意固定负幂趋零，则增加彼此不同的位置，即使铺满整个格，也无法保住点规非平凡的固定优势。这个结论不依赖普通 S1，不能直接抹去 [#279](math_tools/handoffs/2026-12-15/physical-turnclock279/README.md) 的物理公共号。后者可以本来就点规不变。剩余缺口是控制共同点规平凡子空间上的闭路量、原热迹或真实跨带更新。

* 交换群及三色 Maxwell 的伴随旋转恒等，U3 在自旋一处已失败。固定横宽 \(Y\) 先送 \(x_{\rm long}\to\infty\) 时 \(2\pi/x_{\rm long}\to0\)，方盒 \(x_{\rm long}=Y\) 上的 \(2\pi/Y\) 不能作一致下端。
* 带物质的共形对照如 Banks–Zaks 和热边界 \(\mathcal N=4\) 不具备本证明使用的纯面条件律。即使另证同样的方向压缩，中性共形标量仍可能存在。
* 这里未选取避开 \(Z_c=1/T_c\) 的物理横宽，有限物理盒的三维 Ising 临界方向仍可在类函数中。所有原格估计先对固定有限正形状和热长细化，再依原程序送物理层和长轴。没有证明 \(Y e_*\ge32\)、统一低温费用或物理质量隙。
