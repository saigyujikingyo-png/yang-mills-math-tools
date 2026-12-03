# 保持 Wilson 作用的跨片控制

固定双端，用实际时间链接把整列空间链接移到同一标架。这里给出三种可以复算的控制，并独立核对原单片得分的限制。

* [共面双列切场](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/electric-orbit-2026-12-03/research/electric-orbit-2026-12-03/math_tools/handoffs/2026-12-03/electric-orbit/TANGENT.md) 沿两角的磁面等值线运动。逐个电面不变，磁面总和不变。对任意光滑中央 \(f\)，包括同一 \(P^dz\)，有 \(E[(Tf)^2\mid X_0]\ge 4cs^3(|\nabla_i f|^2+|\nabla_j f|^2)\)。这控制自响应，证书还要除以 \(E|T^2f|^2\)。
* [反序反射与连续旋转](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/electric-orbit-2026-12-03/research/electric-orbit-2026-12-03/math_tools/handoffs/2026-12-03/electric-orbit/PROOF.md) 给出带共面磁权的条件投影。各向异性 \(\beta_t=24d,\ \beta_s=\sigma/\beta_t,\ m=4d\)，固定空间格和物理半宽时，共边七列局部剪切在 \(\sigma\le2.5\,10^{-6}\) 有 \(V_m(P^dz)/\|z\|^2\ge .250401190089\)。六边与十二边支撑见表。纯电结论允许任意有限带符号混合。
* [原得分筛查](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/electric-orbit-2026-12-03/research/electric-orbit-2026-12-03/math_tools/handoffs/2026-12-03/electric-orbit/SCREEN.md) 复核两次条件化，再把限制延伸到保持整份中央条件响应的任意修正。若两臂原力成本 \(Y\preceq yG\)，首阶证书至多 \(y/(2-y)\)。要达到四分之一必须 \(y\ge .4\)。旧三词的两盒点读数约 .141，缺真空比值的严格上界。

## 使用

解压后从发行包根目录运行。材料在 math_tools/handoffs/2026-12-03/electric-orbit。Python 3 需 NumPy 与 SciPy，原场回放另需支持 C++17 的 g++。Lean 4 文件只用 Std。逐项散列见根目录 SHA256SUMS。

```sh
python3 -B -m scalar.shear_temporal_noise
python3 -B math_tools/handoffs/2026-12-03/electric-orbit/screen.py
python3 -B math_tools/handoffs/2026-12-03/electric-orbit/bounds.py
python3 -B math_tools/handoffs/2026-12-03/electric-orbit/fixture.py
python3 -B math_tools/handoffs/2026-12-03/electric-orbit/tangent.py
python3 -B math_tools/handoffs/2026-12-03/electric-orbit/replay.py
lean -DwarningAsError=true math_tools/handoffs/2026-12-03/electric-orbit/Orbit.lean
```

各入口依次对照 gradient-probe/exact.json、screen.json、bounds.json、fixture.json、tangent.json、isotropic.json。Orbit.lean 以 30 条定理复核有理恒等式与常数。概率测度、条件化、极限与分析部分见正文。Lean 尚未覆盖这些部分。

程序输入 q 的维度为 (时间,z,y,x,方向,四元数分量)，方向 0 是时间。coupled.enumerate_orbit(q,t0,m,loops,beta_s) 枚举至多 12 根活动列的所有反演。loops 的每项是 (系数,(x,y,z),第一方向,第二方向,宽度)，宽度取 1 或 2。系数包括调用者选择的传播权重。输出含条件均值、原点减均值、条件方差及全部联合对数磁权。tangent.spectra 恢复共面两角上的七面作用及中央局部剪切，quad 返回轨道方差、最优切场证书、响应与成本。实数实现对极近退化端点的稳定性依赖机器精度，程序保留端点和作用误差断言。

## 两盒旧帧诊断

replay.py 在临时目录编译原观察程序，仅增加构型回读。对 \(4^3,6^3\) 每盒取训练编号 0 和 1 的首帧，四帧原 42 列共 168 个值逐个一致。各向同性 \(\beta=2.299188\)，时间圆 288 层。不同编译器或数学库若不能复现，程序会在对照处停止。没有新验收链。

下表用 \(V^{-1/2}\sum(P_{xz}-P_{yz})\)，\(P\) 在此表为半迹。选 \(y+z\) 偶的 \(x\) 边，288 个时间起点都保留。相应 \(yz\) 项在此条件下固定，活动边分别只出现在独立的磁面组。末列是只动中央同色边的热浴，和前面轨道不构成嵌套。

| 空间盒 | 半宽 | 二元反演 | 连续旋转 | 联合 | 中央热浴 |
|---|---:|---:|---:|---:|---:|
| \(4^3\) | 4 | .00009197 | .00541037 | .00570654 | .04450893 |
| \(6^3\) | 4 | .00007972 | .00547531 | .00574982 | .04504039 |
| \(4^3\) | 8 | .00000054 | .00239225 | .00239322 | .04450893 |
| \(6^3\) | 8 | \(3.10\,10^{-9}\) | .00238725 | .00238730 | .04504039 |

TANGENT.md 另用共面两根边、普通迹的**局部**剪切和每十二层一个起点。两组读数的源、单位和分母均不同。所有回放仅用于辨别机制，没有用作置信下界、热圆到真空的替换或传播态结论。

## 尚需支付的量

对指定 \(f=P^dz\) 和可读试词 \(u\)，应在同一真空估计 \(E[f(-T^2u)]\)，保留不同边对的交叉成本，在原 \(\|z\|^2\) 分母上比较。沿用内臂时应处理条件独立性及有限圆外弧。任何有限步的正响应仍需控制成本、无界阶、扩盒与空间去截止。
