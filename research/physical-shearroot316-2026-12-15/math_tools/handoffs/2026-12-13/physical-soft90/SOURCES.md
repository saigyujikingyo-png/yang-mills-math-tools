# 热谱、限序与最小复核

## 固定的历史

本目录承接[第 89 轮来源表](../physical-seed89/SOURCES.md)
和[第 84 轮提取审计](../../2026-12-12/physical-audit84/SCALES.md)。
上游固定版本为 [OpenAI-YM-20261028 的存在性陈述](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157)、
[运行的选择](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L11-L31)
和[Wilson 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L77)。
本文沿用既定群、时钟、原调参历史及原提取，不独立重编该工程。
[全相扩张的相关陈述](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L74)
涉及给定场词向量。尚未据此取得本文要求的普通全空间短迹上端。

每只原方体固定后沿其原网格细化。
同一裸作用及同一单位四体积压强减法下取得全部所需的矩形和缝，形成第一层表。
沿原大盒列再取相容第二层表。下文固定一张这样的表，
热时间、空间长宽比和有限域的 \(q\) 都在表上选择。
只需同时保留可数个分母，实形状用连续性补齐。
用到的上游结论包括

* [实表的普通谱](../../2026-12-12/physical-audit84/PROFILE.md)、
  [压强](../../2026-12-12/physical-thermal85/PRESSURE.md)、
  [有序根角度 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)
  和[横轴比较 (X1)–(X4)](../../2026-12-12/physical-thermal85/RECTANGLES.md)。
  普通真空指数 \(B(\mathbf X)=V P(\infty,\mathbf X)\)，
  \(V=X_1X_2X_3\)，\(P\) 已经扣除全无限压强。
  采用 \(Z(t;\mathbf X)=e^{tB(\mathbf X)}\sum_i e^{-tE_i}\)，
  每根时间轴都允许多个 \(E_i=0\)，各空间分别除本空间的普通真空。
  固定旁观轴时可再扣面积线性项，因为换基双方的面积相等。
* [有理缝](../physical-shear86/SEAM.md)、
  [三维周期格](../physical-shear86/CUBE.md)、
  [整数标号](../physical-shift87/INTEGER.md)、
  [联合实支](../physical-seed89/PLANES.md)
  和[频率粗上端](../physical-seed89/LINES.md)。
  非零动量指实际空间联合整数标记，每个非零编号是热权的一项。
  不用有限环面的连续旋转、能动量锥或某个带源扭迹替代普通热迹。
* [POWER (24)–(45)](POWER.md) 从短迹和给定的对数动量窗到共同正隙，
  其证明依赖上两项及末端的[线性判据](../physical-seed89/LINEAR.md)。
  若要只测短迹，再用本轮[对数窗 (32)](../physical-superlinear90/DISSIPATION.md)
  及[有限角度截断](../physical-superlinear90/THERMOMETER.md)。
  这些均为纸面证明。该动量窗若有问题，(24) 仍可作为两项待验条件。
* [LARGER](LARGER.md)、[CURVE](CURVE.md) 和 [SQRT](SQRT.md)
  从同一实表推到单次超线性充分条件。动量部分重算
  [SUPPORT](../physical-superlinear90/SUPPORT.md)、
  [SWAP](../physical-superlinear90/SWAP.md)、
  [SIEVE](../physical-superlinear90/SIEVE.md) 和
  [DISSIPATION](../physical-superlinear90/DISSIPATION.md) 的有限误差。
  真实格点上的混合来自 [RADIAL (49)–(50)](../physical-elimination89/RADIAL.md)，
  用 [THERMOMETER](../physical-superlinear90/THERMOMETER.md) 的实轴差分取得有限角尾。
  SQRT (68) 使用 (23) 中逐线的热权，并在投影点不同的第三坐标上重新选投影。
  同轮另有 [MODULAR](../physical-superlinear90/MODULAR.md) 的独立动量论证，
  它也可接到 SQRT (71)。
* 末端线性判据经[固定秩递推 (52)](../physical-scale88/CUBIC.md)
  返回每个指定支撑相。在第二层表上只用一项充分大的有限 \(m\) 取得严格初值。
  将那只固定形状盒、固定热时间和固定有限秩传到充分靠后的第一层表。
  各表各做有限次加倍，最后在各自的原物理盒使用
  [低窗计数 (73)](../../2026-12-12/physical-cooling85/RANK.md)。
  缺少这一步时只有热谱比较成立，不能直接判定某个局域物理态的谱。

## 本目录的核查点

[POWER](POWER.md) 的关键步骤是压住二维再推三维。
若把换轴后新短边的动量预先设成零，则 (29) 中的一项没有被证明可删。
必须用同一个有两根非零分量的角验证两个方向，保留短边余相位。
合并余类用全体非零角。只用一个方向时，可以在该轴的 \(q\) 个余类各放
\(3q^{d-1}\) 份，原点再放 17 份，所有该轴角分量非零的插入迹都相同，
但其它方向的余类完全可能缺失。[复算](check.py)保留这个反向对照。

(41) 的 \(x\) 是最长边的相对长度，\(\lambda_i\) 是以它作时间、
扣过共同面积项后的有号指数除以 \(\log m\)。
只拿首个指数的下端会遗漏其余根的热质量。
必须用 (42) 对整列求和，再与 (37) 的热平均比较。
该半平面滤子和交叠角论证由 POWER 推导给出，不依赖外部插值常数。

从项目根执行

~~~bash
python3 -I -B math_tools/handoffs/2026-12-13/physical-soft90/check.py
python3 -I -B math_tools/handoffs/2026-12-13/physical-soft90/replay.py
~~~

两个脚本只用 Python 标准库，各自核对正文的系数表。主脚本还检查相对链接。均不写文件，不联网。
验证 (41) 的关键余量、整数周期换基、投影与非充分方向的反例、
二项滤子的有限幂和。另用浮点竖线积分检查半平面滤子方向。
浮点检验不参与常数证明，也没有进行四维 Wilson 生产计算。


## 九项平方根的两种独立检验

[SQRT (72)](SQRT.md) 的正系数为数值线性规划选择后固定的有理数。
只把试算用于选取参数，最终证明由有理数包围和解析尾给出。
[check.py](check.py) 用区间算术核对 8568 段的端点，
再用二阶导数上界 \(540/w^2\) 扣除插值误差 \(0.00027\)。
一阶导数中有 \(\sqrt{|z|/|R-z|}\) 因子，
只靠 \(|z|,|R-z|\ge w\) 不足以给 \(1/w\)。
正文与复算均使用经比值上端得到的 \(3/w\)。

[replay.py](replay.py) 另外录入同一张十进制表，
只用整数及整数平方根，完全独立于上述导数和主脚本。
对 \(t\in[t_0,t_1]\) 用 \(S_-\le S(t)\le S_+\)，
\(S(t)\) 递增或不变，直接由端点向外舍入。
记 \(Z=|z|^2,\ D=|R-z|^2,\ C=S(R-S)-t^2\)。写
\(d(y)=\max(S_--y,y-S_+,0)\)，逐段用
\[
 \begin{split}
  Z_+&=S_+^2+t_1^2,\qquad D_-=d(R)^2+t_0^2,\\
  D_+&=\max((R-S_-)^2,(R-S_+)^2)+t_1^2,\\
  C_+&= R^2/4-d(R/2)^2-t_0^2,\qquad
  \Re W_R\le \sqrt{\frac{\sqrt{Z_+ D_+}+C_+}{2D_-}} .
 \end{split}
\]
\(D_-=0\) 时先平分区间。
用单调的 \(J_0(S_-)\) 与 \(S_--p+1\) 的较小者，减去
\(aS_+\) 及九项上端，所得数超过 \(0.0002\) 时才接受该段。
初始区间是 \([0,132]\) 和 \([132,10^6]\)。
共 23674 段，长度之和也在整数算术中核对。
其余尾段仍用 (74) 后的 \(\sum c_j R_j/t\)。
因此本页的复算允许不同实现分别检查曲线边界和谱增益。
