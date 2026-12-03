# 普通 Wilson 矩形熵的有限扫上界与双圆换标

工具卡 shape-balance，2026 年 12 月 3 日。保留同一裸参数、原时间投影、四片的全部边和原先的极限顺序。本轮给出有限格不等式、可复算的反向对照和旧场读数。**指定四维格族上的热迹增长上端仍未证明。**

## 优先使用哪一条

1. **直接攻 X。** 取 \(t,2N-t\) 两个独立普通圆。各取一对相对片，公平随机排列两对，保留内部路径。固定这四片，在标签和内场上走一次保持真条件律的正自伴核。若标签翻转概率为 f，则
\[
                     2 f\ \le\ \frac{Z_N^2}{Z_t Z_{2N-t}}=\frac1X.
\]
   此式在任意有限深度合法。按相同起点独立走多对路径，只记录首次异号就能逐步恢复根号，额外截断误差至多 \(\sqrt{2/(2n+1)}\)，有限扫误差另计。若沿指定格族证出翻转下端或该有界读数的下端为物理边长的固定负幂，即可提供[主控新的实轴判据](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ae01741badc3fb8bdd9f1b03b487f3edff442ba3/research/real-crossing-2026-12-03/math_tools/handoffs/2026-12-03/real-crossing/README.md)所需的热迹输入。本卡独立证明至 X 的比较，未重证实轴放大定理。
2. **给三圆的末端费用取上界。** 令 \(M\) 为 N 层普通立方在相隔 \(t/2,N-t/2\) 的两片上的律。对两种相对片律 \(J_t,J_{2N-t}\)，有 \(\log X={\rm KL}(M\Vert J_t)+{\rm KL}(M\Vert J_{2N-t})\)。替换两个时长可读 \(-\log(1-D)\)。对每个共同前缀，变分下端遗漏的正项是一个条件投影平方的积分。使用带正确混合权的正逆扫矩，任意有限阶都给上端。可只抽一根随机弦并按其概率校正，代价是该前缀的真实条件起点和统计精度。
3. **保留斜圆的更强常数。** 取 \(A=Z(1/4,1)\)，对同一个底盒的空间二圈、时间四圈、时间十二圈分别记 \(u_i=Z_i/A^i\)，这里 \(Z_i\) 指各自沿该轴加长 i 倍的普通配分。\(W^6=u_2^4u_{12}/u_4^5\)。先给定每圆的一张片再积分，用四份空间二圈和一份时间十二圈的底盒配对。全局等重标签造成的共同大项直接相消。所需的正熵项和负熵项估计方向相反。结合斜圆路线仍须同一族的形状界和热输入。

## 读数与限制

|入口|结果|
|---|---|
|[斜切审查](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/AUDIT.md)|核查 (4)、(7)–(10)、(15)–(18)。保留半周期平移、实格余量、偏置平均和紧正能窗。|
|[同一底盒上的配对](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/ANCHOR.md)|五个有符号的熵差上端，24 组固定首片反射和四组二维枚举。只用时间熵仍是可取小的独立上端。|
|[真实条件扫描](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/SCAN.md)|正逆扫矩给有限上端。一条路径的幅度在零试词下至多 \(2(1+\max(\log2,12\beta)-\log2)\)，带符号组合另乘系数绝对值和的平方。|
|[真中间圆](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/CIRCLES.md)|六层必须读两格与四格。同帧比旧三格与三格 \(a_{11}\) 高 .00978450 ± .00026539。首块 \(\log X\) 下端公式代入 .00041213，未读量仍缺。|
|[双圆标签与有限分支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/RETURN.md)|正核一次换标、首次异号以及正反过渡路径。对 D 取时长 t,N，得 \(D\le1-2f\)。|
|[原场运输](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/TRANSPORT.md)|128 对旧场的换标概率常用对数中位从 −3706.90 到 −344.27。逐边插值退至 −8243.48。未得到可用的总体翻转下端。|
|[对照文献与来源](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/SOURCES.md)|固定公开版本、每项假设及移用边界。|

**下一项最有区分力的测量。** 固定同一批四片，先在时长相同且可以精确交换全部内弧的零点检查 \(2f=1\)。再回到真实 4、8 层，用规范配准和偶点时间键边缘化后的两个作用，走逐步过渡的可逆路径。以完整路径权验收，不能按某一步翻转次数接力。若只能原地反复刷新同一对合，内部信息仍然保留。当前样本全部为探索，新方案须独立确认。

## 从独立包根复算

~~~sh
d=math_tools/handoffs/2026-12-03/shape-balance
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --lean --upstream
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --lean --upstream --replay --jobs 2
~~~

依赖 Python 3、NumPy、SciPy、Lean 4.32.0。种子重放需要 Linux、g++ 13.3、C++17 和 nice，临时目录编译。不同数学库的浮点末位可能变化。54 个[固定输入](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/shape-balance-2026-12-03/research/shape-balance-2026-12-03/math_tools/handoffs/2026-12-03/shape-balance/inputs.json)、七报告、34 条本轮 Lean 标量；上游斜切的 18 条另列。完整重放旧 48 链 4608 帧，41472 个原值逐项核对，另得 1568 个中间圆系数、6144 个逐帧读数及 128 组三维空间盒的运输比较。没有合并旧统计事件。Lean 未形式化场积分、热极限及质量间隙定理。
