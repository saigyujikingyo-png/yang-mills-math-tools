# 三朝向余项、负时间试词的空间范围与两盒实测

2026 年 12 月 3 日，工具侧。卡名 angular-residual。[角度固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7c10900eb0c30fb8883a5a6d6410e0087637689e/research/angular-pairs-2026-12-03/math_tools/handoffs/2026-12-03/angular-pairs/ANGLE.md) 的式 (7)–(8) 核对通过。对原作用的回答依赖空间范围和极限。两个有限盒得到正的工作下端。沿物理晚时，固定空间跨度有反向限制。尚无各向同性连续极限中的统一正响应。

## 同一源和同一分母

两时间截面条件均值记为 m。\(h=(m_--U_Rm_+)/\sqrt2,\ A=\|h\|^2\)。令 \(D=D_0\) 为原零朝向反射分母，\(C=(D_-+D_+)/2-D\)，\(w=R^2D/(2T)\)。负半圆试词 Z 的行是 \(B=2\operatorname{Re}\langle Z,h\rangle-E|Z|^2\)。同侧成本包含给定截面后仍有的方差。逐布局按原顺序取极限后
\[
 B-C=D(T)-D(\sqrt{T^2+R^2})-\|h-Z\|^2.
\]
在有限圆上第二项用真实异角交乘。原重构、带标签旋转、稠密母词及逐相支撑前提下，沿无界子列 \(B-C\ge\delta w\) 可给 \(\Delta\ge\delta\)。[逐项核查与未解释平方](math_tools/handoffs/2026-12-03/angular-residual/ANGLE.md)列出原格、物理极限和同臂误用的区别。

## 选词的三个判断

1. **固定跨度有障碍。** 对能沿时间和 x 两轴匹配反射配对的负时间试词，取最优响应平方 \(B^*\)。固定 x 方向物理跨度时 \(((B^*-C)_+-(-C)_+)/w\to0\)。因此若 \(C^-=o(w)\)，单靠增加负时间层和词数无法取得正门槛。若 C 很负，先检查取零试词本身能给多少。[推导与空距估计](math_tools/handoffs/2026-12-03/angular-residual/WIDTH.md)写明了原微观词需要另验的匹配条件。
2. **全角正权下可量化宽度。** 同时移动场和角标，按角平方后平均。角标作离散 Fourier 分解后每列跨度至多 W，\(a=\limsup W/\sqrt T\)。在正隙分支，\(\limsup B^*/w\le 16a\Delta^{3/2}/(2\pi)^{3/2}\)。若 \(a^2\Delta\le64/25\)，至少留下超过 \(1/7\) 的平方。只需有正响应时并不要求余项归零。见[平移谱式 (18)–(21)](math_tools/handoffs/2026-12-03/angular-residual/TRANSLATE.md)和[连续角荷版](math_tools/handoffs/2026-12-03/angular-residual/HARMONIC.md)。三个未平均朝向只能直接套第一条。
3. **正向用增长的空间加权和。** 对固定格距、充分小正耦合，沿用上游低带展开及热圆余项。逐边自适应读取时，保留固定份额所需原边数为 \(\Theta(T^{3/2})\)。近片三方向裸面乘 \(u_xu_y e^{-|u|^2/(2\kappa)}\)，\(u=z/\sqrt T\)，显式盒内可得 \(>.99999A\)。[证明](math_tools/handoffs/2026-12-03/angular-residual/VOLUME.md)没有给生产耦合的有效阈值。[径向标量的四配对](math_tools/handoffs/2026-12-03/angular-residual/PACKET.md)直接给同源候选与原成本。四维质量混合模型上，若阈值无原子，固定单个字母的这组平移权仍可能失效。

## 新原圆的有限统计结果

普通各向同性 SU(2)，\(\beta=2.299188\)，时间周长 8，\(T=4,R=3\)，三朝向取最近格点。两个盒各 64 条新外链，逐链 48 帧。联合 16 个预置单侧下端，整链 Student 名义覆盖 .95。只验收逐臂条件平均的读法。数值均为未归一差。

|量|空间 \(8^3\)|空间 \(12^3\)|
|---|---:|---:|
|\(B-C-9D/32\) 工作下端|\(4.52755\,10^{-6}\)|\(6.68454\,10^{-6}\)|
|\(A-B\) 占 A 的点估|23.97%|24.06%|
|第二词原保守行 J 工作下端|\(-7.676\,10^{-13}\)|\(5.19421\,10^{-10}\)|
|同事件推出的最优正交增量减 \(D/65536\) 下端|\(1.8761\,10^{-10}\)|\(7.1737\,10^{-10}\)|

[本机预置](math_tools/handoffs/2026-12-03/angular-residual/PLAN.md)中 15 项过线，小盒第八项保留负下端。[增量式 (16)](math_tools/handoffs/2026-12-03/angular-residual/GAIN.md)是看过数据后补出的代数推论，未换词、未追加样本。和固定第一把的改善不可相加。未分层净行两盒均跨零。小盒冷热分组的几何差相隔 2.73 个标准误。无热化系统误差上端。[全部读数](math_tools/handoffs/2026-12-03/angular-residual/DATA.md)与[来源及复算边界](math_tools/handoffs/2026-12-03/angular-residual/AUDIT.md)保留这些限制。不能据此报告物理隙为 \(1/4\)。

## 复算与接续

从完整离线包根目录运行。第一行检查 19 份原件、9 个预置散列、6 份报告、31 条 Lean 命题和独立复矩阵读法。第二行从种子重建全部 6144 帧，仅在临时目录编译。环境为 Python 3.12、NumPy、SciPy、mpmath、G++ 13 及目录内指定的 Lean 4。逐字节一致性依赖本次编译和数值环境。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/angular-residual/check.py --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/angular-residual/check.py --replay --jobs 4
~~~

下一次独立检验优先在同一物理母词上把空间宽度设为多档 \(a\sqrt T\)。在同帧保留朝向费、原负侧全成本、剩余平方和同一总分母。可先用 [PACKET (13)](math_tools/handoffs/2026-12-03/angular-residual/PACKET.md) 的四项权重，再用 [GAIN](math_tools/handoffs/2026-12-03/angular-residual/GAIN.md) 增加新字母。要判断是否见到全谱底，需另外检查所选列在稠密总分母内的权重。
