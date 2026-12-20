# 第 168 轮 EX　两片可见性、有限 Wilson 流与短波平均

2026-12-17。约定见[共同输入 (54)–(60)](../physical-stride168/INPUT.md)。四维等周 \(L\)，\(8\mid L\)，基本 \(SU(2)\) 原单面 Wilson，单位三球、乘积概率 Haar，\(\mathcal D=\beta^{-1/2}d,\ Z_*=XL^2\)。普通 S1 无界支沿[同一原提取](../../2026-12-12/physical-rg83/INPUT.md)，保留指定相、全 Gauss、重数、电通量、平移标记、共同减法及实际步数。先定有限物理前缀和精度，再取同史充分细格，最后增长物理层。下文只讨论辅助算子。

## 1　分支 A 得到的限制

[EX1–6b](SLICE.md) 直接核出 (59) 的 \(9\pi^2/2\)，保留乘子导数的新增平方 \(O(\beta^{-1/24}\log^2\beta)\)。写 \(m=\|u\|^2,\ g=\langle u,\chi u\rangle,\ g_0=\langle u_{\rm time},\chi u_{\rm time}\rangle\)。截后仍有 \(\|\nabla w\|^2\ge(9/8)\|w\|^2-o(m)\)。更强的 [EX31–36](FACE.md) 保留四元数转色，得到
\[
 \beta^{-1} E_\rho\sum_{e,h}{\rm dist}_2(x_e,x_h)^2|\nabla_h w_e|^2
          \le {\pi^2\over2}\big(3m+{3\sqrt{10}\over5}(m-g)\big)+o(m).
\]
当 \(g\ge\gamma m\) 时，超过 \(K\sqrt\beta\) 的 Hessian 平方占比为 \(O(1/(K^2\gamma^2))\)。在两片间用离散二次函数测试散度，\(\Xi\) 为非阿贝尔时间边费用和截后时间矩下端的较大值。再用 [EX39–42](FACE.md) 按每根时间边的六张面选系数，所有平移片对共用
\[
 X\|(1-\Pi_\mathcal S)f_z\|^2
 \left[\tfrac54(m-g)+g-g_0-\Xi+o(m)\right]\ge(7/192-o(1))m^2 .
\]
故 \(X\mathfrak q_{\rm vis}\ge(1+7/240-o(1))m\)。[EX37–38](FACE.md) 进一步给正失配支同一批 \(\Omega(X)\) 维的**原空间边**梯度 Gram 正下端，排除近纯时间的方向。还不能转给只留活跃根的空间梯度。一般情形未撞出矛盾。未把 (56) 交给任意单个正窗，也未拆掉 (58) 的 \(A_{1b}\)。

用等方差时间边表可直接测试全谱。[EX43–44](FACE.md) 给出
\[
 X\sum_jp_j\|(1-\Pi_{\mathcal S})f_{e_j}\|^2
 \ge(7/240-o(1)) [p_*-C/X]_+.
\]
片误差的加权均值若从现有的 \(O(1/X)\) 改善到 \(o(1/X)\)，就迫使真实失配趋零。

**二维交片另有消失定理。** [EX7–11](SLICE.md) 对任意预定固定条数的二维坐标平面及厚至 \(L^{1-\epsilon}\) 的邻带 \(C\) 给出
\[
 \|\Pi_C\mathbf1_{[a,\infty)}(Z_* H_0)\Pi_{\mathscr G}\|_{\rm op}^2
       \le C_\epsilon(\log^{-2}L+X/(a\log L)).
\]
\(\Pi_C\) 给定这些原边。右端在原限序下趋零。这里直接把二维对数截断乘在逆像的一形式上，绕开从 Hessian 距离矩推条件可测性的障碍。若 \(p_*\) 有正下端，则在 (60) 给的共同正窗方向上，片投影不能由此类交片重建。给定 \(C\) 后两次独立抽余场的原号失配率至少 \(p_*-o(1)\)。若另有同批方向可从正交片对重建，去掉交片条件均值后，两个片空间间的投影长度须在 \(\Omega(X)\) 维上一致保留 \(1-O(1/X)\) 以上。

[实场反查](CONTROL.md) 给一族点规及平移不变、可以有光滑正密度的真 \(SU(2)\) 链变量。原片位、八边 Hessian、(59) 数值、原双套锚及共同 \(X-1\) 维可见性均保留。它用特殊耦合的密度，失去 Wilson 分部和正窗，故只排除纯几何反证。另核自由高斯双模、裸 \(1/\beta\) 伪质量、紧圆及三色 Maxwell 两种限序、含物质方盒与固定临界热边。

## 2　流时间和辅助滤波尺度分开

[EX12–19](FLOW.md) 用带缓冲的原 Wilson 梯度流。速度 \(-q_eF_e\) 在内区为完整原力，出盒平滑降到零。取初始局部作用 \(I(0)\le\alpha\)，\(Q=|\sqrt q F|^2\)。有
\[
 \left[I(\tau)+{l^2\over A}(1-e^{-A\tau/l^2})Q(\tau)\right]'\le0 .
\]
在 \(\tau=\theta l^2\) 处，配置切映射给 \( |d_U\mathcal E_\tau|\le C_\theta\sqrt{I(0)}/l\)。名义半径 \(\sqrt{8\tau}\)。用 RD13 的好读数与流动距离，达到固定阈值的大场可由同级或小级的流后读数见证。故支持 \(l\asymp\beta^{1/4}\)，\(\tau\asymp\sqrt\beta\)，可替换 IR65 的定位乘子，原表换形仍按 IR56。原热核的指定时结论保住 [IR53、71](../physical-inner167/README.md) 的 \(c\beta^{3/2}/\log\beta\)。

[EX20–27](WAVE.md) 用同一初值、\(100\beta\) 预热和有限波平均，把谱平滑尺度做到 **\(T=c_T\beta^{3/2}\)**。对任意固定 \(k\)，精确梯度 \(b_T\) 满足
\[
 \|(TH_1)^k b_T\|\le C_k,\quad
 \|\mathsf P(TH_1)^k b_T\|+\beta^{-1/2}\|\mathsf P\nabla(TH_1)^k b_T\|
     \le C_k e^{-c\sqrt\beta}.
\]
保留 IR79 的失配时窗与维数。该正半定谱乘子未宣称保正函数。另用径向截取恢复互斥读号。[EX28–30](WAVE.md) 把 TA2 与 TC18–21 接到同一短波平均，校正矩阵的三次负部损失降到 \(O(\beta^{-3/2})\)，指定运动的必要长度阶数不变。圆热核反查说明仅凭已有实轴界无法得到同尺度的原热核消失。没有从这些估计得到真实正失配、混合上端或物理正隙。

## 复算

项目根执行以下命令。Python 3 与 NumPy，固定种子，不联网，不写结果文件。省去末尾选项即可独立运行 Python。Lean 选项只读本机已有的 Lean 4.32 与 Mathlib 缓存，十条有限代数结论见 [Audit.lean](Audit.lean)。

`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B math_tools/handoffs/2026-12-15/physical-einstein168/check.py --lean`

[检查程序](check.py) 在 \(8^4\) 核四轴行和与真几何对照，在 \(4^4\) 小格只核流和切映射的代数。另核 240 张有理四元数面、64 种周长与 1024 份有符号扰动、144 个指数型模板、Gaussian 复变换及两模反查。有限检验不代替原格统一估计。
