# 第 173 轮　保壁校正与固定双份的时空对偶检验

2026-12-17。[共同几何和 (29)](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md) 不变。四维各向同性基本表示 \(SU(2)\)，正边概率 Haar，单位三球，每个正向面计一次，\(8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)。没有新生产链。

## 1　辅助时间的上端

对两份原场 \(T_2=K_{\diamond,C}\) 或每轮均匀随机重配的任意偶数份 [RT1](math_tools/handoffs/2026-12-15/physical-return171/MATCH.md) 真实核 \(T_n\)，每对用预定整色或各对独立抽色。每对同名边分别保持六钉作用之和。令 \(v\) 为任意有界有限列，交换前两份取负。沿与[上轮](math_tools/handoffs/2026-12-15/physical-layer172/README.md)相同的 [NV39](math_tools/handoffs/2026-12-15/physical-stable172/FOUR.md) 轨道四矩及所列 DA、F、DF 输入，这一轮得到
\[
 \boxed{\quad
 D_\beta=L^3\frac{(1+\log\beta)^{120062}}{\sqrt\beta},\qquad
 \langle v,T_n^m v\rangle
 \le C(e^{-cV/\beta^4}+m^{-\zeta})\|v\|_\infty^2,\qquad m\ge e^{C'D_\beta}.
 \quad}
\]
\(\zeta>0\)，常数不随列数和副本数变。两份独立辅助扩散同样成立。这个很大的对数幂只是充分大的 \(\beta\) 上界。原来的 \(L^3\beta^{-1/4+o(1)}\) 现降至 \(L^3\beta^{-1/2+o(1)}\)。保留 \(\|\cdot\|_\infty\) 和稀壳例外。[D1](math_tools/handoffs/2026-12-15/physical-dirac168/README.md) 的全扇区无一致谱隙障碍仍成立。

* [诺特 ND1–63](math_tools/handoffs/2026-12-15/physical-nodal173/README.md) 对有固定壁的盒做校正。以实际面序产生的二阶叉积校正边对数，打消体内三阶项，调和壁通量按到壁的层距计费。体内每格余项从三次的 \(\beta^{-1/2}\) 档降到四次的 \(\beta^{-1}\) 档后，初层可取格宽 \(\sqrt\beta\)。
* [EX 爱因斯坦 XF1–84](math_tools/handoffs/2026-12-15/physical-fold173/README.md) 另一证用整面曲率隐式校正、三维壁规和逐层支架。两路都保留反向变换中的同一原场及补偿。
* 主控 [OR1–12](math_tools/handoffs/2026-12-15/physical-orbit173/ANCHOR.md) 与 [OR13–24](math_tools/handoffs/2026-12-15/physical-orbit173/COUNT.md) 在细分时只钉相对规的稀疏参照点，按父盒积分临时值。近壁薄层把递推主系数压到 \(1+O(1/(1+\log\beta))\)。故任给 OR2 之 \(M,\eta\)，可把上式的 \(D_\beta\) 换为 \(M^{3/4}(1+\log\beta)^{185}L^3/\sqrt\beta\)，例外换为 \(C(\sqrt\eta+e^{-cV/\beta^2})\)。[独核变体](math_tools/handoffs/2026-12-15/physical-fold173/ANCHOR-AUDIT.md) 单列重复边的旧壁费用，固定幂可取 61。代 \(M=C(1+\log\beta)^{160001}\) 即上面的展示式。

沿[原历史](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)与[普通 S1 无界支](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)取 \(u=2^j u_0,\ X=K_j(1)^2/K_j(2)\to\infty,\ X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，空间 \(u(4,8,32)\)。工作圆为四边 \(La_{\rm lat}=16u\)。先固定有限物理前缀、形状与精度，在充分晚参考外盒内取充分细相容格，随后扩盒，最后增长物理层。完整 Gauss 迹、指定支撑相、共同体积减法与标记保留。[CF1](math_tools/handoffs/2026-12-15/physical-clock160/README.md) 的 \(h=e_A\) 取自相距 \(L/4\) 的两片，\(m_A\) 是 \(\langle h,(1-e^{-mH_0})h\rangle\ge1/4\) 的首个整数。由 [EX96](math_tools/handoffs/2026-12-15/physical-press169/TRIPLE.md) 与 OR24，后者只需 \(\eta=o(1)\)，
\[
             cXL^2\log X\le m_A\le \exp(CD_\beta).
\]
这是对[极慢支](math_tools/handoffs/2026-12-15/physical-quarter169/SLOW.md)的进一步限制。与 \(m_A\) 同时长的两份原核仍须单独估计。

## 2　固定双份可以只看单份流线

[狄拉克 ZR1–96](math_tools/handoffs/2026-12-15/physical-zero173/README.md) 与[主控 OR25–42](math_tools/handoffs/2026-12-15/physical-orbit173/DUAL.md) 都只以单份测量来下控 \(1-\Gamma_{m_A}\)。后者仍按反对称表，原序留存扣掉换序。对每个原号抽独立公平实符号。由真单份扩散的预解式构造一条确定性流线，逐 \(4^4\) 胞读作用的有向导数。

* [ZR53–69](math_tools/handoffs/2026-12-15/physical-zero173/LIFT.md) 在伙伴上先放零和位移，给单份作短时平滑，再补各自原作用。ZR68 的两个平滑项必须同号差分并在同一个储备参数处代入。[ZR70–76](math_tools/handoffs/2026-12-15/physical-zero173/FREQUENCY.md) 只要求一部分有信号的线通过检验，允许沿线改变试验时间函数。原单份扩散的随机路径未作带内限制。
* [ZR85–96](math_tools/handoffs/2026-12-15/physical-zero173/LOW.md) 的有限频表按新时间取正弦系数。OR28 用原时间和按输入量自选的分段，给暂存峰值与空间流平方的二阶锥对偶。若 \(1-\Gamma_{m_A}\to0\)，对**每个固定** \(\epsilon>0\)，星号律下 \({\cal R}_\epsilon\) 必须依概率发散。OR41–42 只要同一权表下各低动量的三对角逆。OR36–40 表明时间系数逐个取绝对值可以把有界信号误报为发散。
* 下一步只须在一批星号质量有正下端的线上构造 OR31 的有界解，即可得真实两份、真实首次时长的固定正损失。原 Wilson 律上这个输入未得。该损失本身也还不是物理反向。

## 3　边界与复算

1. 紧致 \(U(1)\) 的单边角纤维一般为两点，缺 ZR26–28 的两个单位混合奇异值，OR9 的 \(S^3\) 径向投射也不能换为圆上的同阶界。自由 Maxwell 与三色 Maxwell 可通过二次旋转，不能从辅助时间直接断言有隙。自由纵模 \(2\pi/x\) 在方盒 \(x=Y_{\rm phys}\) 给 \(Y_{\rm phys}E=2\pi\)，固定横宽再延 \(x\to\infty\) 则为零。
2. 加入伴随物质或热超对称物质会改写得分、单边条件律及 (29) 的作用守恒。未用两圈近似判断等边两味伴随 Banks–Zaks，也未排除四维共形窗口。
3. 这里四边同比增长，固定 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界图不满足这个限序。没有从小格观测推出离开临界的统一估计。
4. [物理反查](math_tools/handoffs/2026-12-15/physical-fold173/AUDIT.md) 与[双模反查](math_tools/handoffs/2026-12-15/physical-zero173/README.md)保留实正弦、余弦平方和为常数的检验。裸格伪质量 \(O(\beta^{-1})\)、低阶试词失配和晚时率均不能替代 \(Ye_*\ge32,\ X_jJ_j=O(1)\) 或 \(b_j\to0\)。未排除全部零动量近零堆积，未证明物理质量隙。

四个目录均可在各自目录执行如下命令。无 Lean 缓存时略去参数，仍执行全部有限表及代数复算。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[主控检查](math_tools/handoffs/2026-12-15/physical-orbit173/check.py) 涵盖锚点、有限非交换群的规和帽逆积分、576 个非均匀网格上的原对偶系统及 7 档脉冲。各 [Lean 文件](math_tools/handoffs/2026-12-15/physical-orbit173/Audit.lean) 只核有限代数，连续核估计、上游条件与物理对应依正文检验。
