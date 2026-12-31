# 第 329 轮　把一段纵向能量间隔传到所有更长空间

2026-12-31。沿普通 S1 的四维各向同性基本表示 \(SU(2)\) Wilson 同一历史及 [#327](math_tools/handoffs/2026-12-15/physical-secondlog327/README.md) 的前提。取两根旁观边为一，\(b=P_{\rm unit}(\infty,\infty,1,1)\)，\(A(s)\) 为长空间 \((s,1,1)\) 的首指数，\(B(s)=A(s)-bs\)。固定 \(b\ge b_0>0\)，起点 \(u\) 在固定正紧段，\(RB(u)\le C_0\)，\(R\) 足够大。保留完整 Gauss 迹、真实时间键及平移、整数重数和同一体积减法。每批相容有限布局先在原外盒内加细，再按同一提取扩盒，取得同层实表后才变长度和升层。

## 主结论

[Pressure (1)–(4)](math_tools/handoffs/2026-12-15/physical-propagate329/Pressure.md) 给出与层和长度无关的常数 \(K,C_*\)。令
\[
              L=(\log R+\tfrac12\log\log R-C_*)/u .
\]
对**每一个** \(S\ge R\)，普通及双横缝空间第 \(K+1\) 份以后的根（含第 \(K+1\) 份）和全部非平凡平移角色的真归首能量都至少为 \(L\)。同一层有共同的非负斜率 \(\beta_i\)，使前 \(K\) 份偏差 \(bS-\nu_i(S)\) 截到 \(L\) 后，与同样截断的 \(S\beta_i\) 相差 \(O(e^{-cS})\)。此外
\[
             R B(y)\le C e^{-(y-u)L/K}\qquad(y\ge u).
\]
一次半周换基只用已知段内的有序谱。有限指数和外推到新长边，以平方多项式检验未知表的整数重数。非平凡角色如果跌入窗口，必在同一个普通谱序号上重复穿过两道阈值。由此每次翻倍只付 \(O(L/\sqrt S)\) 可求和损失。审计及起效长度见 [Review](math_tools/handoffs/2026-12-15/physical-propagate329/Review.md)。

## 固定层上的第二簇

[条目 (27)](math_tools/handoffs/2026-12-15/physical-propagate329/Rigidity.md) 与 [Mass (34)–(41)](math_tools/handoffs/2026-12-15/physical-propagate329/Mass.md) 在一张固定表上给二择一。记 \(J\) 为零斜率份数。若同层有 \(S_j\to\infty\) 使 \(-\log B(S_j)/S_j\to\infty\)，则普通表的前 \(J\) 份在长端精确等于 \(bS\)，全正轴可接续，下一份至少线性远离。否则 \(B>0\)，存在固定 \(M\ge L\)。[Real (A)–(C)](math_tools/handoffs/2026-12-15/physical-propagate329/Real.md) 用实热迹与正多项式给
\[
 bS-\nu_{J+1}(S)=M+O((\log S/S)^2),\qquad
 c e^{-MS}/\sqrt{S\log S}\le B(S)\le C e^{-MS/2}.
\]
在每一指定生成元、模数 \(q\le S/(C_0'\log S)\) 的**每个**纵余类都有首簇外根，偏差至多 \(M+C(q\log S/S)^2\)。此段的常数和起效长度可随表变化。不同层各自的有限起始段不能触发同层超指数判别。[Amplify](math_tools/handoffs/2026-12-15/physical-propagate329/Amplify.md) 有正压强且满足部分普通热表条件，未给同史 Wilson 或完整的联合缝。

## 三项对照及复算

未排除全零平台堆积或证明指定相质量间隙。紧致 \(U(1)\) 与三色 Maxwell 的平坦角、通量和起步间隔须另查。方盒 \(x=Y\) 给 \(Y(2\pi/x)=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 得零。Banks–Zaks 或热边界 \(\mathcal N=4\) 共形例若在同比形状下有界便缺无界支，本轮没有给群特异的压强输入。三维 Ising 临界处固定 \(Z_c=1/T_c\)，四轴同比与留一轴再放大其余轴不可互用。

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B check.py --lean`。三个标准库脚本检查换基、多项式插值、实迹比较和模型。Lean 4.32 只复核 [30 条标量式](math_tools/handoffs/2026-12-15/physical-propagate329/Audit.lean)，没有形式化所有极限与物理前提。无新增生产链。本轮沿用 12 月 31 日外部筛选，无新增外部定理前提。
