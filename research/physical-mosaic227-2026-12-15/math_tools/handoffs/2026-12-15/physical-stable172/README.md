# 第 172 轮　诺特路的轨道三次矩和熵倾斜

2026-12-17，NV1–71。只用项目内原稿。在 [第 168 轮共同输入](../physical-stride168/INPUT.md) 下，保持四维各向同性基本 \(SU(2)\)、单位四元数弦距、正边概率 Haar、逆向读逆、每张正向面一次、基本半迹 \(\operatorname{Re}\)。四轴同长 \(L,\ 8\mid L,\ V=L^4\)，普通真圆
\[
 \rho(dU)=Z^{-1}\exp\{-\beta\sum_p(1-\operatorname{Re}U_p)\}\,dU.
\]
取原列 \(\beta\to\infty,\ \beta=O(\log L)\)。以下轨道估计实际只需 \(L/\beta^3\to\infty\)。将弱式误差吸收到面积指数时仍取原列。所有概率、熵及换元都在同一裸点。

**结果与条件。** 以 [DA 第 3–8 节、§11.3 的无源筛选核算与 DA53](../physical-audit149/README.md)、[F7–17、F38–41](../physical-force146/README.md) 和 [DF8–11、18–20](../physical-difference148/README.md) 的四开盒解析估计为上游。第 9 节的熵比较在下页重作，力差、裸区间平均、逐点比热上界均不需要。写
\[
 \mathcal K(Q;U)=
 \min_{p:Q\to SU(2)}
     \sum_{xy\in E_+(Q)}\beta^{3/2}|1-p_x U_{xy}p_y^{-1}|^3 ,
 \qquad \mathcal K(U)=\mathcal K(\mathbb T_L^4;U).
 \tag{NV1}
\]
局部盒只计完整内边。最小值可测且点规不变。以下两种选取分别可用，\(b\) 只出现在证明和误差中。

| 选取 | \(b\) | \(B_\beta=\beta^2/b^{10}\) |
|---|---|---|
| 原筛选 | \((1+\log\beta)^4\) | \(\beta^2/(1+\log\beta)^{40}\) |
| DA §11.3 明列幂次内的四开档 | \(\beta^{1/100000}\) | \(\beta^{19999/10000}\) |

存在固定 \(c,C>0\)，对任意单份倾斜律 \(\nu\) 有
\[
 \boxed{\quad E_\nu\mathcal K(U)\le C V+C B_\beta D(\nu\Vert\rho).\quad}
 \tag{NV2}
\]
这里 \(D\) 是自然对数 KL。没有平移、点规或光滑性要求。等价地，缩小 \(c\) 后
\[
 \log E_\rho e^{c\mathcal K/B_\beta}\le C V/B_\beta,\qquad
 \rho\{\mathcal K>C V+t\}\le \exp[-c(V+t)/B_\beta]\quad(t\ge0).
 \tag{NV3}
\]
由 NV2 对归一的指数倾斜使用熵恒等式，取 \(cC<1\) 即得第一式，第二式增大阈值即可。反向用 Jensen 的熵不等式。特别地，在任意密度熵 \(D/V\le C_0/B_\beta\) 的倾斜下，三次矩的每点均值仍有固定上界。

令 \(H_{(U,U')}(g)=\sum_{xy}(1+\beta |U_{xy}-g_xU'_{xy}g_y^{-1}|^2)^{3/2}\)，正是 [BT24](../physical-bath171/AREA.md)。若两份各自最优的点规为 \(p,p'\)，用 \(g_x=p_x^{-1}p'_x\)，逐边三角给 \(\min_g H\le C(V+\mathcal K(U)+\mathcal K(U'))\)。故**只要两边缘均为原律**，任意相关方式都有
\[
 \boxed{\qquad
 \Pr\{\min_g H>C V+t\}\le e^{-c(V+t)/B_\beta}\quad(t\ge0).
 \qquad} \tag{NV4}
\]
同理任意联合倾斜律下的平均上端只付两个边缘 KL 之和。若参考是两份原积律，该和不超过联合 KL。给质量至少 \(e^{-V/B_\beta}\) 的原事件作条件化正落在这档。真更新仍起步于独立同参原场。

## 证明导航

1. [倾斜后的工作盒](TILT.md) 给 NV7–16。四开工作盒的内部合格事件上，DA37–38 的曲率与耦合两项只多付该盒的 KL。盒外横切作用在全格只付 \(O(V/\beta^2)\)。还得到一条对任意给定的互不相交小盒族的估计。
2. [四轴反射](BOARD.md) 给 NV17–23。把“小盒内部的末级标架条件成立，但该小盒自身三次矩太大”作为新棋盘事件。在整铺区内，第一步迫使开盒积分付出 \(cM/\beta^{3/2}\) 的指数。初始坏面与逐级首次失败另计。这一步处理任意位置的多点尾，保留原 \(L\) 的真分母。
3. [坏盒内逐级缩小标架](PATCH.md) 给 NV24–30。只在坏的父盒中继续细分。合格子盒按图内或轴规的费用停止，坏子盒继续保留自身的轨道最小值。尺度比选成足够大的绝对常数，递推后每个坏盒的首层费用至多 \(C\beta^2\)，各层按几何级数可加。由占用数的联合指数矩得到 NV2。
4. [传回原核及反查](AUDIT.md) 给 NV31–33。在 [BT23–37](../physical-bath171/AREA.md)、[RT83–95](../physical-return171/SMOOTH.md) 的其余输入下，对交换头两份取负的任意有界有限列 \(v\)，仍取原 (29) 或 RT1 的偶数份重配，
\[
 \langle v,T_n^m v\rangle
 \le C\|v\|_\infty^2\left(e^{-cL^3}+e^{C L^3}/m\right),\qquad m\ge1 .
 \tag{NV5}
\]
这一步使用 \(V/B_\beta\gg L^3\)。对普通 S1 无界支、同一原号、\(p_j\asymp M_{\rm lab}^{-1}\)，因此有
\[
 \sup_{m\ge e^{C'L^3}}
   \big(\Gamma_m+\langle Jh,T^m Jh\rangle\big)
                          \le C e^{-cL^3}. \tag{NV6}
\]
这仍是辅助核的弱式。没有给每一个总作用壳建立谱隙，没有排除第 169–171 轮的极慢支，也没有证明物理质量隙。

## 四次矩与分层交换

[选网和符号](WALL.md) NV34–38 给有界归一与高斯截小。另一路从 [临界四次矩](FOUR.md) NV39–46 出发，单份有
\[
 \Pr_\rho\left\{\min_h\sum_e(1+\beta|(h\cdot U)_e-1|^2)^2
              > C(1+\log\beta)^{160001}V\right\}\le e^{-cV/\beta^4}.
\]
此式只用 NV18–23 中的首面与首次失败，不用 NV2、NV17 或 DA 第 9 节。接 [固定一层](WEDGE.md) NV47–54 可先得 \(L^3\beta^{-1/16}\) 乘固定对数幂的辅助交换费用。再用 [只在未接受盒中分割](TREE.md) NV55–62 和 [树上反向积分](BRANCH.md) NV63–71，条件于 ES、RT 其余路径与原核输入，有
\[
 D_\dagger=L^3\beta^{-1/4}\exp[O((1+\log(1+\log\beta))^2)],\qquad
 \sup_{n\ {\rm 偶},\ m\ge e^{C'D_\dagger}}
 (\Gamma_m^{(n)}+\langle Jh,T_n^m Jh\rangle)\le C e^{-cD_\dagger},
 \quad m_A\le\lceil e^{C'D_\dagger}\rceil .
\]
这是同一普通 S1 原号晚时刻的条件推论。独立复核主控稿 LY1–16 见 [反查页](AUDIT.md)。四次矩路径与三次熵路径只共享棋盘筛选等上游工具。

## 复算

从项目根运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-stable172/check.py --lean
~~~

[离线脚本](check.py) 用固定种子、标准库和 NumPy，带参数时调用 Lean 4.32.0 与已有只读 Mathlib 缓存。[Lean 补件](Audit.lean) 只核有限代数。检查范围及未形式化部分见 [反查页](AUDIT.md)。
