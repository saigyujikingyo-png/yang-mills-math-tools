# 第 296 轮　真实长圆三片与有限码热迹判据

**先读 [CM9–11](math_tools/handoffs/2026-12-15/physical-cylinder296/Middle.md)、[CT5–7](math_tools/handoffs/2026-12-15/physical-cylinder296/Doubling.md) 与 [匹配外推](math_tools/handoffs/2026-12-15/physical-cylinder296/Matched.md)。** 在同一只有限空间盒上，取一只短圆的对径两片和另一只长圆的单片，构成独立参考。只用长圆自身的连续三片，可从下方读出短圆的对数热迹。在反设的上升主峰上，二者首阶相同。得到了一个可单独反驳该分支的有限码 KL 目标。未得到真四维低温上端。

## 1　两项可以在原格独立使用的检验

所有时间为实际整步。转移 \(U_v\) 为普通 Gauss 转移幂，按本空间首根归一，\(K(v)=\operatorname{Tr}U_v\)。短圆周长 \(4t\)，长圆周长 \(T>2t\)。定义
\[
 P=\operatorname{Law}_T(X_0,X_t,X_{2t}),\qquad
 Q=\operatorname{Law}_{4t}(X_0,X_{2t})\otimes\operatorname{Law}_T(X_t).
\]
对右端的两个样本独立抽，按片名对齐。各片读完整正向空间边，所有未读场按各自的原律积分。保留真实时间键的权。令 \(g(v)\) 如 [CT1](math_tools/handoffs/2026-12-15/physical-cylinder296/Doubling.md)。则
\[
 \begin{split}
 \operatorname{Aff}(P,Q)&\le K(4t)^{-1/2},\\
 D(P\|Q)&=\log K(4t)+2[g(t)-g(2t)]+g(T-2t)\ge\log K(4t).
 \end{split}
\]
上端用于热迹，下端用于实际 KL。将 \(P\) 的两端任意改成 \(\alpha\)，给两端后的桥保留真实普通条件核 \(B\)，则
\[
 \log K(4t)\le D(\alpha\|Q_{\rm ends})+I_{\alpha B}({\rm ends}:{\rm middle}).
\]
这一行需要另付端点提议成本。可比较 [两片三律](math_tools/handoffs/2026-12-15/physical-cylinder296/Price.md)，其中同时出现两笔 KL，单取一笔未给同样的下端。

在基本表示 \(SU(2)\) 的普通 Wilson 格固定每边有限码，弦径 \(\le d\)，记三片全码为 \(C\)，每片有 \(V\) 个格点。偶空间周期下
\[
 \boxed{\quad \log K(4t)\ \le\ D(P_C\|Q_C)+45\,\beta(9V)d^2.\quad}
\]
一般周期至少四取 65。见 [Matched (1)–(5)](math_tools/handoffs/2026-12-15/physical-cylinder296/Matched.md)，有有限码版的指数下尾。用 [Codes](math_tools/handoffs/2026-12-15/physical-cylinder296/Codes.md) 的八张球面图可取 \(8b^3\) 种码，\(d\le2\sqrt3/b\)。未把标号边数缩到固定物理网格。另给适用于不同圆积布局的 [CC1](math_tools/handoffs/2026-12-15/physical-cylinder296/Codes.md)，只要求共同的局部作用几何。

## 2　定点、整批与峰列

[输入及量词](math_tools/handoffs/2026-12-15/physical-cylinder296/INPUT.md) 固定普通 S1 全尾下的相容形状与选峰。用所选**另一只**空间立方的边长为单位。\(X=K(1)^2/K(2), L=\log X,\ c=\log(K(1)/K(2))\to0,\ T\sim mL,\ m\to\infty\)。长圆取峰圆，固定 \(t=1/4\)。在真实长圆三片上有
\[
 \log K(1)=L-c,\qquad
 E_P|\log(dP/dQ)-L|=O(1+cL).
\]
[CT5–7](math_tools/handoffs/2026-12-15/physical-cylinder296/Doubling.md) 只用短核的平方差与三处更短热迹的有界误差。跨一列二倍时距时 [CT3–4](math_tools/handoffs/2026-12-15/physical-cylinder296/Doubling.md) 只需最短一端的热迹上端。两者都无需把颜色沿整圆复原。

令 \(b=\lceil C_0\sqrt{\beta\,9V/L}\rceil\)。在偶周期上，若能在全部候选中按原限序证
\[
 \limsup\frac{D(P_C\|Q_C)}{L}<1-\frac{540}{C_0^2},\qquad C_0>\sqrt{540},
\]
即与选峰矛盾。若 \(C_0\to\infty\)，码版分数除 \(L\) 也在 \(L^1\) 趋一。门槛只用一次给定的真实全码分布，不能用同几何有限训练集的经验熵代付。对 \(Q\) 的中片另选独立码律时可改用 Matched (5) 的下尾。

[CD1–7](math_tools/handoffs/2026-12-15/physical-cylinder296/Drift.md) 和 [CM6–10](math_tools/handoffs/2026-12-15/physical-cylinder296/Middle.md) 把相应判据换成连续揭示的预测平方。三片先读两端，再读中片时，每段只须两套后验均值。真实长圆下 \(\frac12\sum\int|m_P-m_Q|^2\) 除 \(L\) 趋一于 \(L^1\)。若全部三片任意重排，仍有此结论，但跨段后验要重算。这是观测精度积分，不能当作物理时间。

## 3　两种不同的空间定位

* [CP5–11](math_tools/handoffs/2026-12-15/physical-cylinder296/Price.md) 用峰圆两片、短圆两片、两份独立峰圆片。共同平移，固定偏移的一对小盒，\(M^3\) 个位置。一个真实圆上作 \(J\) 次测量，每次只用一种前缀顺序，轮换后均值为 \(L/M^3+o(L)\)。不含标签。独立的 [Bills](math_tools/handoffs/2026-12-15/physical-cylinder296/Bills.md) 给出各步条件亲和、重算接受率及误用真前缀对数的反例。
* [SC1–7](math_tools/handoffs/2026-12-15/physical-cylinder296/Three.md) 只用峰圆三片，近两片分开 \(ga\)，第三片在第一片的对径。给条带外及已读盒，分别平移两边条带内的 \(M^2\) 只小盒。一次重抽作交乘，定点对的均值为 \(e^{-cag}\mathcal H/(2M^4)+o(L)\)，\(\mathcal H\) 是保留色的真端权截熵。它可以很小。短时间内 \(Jca\to0\) 的重复可以读回当次的截断分数。见 [独立审计](math_tools/handoffs/2026-12-15/physical-cylinder296/Independent.md) 的单次不集中例。两种定位的条件、归一和目标量各异。
* [短柱](math_tools/handoffs/2026-12-15/physical-cylinder296/Cylinder.md)、[驻留段](math_tools/handoffs/2026-12-15/physical-cylinder296/Marks.md)、[时距差](math_tools/handoffs/2026-12-15/physical-cylinder296/Delay.md) 分开计算给单侧或双侧外端后的损失。[交叉墙](math_tools/handoffs/2026-12-15/physical-cylinder296/Grid.md)、[平移平均](math_tools/handoffs/2026-12-15/physical-cylinder296/Traverse.md)、[局部试验](math_tools/handoffs/2026-12-15/physical-cylinder296/Local.md) 与 [单柱](math_tools/handoffs/2026-12-15/physical-cylinder296/Column.md) 说明只读局部窗口还要保留哪些侧壁。整圈泄漏的实际逆向界仍缺。

复算、独立对照、三类物理反查及适用边界见 [INPUT](math_tools/handoffs/2026-12-15/physical-cylinder296/INPUT.md)。没有给出原四维统一质量隙。
