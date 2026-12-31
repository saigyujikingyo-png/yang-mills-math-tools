# 只在未接受的盒内继续加壁

NV55–62。沿 [NV39–46](FOUR.md)、[NV47](WEDGE.md) 及 [ES1–16](../physical-spin172/FRAME.md) 的四块约定。新增变量都在证明内归一。相邻父盒可以选不同子网，不要求墙外一致。所有边均按同一商格一次归属，两处两份合为一组。先给正向概率与计数，反向积分在 [NV63–71](BRANCH.md)。

## 1　层数和尺度

写 \(\Lambda=1+\log\beta\)，\(K=\Lambda^{160001}\)，
\[
 d=\lceil\beta^{1/4}\rceil,\qquad
 t_i=\sqrt\beta\,\Lambda^{-3^i},\qquad
 J=\min\{i:t_i<16\},\quad
 R_i=\lceil t_i\rceil\ (0\le i<J),\quad R_J=1.
 \tag{NV55}
\]
只考虑充分晚，\(J\ge1,\ J=O(1+\log\Lambda)\)。对 \(i+1<J\)，\(R_i/R_{i+1}\ge\Lambda^2/2\)。关键预算为
\[
 \frac{\sqrt\beta}{R_0}\le\Lambda,\qquad
 R_i^4\left(\frac{d^2}{R_{i+1}}\right)^{4/3}\le C\beta^2
                       \quad (0\le i<J).
 \tag{NV56}
\]
代 \(t_i\) 而不取整，后式两边的 \(\Lambda\) 幂正好相消。最后一次用 \(t_J<16\) 只多固定倍。以下 \(\mathfrak M=\exp[C_0(1+\log\Lambda)^2]\)，\(C_0\) 预先取得充分大，足以容纳 \(K(C\Lambda)^{J+C}\) 及固定次的 \(\Lambda,J\)。\(\mathfrak M=\beta^{o(1)}\)。

第零层用宽在 \([R_0,2R_0]\) 的 ES1 顶网和 NV35、42 的选择。各层 \(i<J\) 的当前闭盒 \(C\) 宽在 \([R_i,2R_i]\)，壁是其整个边界。一盒的两处两份共用以下所有离散选择。令
\[
 F_E(X,g)=\sum_{e\in E}(1+\beta|(g\cdot X)_e-1|^2)^2,\qquad
 T_C=F_{E(C)}(X,h)+
       R_i\big[F_{E(\partial C)}(X,h)+F_{E(\partial C)}(X,g)\big].
 \tag{NV57}
\]
\(X\) 仍表两份原场，\(h\) 是本层辅助试验，\(g\) 是已选的实际规。求和含四块。\(E(\partial C)\) 为闭盒内两端在边界的边，\(D(C)=E(C)\setminus E(\partial C)\)。\(T_C\) 略大于 NV42，额外常数由格点数吸收。用 NV39、42 得除 \(e^{-cV/\beta^4}\) 外，\(\sum_{i=0\text{ 层}}T_C\le CKV\)。若仅给 \(M\ge1\) 及 [ES71](../physical-spin172/TAIL.md) 的 \(\eta_\beta(M)\)，则可将 \(K\) 换为 \(M\)，例外改为 \(2\eta_\beta(M)+C e^{-cV/R_0}\)。

## 2　先试小域，失败才挑子网

给定 \(X\) 和本盒实际壁规。严格内点未知，先用 [NV47](WEDGE.md) 前的四范 ES8 第一分支 \(q_C^1\)，取 \(\varepsilon=\Lambda^{-2}\)。令
\(b_C=1-\int q_C^1\,dg_{I(C)}\)，其中 \(I(C)\) 为严格内点。选第一分支即在本盒停止，取该项未归一密度。余下质量乘 \(b_C\)，按以下概率继续。这与先读独立高斯再按截断接受等价。没有对 \(b_C\) 作除法。记 \(a_C=\min(\beta^2\|\partial\Delta^{-1}u_C\|_4^4,\beta^2\varepsilon^4)\)，未接受记 \(C\in\mathcal F_i\)。按 NV47，
\[
 \begin{aligned}
 \#\mathcal F_i\,\beta^2\varepsilon^4
      &\le C\sum_{\text{当前层}}(T_C+a_C),\\
 \sum_{\text{本层接受}}F_{E(C)}(X,g)
      &\le C\sum_{\text{当前层}}(T_C+a_C),\qquad
 \Pr\{\textstyle\sum_{\text{当前层}} a_C>C'V\mid\text{到本层}\}
                  \le e^{-c V/\beta^2}.
 \end{aligned}\tag{NV58}
\]
末式由 NV46，给此前历史后所有读数独立，同层严格内点互不相交，\(\sum R_i^4\le CV\)。

未接受的盒先取一份试验 \(z\)，在本盒边界等于 \(g\)，内部密度为
\[
     \kappa_C(X,g_{\partial C};z)=
       e^{-F_{D(C)}(X,z)}\Big/\int e^{-F_{D(C)}(X,k)}\,dk_{I(C)},
       \qquad k_{\partial C}=g_{\partial C}. \tag{NV59}
\]
若 \(i=J-1\)，令 \(g_I=z_I\)，本盒称底层未接受盒，停止。否则 \(s=R_{i+1}\)。在父盒每轴选起段宽 \(s,\ldots,2s-1\)，此后每段宽 \(s\)，最后不足 \(s\) 的并入前段。各轴选择独立作笛卡尔积，记选法 \(\alpha\)。新壁点 \(W_\alpha^+\) 是原严格内点中的分点超平面并。新壁边 \(E_\alpha^+\) 是 \(D(C)\) 中两端在新旧壁点并的边。每条 \(D(C)\) 边至少有一个严格内端点，均匀选法下入新壁的概率至多 \(4/s\)。故至少半数选法满足 \(s F_{E_\alpha^+}(X,z)\le8 F_{D(C)}(X,z)\)。

用该比值处在八以内为一、十六以上为零的光滑截断，除以所有选法的均值，得相对均匀律密度，至多二。再按 NV59 积分去掉 \(z\)，得 \(\pi_{C,\alpha}(X,g_{\partial C})\)，仍至多二且平均一。取到网后，只在 \(W_\alpha^+\) 上重抽实际规，以 \(E_\alpha^+\) 的四次费用取 Gibbs 密度，固定原壁。这样给各子盒的实际边界。试验 \(z\) 可保留给所有儿子作 \(h\)，但下一步的真实选择**只**读原场和子盒实际边界。因此在联合律上每处 \(\pi_{C,\alpha}\) 都可以先消去试验。每个节点上述选择精确归一，向上归纳得整片内点及离散树对固定根壁的总质量为一。

边的所有者从顶层开始递归决定。每遇到一条闭盒边由多个子盒共有，依预定几何次序取第一个。这样每条边分给一只最终停止的盒，凡是其非壁边只能归给它。壁点在整树上只取一次实际规，亦即初次出现为壁时取。相邻父盒的旧公共壁规保持不变。

## 3　任意壁值下的试验上端

在任意 \(T_C\) 下均有
\[
 \inf_{z_I}F_{D(C)}(X,z)\le C\big(R_i^4+\Lambda T_C\big),\qquad
 \log E_{\kappa_C} e^{F_{D(C)}(X,z)/2}
          \le C\Lambda(R_i^4+T_C).
 \tag{NV60}
\]
给出避开小振幅假设的证明。把相对边界规 \(g h^{-1}\) 先沿 NV43 的半径插值延拓为实四元数 \(u\)，暂不归一。投影重数与三维振幅估计在大振幅下仍成立，故
\(\sum|\partial u|^4\le C R_i\sum_\partial|\partial(g h^{-1})|^4\)，且 \(|u|\le1\)。从实四维半径 \(1/2\) 球内均匀取 \(a\)。把 \(u\) 沿从 \(a\) 穿 \(u\) 的射线投到单位球面，边界原值固定。以单位方向 \(n\) 参数化，交点
\(a+n(\sqrt{1-|a|^2+(a\cdot n)^2}-a\cdot n)\)
对 \(n\) 一致 Lipschitz。相邻点的投影弦距至多 \(C\min(1,|u-v|/|u-a|)\)。在 \(|u-a|\le\beta^{-1}\) 用有界弦距，其余积分负四阶矩，均值四次至多 \(C(\beta^{-4}+\Lambda|u-v|^4)\)。所有点同时避开 \(a\) 几乎必然。取不超过期望的实现，与试验 \(h\) 相乘，证明第一式。也可用 [ES79](../physical-spin172/GIBBS.md) 的分层径向延拓。

在极小值点各内点取 \(c\beta^{-2}\) 小球，因每点的对数导数至多 \(C\beta^2\)，分母至少 \(e^{-\inf F-C R_i^4\Lambda}\)。留半指数后的分子至多一，得第二式。新壁 Gibbs 同理，给试验在新壁上的值后，其费用的半指数矩对数至多 \(F_{E_\alpha^+}(X,z)+C\Lambda R_i^4/s\)，因为新壁点数至多 \(C R_i^4/s\)。无需新壁图连通。

在给定上层及本层得到的未接受盒后，各盒可独立取 NV59。记 \(U_i=\sum_{\text{当前层}}T_C\)。由 NV60 及 Markov，除 \(e^{-cV}\) 外，试验 \(F_{D(C)}\) 之和至多 \(C\Lambda(V+U_i)\)。若继续分割，已选的 \(s F_{E_\alpha^+}(X,z)\) 至多试验费用的十六倍。新壁半指数矩给实际 \(s F_{E_\alpha^+}(X,g)\) 的和同样至多 \(C\Lambda(V+U_i)\)，例外至多 \(e^{-c V/s}\)。子盒内边与壁边按格点至多重复固定次。子盒试验就是 \(z\)，在旧壁上与实际 \(g\) 相同，\(s\le R_i\)，故
\[
                       U_{i+1}\le C\Lambda(V+U_i). \tag{NV61}
\]
此步只按一层积分，不要求给定此前成败时原场仍有 Wilson 条件律。

## 4　输出所需的真实内点标签

最后的底层未接受盒给每组归属边另取光滑二值标签。若四条规变边的弦距平方和不超过 \(\tau^2\)，总是取旋转，达到 \(4\tau^2\) 总是取硬交换，中间光滑独立选取。固定 \(\tau>0\) 充分小，使旋转时仍在 [ES21](../physical-spin172/SPIN.md) 的共同小角图中。所有接受盒的归属边总是旋转。用 \(\mathcal H\) 表硬标签边组，\(W^\dagger\) 表顶壁、全部新壁及底层未接受盒的全部严格内点之并。由 NV58–61 和有界重叠，增大 \(C_0\) 后，除 \(e^{-cV/\beta^4}\) 外，
\[
 \begin{aligned}
 \sum_{e\ \mathrm{全格}}(1+\beta v_e^2)^2+
       \beta^2\Big(|\mathcal H|+\sum_{i<J}\#\mathcal F_i\Big)
      &\le \mathfrak M V,\qquad v_e=|(g\cdot X)_e-1|.
 \end{aligned}\tag{NV62}
\]
确实每组硬标签至少付 \(c_\tau\beta^2\)。底层未接受盒的内部费用由 NV60，边界费用由 NV57；接受盒用 NV58。中间累计 \(\varepsilon^{-4}\) 只用于各级失败数，不用于 NV61。全过程没有为所有潜在的内点选择取并。按 ES71 参数版，NV62 的例外是 \(2\eta_\beta(M)+C e^{-cV/\beta^2}\)，\(\mathfrak M\) 足以容纳预定固定次对数的 \(M\)。后段只对可从实际规、几何及标签读取的费用作光滑截断。
