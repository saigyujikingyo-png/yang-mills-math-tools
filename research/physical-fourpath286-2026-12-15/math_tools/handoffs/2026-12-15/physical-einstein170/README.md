# 第 170 轮　同一批互斥平台的多宽度真盒费用

2026-12-17，爱因斯坦路 EZ1–77。沿[共同输入](../physical-stride168/INPUT.md)的普通 S1 无界支、指定相与同史提取。标准空间 \(u(4,8,32)\) 读 \(X\)，工作圆 \(L a_{\rm lat}=16u,\ 8\mid L\)。先固定物理前缀、布局和精度再加细格，最后增长物理层。核查 [EX96–109](../physical-press169/TRIPLE.md)、[EX110–118](../physical-press169/FOUR.md) 未见推翻结论的缺口。

**原输入下可在一张表上保留 [CF3](../physical-clock160/README.md) 的全部宽度，并把所有固定上限内的盒费和 Fisher 同时多除 \(\log X\)。** 若允许小盒逐场振幅多 \(Cq/L\)，同阶降费可一致做到 \(q\asymp\beta^{1/4}\)。全宽度都多除对数还缺一项原片号检验。

任意先定 \(\omega>0\)，至少 \((1-\omega)M\) 个原号共用一张光滑、点规与全平移不变的概率表 \(w\)，正号闭支撑 \(S_j\) 互斥。令 \(\alpha_j=E_\rho w_j,\ f_j=w_j/\alpha_j,\ \xi_j=f_j\rho,\ G_j=\{A=I=j,w_j=1\}\)，其中 \(I\) 是平移多数。则
\[
 \rho(G_j)\asymp \alpha_j\asymp \rho(S_j)\asymp X^{-1},
 \quad \xi_j(G_j)\ge1-C_\omega/X,\quad
 D(\xi_j\Vert\rho)=\log X+O(1),\quad f_j\le C X .
\]
对每个 \(D\subseteq D_R(x),\,1\le R\le L/16\)，用 \(P_D\) 表示给原外场的真条件期望，\(Q_D=1-P_D\)。置 \(\ell=\log X\)，则
\[
 \beta^{-1}E|\nabla\sqrt{f_j}|^2\le \frac{C_\omega b}{XL^2\ell},\qquad
 E f_j\log(f_j/P_D f_j)+\|Q_D\sqrt{f_j}\|^2\le
        \frac{C_\omega b}X(R/L)^6\,c_R .
\]

| 可选表 | \(b\) | \(c_R\) | \(\operatorname{osc}_D w_j^p,\ p>0\) |
|---|---|---|---|
| [EZ39–40](BOX.md) 任意固定 \(q\ge1\) | 1 | \(R\le q\) 为 \(1/\ell\)，其余为 1 | \(C_{p,q}R/L\)，费用常数也可依赖 \(q\) |
| [EZ50–57](GROW.md) 二幂 \(q\le c_0\beta^{1/4}\) | 1 | 同上 | \(C_p(R+q)/L\)，常数对 \(q\) 一致 |
| [EZ66–71](VOTE.md) 十五带 | \(b_X\) | 全部为 1 | \(C_pR/L\) |
| [EZ73](VOTE.md) 十五带再重抽 | \(b_X\) | \(R\le q\) 为 \(1/\ell\)，其余为 1 | 与 EZ50 同 |

十五个等距短带只读原号，\(S_j^{\rm count}\) 为投 \(j\) 的票数，
\(b_X=X\sum_j\rho(4\le S_j^{\rm count}\le11)+X^{-5/32}=O(1)\)。
若中档率之和为 \(O(1/(X\log X))\)，第三行即给全宽度 KL 与方差多除 \(\log X\)，Fisher 多除 \((\log X)^2\)，同时保持原逐场振幅。该条件可按 EZ65 的有限真迹复算，**尚未从普通 S1 推出**。增带可使误判余项为任意预定负幂，须重测对应票档。各行内部无需按宽度换表。好列的未归一估计保留 \(M-O(\sqrt X)\) 列。

[EZ74–77](FULL.md) 用逐列不同的截断把其余原号放回同一张多带表。补号质量降到 \(O(1/X)\)，给原场后的随机号 \(Y\) 满足 \(I_\rho(Y:U)\ge\log(M+1)-C/X\)。全表总费用达到 CF2 的 \(1/X\) 阶，未假设实际错号率有同阶下界。较差列的梯度另按 \(l_j\asymp1+\log_+(1/(Xe_j))\) 逐号记账。

**证明入口。** [逐面真热桥与分级截取](BRIDGE.md)给任意宽度权重的联合估计。[四带核差与逐列去权](TABLE.md)保留共用支撑余量。[五轮真条件重抽](BOX.md)处理高作用及分块缝。[半径一致的低作用估计](LOCAL.md)从小规延续、同壁连通和水平 Bochner 得到 \(Cr^2/\beta\)。[两根判据、整跳反例与物理反查](LIMITS.md)说明单法向闭环迹的限制，保留三类物理对照、自由高斯双模和 \(\beta\) 抵消。未从辅助低费推出物理质量隙。

**离线复算。** 在本目录运行 `python3 -IB check.py`（NumPy），加 `--lean` 用本机 VerifiedCore 的只读 Mathlib 缓存核查 [21 个标量引理](Audit.lean)。[脚本](check.py)覆盖嵌套切口、热流、离散 Hodge、四元数投影、缝、条件核、闭环路径、票数与物理归一。有限复算不替代原格定理的证明，也未测 Wilson 律的中档率。
