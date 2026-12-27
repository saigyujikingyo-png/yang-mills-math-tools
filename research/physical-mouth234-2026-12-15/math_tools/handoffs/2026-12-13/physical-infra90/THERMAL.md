# 真实 Wilson 的整条位移族和一侧指数界

沿用 [OFFSET](OFFSET.md)。结论以第 83–89 轮的纸面输入为前提，[原矩形](../../2026-12-12/physical-axis84/RECTANGLE.md)、[普通热压](../../2026-12-12/physical-thermal85/PRESSURE.md) 和 [固定盒之极限](../physical-real89/WINDOW.md) 均在此列。\(R_p\) 是十月原盒。每个辅助矩形与其无限体积常数用同一个 \(B^0_{N,p}+h\)、同一格距 \(1/d_N\)，同一概率 Haar 和 Gauss 投影。

记 \(P_h({\bf l})\) 为减去无限体积密度后的物理压强极限，简记
\(p_h(t)=P_h(t,\infty,\infty,\infty)\)，\(e_h(t)=tp_h(t)\)。
对任何 \(h\in\mathbb R\) 有下列结论。

* 普通矩形的相对压强、真空归一热迹、有重数热谱有同一历史内的联合 \(p,N\to\infty\) 极限。\(h\) 在实紧集上可与形状同时趋于极限。对压强允许边长无穷，对热谱取固定正有限空间和正有限热时。这里的谱收敛是归一热权按非增序列在 \(\ell^1\) 内收敛，零尾按需要补足。对保持正权的编号可取对数。
* 对所有 \(t\ge s>0\)，\(t^2p_h(t)\le s^2p_h(s)\)。设 \(A\to+\infty\)。仅用原时钟的既有准入，有
  \[
  \begin{split}
   \limsup_{A\to\infty} A^{-1}
     \log(1+\sup_{t\ge1}t^2p_{-A}(t))&\le 4/c_G,\\
   \limsup_{A\to\infty} A^{-1}
     \log(1+\sup_{t\ge1}t^2p_{+A}(t))&\le 2/c_G.                \tag{T1}
  \end{split}
  \]
  [重新计价](REBASE.md) 另行处理正方向，可将第二个上端降到零。负向仍只给前式。
* 上述估计允许先取 \(p,N\) 极限，随后 \(A\) 任意大。对 \(N\) 尚不足以支撑 \(A\) 的格，未作统一断言。

## 1　固定原盒与换原盒

取 \(|h|\le A\) 和 [OFFSET §1](OFFSET.md) 的 \(m_0\)。对足够细格，在 \(i\ge m_0\) 的每层有精确推前、活动上端、\(b_i/2\le\beta_i^h\le2b_i\) 及原时钟。第 83 轮的 [CELLS §1–3](../../2026-12-12/physical-rg83/CELLS.md) 只用该段。下端 \(b_i/2\) 足以保留 (P14) 的四分之一，(P15) 的反射仍在顶层。第 84 轮 [UV §1,3](../../2026-12-12/physical-axis84/UV.md) 将取整所用 \(v\) 的固定下端提高到 \(m_0\) 即可，其停止层更高，全部修补和熵计算都在有效段。因只取 \(N\to\infty\)，可直接取 \(N\) 越过固定形状所需的停止层。这样 (Q1) 和 [PLANES (P2)–(P7)](../physical-real89/PLANES.md) 对此紧集成立。正实周期的压强、谱和迹按 [WINDOW](../physical-real89/WINDOW.md) 推出，起点的有限层全变差收敛由 [OFFSET §3](OFFSET.md) 给出。跨轴时仅用辅助矩形上相同的裸作用和有限个真实原核，并未给辅助矩形重新建立有效作用。各步的热迹正时间上界与小分母下界都可在 \(h\) 紧集上统一。倒长度等度连续性和谱尾估计处理非对齐矩形。谱的末项也可直接从幂和回读，按 \(t/2\) 的上界控制 \(t\) 时前 \(K\) 项之外的尾。

任取**一个**固定原索引 \(p_0\)。按 [LIMIT (C14)–(C17)](../physical-real89/LIMIT.md)，
\[
  a_{N,p}=B^0_{N,p}-B^0_{N,p_0}
       \longrightarrow D_{\infty,p_0}(\bar\beta)
       \qquad (p,N\to\infty).
\]
若 \(h_{N,p}\to h\)，在 \(p_0\) 上取位移 \(h_{N,p}+a_{N,p}\)，横向周期任意、纵向对齐的普通矩形在这两种记账下的裸参数完全相等。新位移在实紧集内，故由固定 \(p_0\) 的全段收敛给出联合极限，并证明连续性。无穷边先以有限边逼近，(Q1) 在倒长度坐标给出的误差一致。这里完全保留了常数 \(D_{\infty,p_0}(\bar\beta)\)，不能把固定原盒的同名 \(h\) 未经修正就当作 \(P_h\)。

由 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 立得 \(t^2p_h(t)\) 非增。特别 \(\sup_{t\ge1} t^2 p_h(t)=p_h(1)\)。固定 \(h\) 的一般大矩形也保留 (P8)。

## 2　只用同一套原预算再往下走

令 \(A\) 足够大，\(h=\pm A\)，\(j\) 为 \(b_j\ge C_0 A\) 的首层，固定 \(C_0\) 使 [OFFSET (I1)](OFFSET.md) 可用。由 \(L_i=d_{i+1}/d_i\le\log b_i\)、\(b_{i+1}-b_i=c_G\log L_i\)，有 \(b_j=C_0 A+o(A)\)。对 \(N\ge j\)，原 `Selected.running` 及 (I1) 给出
\[
                  \beta_j^h=b_j+h+o(A) .                         \tag{T2}
\]
这里和下文的误差对 \(N\ge j,p\) 一致。

实际 `Campaign.L.supplier` 给
`Recipe.Issues N p`。按十月 `YM/Shoot/Criteria.lean` 第 72–107 行、`YM/FullVolume/C/Songbook.lean` 第 62–97 行及 `YM/FullVolume/Gain/Motion.lean` 第 49–83 行，把输入区间取成一点，沿途的 `Curve` 由初段及每一步的输出对该点限制而来。顶端 `Starter.inits.2` 与 `Plato.begins` 给出同一个 `launch`。任一步 `Relays.continues.2` 给出 `sails`，同一输入的输出由 `sails_singleton` 唯一。因此在 \(N\) 到 \(j\) 上是 (T2) 所用的轨道，向下再走时只需检查**输入**在宽带内。每次输出保留 `Lives`、精确 `link` 和
\[
 |(\beta_i^h-b_i)-(\beta_{i+1}^h-b_{i+1})|
 \le \mathrm{drift}_{J(i+1)}\le J(i+1)^{-2}\log L_i .             \tag{T3}
\]
实际时钟的最后一界为 `Calendar.Fits.driftSmall`。这里的区间缩成一点，无需另证输入场对任意新裸温度都是一条连续曲线。

取 \(0<\epsilon<1\)，按正负号分别令 \(a_+=1+\epsilon,\ a_-=2+\epsilon\)，\(v\) 为首个 \(b_v\ge a_\pm A\) 的层。\(v\to\infty\)，
\[
   \sum_{i=v}^{j-1}\mathrm{drift}_{J(i+1)}
       \le (b_j-b_v)/(c_G J(v+1)^2)=o(A).
\]
故只要走到 \(i\ge v\) 就有 \(\beta_i^h=b_i+h+o(A)\)，严格留在 \([b_i/2,2b_i]\) 内。逐步归纳完成真实段，这一步没有把估计预先用在尚未准入的输入上。

## 3　回到压力

取 \(s_A=64/d_v\)，必要时只看充分大 \(A\)。[UV (U2)–(U4)](../../2026-12-12/physical-axis84/UV.md) 的停止层和以后各层都在获准段内，故 (U1) 在 \(s=s_A\) 给出
\[
                 p_h(s_A)\le C s_A^{-4} b_v^{P}.
\]
按 (P3)，所有 \(t\ge s_A\) 同时有
\[
            t^2p_h(t)\le C s_A^{-2} b_v^{P}.
\]
又 \(\log d_v=(a_\pm A+o(A))/c_G\)。除以 \(A\) 后先取上极限，再令 \(\epsilon\downarrow0\) 即得 (T1)。同样把各边同时除以 \(s_A\)，把压力乘 \(s_A^4\)，(P8) 的证明对 (P1) 的常数只线性使用，遂有
\[
        P_h({\bf l})\le C s_A^{-2} b_v^P\sum_i l_i^{-2}
                     \qquad(\min l_i\ge s_A).                    \tag{T4}
\]

**边界。** 这是一条沿裸初值方向的比较。不曾证明 \(P_h(t)=e^{-4h/c_G}P_0(te^{-h/c_G})\)，亦未证明物理应力张量迹的符号。即使另有这一缩放式，(T1) 的负端仍只会给过大的冷尾上端。
