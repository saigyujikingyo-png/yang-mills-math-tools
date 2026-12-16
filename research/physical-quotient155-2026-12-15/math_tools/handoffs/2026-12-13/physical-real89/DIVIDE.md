# 可除重数下的普通短迹阈值

令 \(r\ge1\) 为一张**第二层**普通实形状表的固定整数。假设每个横截面上的每个能量及整数动量的联合重数均是 \(r\) 的倍数。一个只用原中心的充分取法是 [COMPONENTS (U5)](COMPONENTS.md) 的原 \(G\) 数值。无需假设第一层表或有限原格有此可除性。

设普通真空归一热迹 \(Z_0(s;T,T,T)\le K\)。则 \(K\ge r\)。对 [VARIABLE (61)](../physical-angle88/VARIABLE.md) 的所有相同上游假设，有
\[
 \boxed{\qquad
       T/s\ \ge\ 2^{19}(K/r)^{7/3}
        \quad\Longrightarrow\quad
       T\Delta_\xi\ \ge\ 24(K/r)^{1/3}
       \quad\text{对每个指定支撑相。}\qquad}                      \tag{V1}
\]
同样可用普通纯度 \(Z_0(2s)/Z_0(s)^2\ge 1/K\)。特别，若有无隙支撑相，则每个 \(T>0,m>0\) 在该表上须满足
\[
                   Z_0(T/m;T,T,T)>r\,(m/2^{19})^{3/7}.          \tag{V2}
\]
这里 \(Z_0\) 是真空归一迹，勿与 [MIDPOINT](MIDPOINT.md) 中未归一的原普通配分混用。

## 1　第二层表上同除

把普通四维表及三个半缝表均除以 \(r\)，记上标撇。普通热能列由每 \(r\) 个同能同动量编号保留一个构成，首能仍零。\(B\) 及 \(g\) 不动。每个时间方向
\[
   S'=S-\log r\ge0,\qquad A_b'=A_b/r,\qquad
   \mathcal T'_k=\mathcal T_{rk}/r .
\]
二时长普通纯度乘 \(r\)，且原纯度 \(\le1/Z_0(s)\)。以下逐项核实所用第 88 轮输入。

* [CENTERED (43)](../physical-scale88/CENTERED.md) 的有序谱角度由原 [ANGLE (2)](../../2026-12-12/physical-cooling85/ANGLE.md) 限制到全列第 \(rj\) 项得到。交换式两端同减 \(\log r\)，保留 \(S'_T(u)\ge (T-u)g(u)\)。
* [HARMONIC (43)](../physical-shear86/HARMONIC.md) 的各非平凡动量幂在除后仍各至少有一个所需能级，因为只减重数，全部标记都在。故相位能量下端可用 \(\pi e^{-2S'(s)}/s\)。不用为除后的表另造一个原格正核。
* [HALF (29)–(30)](../physical-scale88/HALF.md) 的沿缝换轴恒等式两端同除，半缝正负重数可除。横缝换轴时只要求正 Laplace 测度，除以正数仍成立，不要求斜空间的整数重数也可除。[RECURRENCE (27)](../physical-scale88/RECURRENCE.md) 及 [TAIL (47)](../physical-scale88/TAIL.md) 的输入因此完整保留。

故在第二层除后表，按 [VARIABLE](../physical-angle88/VARIABLE.md) 取 \(K'=K/r,\ h=\lceil3K'/2\rceil,\ k=h-1\)，在 \(K'\le16\) 时走 [CUBIC (53)](../physical-scale88/CUBIC.md) 的分支。两者分别给某个 \(T_0>0\)，
\[
   \mathcal D'_k(T_0)< e^{-112h},\qquad
                       16h\,T/T_0\ge24 (K')^{1/3}.
\]
这里 \(\mathcal D\) 是 [CUBIC §1](../physical-scale88/CUBIC.md) 在三维边长 \([T_0,8T_0]\) 上的最大尾和与半缝差。仅在第二层用 (49) 任意多次，得到
\[
    \mathcal D_{rk}(2^jT_0)
       \le r\,\exp[-(16\cdot2^j+6j+96)h].                         \tag{V3}
\]

## 2　递推后恢复原重数，不损失常数

不能把除后表的初值直接传给第一层的同编号。取任意充分大的固定整数 \(q\)，
\[
                   H=2^q h-1,\qquad H-1\ge rk.
\]
对充分大的固定 \(j\ge q\)，有
\[
        (16\cdot 2^j+6j+96)h-\log r
                     >(16\cdot2^{j-q}+6(j-q)+96)H .              \tag{V4}
\]
因为左减右的指数增长部分恰为 \(16\cdot2^{j-q}\)，其余至多线性。由 (V3) 和尾编号单调性，在**原第二层**表上得
\[
        \mathcal D_{H-1}(2^jT_0)
                      < e^{-(16\cdot2^{j-q}+6(j-q)+96)H}.
\]
现在 \(H,j,q\) 全已固定，按 [CUBIC §2](../physical-scale88/CUBIC.md) 的实形状紧集收敛，这个严格界传给充分靠后的原第一层表。从 (49) 的第 \(j-q\) 项开始，取时间单位 \(2^q T_0\)，继续在原第一层表上递推。任意足够大的原盒边 \(R\)，选倍时 \(t\in[R/4,R/2]\) 即得
\[
         S_{R^3}(t)\le\log H,\qquad
         \mathcal T_{H-1}(t;R^3)
                     \le\exp[-16H t/(2^q T_0)] .
\]
使用普通原群 [RANK (73)](../../2026-12-12/physical-cooling85/RANK.md) 与 CUBIC §2 的支撑相论证，得到
\(T_0\Delta_\xi\ge 16H/2^q=16(h-2^{-q})\)。\(q\) 可取任意大，故得到 \(16h\) 及 (V1)。每个 \(q\) 内仅在固定实形状处作一次层间传递。此处无需任何随 \(R\) 的联合收敛速度。

本条件若 \(r=1\) 就是原 (61)。若真中心若干单面确实消失，(U5) 给可能的严格放宽。例如原中心阶二，唯一非零单面若消失，则 \(r=8\)，同一 \(K\) 的所需长宽比减少为原来的 \(1/128\)。本轮没有证明这一消失在特定群上实际发生，也没有从低层面集中推导出所需普通短迹。
