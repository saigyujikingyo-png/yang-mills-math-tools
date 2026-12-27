# 三根短周期的真实上端

沿 [THERMAL](THERMAL.md)、[HOT](HOT.md) 定义 \(P_h\)。对 \(k=1,2,3\)，令
\[
   G_h^{(k)}(t)=t^4P_h(t^k,\infty^{4-k}),\qquad
   c_k={\dim G\over\pi^2}\sum_{z\in\mathbb Z^k\setminus0}|z|^{-4}.
\]
记 \(t^k\) 为 \(k\) 根同长 \(t\) 的边，\(\infty^{4-k}\) 同理。\(G_h^{(1)}=t^4p_h(t)\)，而 \(G_0^{(3)}\) 正是 [ENDPOINT](../physical-seed89/ENDPOINT.md) 所要求的实际压强系数。\(c_1=(\dim G)\pi^2/45>0\)。

**上端和已知下端。** 在以下每一种极限中
\[
 c_1\le\liminf G_h^{(k)}(t)\le\limsup G_h^{(k)}(t)\le c_k.          \tag{R1'}
\]
窗口如下。

1. 指定中心 \(h=0,\ t\downarrow0\)。同样适用于 \(h\) 在固定有界实段内任意变化，\(t\downarrow0\)。
2. 固定 \(\epsilon>0,\ h=-A,\ A\to+\infty\)，取首个 \(b_v\ge(2+\epsilon)A\)，\(0<t\le4/d_v\)。
3. 采用 [REBASE](REBASE.md) 所述的单步拆包，\(h\ge0,\ 0<t\le\max(1,h^{1/5000}),\ h+\log^+(1/t)\to\infty\)。

因此，对整个正裸方向和时间轴有
\[
      0\le G_h^{(k)}(t)\le C
              \left[1+{t^2\over(1+h)^{2/5000}}\right].           \tag{R2'}
\]
对有界位移和指定中心的短时结论，不用上移任何时钟门槛。三轴的下端在本页只来自单轴，未声称已经证明三轴自由场等式。

## 1　极限上端

沿 [SCREEN](SCREEN.md) 规定的两类时间格。由 (U5')、[TURNS (W0')、(W5')](TURNS.md) 及 [DET (D1')](DET.md) 的四轴长盒下端，消去同一 \(\beta_m\)、Haar 常数与 \(J_m\)，得
\[
 G_h^{(k)}(t)
       \le c_k+o(1)+C\limsup_N\limsup_p {t^4\mathcal E\over V_Q}.
\]
第一类格上 (SC1) 的末项为 \(o(1)\)。第二类格上有
\(G_h^{(k)}(t)\le c_k+\epsilon_h[1+G_h^{(k)}(t/4)]\)，
\(\epsilon_h\to0\)，且 \(s\le t\le8s\) 时最后误差直接为 \(o(1)\)。按 [POLY §4](POLY.md) 取 \(t/4\) 下方最大的 \(s\) 倍数 \(t'\)，每根轴的单调性给 \(G_h^{(k)}(t/4)\le16G_h^{(k)}(t')\)。逐个倍数先得有界，再得上端 \(c_k+o(1)\)。按 [HOT §2](HOT.md) 的取整与二次极限推到所列实时间。单轴下端由 HOT 的等式和逐轴单调性立即得到。

## 2　向长时间传递

写 \(T=\max(1,h^{1/5000})\)。由 (R1') 与 [THERMAL §1](THERMAL.md) 的紧区间连续性，\(0<t\le T\) 时 \(G_h^{(3)}(t)\le C\)。对 \(t\ge T\) 依次放开三根轴，以第一根为例，[P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 给
\[
 t^2[P_h(t,t,t,\infty)-P_h(\infty,t,t,\infty)]
 \le T^2[P_h(T,t,t,\infty)-P_h(\infty,t,t,\infty)]
 \le T^2P_h(T,T,T,\infty).
\]
后两根同样，各步都至少有一根无限的横轴。故 (R2') 成立。更精确地，
\[
 \limsup_{h\to+\infty} h^{2/5000}
    \sup_{t\ge h^{1/5000}} t^2P_h(t^k,\infty^{4-k})
                  \le c_1+\cdots+c_k .                           \tag{R3'}
\]
每步只保留剩下的有限轴数，按相应的 (R1') 即可。

**限度。** 这给 \(h\to+\infty\) 时可随 \(h\) 延长的真三轴窗口。回到 \(h=0\) 的 \(u\to\infty\)，只有 \(G_0^{(3)}(u)\le C u^2\)，尚不能验证原 [ENDPOINT (89)](../physical-seed89/ENDPOINT.md)。压强经高层延拓的方向和下端缺口集中在 [UNFOLD](UNFOLD.md)。
