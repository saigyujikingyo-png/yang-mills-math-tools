# 真 Wilson 单轴热压的自由场首项

保留指定十月历史的矩阵群、格距、原恒温调参及概率 Haar。令 \(d=\dim_{\mathbb R}G\)，
\[
     c_*=d\pi^2/45,\qquad p_h(t)=P_h(t,\infty,\infty,\infty),
          \qquad G_h(t)=t^4p_h(t).
\]
\(P_h\) 减去同一裸格的全无限密度。\(h\) 是**裸参数加法**，在任一固定 \(h\) 先取联合极限，见 [THERMAL](THERMAL.md)。下列是基于本目录与所引各轮纸面输入的推论。

* 指定中心以及任一有界实段，均有
\[
             \lim_{t\downarrow0} G_h(t)=c_*                       \tag{H1}
\]
且收敛在该实段上一致。指定中心只用原实历史，无需改变生产预算。负向位移 \(h=-A\to-\infty\)，取任何固定 \(\epsilon>0\) 及 \(v\) 为 \(b_v\ge(2+\epsilon)A\) 的首层，仍有
\[
             \sup_{0<t\le 4/d_v}|G_{-A}(t)-c_*|\to0.             \tag{H2}
\]
* 若使用 [REBASE](REBASE.md) 拆出的真实单步生产条件，还有
\[
 \lim_{X\to\infty}
 \sup_{\substack{h\ge0,\ 0<t\le\max(1,h^{1/5000})\\
                  h+\log^+(1/t)\ge X}}
                |G_h(t)-c_*|=0 .                               \tag{H3}
\]
特别地，所有 \(h\ge0,t>0\) 满足
\[
       G_h(t)\le C\left[1+{t^2\over(1+h)^{2/5000}}\right].
                                                                    \tag{H4}
\]
对 \(0<\delta\le1/5000\)，当 \(h\to+\infty\)，
\[
 \sup_{t\ge h^\delta} t^2p_h(t)=(c_*+o(1))h^{-2\delta}.            \tag{H5}
\]
* 上述各极限同时给 \(t^4\) 乘热能密度趋于 \(3c_*\)，\(t^3\) 乘热熵密度趋于 \(4c_*\)。在不可微时，按左右导数夹出的整个区间都满足此式。

## 1　热差的常数

先在 [SEW §1](SEW.md) 的范围。记 \(y=1+\log x_v\)，\(s=4/d_v\)，\(s\le t\le s y^2\)，\(t\in(4/d_{v+1})\mathbb N\)。本页所有消去先固定 \(v,h,t\)，取充分大的 \(N\) 后令 \(R=R_p\to\infty\)，再令 \(N\to\infty\)，最后 \(y\to\infty\)。写 \(n=t d_m,\ H=R d_m,\ V=R^3,\ q=\lfloor2R/t\rfloor-1\)。热迹对数为 \(S(t)\)。[SEW (S7)、(S11)、(S12)](SEW.md) 给出夹逼
\[
 \log Z^{\rm good}(n,H^3)-\tfrac2q\log Z_R^\flat
       \ \le\ S(t)\ \le\
 \log Z^{\rm loc}(n,H^3)-\tfrac2q\log Z_R^\flat
\]
其中两端各允许 \( [o_y(1)+o_R(1)] V/t^3\) 的误差。按 [DET (D1')](DET.md)，三个配分都含相同的
\(
         3\log[c_0(2\pi/\beta_m)^{d/2}]-d J_m/2
\)
每格项。在所用限序内 \(\frac2q H^4=(1+o_R(1))nH^3\)。即使该项随 \(N,p\) 改变，由 \(\beta_m\in[x_m/2,2x_m]\) 及 (D2')，在固定 \(h,m\) 时它仍一致有界。因此它和一切按盒体积的剥离常数都抵消。由 \(t^3 nH^3/V=n^4\) 得
\[
       {t^3 S(t)\over V}=d n^4(I_\infty-I_n)+o_y(1)+o_R(1).     \tag{H6}
\]
左边的两重极限为 \(G_h(t)\)，因 \(S(t)/(tV)\) 等于
\(P_{N,p,h}(t,R,R,R)-P_{N,p,h}(\infty,R,R,R)\)，第二项趋零。这里没有取两只不同裸格常数的差。

对空间频率 \(p\) 取
\[
  \widehat p^2=4\sum_{j=1}^3\sin^2(p_j/2),\qquad
        \omega(p)=2\operatorname{arsinh}(\widehat p/2).
\]
则 \(\Delta(k_0,p)=e^\omega|1-e^{-\omega+ik_0}|^2\)。对 \(p\ne0\) 的完整时间积分是 \(\omega\)，零相位时间网格平均为
\(\omega+(2/n)\log(1-e^{-n\omega})\)。原点的对数可积。于是
\[
  d n^4(I_\infty-I_n)=
       {2d\over(2\pi)^3}
       \int_{[-n\pi,n\pi]^3}-\log(1-e^{-n\omega(u/n)})\,d^3u
                   \longrightarrow {d\pi^2\over45}.
\]
确实 \(\omega(p)\ge c|p|\)，零延拓后的被积函数由
\(-\log(1-e^{-c|u|})\) 支配，逐点极限的积分为 \(8\pi\sum_{k\ge1}k^{-4}=4\pi^5/45\)。得到所述网格上的极限。规范方向在 DET 中已用树规行列式扣过一次，此处没有另乘轨道数。

## 2　连续时间与位移

\(h\) 在实紧集且 \(t\downarrow0\) 时，取首个 \(s_v=4/d_v\le t\)，则 \(t/s_v\le L_{v-1}\le y_v,\ y_v=1+\log b_v\)。在 \(s_{v+1}\) 的格上向上和向下取整，仍在 [SEW](SEW.md) 的范围，两个取整值之比至多 \(1+1/L_v\to1\)。用 \(p_h\) 非增夹住，即得 (H1)。同理 [THERMAL (T2)–(T3)](THERMAL.md) 给负方向自 \(v\) 起整段，可对所有 \(0<t\le s_v\) 用这套取整，得 (H2)。把窗口端点放大至 \(2s_v\) 也可直接用同一个 \(v\)。例如 (H2) 与压强非增、[P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 给
\[
   \sup_{t\ge s_v} t^2p_{-A}(t)=(c_*+o(1))s_v^{-2}.
\]
这里 \(s_v=\exp[-(2+\epsilon)A/c_G+o(A)]\)，故在固定 \(t=1\) 的上端仍只有 [THERMAL (T1)](THERMAL.md) 的指数。

对 \(h\to+\infty\)，用 [REBASE](REBASE.md) 的 \(x_i=b_i+u,\ u=h+O(1)\)。若 \(t\to0\)，仍用前段选层和取整。若 \(t\) 有正下限，先固定任一充分大的 \(v\)，令 \(s_v\) 小于此下限的一半。[POLY](POLY.md) 保持第 1 节的消项，(H6) 的误差可为 \(o_h(1)(1+G_h(t/4))\)，其中 \(o_h(1)\) 对 \(s_v\) 的整倍数至 \(2h^{1/5000}\) 一致。按该页第 4 节在整数倍上归纳得到一致极限。对任意非格点时间用 \(s_v\) 网格上下夹逼，最后令 \(v\to\infty\)，取整相对损失随之消失。此论证也可对任意序列取子列使用，故连同 (H1) 得 (H3)。允许将 \(h^{1/5000}\) 乘任一正的固定常数，因为 [POLY §1](POLY.md) 中 \(n\le x^{1/2000}\) 仍成立。

按 [THERMAL §1](THERMAL.md) 的联合连续性及 (H3)，在 \(0<t\le\max(1,h^{1/5000})\) 有统一常数上端。较大的 \(t\) 用 \(t^2p_h(t)\) 非增给 (H4)；同一单调性将 (H5) 的上确界精确降到左端点。

## 3　能量和熵

写 \(e_h(t)=t p_h(t)\)，即热迹的单位空间体积对数极限。有限格归一迹的对数为凸函数，极限保留凸性。任意 \(0<\alpha<1/2\)，两侧导数都夹在向前或向后 \(\alpha t\) 的割线斜率之间。上述各窗可先放大常数倍，故在任一所述极限中，先取极限再令 \(\alpha\downarrow0\)，有
\[
 t^4(-e'_{h,\pm}(t))\longrightarrow3c_*,\qquad
 t^3(e_h(t)-t e'_{h,\pm}(t))\longrightarrow4c_* .
\]
固定时间的热力学能量或熵若只有上下极限，仍由有限体积同样的割线夹住。这不蕴含固定 \(h\) 整根时间轴可微。

**对红外问题的边界。** (H3) 给 \(h\gtrsim t^{5000}\) 方向的一致上端和真首项。(H4) 回到 \(h=0\) 后只给 \(O(1+t^2)\)。从这些公式到指定的 \(t\to\infty\) 端还缺不同裸位移间的长时间比较。即使假定通常的缩放式 \(p_h(t)=e^{-4h/c_G}p_0(t e^{-h/c_G})\)，此方向的 H3 也只回到原作用的短时端。未用缩放式作任何证明。
