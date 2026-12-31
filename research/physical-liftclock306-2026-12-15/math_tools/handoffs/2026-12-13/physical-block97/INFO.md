# 连续共同变量与热迹余量

以下推广 [BRIDGE](BRIDGE.md) 和 [LIMIT](LIMIT.md)。共同变量可以连续，可以容许一定额外条件相关。仍用同一只真圆及同一指定细化。给定薄片联合试律 \(Q_{XYJ}\)，写
\[
       {\rm TV}(Q_{XY},P_b)\le\epsilon,\qquad
       K=I_Q(X,Y:J),\quad d=I_Q(X:Y\mid J).
\]
只需处理 \(K+d<\infty\)。本页 \(K\) 不带下标，表示信息量。带下标 \(K_s=\operatorname{Tr}T_s\) 是按首根一的热迹。令 \(M,h,\gamma,p\) 用 [BITS](BITS.md) 的两带读数及正概率，或用同轮 [WINDOW](../physical-thick97/WINDOW.md) 的固定宽度版本。记 \(\theta=e^{-\gamma b}\)。则对 \(\epsilon\le p/100\) 有
\[
 \boxed{\quad
  M\theta \ \le\ C_p\left[K+d+1+
           \sqrt{M\big(d+1+(h/R)\min\{K+d,\Lambda\}\big)}\right],
 \quad \Lambda=\log(K_\ell/K_R),\quad
                  \ell\simeq R/4 .
 \quad}                                                            \tag{28}
\]
可将 \(\Lambda\) 进一步换成下面 (31) 的热量差。取格长 \(\ell\) 时向下取整即可。固定宽度版有 \(M\asymp R^3,h=O(1)\)，单边读数用 [REFINE (5)](../physical-positive97/REFINE.md) 的指数矩补位。若只走本目录的符号版，\(M\asymp R^3/\log^{12}(2R), h=O(\log^2(2R))\)，用 (21) 即够。两版的严格幂相同。

## 1　对试分布只收互信息

取 \(B_0=\{P_b>2Q_{XY}\}\)，比较都用两律之和作底，
\(P_b(B_0)\le2\epsilon\)。在 \(Q\) 下
\(I_Q(X:Y)\le K+d\)，故其对数密度相对 \(Q_X\otimes Q_Y\) 的正部期望至多 \(K+d+1/e\)。在真律下，每边
\(Q_X>e^s P_X\) 或 \(Q_Y>e^s P_Y\) 的概率各至多 \(e^{-s}\)。因而
\[
 P_b\{D_b>\log2+2s+v\}\le
    3\epsilon+2e^{-s}+(K+d+1/e)/v .                                \tag{29}
\]
这里对数密度超过 \(v\) 的试律事件先按 \(Q\) 计，再把概率误差 \(\epsilon\) 加回。令 \(s=\log(1000/p)\)，\(v=1000(K+d+1)/p\)。由 [BRIDGE (9)](BRIDGE.md)，截去一份真概率小于 \(p/3\) 的坏集后，
\[
       D_{\rm ext}\le C_p(1+(K+d)h/R).
\]
对真配对成功事件再删去 \(B_0\) 及上述坏集，留 \(G\) 使真质量至少 \(p/2\)。令 \(H=\mathbb P(\cdot\mid G)\)，按 \(Q\) 的 \(J\mid X,Y\) 后验补标签。即使 \(G\) 使用符号种子或两带内部，补上的后验仍只看 \(X,Y\)。于是
\[
   H_{XYJ}\le (4/p)Q_{XYJ},\qquad
   I_H(J:\text{两带})=I_H(J:X,Y)\le (4/p)(K+1/e) .
\]
后一式用 \(Q_J\) 作候选边缘，
\(E_H\log[dQ_{J\mid X,Y}/dQ_J]\) 上控互信息，再取正部。对照
\(\widetilde Q=Q_J Q_{X\mid J}Q_{Y\mid J}K_X K_Y\)
仍用真单侧核独立生长。相对 \(Q_{XYJ}K_XK_Y\) 的对数代价由 (11)–(12) 给出。换成 \(\widetilde Q\) 只多
\[
    E_H\log\frac{dQ_{XY\mid J}}{d(Q_{X\mid J}\otimes Q_{Y\mid J})}
           \le (4/p)(d+1/e).
\]
因而
\[
 I_H(\text{左带}:\text{右带}\mid J)
        \le C_p(1+d+(K+d)h/R).                                    \tag{30}
\]
用 (21) 的证明将两处 \(\log r\) 各换成 \(I_H(A:J),I_H(B:J)\)，或在真边缘支配 \(H\le(2/p)\mathbb P\) 下用 REFINE (5)，得到 (28) 中不用 \(\Lambda\) 的一版。标记从未按离散熵收费。

## 2　相同补弧还可只付热量差

令
\[
   V_s(x,y)=\log\frac{T_s(x,y)}{K_R\sqrt{\rho(x)\rho(y)}},\quad
   v_s=E_{P_s}V_s .
\]
此处 \(T_s\) 是首根一的转移。则 \(E e^{-V_s}\le1\)，因为端点积分给
\(\langle\sqrt\rho,T_{R-s}\sqrt\rho\rangle\)。由核的二阶 Gram 和 Jensen，
\(0\le v_s\le\log(K_s/K_R)\)。
(3) 的三个 \(T\) 对数可全部换成 \(V\)，常数抵消。于是
\[
 v_t-v_{t+h}=c(t,h)+v_{R-h},\qquad c(t,h)=E L(t,h)\ge0 .
\]
由条件数据处理，\(c(t,h)\) 随 \(t\) 不增。令
\(t_0=R-b-2h,\ k=1+\lfloor(t_0-\ell)/h\rfloor\)，则
\[
 0\le E D_{\rm ext}\le 2c(t_0,h)\le 2\Lambda'/k,\qquad
 \Lambda'=v_\ell-v_{\ell+kh}-k v_{R-h}\le\Lambda .                  \tag{31}
\]
因 \(D_{\rm ext}\) 是真对数密度，正部期望至多 \(E D_{\rm ext}+1/e\)。故以 \(C_p(1+\Lambda'h/R)\) 为截线也可删去真概率低于 \(p/3\) 的坏集。两版截线择小，余同 (30)，即得 (28)。\(\Lambda'\) 把完全静止或匀速的部分消去。这个热准则不需要知道真空向量。

若 \(\Lambda'\le R^{4-2Cg+o(1)}\)，由 \(\gamma<g\) 的严格余量，(28) 在 \(d=0\) 时给 \(K\gtrsim M\theta\)，即使 \(1<Cg\le3/2\) 也有完整的 \(3-Cg\) 严格幂。只假设 \(\Lambda\) 有相同上界也足够。尤其若 \(K_{R/4}\) 为多项式，补弧项只占常数量级。原格上并未取得所需热前提。

在真空 Doob 稳态直线上，给 \(X,Y\) 后，向外的两条臂已经独立且各只需本端。故 (30) 中直接删去 \((K+d)h/R\)。只要该直线另有相同单侧与配对输入，整个 \(Cg<3/2\) 区间都给 \(3-Cg\)。已知一只热圆所用转移的真空向量，并不会把那只圆变成稳态直线。

## 3　反向幂次

若沿指定提取有误差趋零的薄片生成，\(K\le R^{\alpha+o(1)},d\le R^{\delta+o(1)}\)，\(0\le\alpha,\delta<3\)，(28) 给每个支撑相
\[
     \Delta_\xi\ge \frac1C\min\{3-\alpha,\ (3-\delta)/2,\
                                                   (4-\alpha)/2\}. \tag{32}
\]
若又有 \(\Lambda'\le R^{\beta+o(1)}\)，最后的 \(\alpha\) 可换成
\(\min(\alpha,\beta)\)。将 \(K\) 换成 \(\log r\) 并取 \(d=0\) 即回到正乘积混合。费用中的 \(d\) 本身由 \(\sqrt{M(d+1)}\) 吸收时用 \(d=o(M)\)，否则原式已无幂次约束。
