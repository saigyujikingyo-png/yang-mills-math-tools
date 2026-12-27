# 指定极限的统一物理短圆上端

本页将 [裸参数尺度律](SCALING.md) 与中间层的带估计合并。全部结论为纸面推导。采用第 83–90 轮及本文各子页注明的输入，未形式化为 Lean 定理。

## 1　结论

固定十月指定 \(G.\mathrm{Simple}\)、表示和历史，在原 \(N,p\to\infty\) 联合极限取 \(h=0\)。\(P\) 为减去同裸全无限密度的每单位物理四体积压强。原格完整片转移含全部 Gauss 及全部重数，除以最高特征值，极限对数迹为 \(S(t;\mathbf L)\)，热谱 Shannon 熵为 \(H(t;\mathbf L)\)。记 \(D=\dim G\) 和
\[
   b(X)=1+\log(1/X),\qquad
   L_0(X)=\tfrac D2\log b(X)+\mathbf1_{D=3}\log(1+\log b(X)),
                             \qquad 0<X\le1 .
\]
本页的 \(L_0(X)\) 是一个函数，与块长无关。

对至少一根边无限、其余边均不小于 \(X\) 的任意形状，
\[
 \boxed{\quad 0\le P(\ell)\le P(\infty,X,X,X)\le C X^{-4}.\quad}    \tag{U6}
\]
特别 \(\sup_{0<t\le1} t^4p_0(t)<\infty\)。由 [SCALING (R1)](SCALING.md)，同一常数可用于所有 \(h,t\) 满足 \(te^{-h/c_G}\le1\) 的 \(t^4p_h(t)\)，包含 \(h\ge0,\ 0<t\le1\)。

四根边有限时有更精确的区分。若 \(\ell=(t,\mathbf L)\)，\(X=\min_i\ell_i\le1,\ W=\prod_i\ell_i\)，则
\[
 \boxed{\quad |WP(\ell)-L_0(X)|+
             |S(t;\mathbf L)-L_0(X)|+
             |H(t;\mathbf L)-L_0(X)| \le C W/X^4 .\quad}          \tag{U7}
\]
例如 \(X=t\)，横体积 \(V=\prod_i L_i\)，则 \(H-S=t\,\mathbb E E\le C V/t^3\)。对固定正下限以上的横向周期，\(S,H\le C V/t^3\) 在小 \(t\) 上一致成立。若允许全部横向周期也缩小，统一的 \(S,H\le C V/t^3\) 在一族 \(L_i\ge t,\ 0<t\le1\) 上成立，当且仅当 \(t^3 L_0(t)/V\) 在该族有界。

特别 \(X^4P(X,X,X,X)\)、\(S(X;X^3)\) 与 \(H(X;X^3)\) 都为 \(L_0(X)+O(1)\)。四条边同时趋零时，不能在 (U6) 直接删去无限边条件。统一上端不包含无条件的 \(t\to\infty\)，也不推出质量隙。

## 2　先在同一原盒使两项相消

固定原索引 \(p\)，\(R=R_p\)。记 \(a_p=\lim_N(B_{N,\infty}-B_{N,p})\)。由 (R1)，对足够小的任意 \(X>0\)，令
\[
          h=a_p+c_G\log(R/X),\qquad
          S_\square(X)=S(X;X^3),\quad H_\square(X)=H(X;X^3).
\]
固定 \(h\) 后先取 \(N\to\infty\)，原 \(p\) 的 \(B_{N,p}+h\) 在 \(R^4\) 上的 \(S,H\) 正是这两个量的逼近。熵随谱收敛，因为半时长迹有界，可将小热权的 \(-z\log z\) 用较低次幂及一致尾控制。任意尺度因子仅改变能量单位，不改变同形状的热概率。

对该原盒按 [SUFFIX](SUFFIX.md) 取 \(m\)，固定 \(A\) 同时大于 [SMALL §3](SMALL.md) 和 [BANDS §3](BANDS.md) 要求的下限。中间格 \(n=(\log h)^{A+o(1)}\)。记 \({\cal M}\) 为 [SLICE (L8)](SLICE.md) 只由有限个固定群图决定的函数。由 [ORBIT (O7)](ORBIT.md)，
\[
            S_\square(X)\ge \log{\cal M}(h^{-1/2})-C .
\]
另一方面，最细原完整片相距 \(R/4\) 的互信息由 [BANDS (B2)](BANDS.md) 及 [GAUSS (G1)](GAUSS.md) 至多为
\(\log{\cal M}(h^{-1/2})+C\)。
[第 83 轮 ENTROPY (2)](../../2026-12-12/physical-cone83/ENTROPY.md) 对原转移取 \(q=4\)，给
\[
 \begin{split}
 0\le H_\square(X)-S_\square(X)
    &\le 2\,[\log{\cal M}(h^{-1/2})+C-S_\square(X)],\\
 S_\square(X)&=\log{\cal M}(h^{-1/2})+O(1),\qquad
         0\le H_\square(X)-S_\square(X)\le C .                   \tag{U8}
 \end{split}
\]
因此平均热能的无量纲费用有固定上端。单独的对数迹与熵可共同发散。这一步依赖下界和上界使用同一函数 \({\cal M}\)，任一端损失 \(o(\log h)\) 仍不够。

由 (L8) 的固定倍数稳定性，\(X\) 到 \(2X\) 间 \(S_\square\) 振幅至多 \(C\)。由 [VOLUME (W1)](VOLUME.md) 得更明确的 \(S_\square(X)=L_0(X)+O(1)\)。证明 (U6) 只要振幅和 (U8)。在 \(X\) 远离零的紧区间内用正实热表的连续性补齐。

## 3　由四轴压力恒等式消去共同发散项

写
\[
 Q_4(X)=P(X,X,X,X),\qquad Q_3(X)=P(\infty,X,X,X).
\]
对每个有限正形状，按 [第 85 轮 PRESSURE (P1)–(P2)](../../2026-12-12/physical-thermal85/PRESSURE.md)，
\[
 \partial_t P(t,\mathbf L)=-H(t;\mathbf L)/(t^2 V),\qquad
 Q_4(X)-Q_3(X)=X^{-4}S_\square(X).
\]
各偏导连续，因为有序热权连续且紧集上熵尾一致。由四轴对称，
\[
                  -Q'_4(X)=4X^{-5}H_\square(X).
\]
无须对无穷端求导。积分后代入第二式，并将常数 \(S_\square(X)\) 的积分显式扣掉，有
\[
 \begin{split}
 Q_3(X)-Q_3(2X)
    ={}&4\int_X^{2X} v^{-5}\,[H_\square(v)-S_\square(X)]\,dv\\
       &+(2X)^{-4}[S_\square(2X)-S_\square(X)] .
 \end{split}                                                        \tag{U9}
\]
由 (U8) 及上述振幅，右端至多 \(C X^{-4}\)。从 \(X\) 倍增到 \([1,2]\) 几何求和，再用每轴单调性即得 (U6)。这里四轴导数中的系数 4 与 \(X^{-4}\) 导数的系数必须完全一致。

## 4　有限形状

对有限 \(\ell\)，写 \(S_i(\ell)\) 表示取第 \(i\) 根为时间的普通对数迹。由 (U6) 和 (P2)，若最短边为 \(X\le1\)，则
\[
           0\le W P(\ell)-S_i(\ell)\le C W/X^4 .                \tag{U10}
\]
从而可把时间方向切换为任一轴，损失至多 \(C W/X^4\)。对时间自身，延长时 \(S_i\) 非增。

上界将每根大于 \(X\) 的边轮作时间并缩至 \(X\)，四体积只降，最短边不变。由 (U10) 至多四次，得到 \(S_i(\ell)\le S_\square(X)+C W/X^4\)。下界若最长边 \(M\le1\)，每次将当前一根最短边作时间并延长至 \(M\) **或下一较大边**，以下明确采用分组操作。把所有同为最短的 \(q\) 根从 \(v\) 同步延到下一个长度 \(v'\)，其中 \(1\le q\le3\)。若一次依次延伸，可能在中途增加 \(W/v^4\)。故将这一同步变化分为 \(v\to\min(2v,v')\) 的多段，每段内部依次延各根。中途 \(W/v^4\) 至多增为起点的 \(2^q\) 倍，每个完整倍增段后则乘 \(2^{q-4}\le1/2\)。每组至多一个短尾段，且组数至多三。按 (U10) 和时间单调，累计代价 \(\le C W/X^4\)，其中右侧为初始值。因此
\[
 S_i(\ell)\ge S_\square(M)-C W/X^4
              \ge L_0(X)-C' W/X^4 .
\]
最后一步可用 \(S_\square\) 倍增振幅及 \(1+\log(M/X)\le C W/X^4\)。若 \(M>1\)，则 \(W/X^4\ge1/X\)，非负性已给所需下端。由 (U10) 也得 \(WP(\ell)\) 的结论。

最后由对数迹的时间凸性，
\[
     0\le H(t;\mathbf L)-S(t;\mathbf L)
                       \le 2[S(t/2;\mathbf L)-S(t;\mathbf L)] .
\]
半时长最短边在 \([X/2,X]\) 内，体积与最短边四次幂之比至多增为八倍，且 \(L_0\) 振幅有界，故证 (U7)。

## 5　谱窗

令 \({\cal N}_{X^3}(E)\) 为立方空间上按重数计的能量计数。由 (U8)，在时长 \(X\) 的热概率下平均能量 \(\le C/X\)。至少半数热质量在 \(2C/X\) 内，而各态质量 \(\le e^{-S_\square(X)}\)。反向用 \({\cal N}(E)\le e^{XE+S_\square(X)}\)。故有固定 \(C_*>0\)，
\[
        {\cal N}_{X^3}(C_*/X)
           \asymp b(X)^{D/2}\,(1+\log b(X))^{\mathbf1_{D=3}} .
\]
这把 [SMALL §4](SMALL.md) 的窗宽降至固定常数乘 \(1/X\)。对任意 \(E\ge0\)，取 \(u=X(1+XE)^{-1/4}\)，由 (U7)
\[
 \log{\cal N}_{X^3}(E)\le L_0(X)+C(1+XE)^{3/4}.
\]
其中 \(L_0(u)-L_0(X)\) 由 \(C(1+\log(1+XE))\) 吸收。未对低能单态、动量、真空唯一性作额外假设。

