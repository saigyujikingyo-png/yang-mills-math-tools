# 固定物理空间的高能计重常数

沿 [THERMAL](THERMAL.md) 的联合真热表，固定有限实 \(h\) 和空间三边 \({\bf L}>0\)，写 \(V=L_1L_2L_3,\ M=\min_i L_i\)。令 \(S_h(t;{\bf L})=\log\sum_j e^{-tE_j}\)，所有有限能量从真空起按重数计入，\({\cal N}_h(E;{\bf L})\) 计 \(\le E\) 的总重数。由 [HOT](HOT.md)、[SHORT](SHORT.md) 及第 85 轮换轴关系，有
\[
 \begin{split}
 S_h(t;{\bf L})&\sim c_1 V t^{-3} &&(t\downarrow0),\\
 \log{\cal N}_h(E;{\bf L})&\sim {4\over3^{3/4}}(c_1 V)^{1/4}E^{3/4}
                                                  &&(E\to\infty),\\
 E_j&\sim\left({27\over256 c_1V}\right)^{1/3}(\log j)^{4/3}
                                                  &&(j\to\infty),
 \qquad c_1={\pi^2\dim G\over45}.                                 \tag{N3}
 \end{split}
\]
也适用于任一固定原索引 \(p\) 的细化热表，只需按 [THERMAL §1](THERMAL.md) 补回相应的有限裸位移。这里的时间趋零和能量增大均在热表形成之后。没有直接令物理热时长等于最细格步。

## 1　体积余量

省略 \(h\)，写 \(b(t)=t^4P(\infty,t,t,t)\)，\(S_\square(t)=S(t;t,t,t)\)。任意 \(M\ge t>0\)，都有绝对常数 \(C\) 使
\[
 \left|{t^3\over V}S(t;{\bf L})-t^4p(t)\right|
       \le C b(t)(t/M)^2+S_\square(t)(t/M)^3.                    \tag{N4}
\]
本式对长时间同样有效。它单独保留方盒对数迹，允许它在小体积上发散。

先取同一长度 \(M\) 的立方空间。沿 [第 85 轮 (P3)、(P5)](../../2026-12-12/physical-thermal85/PRESSURE.md)，写
\[
 B_{Y,Z}(x)=xYZ[P(x,\infty,Y,Z)-P(\infty,\infty,Y,Z)].
\]
若 \(x,Y,Z\ge t\)，则 \(B_{Y,Z}(x)\le YZ b(t)/(t^2 x)\)。由换轴恒等式
\[
 S(a;x,Y,Z)=x B_{Y,Z}(a)-a B_{Y,Z}(x)+S(x;a,Y,Z).
\]
记 \(D(v)=S(v;t,v,v)\)。对 \(v\ge2t\) 将热时长先降至 \(v/2\)，依次将两根 \(v\) 横轴改至 \(v/2\)，每次换轴后可将热时长再降至 \(v/2\)。于是
\[
 D(v)\le v B_{t,v}(v/2)+v B_{t,v/2}(v/2)+D(v/2)
               \le 3(v/t)b(t)+D(v/2).
\]
当 \(t\le v<2t\) 时改将热时长与两横轴都降至 \(t\)，得 \(D(v)\le 6b(t)+S_\square(t)\)。故 \(D(M)\le C (M/t)b(t)+S_\square(t)\)。

现在
\[
 tM^3 P(t,M,M,M)
   = t M^3P(t,\infty,M,M)+D(M).
\]
这是沿第二轴直接扣真空。再把右侧第一项的两根 \(M\) 依次伸到无限，每次按 (P3) 费至多 \(tM^3 b(t)/(t^2 M^2)=(M/t)b(t)\)。于是
\[
 0\le P(t,{\bf L})-p(t)\le P(t,M,M,M)-p(t)
        \le {C b(t)\over t^2 M^2}+{S_\square(t)\over t M^3}.
\]
另一端，按 (P3) 逐根打开，\(0\le P(\infty,{\bf L})\le3 b(t)/(t^2 M^2)\)。用 \(S/(tV)=P(t,{\bf L})-P(\infty,{\bf L})\) 即得 (N4)。

固定 \(h\) 时 \(b(t)\) 有界，\(S_\square(t)\le C(1+\log(1+\log(1/t)))^P\) 对充分小 \(t\) 成立，由 [FOUR](FOUR.md) 及有界位移的同一有效段得出。故 (N4) 与 (H1) 给 (N3) 首行。若空间边长随 \(t\) 变化，首行仍适用于 \(t/M\to0\) 且 \(S_\square(t)(t/M)^3\to0\)。固定空间上按 [HOT §3](HOT.md) 的割线论证还得到平均无量纲热能 \(t\,E_tE\sim3 c_1 V/t^3\) 及热熵 \(H\sim4 c_1 V/t^3\)。

## 2　从正迹读出两侧计数

令 \(a=c_1V>0\)。按正迹，
\(\log{\cal N}(E)\le tE+S(t)\)，取 \(t=(3a/E)^{1/4}\) 给所需上端。

对任意 \(0<\epsilon<1/2\)，热概率 \(\mathbb P_t(j)=e^{-t E_j-S(t)}\) 下，取足够小的固定 \(\eta>0\)。则
\[
 \log\mathbb P_t\{E_j\ge3a(1+\epsilon)t^{-4}\}
    \le S((1-\eta)t)-S(t)-3a\eta(1+\epsilon)t^{-3}
    \le -c_\epsilon t^{-3}.
\]
因 \((1-\eta)^{-3}=1+3\eta+O(\eta^2)\)。下尾用 \(1+\eta\) 和 \(1-\epsilon\) 同样。故落在这两个端点之间的权重趋一。每项至多
\(\exp[-3a(1-\epsilon)t^{-3}-S(t)]\)。取
\(E=3a(1+\epsilon)t^{-4}\)，得
\(\log{\cal N}(E)\ge S(t)+3a(1-\epsilon)t^{-3}+o(1)\)。
最后令 \(\epsilon\downarrow0\)。由计数非减，把两侧在 \(1\pm\epsilon\) 倍能量处反解给第三行，整数重数不需简单性。

**回传边界。** (N4) 的相对误差同时含 \(b(t)\) 和方盒对数迹。在长时间上如果两者不受控，单凭 (N3) 的高能首项不能推出任何低谱空窗。
