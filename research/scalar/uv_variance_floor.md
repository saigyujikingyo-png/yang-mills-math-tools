# OPE 对同一短距起点的尾预算也有下界

固定一个原真空相、\(0<\theta<1\)、\(a>0\) 和参考物理长度（下式取为一）。从 \(t\downarrow0\) 出发，可以任意选 \(0<b=b(t)\le at\)，然后在每个区间 \([t,U]\) 内冻结这个 \(b\)，其中 \(U=t^\theta\)。取 \(n\ge1\) 次时间差。令 \(d=8+4k\) 对应点源 \(S^k T_{00}\) 或 \(S^kY\)，\(d=5\) 对应[零动量时空对角差](uv_rest_anchor.md)。在该源的时间倾斜下有
\[
 \liminf_{t\downarrow0}\ \sup_{t\le u\le t^\theta}
            u^2\operatorname{Var}_{u,b(t)}(E)\ \ge d+2n . \tag{1}
\]
在静止读者中 \(E=m\)。所以一次差的每个这样的短距窗口，其质量方差预算上确界至少为 \(7-o(1)\)。点 \(T_{00}\) 的一次差则有更直接对应原锚点的结果
\[
 \liminf_{t\downarrow0}\sup_{t\le u\le t^\theta}
 u^2\operatorname{Var}_{u,b(t)}(m)\ \ge 2 .
 \tag{2}
\]
在 \(S^k T_{00}\) 上，(2) 右侧可换成 \(2+4k\)。这些下端来自真实紫外壳，适用于先任意缩小 \(t\) 再选择微小 \(b\) 的方案。[点能量的紫外下端与 OPE 上端](uv_point_anchor.md) · [原一次差的壳内方差上控](energy_casimir_doubling.md)

## 三个固定传播读数即可检验有限窗口

写 \(C=C_{b,n}\)，\(e(u)=-(\log C)'(u)\)。指数倾斜给 \((\log C)''=\operatorname{Var}(E)\)，故精确有
\[
 \log[C(t)/C(U)]-(U-t)e(U)
   =\int_t^U(s-t)\operatorname{Var}_{s,b}(E)ds .
\]
定义 \(J_b=\log[(U+b)/(t+b)]-(U-t)/(U+b)\)，\(J_0>0\)。由 \(e(U)\le 2\log[C(U/2)/C(U)]/U\) 得
\[
 \sup_{t\le s\le U}s^2\operatorname{Var}_{s,b}(E)\ge
 \frac{\log[C(t)/C(U)]-2(1-t/U)\log[C(U/2)/C(U)]}{J_0}. \tag{3}
\]
这里只需三个不同的传播时刻，每个都用同一缓冲时间差。若已有 \(\operatorname{Var}(E)\le h/(s+b)^2+\operatorname{Var}(m)\)，从分子再减 \(h J_b\)，即得质量方差上确界的下端。原点能量一次差取 \(h=8\)：类时壳内的能量方差至多 \(8/(s+b)^2\)，各壳条件能量均值对质量为 1-Lipschitz。重加权 \(s_{\rm mass}^{2k}\) 不改变任何正壳的条件概率。

## 两个尺度端点足以推出极限

令 \(D=d+2n\)，\(v\) 是任一足够短的传播时距，\(0<b\le av\)。在正谱区间 \(E\in[1/v,2/v]\) 上，\(1-e^{-bE}\) 有统一的正下端常数乘 \(bE\)。用该带的迹壳下界，以及全谱 \(1-e^{-bE}\le bE\) 和较短正时距的 OPE 上界，得
\[
 c\frac{v^{-D}}{\log^2(1/v)}\le C_{b,n}(v)/b^{2n}
       \le C_\epsilon v^{-D-\epsilon}.
\]
因此 \(\log[C(t)/C(U)]=D\log(U/t)+o(\log(1/t))\)，对 \(b\le at\) 一致，并有 \(\log[C(U/2)/C(U)]=o(\log(1/t))\)。由 \(J_0\sim\log(U/t)\) 得 (1)。在此窗口 \(J_b/J_0\to1\)，于是点能量一次差得到 (2)。这些量均已无量纲化。也可取固定 \(U>0\) 得相同下端。

**对正向搜索的后果。** 点能量一次差若依靠共同预算 \(u^2\operatorname{Var}(m)\le\gamma\) 与 \(A>2^\gamma\) 定隙，OPE 对原读者保证的是任一严格小于 4 的锚点门槛；若预定 \(\gamma<2\)，则从所有充分短的 \(t\) 出发，预算必已在 \([t,t^\theta]\) 内失效。对静止一次差，共同预算门槛与可保证的锚点端值相应为 7 与 128。某个中间物理尺度仍可获得严格正裕量，逐段变化的预算也要按其实际加权和评价。(1)–(3) 只给局部预算的必要下端，不能由此推出谱隙的任一方向。
