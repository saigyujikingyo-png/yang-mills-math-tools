# 一段固定倍率足以把指数空间误差传回原方体

[FROZEN](FROZEN.md) 在一张有整数平台的实形状表上固定一条周期。本页把其中的 (B5) 改成对一族表一致，只需在有限物理区间上验收一次。这样在原来的限序中可以让 \(t_R\) 随原 \(R\) 改变，并把[一般的短迹误差 (P9)](PRESSURE.md)压到常数或指数阶。

## 1　一个充分输入

采用[短外幂 (70)](../physical-cooling85/SMALL.md) 和[连续倍率 (75)](../physical-cooling85/RANK.md)。只用实形状部分，不用该页原窗秩的物理下端。固定 \(k\ge1,\ h=k+1,\ L=2(h+1)\)，\(D,C'_k\) 按 [PAIR §2](PAIR.md)。取 \(s,\alpha>0\)。设
\[
 C'_k\sup_{\mathbf x\in[1,L]^3}
        \delta(v;v\mathbf x)\le e^{-\alpha v}
                                  \qquad(s\le v\le 2s).             \tag{U1}
\]
\(\delta\) 是相应的 \(h\) 阶初等对称和。一族实形状表若有共同的 (U1)，以下常数仅依赖这几个参数。

* 若一张第二层聚点 \(P\) 进入 [FROZEN](FROZEN.md) 所述的整数平台，按该页 (B2) 的最初一步和[比较尺度 (C4)](../physical-angle85/CROWD.md)，可选固定 \(s,\alpha\) 使 (U1) 有严格余量。沿取到 \(P\) 的同一列第一层聚点，(U1) 对所有充分大的原 \(R\) 成立，因为 [EXTERIOR (44)](../physical-cooling85/EXTERIOR.md) 由固定实紧集上的普通迹比计算 \(\delta\)。这里不用每张第一层表分别到达平台的未知时间。
* 也可直接在 [PAIR (A4)](PAIR.md) 中，仅将第一行的 \(L\) 换成 \(2L\)，保持 \(C'_k\) 不变。取本页 \(s=X\)。在 \(X\le v\le2X\) 和全部所需横截面，(A3) 于 \(u=X/B\) 的上端仍成立。升至 \(v/u\ge B\) 次幂后，\(C'_k\delta\le\theta<1\)。于是可取 \(\alpha<-\log\theta/(2X)\)。特别地，[PAIR (A1)](PAIR.md) 的长宽比再乘八就足够。本页与 (A1) 收费不同，本页要控制所有 \(v\) 的压强误差。

## 2　在任一条固定周期上转用递推

先用 (75) 从 (U1) 得所有 \(v\ge s\) 同一式。给定 \(r\ge t\ge 2s\)，选整数 \(n\ge0\) 使
\[
                  w=2^{-n} r\in(t/2,t].
\]
此时 \(t/w\in[1,2)\)，故 \(\delta(w;t,wx,wy)\le (C'_k)^{-1}e^{-\alpha w}\) 对所有 \(x,y\in[1,L]\) 成立。只扩张后两根横轴，\(t\) 保持不变。和 (75) 完全相同的归纳每一步只用两次扩张。因此
\[
 C'_k\sup_{x,y\in[1,L]}\delta(r;t,rx,ry)\le e^{-\alpha r}
                          \qquad(r\ge t\ge2s).
\]
这里 \(w\) 只在这次推出 \(r\) 时选定。尽管 \(t\) 可以比最终 \(r\) 短很多，它始终是未改变的横向周期。

应用[短空间长边估计 (70)](../physical-cooling85/SMALL.md) 于整数 \(l\ge h\)，取 \(j=D(l-h)\)，得到
\(\delta(r;t,lr,Y)\le C(1+l)^D e^{-\alpha r}\)，其中 \(Y\in\{r,2r\}\)。于是按 [FROZEN §2](FROZEN.md) 取 \(l=\lfloor e^{\alpha r/(2D)}\rfloor\)，放开两根横轴。对没有固定周期的原三轴表也作同一计算，这次在 (55) 的差中其余两根都取 \(r\) 或 \(2r\)，依次放开三根。得到
\[
 \begin{split}
  t r^3\,[P(t,\infty,r,r)-P(t,\infty,\infty,\infty)]
       &\le C e^{-c r},\\
                  r^4 P(\infty,r,r,r)&\le C e^{-c r}.
 \end{split}
\]
两式在 \(r\ge\max(t,r_0),\ t\ge2s\) 上成立，可取 \(c=\alpha/(2D)\)，\(r_0\) 同样只依赖初始参数。和 (B3) 合用得到
\[
 \boxed{\quad
  -C e^{-cr}\le S_{r,r,r}(t)-r^3 e_P(t)
                     \le \log k+C e^{-cr} .\quad}                 \tag{U2}
\]
这个版本不需证明任何第一层表的真空数就是 \(k\)。若某表在很晚才丢掉若干个低态，(U2) 也不会失效。

## 3　先固定原盒再取细化

沿 (U1) 转移得到的原盒子列，每个原 \(R\) 固定后以产生相应第一层表的同一细格子列计算，令 \(r=R,\ 2s\le t_R\le R\)。由 [P1–P2](PRESSURE.md) 和 (U2)，有
\[
 -C e^{-cR}\le\lim_N
    [S_{R,N}(t_R)-R^3 e_{R,N}(t_R)]
              \le\log k+C e^{-cR}.                              \tag{U3}
\]
这里 \(N\) 按所选细化子列。对非整数时间，可取相应的原格对齐逼近。没有把 (U3) 用在任意指定的联合对角线上。

若 \(t_R\sim C_0\log R\) 且在这些第一层表上 \(e_{P_R}(t_R)\le R^{-\delta+o(1)}\)，则以 \(J_R(t_R)\le S_R(t_R)\) 及[低窗 (7)–(9)](../physical-cone83/CONE.md) 得
\[
      \Delta_\xi\ge
       \begin{cases}
              \delta/C_0, & k=1,\\
              \min(\delta,3)/C_0,& k\ge2 .
       \end{cases}
\]
若用同列裸格上端代替 \(e_{P_R}(t_R)\)，对每盒任意细的该细化子列有此上端就够。与一般 (P9) 的 \(\min(\delta,2)\) 比，这里增用了 (U1)。这个输入本身已经有正指数的充分性。上式说明在一份另行测得的更精细压力上端下，空间误差是否还会限制可转移的物理率。
