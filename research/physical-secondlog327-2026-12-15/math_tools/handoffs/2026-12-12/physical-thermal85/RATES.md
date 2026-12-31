# 从一次外幂验收到整数平台和更大的指数

[PAIR](PAIR.md)、[CUBE](CUBE.md)、[THREE](THREE.md) 给出的外幂检验还可以用来启动 [FROZEN](FROZEN.md) 和 [COUNT](COUNT.md)。本页区分验收时允许的低态数 \(k\) 与最终平台整数 \(\ell\)。两者未必相同。

## 1　一次输入

令 \(h=k+1\)。下列两种检验任取一种，\(T>0,\ 0<\theta<1\) 固定。

* 使用[原整数表](../physical-cooling85/EXTERIOR.md)和[矩扩张](../physical-cooling85/MOMENTS.md)，有 \(C_k M(T)\le\theta\)。例如 [THREE (W6)](THREE.md) 用 \(T=Bu\)，[CUBE (G6)](CUBE.md) 用 \(T=BX\)，两者均可取 \(\theta=1/2\)。
* 使用[短表](../physical-cooling85/SMALL.md)，有 \(C'_k M_{\rm s}(T)\le\theta\)。例如 [PAIR (A4)](PAIR.md) 用 \(T=X\)。

在同一张表上，两法都给 [FROZEN](FROZEN.md) 的整数极限 \(1\le\ell\le k\)。记 \(m=\liminf_{r\to\infty} E_{\ell+1}(r,r,r)\)。令 \(a=-(\log\theta)/T\)。则
\[
 \boxed{\quad m\ge\frac a{h-\ell},\qquad
      \gamma_-\ge
       \begin{cases}
            a/k,&\ell=1,\\
            a/[2(h-\ell)],&\ell\ge2,
       \end{cases}\qquad
      \Delta_\xi\ge \frac a{h-\ell} .\quad}                        \tag{V1}
\]
这里 \(\gamma_-=\liminf_{t\to\infty}-t^{-1}\log e_P(t)\)。第二式只需同轮 [CROWD (C3)](../physical-angle85/CROWD.md) 和下文第 2 节所用输入。末式用[同轮刚性 (R3)](../physical-angle85/RIGID.md)对实际原提取的相接口。若不使用该接口，直接把第二式的压力率送回[原窗 (7)](../physical-cone83/CONE.md)即可。

## 2　证明

以 \(T_j=2^j T\) 记加倍列。由外幂递推，在相应整表或短表上有
\[
              \delta_h(T_j;{\bf L})\le C^{-1}e^{-aT_j},
\]
其中 \(C\) 为所用的 \(C_k\) 或 \(C'_k\)。在[外幂 (55)](../physical-cooling85/EXTERIOR.md)中选
\(l=\lfloor\exp(aT_j/(2D))\rfloor\)，按 [矩估计 (57)](../physical-cooling85/MOMENTS.md) 或 [短表 (70)](../physical-cooling85/SMALL.md) 给
\(\delta_h(T_j;lT_j,Y,Z)\le C_1(1+l)^D e^{-aT_j}\)，其中 \(Y,Z\in\{T_j,2T_j\}\)。相应每项压强增量乘 \(T_j^4\) 至多为 \(C_2/l\)。逐次扩大三条有限轴再望远镜，得
\[
             b(T_j)=T_j^4 P(\infty,T_j,T_j,T_j)
                           \le C_3 e^{-aT_j/(2D)} .
\]
对 \(T_j\le v\le 2 T_j\)，由压强单调得 \(b(v)\le16 b(T_j)\)。故 [同轮整数边界 (34)–(36)](../physical-cooling85/BARRIER.md) 保证整数极限 \(\ell\ge1\)。在 \(T_j\) 立方上，前 \(k\) 项之后的概率至多 \((h!\delta_h)^{1/k}\to0\)。首概率至少为 \((1-o(1))/k\)。所以 \(Z(T_j^4)=\exp(b(T_j)+S_{T_j^3}(T_j))\le k+o(1)\)，得 \(\ell\le k\)。

用[同轮整数尺度估计 (C4)](../physical-angle85/CROWD.md)，前 \(\ell\) 项的概率在 \(T_j\) 立方都趋于 \(1/\ell\)。再用[固定比例极限 (R1)](../physical-angle85/RIGID.md)，编号 \(\ell+1,\ldots,h\) 都有阈值 \(m\)。由于 \(\delta_h\) 至少为最前 \(h\) 项的乘积，若 \(m<\infty\)，
\[
       a\le\liminf_j -T_j^{-1}\log\delta_h(T_j;T_j,T_j,T_j)
          \le(h-\ell)m .
\]
若 \(m=\infty\) 此下端自动成立。至此得到 (V1) 第一式。此处用到了刚性中的能级极限，未用它第 5 节的原相外幂接口。[CROWD (C3)](../physical-angle85/CROWD.md) 和[刚性 (R3)](../physical-angle85/RIGID.md) 分别给后两式。

## 3　不预知 \(\ell\) 的数值

对所有可能 \(\ell\)，有
\[
     \gamma_-\ge\frac{a}{\max(k,2k-2)},\qquad
                  \Delta_\xi\ge a/k.                               \tag{V2}
\]
特别 \(k=1,2\) 时只经热压也获得 \(a/k\)。由此有以下可选增强。

* [PAIR (A1)](PAIR.md) 对任意 \(k\) 的低温压力指数可改为
\[
                  \gamma_-\ge
              2^{-17}/[(1+H_0)h^3s] .
\]
这是因为 (A4) 可取 \(-\log\theta\ge(\log2)hB/5\)，再用该页第 3 节的 \(B\) 下端与 \(\max(k,2k-2)\le2k\)。原 (A2) 首行只用外幂长边控制，无须能级刚性。
* [PAIR §4](PAIR.md) 中 \(p\ge1/2,\ X/s\ge400000\) 时，压力和相均有至少 \((\log2)/(2X)>0.345/X\) 的率。这时 \(k=2\)，最终平台可以是 1 或 2。
* [CUBE §6](CUBE.md) 中 \(H\le\log2,\ J\le10^{-32}\) 时，\(k=2,\ B=128\)，压力和相均有至少 \((\log2)/(256 X)>0.0026953/X\) 的率。[THREE §7](THREE.md) 中 \(H\le\log2,\ J\le10^{-25}\) 时，把 \(X\) 换成 \(u\) 有相同结论。

由第一节没有必要在达到 (A1) 后再验收额外一段时长才能使用 [UNIFORM](UNIFORM.md)。已知平台后，可以选新的固定尺度和统一余量，转给产生该表的一列第一层聚点。但若要在原先的 \(X\) 上就写出区间余量，仍应按该页 (U1) 直接核实。
