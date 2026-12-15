# 半边长时只需移动平均

沿用 [ENDPOINT](ENDPOINT.md) 的实表、\(X,D\)、\(x=\log(u/u_0)\) 和 \(\ell=\log 2\)，另用 [有序根导数 (21)](PROJECTION.md)。不预设 \(X\) 有界，也不预设任何未平均的三时长误差上端。记 \(g=XD\)。则
\[
 \boxed{\quad
       \limsup_{x\to\infty}\int_x^{x+\ell}g(s)\,ds < 2^{-63}
          \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .
       \quad}                                                      \tag{43}
\]
同时有 [整数定理 (2)](../physical-integer104/README.md) 的同一整数。时间是边长的一半。本页用平均本身取得 (38) 所需的固定前部，不使用作用插入的斜率。输入尚未在生产格上验证。

## 1　先排除能量跨越

令 \(e=2^{-63}\)。在充分晚的每个长 \(\ell\) 区间中，\(\int g\le e\)。由 [CUBE (1)](CUBE.md) 和 \(b(x-s)\ge e^{-4s} b(x)\) 对 \(s\ge0\) 成立（只用全无限减法后的压强逐轴非增），
\[
       b(x)\le1764\sqrt{8e/(1-2^{-8})}<5200\sqrt e .
\]
因此以 \(u/2\) 为时间单位的有序能量 \(\omega_i\) 满足
\[
               |\omega_i'|\le7\omega_i+1/1024
\]
几乎处处。这里用 (21) 中的 \(48 b(x-\ell)\)，没有 \(\log X\) 费用。

对任一晚处 \(x\)，在 \([x-1/16,x]\) 取 \(x_0\) 使 \(g(x_0)\le16e\)。由上式积分，
\[
      \tfrac58\omega_i(x_0)-1/1024
        \le\omega_i(x)\le\tfrac85\omega_i(x_0)+1/1024 .
\]
在 \(x_0\) 用 [CUBE (2)](CUBE.md) 的 \(y_i=k e^{-\omega_i}\)。因 \(k\le1+\sqrt{g(x_0)}\)，\(y_i>1/2\) 时 \(|y_i-1|\le\sqrt{2g(x_0)}\)，故 \(\omega_i(x_0)\le1/16\)。其余 \(\sum e^{-\omega_i(x_0)}\le4g(x_0)\le64e\)，每个 \(\omega_i(x_0)>4\)。于是对每个晚处 \(x\)，前部能量低于 \(1/5\)，尾部高于 2。各有序根连续，故前部是同一批 \(m\ge1\) 个编号。没有声称这是同一群本征向量或同一真空相。

## 2　只在加长后的时间控制尾部熵

记 \(w_i=e^{-\omega_i(x)}\)。时间加倍后
\[
       \sum_{i>m} (1+2\omega_i(x)) w_i^2
                  \le 6\sum_{i>m} e^{-\omega_i(x_0)}
                  \le384e .                                     \tag{44}
\]
确实 \((1+2v)e^{-2v/5}\le5\)，且 \(\exp(-8v/5)\le\exp(8/(5\cdot1024)-\omega_i(x_0))\)。没有用 \(\sum_{i>m}w_i\) 的点态上端。

令 \(M=\sum_{i\le m}w_i^2\ge m/2\)，\(R=\sum_{i>m}w_i^2\)，\(q_i=w_i^2/M\) 在前部。对当前点 \(x\) 用 (2)，每个前部 \(y_i=k w_i>1/2\)，故
\[
 \sum_{i\le m}(w_i^2-k^{-2})^2\le4\sum_{i\le m}(w_i-k^{-1})^2
                \le8g(x).
\]
均值最小化平方偏差，且 \(\log z\le z-1\)，所以
\[
 0\le\log m-H(q)\le m\sum_{i\le m}(q_i-1/m)^2\le 32g(x)/m .
\]
完整的时间 \(u\) 热熵 \(H(x)\) 与前部熵之差为
\[
  \log(1+R/M)-\frac{R}{M+R}\sum_{i\le m}2\omega_i q_i+
                     \frac{\sum_{i>m}2\omega_i w_i^2}{M+R}.
\]
由 (44) 其模至多 \(1536 e/m\)。代入 [立方配分的积分式](ENDPOINT.md) 得
\[
 |F(x)-\log m|\le
       \big[1536+4\cdot32/(1-2^{-4})\big]e/m<1700e/m ,
 \qquad |Z(u,u,u,u)-m|\le1800e .                                  \tag{45}
\]

## 3　用两个好点恢复普通实盒

对晚处二进 \(T\)，在 \(a\in[10T/11,T]\) 中选 \(g(a)+g(2a)\le22e\)，如 (41) 一样按 \(\log a\) 平均。此处用括号内的物理长度指点。由于两点的 \(g\) 都很小，那里 \(y_i>1/2\) 的编号恰为本页前部。因此 (36) 给 \(|X-m|\le176e\)。照 [ENDPOINT §2](ENDPOINT.md) 在 \(t=1/2,1,2,4\) 的三个相等空间轴取
\[
          Z(tu;u,u,u)
         \le(1+2000 e/m)^4 (m+176e+22\cdot22e)\le m+9000e .
\]
方形比较补齐顶点，中点反插值改用 (45)，得 \([a,2a]^4\) 上绝对误差至多 \(16(1800+9000)e<2^{18}e\)。因为 \(2^{18}2^{-63}=2^{21}2^{-66}\)，[ENDPOINT §3](ENDPOINT.md) 的全部后续常数不变，得 (43)。
