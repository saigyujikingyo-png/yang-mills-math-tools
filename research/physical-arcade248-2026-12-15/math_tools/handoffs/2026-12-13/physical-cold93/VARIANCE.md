# 从实际压力和平均热能中扣除同盒热方差

仍用 [TESTS 第 1 节](TESTS.md) 的固定边值。写
\[
   V(x)=M_r(x)-M(x)=\int_r^1{\rm Var}_{e^{-t w_i}/K_t}(w_i)\,dt\ge0,\quad
   \eta=(r-3k)/\beta,\quad \eta_0=r^4/3 .
\]
[有理复算](check.py) 给
\(.20836<\eta<.20838,\ \eta_0>.2267,\ 1-\eta/\eta_0>.081\)。
因此取 \(a=.20836\) 或任意固定 \(0\le a\le\eta\)。
定义
\[
 I_a(X)=I(X)-a\int_0^X V,\quad
 J_a(X)=J(X)-a\int_0^X V,\qquad
 I_a^*(X)=\sup_{0\le s\le X} I_a(s),\quad J_a^*(X)=\sup_{0\le s\le X}J_a(s).
\]
则 [TESTS (T3)](TESTS.md) 中的 \(I,J\) 可分别改用 \(I_a^*,J_a^*\)，
系数保持不变。也可改用
\(\int_0^X (b-aV)_+\) 或 \(\int_0^X (M-aV)_+\)。
在 (T4) 里直接以 \(I_a,J_a\) 代入即够，因该式只读一个端点。
这里的改进不要求 \(V\) 尖峰稀疏，扣款后有符号的原函数一般不预设单调。

## 1　不会抹掉整个积分量级

用同一个 \(r\)，把 [DISK](DISK.md) 的边值先改成常数 \(v=r\)。
此时 \(k=0\)，(D2) 直接是首指数上端，(D3)–(D6) 原样成立。
对应 \(\beta_0=3r^{-3}\)，故 (D6) 第一行给
\[
      I-\eta_0\int_0^X V\ge-O(1),\qquad
         I_a(X)\ge(1-a/\eta_0)I(X)-O(1)\ge .081 I(X)-O(1).        \tag{V1}
\]

回到原阶梯，在 (D5) 中保留
\(L_b-b[\beta-3(r+k)]/4\)。
[两步增长 (53)](../physical-pressure91/KINETIC.md) 给
\[
 L_b-b[\beta-3(r+k)]/4
 \ \ge\delta\,b,\quad
 \delta={\mathbb E}\left[
  \Psi\int_0^{-\log v}
    \left(\frac1{3e^{2s}-3+e^{-2s}}-e^{-4s}\right)ds\right]>0 .
\]
被积函数在 \(s>0\) 严格为正，因为差号对应
\(e^{4s}-(3e^{2s}-3+e^{-2s})=(e^{2s}-1)^3/e^{2s}>0\)。
有正测度的弧满足 \(v<1,\ \Psi>0\)。于是
\[
 \begin{split}
 I_a+C_0&\ge q^{-1}\log K+(1/4+\delta/\beta)b+W/\beta,\\
 J_a+C_1&\ge (q^{-1}-1/4)\log K+(\delta/\beta)b+W/\beta.          \tag{V2}
 \end{split}
\]
特别是 \(F(X)=b(X)+\log K(X)\le C[J_a(X)+C_1]\)。
又 \(I_a-J_a=(F-F(0))/4\)，故
\(I(X)\le C'[1+J_a(X)+|C_1|]\)。
还可以保留 [TESTS (T2)](TESTS.md) 的次项。令 \(D=I,J\)，对应
\(p=q^{-1},\kappa\)，\(T=D_a^*(X)\)。由上述界 \(D(X)\le C(1+T)\)。
若 \(0<a<\eta\)，置 \(r_0=a/\eta\)。因为
\(D_a=(1-r_0)D+r_0D_\eta\)，在 (T2) 的每个 \(n\le D<n+1\) 分段上有
\[
 \log K\le C+\frac1p
      \min\big(n,\,(T-(1-r_0)n)/r_0\big).
\]
第一项的单位误差已计入常数。这个上端的指数在 \(n\le T\) 和 \(n>T\)
两侧都按几何级数衰减。代入 (T2) 证明的 \(Z_n\)，再将删去的
\(O((1+T)\log(2+T))\) 总长度加回，得 \(X\le C'(1+T)e^{T/p}\)。
所以 \(T\ge p(\log X-\log\log X)-O(1)\)，包括推荐的 \(a=.20836\)。
在端点 \(a=\eta\) 每段仍有 \(\log K\le T/p+C\)，求和给
\(X\le C''(1+T)^2e^{T/p}\)，只将次项换成 \(2\log\log X\)，首项仍足够 (T3)。
\(a=0\) 是 (T2) 本身。
取正部积分时这些上确界只会被增大；不扣款的上端也分别覆盖扣款后的上端。

## 2　有限盒与真空抵消

在固定空间 \(u^3\) 上，令 \(z(t,x)=\log Z(tu,u,u,u)\)。
有
\[
        V(x)=\partial_tz(1,x)-\partial_t z(r,x).
\]
任意共同四体积项都是 \(t\) 的线性函数，已在差中完全消去。
例如固定 \(0<\epsilon<(1-r)/2\)，可以使用下端
\[
 V_\epsilon(x)=
 \frac{z(1,x)-z(1-\epsilon,x)-z(r+\epsilon,x)+z(r,x)}{\epsilon}
                         \ \in[0,V(x)] .
\]
这是同一空间上两条不交割线的斜率差，依凸性成立。
先在连续极限读取各有限形状，\(V_\epsilon\) 也可逐点换成任意有理
\(r'\in[r,1-2\epsilon]\) 的同式，仍是 \(V\) 的下端。
不必在有限格对整步热时长求导。取有理数后，可把四个时间统一对齐到同一格网，
总时间分别相等，体积项在原裸格精确抵消。用这些下端扣款时，上述充分条件照样有效。

为同时绕开 \(b\) 的无限边，固定 \(X\) 后取
\(m=\lceil(X\log(2+X))^{1/4}\rceil,\ L=m^4,\ h=\log m\)，令
\[
   R_L(x)=L^{-1}\,[z(L,x)-F(x+h)]_+ .
\]
以下只需要同一批有限普通盒，
\[
   \liminf_{X\to\infty}
   \frac{\displaystyle\sup_{0\le s\le X}
       \int_0^s ( R_L(x)-a V_\epsilon(x))\,dx}{\log X}\le .27029
        \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0 .            \tag{V3}
\]
确实，[FINITE (75)](../physical-pressure91/FINITE.md) 给出
\(\int_0^X |R_L-b|\le o(1)[1+I(X)]\)。
由 (V1)，当 (V3) 分子沿一列为 \(O(\log X)\) 时可吸收这个余项，
得 \(I(X)=O(\log X)\) 且替换误差为 \(o(\log X)\)。
所以 \(I_a^*(X)\) 的充分条件成立。
每个 \(X\) 的全部长度先固定，原格细化和指定扩盒后才增大 \(X\)。
若在固定裸位移读取，则依赖
[尺度律 (R1)](../physical-renorm91/SCALING.md)，把全部 \(x\)
同时对应到 \(h_{\rm bare}=-c_Gx\)，每次比较都用同一裸参数。
该额外读法不参与 (V1)–(V2) 的证明。
