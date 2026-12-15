# 二次幂下的压力系数与全热迹增长率

沿用 [DISK](DISK.md) 的记号，定义 \(g_j(u)=u^4P(u^{\times j},\infty^{4-j})\)。
于是 \(g_3=b,\ g_4=F\)，右边在 \(x=\log(u/u_0)\) 处取值。
由 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 存在
\[
          A=\lim_{u\to\infty}u^2P(u,\infty,\infty,\infty)\in[0,\infty).
\]
令 \(t_*>0\) 为 \(t_*\tanh t_*=1\) 的唯一根，置
\[
             \gamma=4+8t_*^2/\pi^2=5.16659\ldots<5.16660 .
\]
无额外冷端输入，得到
\[
 \boxed{\quad
    \limsup_{x\to\infty}\frac{F'(x)}{2u^2}\le \gamma A,\qquad
    \limsup_{x\to\infty}\frac{F(x)}{u^2}\le\gamma A .
       \quad}                                                      \tag{A1}
\]
直接用 [CUBIC (C6)](../physical-dimension86/CUBIC.md) 逐项积分给第二式的常数 6。
本页降低的是普通全配分的系数。
三紧轴压力 \(b\) 仍有 \(\limsup b/u^2\le3A\)，没有证明 \(A=0\)。

## 1　各根长边分别估计

固定 \(1\le j\le3\) 和 \(j\) 个正比率 \(a_i\)。
则
\[
       \limsup_{u\to\infty} u^2P(ua_1,\ldots,ua_j,\infty^{4-j})
                   \le A\sum_{i=1}^j a_i^{-2}.                  \tag{A2}
\]
\(j=1\) 为定义。固定 \(S>0\)，在已有一根无穷的情况下用 (P3)，
从 \(S\) 延到 \(ua_1\)，多付的压力相对去掉该根后的值至多为
\((S/(ua_1))^2 P(S,ua_2,\ldots,\infty^{4-j})\)。
先取 \(u\to\infty\) 上极限，由实表在无穷端连续性得到
\(a_1^{-2}S^2P(S,\infty^3)\)，最后令 \(S\to\infty\)。
其余各根用归纳假设。正紧比率上这些量一致有界，由各轴单调和固定比率 (A2) 可知。
所以固定 \(v\) 有
\[
             \limsup_{x\to\infty}u^{-2} B_x(v)
                         \le A(v^{-1}+2v).                        \tag{A3}
\]

## 2　直接留在立方

这里把 (D2) 的边值范围放宽到正紧区间 \([c,C]\)，且只要求 \(k>0\)。
其证明只到 (D2) 为止，未用 (D1) 或 \(r\ge3k\)，故原样有效。
选 \({\mathbb E}v=1\)。此时四根相等，在第 2 节的平均式中
\(\overline{\lambda_i}=G_r=F'/4\)，直接给无条件微分式
\[
     \boxed{\quad (1+k)F'/4\le {\mathbb E}[\omega B_x(v)] .\quad}   \tag{A4}
\]
注意 \(1+k={\mathbb E}(\omega v)\)。先保持正紧范围，在 (A4)
用 (A3) 及一致上端，得
\[
         \limsup \frac{F'}{2u^2}
          \le A\left(4+2\frac{{\mathbb E}(\omega/v)}
                                   {{\mathbb E}(\omega v)}\right).
\]

令 \(m=\tanh t_*,\ \sigma=4t_*^2/\pi^2\)，取
\[
              v(\theta)=\frac{m}{\sqrt{\sigma}}\,
                  \frac{\cos(\theta/2)}
                        {\sqrt{1-m^2\cos^2(\theta/2)}} ,
                        \qquad -\pi\le\theta\le\pi .
\]
用 \(z=\sin(\theta/2)\) 在半弧上换元，得
\[
 {\mathbb E}v=\frac{2}{\pi\sqrt{\sigma}}\operatorname{artanh}m=1 .
\]
\(v\) 对 \(\cos\theta\) 严格递增，故 \(k>0\)。
\(v\) 在 \(\pm\pi\) 为零，先以 \(v_\epsilon=(v+\epsilon)/(1+\epsilon)\)
应用 (A4) 并取长时上极限，之后令 \(\epsilon\downarrow0\)。
因 \(\omega/v\) 在端点趋零，受控收敛适用。
写 \(D(z)=1-m^2+m^2z^2\)，则
\[
 {\mathbb E}(\omega/v)-\sigma{\mathbb E}(\omega v)
  =\frac{4\sqrt{\sigma}}{\pi m}
          \int_0^1(2\sqrt{D(z)}-1/\sqrt{D(z)})\,dz
  =\frac{4\sqrt{\sigma}}{\pi m}(1-m\operatorname{artanh}m)=0 .
\]
由此得 (A1) 第一式。对任意 \(\epsilon>0\) 取充分晚的
\(F'\le 2u^2(\gamma A+\epsilon)\) 积分，得到第二式。

此比值在仅用 (A3) 的 (A4) 中已经最小。
确实，设 \(\lambda=2\sigma/m^2\)，则 \(\omega/v^2=\lambda-\sigma\omega\)
几乎处处。对任意正边值 \(w\) 且 \({\mathbb E}w=1\)，
函数 \(\omega/w+(\lambda-\sigma\omega)w\) 在上述 \(v\) 处逐点最小。
积分即得 \({\mathbb E}(\omega/w)\ge\sigma{\mathbb E}(\omega w)\)。
最优性只在本节所列的放缩内。

## 3　同一裸参数下的可查后果

取 \(L>1\)，同四体积的长盒差
\[
      J_L(x)=\log Z(Lu,u,u,u)-F(x+\tfrac14\log L)
\]
在原裸格可用等体积整数边，或按形状极限取值。
因为 \(b/u^2\ge u^2P(u,\infty^3)\ge A\)，
\[
    \liminf_{x\to\infty} \frac{J_L(x)}{u^2}
                                \ge(L-\gamma\sqrt L)A .
\]
任一固定 \(L>\gamma^2\) 的此下极限非正，即得 \(A=0\)，继而
\(g_j=o(u^2)\) 对全部 \(j\) 成立。等四体积整数盒例如可用
\(L=(7/3)^4\)，短边为 \(81n\)，长边为 \(2401n\)，另一盒四边各为 \(189n\)。
这里尚无真实输入验证该下极限。对于整段的 \(J_L\) 上端，
[第 91 轮 BALANCE 第 2 节](../physical-pressure91/BALANCE.md) 另有直接结论。
