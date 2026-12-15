# 局部线性递推

采用 [DISK](DISK.md) 同一张表和记号。记
\(I_{l,h}=\int_l^h b,\ J_{l,h}=\int_l^h M\)。
对 \(0<\eta\le1,\ h-l\ge2\)，有无附加长时假设的
\[
 \boxed{\qquad I_{l,h}\le \eta I_{l-2,l}
                      +10^5\eta^{-1} J_{l-1,h} .\qquad}          \tag{L1}
\]
因此 [第 91 轮不对称带 (61)](../physical-pressure91/STRIP.md) 对热能的
\(D(1+D)^{3/2}\) 可改成一次的 \(D\)，左侧起始损失也只需两单位长度。

## 1　输入和小圆弧

[两步增长 (53)](../physical-pressure91/KINETIC.md) 给出
\(b(x+t)\le(3e^{2t}-3+e^{-2t})b(x)\) 对 \(t\ge0\) 成立。
当 \(h-l\ge2\) 时，
\[
 I_{l,h}\ge b(h)\int_0^2\frac{dt}{3e^{2t}-3+e^{-2t}}
             \ge \tfrac27 b(h).
                                                                    \tag{L2}
\]
积分延到无穷，代 \(z=e^{-2t}\) 得
\(\tfrac12\int_0^1 dz/(3-3z+z^2)=\pi/(6\sqrt3)\)。
尾至多 \(e^{-4}/2<.01\)。另由 \(e^{-4x}b(x)\) 非增有
\(b(s)\le5 I_{s-1,s}\)。

令 \(y=\pi-|\theta|\in[0,\pi]\)，在 \(0\le y\le t\) 取 \(v=1/2\)，
其余取 1，\(0<t\le1/10\)。
[DISK (D3) 至 (D5)](DISK.md) 的各量为
\[
 \begin{gathered}
 d=t/(2\pi),\quad r=1-d,\quad k=\sin(t)/(2\pi),\quad
 z=d-k\le d\,t^2/6,\quad 0<3k<r,\\
 \beta=3+42z,\qquad 4\alpha-\beta=4d-45z\ge 3.925d,\qquad
 L_b(l)=48z I_{l-\log 2,l}\le7d^2 I_{l-2,l}.
 \end{gathered}
\]
弧靠近 \(\omega\) 的零点，故 \(L_b\) 只花三阶代价。

## 2　起点改为热能

写 \(a=-\log r\le2d<1/20,\ E=I_{l-2,l}\)。
在 \([l-a,l]\)，由上面的单位段估计和
[横向首指数界](../physical-seed89/CROSSING.md)，有
\[
   b(s)\le5E,\qquad -b'(s)\le 96 b(s-\log2)\le480 E
                      \qquad\text{几乎处处}.
\]
因为 \(a+\log2+1<2\)，上述长度一的段全在 \([l-2,l]\)。
在时长 \(ru\) 的立方出发，把其余三边从 \(ru\) 伸到 \(u\)。
由[沿首指数积分 (20)](../physical-seed89/THREE.md) 的普通配分上端，
\[
 \begin{split}
 G(r,l)-F(l)
   &\le F(l-a)-F(l)+(e^{3a}-1)b(l-a)\\
   &\le 4J_{l-1,l}-4a b(l-a)+960a^2 E+(3a+6a^2)b(l-a)\\
   &\le 4J_{l-1,l}+990a^2 E .
 \end{split}
\]
第二行用 \(\int_{l-a}^l b\ge a b(l-a)-240a^2 E\) 和 \(e^{3a}-1\le3a+6a^2\)。
于是
\[
     H(l)\le \alpha F(l)+4J_{l-1,l}+4000d^2 E,\qquad
     H(h)\ge \alpha F(h)-d b(h).
\]
把这两端代 (D4)，用 \(F(h)-F(l)=4(I_{l,h}-J_{l,h})\)，得
\[
        (4d-45z)I_{l,h}
         \le4\alpha J_{l,h}+4J_{l-1,l}+4000d^2 E+d b(h).
\]
因 \(\alpha\le1\) 和 (L2)，左侧吸收末项后至少剩 \(.425d I_{l,h}\)。
取 \(d=\eta/10^4\) 即得 (L1)。

## 3　由热能上端传给压力

取 \(0<\eta<1\)。令 \(D(x)=\int_{x-3}^x M\)，
\(A(x)=\int_{x-2}^x b\)。对 \(x\ge2\)，取 \(n=\lfloor x/2\rfloor\)，则
\[
 b(x)\le\tfrac72 A(x)\le\tfrac72
  \left(\eta^n\!\!\sup_{s\in[0,2]} A(s)
       +10^5\eta^{-1}\!\!\sum_{j=0}^{n-1}\eta^j D(x-2j)\right).   \tag{L3}
\]
任意实数 \(\nu,p\)，只要
\(D(x)=O(e^{\nu x}(1+x)^p)\)，就有相同的 \(b\) 上端。
取 \(\eta<\min(1,e^{2\nu})\) 后，求和中多项式比至多
\((1+2j)^{|p|}\)，几何级数收敛。
若原上端为小 \(o\)，固定有限段和尾段分开，同样传递小 \(o\)。
例如任意 \(\nu<2\) 的长度三热能积分 \(O(u^\nu)\)
都足以把通用 \(b=O(u^2)\) 的幂降到 \(\nu\)。

反向在 \(\nu>0\) 时也成立，因 \(F(x)\le F(0)+4I(x)\) 与
\(J(x)=I(x)+(F(0)-F(x))/4\le I(x)+F(0)/4\)。
对明确的齐次降幂任务，\(b\) 和长度三热能积分的正幂上端等价。
(L1) 本身没有提供其中任一量小于通用幂的独立 Wilson 输入。
