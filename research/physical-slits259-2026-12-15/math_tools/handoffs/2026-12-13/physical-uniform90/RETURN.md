# 一次普通短迹的条件回传

固定[原运行与相容提取](../physical-seed89/SOURCES.md)。
若在一张第二层实表上有充分大的有限 \(m=T/s\)，满足
\[
  \mathscr Z(s;T,T,T)\le mH,\quad H\ge1,\qquad
                          H^{9/8}\le 2^{-1400}\log m ,            \tag{R1}
\]
则令
\[
 L=4096H,\quad D=(8L)^{1/4},\qquad
 h=\lceil3mH\rceil,\qquad k=h-1 ,
\]
可得
\[
                  \boxed{\quad \Delta_\xi\ge16h/(D T)\quad}      \tag{R2}
\]
对每个原提取的指定支撑相成立。常数为充分条件，未数值化最低的 \(m\)。
若有一列 \(m\to\infty\) 及 \(H^{9/8}=o(\log m)\)，则最终满足 (R1)。
普通纯度 \(Z(2s)/Z(s)^2\ge1/(mH)\) 也可作输入，
因同一截面真空因子消去且 \(\mathscr Z(2s)\le\mathscr Z(s)\)。

## 1　先付放大后的短时长

用 \(T=1\) 作原单位。\(D<2^4H^{1/4}\le\log m\) 对充分大的
\(m\) 成立。依 [CUBE (C1)](CUBE.md)，在边长 \(D\) 的空间有
\[
 \beta=C D^p/m,\qquad
 \mathscr Z(\beta;D^3)\le4mH D^\ell,\qquad
 M=D/\beta=m/(C D^{p-1}),\qquad C=2^{1092}.
\]
这里 \(p=3/2+1/\ell,\ \ell=\log\log m\)，故
\(D^{p-1}\le e\sqrt D<2^4 H^{1/8}\)，
\(M=m^{1-o(1)}\)，上端至多 \(M^{1+2^{-28}}\)。
以 \(D\) 为局部长度单位，帽号表示局部能量
\(\widehat E(\mathbf X/D)=D E(\mathbf X)\)。

在 \(\mathbf X=(X,Y,Z)\in[D,8D]^3\) 上若 \(E_i(\mathbf X)\le2mL/D\)，
由 [(A1)](AUDIT.md) 沿联合实支退到边长 \(D\) 的盒，
\[
 \widehat E_i(\mathbf1)
       \le 8^3\big((1+o(1))2mL+O(\log M)\big)
       \le 2^{12}mL\le2^{-244}M\log M .                           \tag{R3}
\]
最后一式由
\[
       mL/M=C L D^{p-1}\le 2^{1108}H^{9/8}\le 2^{-292}\log m
\]
和 \(\log M\ge\tfrac12\log m\) 直接得出。
在这个母盒上把 [(C2)](CUBE.md) 的 \(\lambda\) 取 1，
轮换三轴即知源编号全为零动量。退回原形状标号保持不变。

## 2　原单位的全零计数

在局部单位以下取 \(r=2^{41}\)。
局部空间的距离因子不超过 \(8^3\)，故满足 \(r/D_{\mathbf X/D}\ge2^{32}\)。
依 [(F5)](FIXED.md) 及其[上端放宽](CUBE.md)，
从 \(\mathbf X/D\) 起，顺次将三根边各除以 \(X,Y,Z\)。
每次热时倍率与相应的除数相乘，距离因子至多乘同一除数。
全部三根标记为零时可以沿这些双射保留每个编号，绝对差求和给
\[
 \frac1M\sum_{\mathbf n_i=0}
 \big|e^{-rD E_i(\mathbf X)/M}
            -e^{-rXYZ D E_i(\mathbf1)/M}\big|
                       \le O(M^{-1/20}).                          \tag{R4}
\]
这里 \(\mathbf1\) 指原物理边长 1，局部形状为
\((1/D,1/D,1/D)\)。退到 \(D^3\) 证明 (R3) 和本段压到原单位立方
允许使用不同的标记双射。

若 \(E_i(\mathbf X)\le2mL/D\) 且 \(E_i(\mathbf1)>4mL/D^4\)，
则 (R4) 中该编号的差至少 \(\tfrac12 e^{-2rmL/M}\)。
例外总数至多 \(O(M^{1-1/20}e^{2rmL/M})=o(m)\)，
因为 \(2rmL/M\le2^{-250}\log m\)。
其余对应原单位能量 \(E_i(\mathbf1)\le4mL/D^4=m/2\)，
由原输入最多 \(e^{1/2}mH\) 个编号。故在全部 \([D,8D]^3\)
上，能量不超过 \(2mL/D\) 的所有编号少于 \(2mH\)，且均为零动量。

## 3　固定严格余量再回原表

\(D/2\ge2(8D)^3/m\)，可直接用原单位的 (A1) 前的短时上端
\(\mathscr Z(D/2;\mathbf X)\le2mH\)。
在热时 \(D\) 上去前 \(k\) 个热权的尾及任意一根半缝的差均至多
\[
                 4mH e^{-mL}=4mH e^{-4096mH}<e^{-112h} .
\]
于是对相容的第二层表使用 [CUBIC (52)](../physical-scale88/CUBIC.md)
给 (R2)。只选一个满足条件的有限 \(m\)，固定该次的 \(T,D,h\)，
将严格不等式传回第一层表后再按各原盒分别迭代。
若只有抽象谱表而没有原相秩计数，所得为尾和及半缝估计。
尚未从十月指定裸作用及其真实调参证明 (R1)。
