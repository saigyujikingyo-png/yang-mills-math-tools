# 最短边只需取对数长度

沿用 [THRESHOLD](THRESHOLD.md) 的记号与输入。这里允许长宽比增长。
给固定 \(C\ge1,\ 0<\beta<\lambda_*\)，存在常数 \(A,M,c>0\)，
使 \(R\) 充分大、\(M\log R\le r\le R,\ r\le X_i\le CR\) 时
\[
 \begin{split}
       B(\mathbf X)+E_{k_0}(\mathbf X)&\le e^{-c r},\\
       e^{S_{\mathbf X}(A\log R)}&\le 2k_0,\\
       H(u;\mathbf X)&\le 2k_0 e^{-\beta(u-A\log R)}
                                          \quad (u\ge A\log R).
 \end{split}                                                     \tag{G1}
\]
前 \(k_0\) 项在所有有理空间平移上均取平凡字符。缩小 \(c\)、增大 \(M\)
后对 \(A\log R\le u\le CR\) 还有
\[
       Z(u;\mathbf X)
           =k_0+H(u;\mathbf X)+O(e^{-c r}).                      \tag{G2}
\]
全部常数可以先依赖 \(C,\beta\) 和表，再选 \(R\)。在 (G1) 的前两行
无需预先知道 \(\lambda_*\) 有限。

## 一　长边上首指数和低能项

压强逐轴不增。所有空间边在 \([r/2,CR]\) 时
\[
  B(\mathbf X)\le (2CR/r)^3 B(r/2,r/2,r/2).
\]
由 [PLATEAU (61)](../physical-scale88/PLATEAU.md)，右边至多
\(C' R^3e^{-c' r}\)。从 \((r,r,r)\) 开始每次伸长一轴，
在 [ANGLE (2)](../../2026-12-12/physical-cooling85/ANGLE.md)
以 \(r/2\) 作参照。一次变化给
\[
   E_i(X,y,z)\le(2CR/r)\,[E_i(r,y,z)+B(r/2,y,z)] .
\]
这里 \(g(r/2)\le B(r/2,y,z)\)。三步后，
\(E_{k_0}(\mathbf X)\le C''R^6 e^{-c'r}\)。
令 \(M\) 足够大即可将各多项式因子吸收到指数。由
[UNIFORM (U3)](UNIFORM.md)，全范围内最终有 \(d\ge\beta\)。
[HARMONIC (43)](../physical-shear86/HARMONIC.md) 中取固定
\(k_0+1\) 个字符幂，立即排除前 \(k_0\) 项的一切非平凡字符。

## 二　每次增边后只追加常数时间

令 \(K_0=2k_0\)，选 \(a>0\) 使 \(K_0^{27}e^{-\beta a}\le k_0\)。
在 \([r,2r]^3\) 上，以 [PLATEAU (62)](../physical-scale88/PLATEAU.md)
取 \(A_1\log r\) 的起始时间，使真空归一整迹至多 \(K_0\)。
对给定目标 \(\mathbf X\)，每边除以适当二幂即落入此范围。
从这只盒起，每步把尚需伸长的轴加倍，至多
\(1+\log_2(CR)\) 步。可先取 \(A\) 使
\[
            A_1\log r+a[1+\log_2(CR)]\le A\log R .
\]
再取 \(M\ge 2A\)，各步时长至多 \(r/2\)。
按 [逐轴估计 (X2)](../../2026-12-12/physical-thermal85/RECTANGLES.md)，
每轴加倍后对数迹上端至多乘三，三轴后整迹至多 \(K_0^{27}\)。
追加 \(a\) 的时长，低端至多 \(k_0\)，尾和至多 \(K_0^{27}e^{-\beta a}\)，
故返回 \(K_0\)。全过程中最短边至少为 \(r\)，所以这里的 \(\beta\)
没有随步数下降。

到达目标再延长到 \(A\log R\)，然后用同一条 \(d\ge\beta\) 得 (G1)。
由第一行在 \(u\le CR\) 的范围上展开首指数和前 \(k_0\) 个热权，
再吸收一次 \(R\) 因子，得 (G2)。
