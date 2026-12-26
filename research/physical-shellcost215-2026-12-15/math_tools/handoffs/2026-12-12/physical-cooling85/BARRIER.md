# 一条轴的零温压强能量判据

在同一张形状表上记
\[
  A(T)=\log Z(T,T,T,T),\quad
  b(T)=T^4 p(\infty,T,T,T),\quad S(T)=A(T)-b(T).
\]
这里 \(b(T)\) 是把一根轴先取无限后，按余轴共同长度 \(T\) 还原的无量纲量。它只需要零温压强与真空首根，不用任何四维斜切口。\(S(T)\) 是另外三根周期也等于 \(T\) 时的真空归一对数迹。用 \(x=\log T\)，将 \(A(e^x)\) 记为 \(A_x\)，其余同样用下标表示取值，导数另记点。令 \(u_i=e^{-TE_i}\) 是该盒真空归一的谱，含全部重数，\(U_x=\sum(-u_i\log u_i)/\sum u_i\)。由[形状表](../physical-audit84/PROFILE.md)的实解析性和四轴对称，
\[
             \dot A_x=4(b_x-U_x),\qquad
             \operatorname{dist}(e^{S_x},\mathbb Z)
                    \le e^{S_x} U_x/\log 2 .                      \tag{33}
\]
后一项把每个 \(u_i\) 舍到最近的 0 或 1 即得，因 \(\min(u,1-u)\le-u\log u/\log2\)。不需给 \(b\) 的导数。

## 1　整数间的上穿障碍

只要
\[
 \boxed{\quad \limsup_{T\to\infty} \log T\ T^4 p(\infty,T,T,T)
                              <1/4,\quad}                          \tag{34}
\]
就有 [INTEGER (25)](INTEGER.md)，且必有整数极限。事实上此时 \(b_x\le a/x\) 对某个 \(0<a<1/4\) 及充分大 \(x\) 成立，故 \(e^{A_x}\le C x^{4a}\)，\(e^{A_x}b_x\to0\)。在任一 \(\dot A_x\ge0\) 处
\[
   \operatorname{dist}(e^{A_x},\mathbb Z)
       \le e^{A_x} b_x(1+1/\log2).                                \tag{35}
\]
在一切足够晚的尺度，\(e^{A_x}\) 不能再向上越过半整数，因首次到达时导数非负。故它有界。若其下极限小于上极限，夹在两者之间取一个非整数，又将被无界多次上穿，矛盾。若唯一极限为非整数，由 (33) 有 \(U_x\) 一致正，\(\dot A_x\) 最终一致负，亦矛盾。

更一般地，\(e^{A_x} b_x\to0\) 本身就够。又若 \(b_x\to0\)，则只要肯定 \(e^{A_x} b_x\) 在所有足够晚的上行点严格小于 \(1/[2(1+1/\log2)]\) 且有共同余量，先得有界，再由相同证明取极限。特别 \(A_x\) 有界时，只须 \(b_x\to0\)。

## 2　从立方到所有相近矩形

令 \(\mathbf l\in[T,2T]^4\)。某一轴作时间，\(\partial_i F\) 至多为该轴首指数；用其余三轴的单调性，此上端至多 \((2T)^3 p(\infty,T,T,T)\)。从 \(T^4\) 一轴一轴走到 \(\mathbf l\)，再继续到 \((2T)^4\)，得到
\[
       A(2T)-32 b(T)\le F(\mathbf l)\le A(T)+32 b(T).             \tag{36}
\]
由此立方的有限极限与 \(b(T)\to0\) 已给 (25)。若 \(\int_1^\infty b(T)\,dT/T<\infty\)，也自动成立。此时 \(A\ge0\)，其正变差由 (33) 可积，故有极限；又由 \(b(t)\ge b(T)(t/T)^4\) 对 \(T/2\le t\le T\) 积分得 \(b(T)\to0\)。

## 3　量词和反向预测

只需在 [SCALES](../physical-audit84/SCALES.md) 中找到一张同列 \(P=p\) 满足 (34) 或任一充分条件，便由 [INTEGER](INTEGER.md) 得全部指定支撑相上的共同正指数。可用每张形状表自身的无限方向首谱，不能在每一尺度独立换形状表。

反过来，只要有一个指定支撑相无隙，每张这样的表必均满足
\[
 \limsup_{T\to\infty}\log T\, b(T)\ge1/4,\qquad
       \int_1^\infty b(T)\,\frac{dT}T=\infty.                    \tag{37}
\]
对极小能量跃迁的单个权重不必有统一下端。这里未从 \(t e_p(t)\) 的单调性推出 (34)，后者要求比 [COOL](COOL.md) 强得多的真空压强估计。
