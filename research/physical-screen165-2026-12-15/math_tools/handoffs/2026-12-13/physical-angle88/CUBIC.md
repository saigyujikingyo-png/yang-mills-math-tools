# 固定八倍空间范围的递推

本页基于同轮 [HALF](../physical-scale88/HALF.md) 的两种半缝换轴与
[RECURRENCE (27)](../physical-scale88/RECURRENCE.md)，改用未归一的**秩尾**
和 [Hermite 计数](HERMITE.md)。这里的结论是条件性的。所需短迹上界尚无十月 Wilson 动力学证明。

## 一　结论

沿十月原选择的同一第二层形状聚点，在普通空间 \(T^3\) 上，记
\[
 K\ge Z_0(s;T,T,T)=\sum_i e^{-s E_i(T,T,T)},\qquad m=T/s .
\]
若只给短热纯度 \(P_{\rm th}=Z(2s;T,T,T)/Z(s;T,T,T)^2\ge1/K\)，
也有此上界，因为 \(Z_0(2s)\le Z_0(s)\)。
设 \(h=\lceil4K\rceil\)。则
\[
 \boxed{\quad m\ge 2^{29}K^3(1+\log K)
   \quad\Longrightarrow\quad T\Delta_\xi\ge 2048 h
       \quad\text{对每个指定支撑相 }\xi .\quad}                \tag{1}
\]
数值只为方便复算。证明不要求非平凡中心、单真空或线性色散。
因此若有指定相无正质量隙，每张第二层形状表上均有
\[
 -\log P_{\rm th}\ \ge\ S(T,s)=\log Z_0(s;T,T,T)\
 \ge \tfrac13(\log m-\log\log m)-O(1) \qquad(m\to\infty).       \tag{2}
\]
事实上令 \(K=e^S\)，取 (1) 逆否，再分 \(S\ge\log m\) 或 \(S<\log m\)。

## 二　单轴放大

沿用 [HALF (29)](../physical-scale88/HALF.md) 的 \(A_b\) 和首指数 \(B\)。
定义
\[
 \mathcal D_h(T)=\sup_{\mathbf x\in[T,8T]^3}
       \max\left\{\sum_{i\ge h}e^{-T E_i(\mathbf x)},
                          A_x(T;\mathbf x),A_y(T;\mathbf x),A_z(T;\mathbf x)\right\}.
\]
四项倍时后各自至多平方。以新时长 \(2T\) 为单位，在 \([1,4]^3\)
上已有新上界。下证每次把一轴从 \([1,4]\) 扩至 \([1,8]\)，
若旧区四项在单位时间的上端为 \(d=e^{-H},\ H\ge2h\)，则新上端可取
\[
              d\exp\{50h[1+\log(H/h)]\}.                      \tag{3}
\]
其余两轴的范围可已扩大。以下写 \(x\) 为待扩轴，固定 \(y,z\)，
\(B(x)=b_0 x+g(x)\)，其中 \(g\ge0\) 不增。旧范围中 \(Z_0(1)\le h-1+d\le h\)。
由 [矩形换轴](../../2026-12-12/physical-thermal85/RECTANGLES.md) 得
\[
       3g(1)\le4g(1)-g(4)=\log Z_0(1;4,y,z)-\log Z_0(4;1,y,z)\le\log h .
\]

固定 \(4<x\le8\) 及 \(1\le t\le2\)，令
\(n=\lceil h(x-2)\rceil\le6h,\ \lambda=(x-2)/n\le1/h,\ u_j=2+j\lambda\)。
在 \(j\le 2(h-1)\) 时 \(t\le u_j\le4\)。故
\[
       R_j=e^{-u_jB(t)}(Z-Z^b)(t;u_j,y,z)\in[0,d],
\]
因为 \(t B(u_j)-u_j B(t)\le0\)。沿 \(u_j\) 作时间。

* 普通谱在 \(e^{-\lambda E_i(t)}\) 处的质量为 \(e^{-2E_i(t)}\)，第 \(h\) 个起总和至多 \(d\)。
* 沿 \(y,z\) 的半缝在该时间上是正热迹，毋须尾界。
* 沿 \(x\) 的半缝用 [换基 (30)](../physical-scale88/HALF.md)。
  令 \(c_i=B(t)-B(2t)/2+E_i(2t)/2\ge E_i(2t)/2\)。
  原子为 \(e^{-\lambda c_i}\)，质量为带符号的 \(e^{-2c_i}\)。
  因 \(2t\in[2,4]\)，丢前 \(h-1\) 项的全变差至多 \(d\)。

由 (27) 得 \(R_n\le2^{10h-1}d\)。
换回单位时间方向的首指数，成本不超过
\(\exp(8g(1))\le h^3\)。所有 \(A_b(t;x,y,z)\le h^3 2^{10h-1}d\)。
再从共同半缝去掉另一端的插入，代价为
\(e^{(x/2)B(2t)} A_{2t}(x/2;2t,y,z)\le e^{x B(t)}d\)。
以 \(e^{2tB(x/2)}\) 除两端，\(xB(t)-2tB(x/2)\le8g(1)\)。
因此对 **每个实数** \(1\le t\le2\) 都有
\[
 \left|\sum_i a_i^t-\sum_i b_i^t\right|\le2^{12h}d,\qquad
 a_i=\sigma e^{-E_i(x)},\quad b_i=e^{-2E_i(x/2)},\quad
 \sigma=e^{B(x)-2B(x/2)}\in[h^{-1},1].
\]
这里用 \(h^3\le 2^{2h}\) 和 \(2g(1)\le\log h\)。
又 \(x/2\in[2,4]\)，故 \(\tau_h(b)\le d\)。代入 [Hermite (C)](HERMITE.md)
得到 \(\sum_{i\ge h} e^{-E_i(x)}=\sigma^{-1}\tau_h(a)\) 满足 (3)。
前面的三项半缝界更小。这个证明只需 \(t=1+j/\lceil H\rceil,\ 0\le j<2h\)
的普通幂和，半缝初值仅在 \(u_j\in[2,4]\) 取样。

## 三　倍时误差的求和

若 \(\mathcal D_h(T)\le e^{-4096h}\)，令 \(r_0=4096\)，并取
\[
       r_{j+1}=2r_j-150[1+\log(2r_j)] .
\]
倍时先平方，再做三次 (3)，得到
\(\mathcal D_h(2^jT)\le e^{-h r_j}\)。确切说，每个轴都可按
\(50h[1+\log(2r_j)]\) 预扣。中间使用的 \(H\) 至少为 \(hr_{j+1}\)。
当 \(r_j\ge4096\) 有 \(r_{j+1}\ge r_j\)。又 \(r_j\le2^j r_0\)，因而
\[
  2^{-j}r_j\ge r_0-150\sum_{i\ge0}2^{-i-1}
                         (1+\log r_0+(i+1)\log2)
   =4096-150(1+\log4096+2\log2)>2048 .                        \tag{4}
\]
全过程的空间倍率只到八。该常数与 \(h\) 无关。

## 四　初值与指定相

在 (1) 的假设下，取 \(W=2K,\ L=1+2048 hW^2,\ u=T/L\)。
由 \(h\le5K,\ L\le40961K^3\)，有 \(1<L\le m\)。
[短时扩大 (A3)](../../2026-12-12/physical-thermal85/PAIR.md) 取 \(B=8\)，
对 \(m\ge2\)，乘 \(L/m\) 的因子至多 \(14\cdot8^3\)。
因 \(14\cdot8^3\cdot40961<2^{29}\log2\)，全 \([T,8T]^3\) 上
\(Z_0(u)\le W\)。因此
\[
  \sum_{i\ge h} e^{-T E_i}\le W(W/h)^{L-1},
   \qquad A_b(T)\le 2W\exp[-\pi (L-1)/W^2].
\]
前者用有序第 \(h\) 项在时刻 \(u\) 至多 \(W/h\)，后者用
[平移试向量 (43)](../physical-shear86/HARMONIC.md)。
两项严格小于 \(e^{-4096h}\)，因 \(W\ge2,\ h\ge2W,\ \log h\le h\)。

取与该第二层聚点相容的同列第一层形状表。初值有严格余量，故充分大的原盒
上也满足 (4) 的初值。这里甚至可直接对普通迹的 (A3) 取极限余量后重做两项上界，
无须先对秩尾与半缝取第二层极限。每个原盒上单独做有限次放大，
至 \(t_R=2^jT\in[R/4,R/2]\)，空间 \(R^3\) 在范围内，得到
\[
   Z_0(R/2;R^3)\le h,\qquad
      \tau_h((e^{-t_R E_i(R^3)})_i)\le e^{-2048 h t_R/T}.        \tag{5}
\]
若任一指定支撑相在 \(0<E<g<2048h/T\) 中有非零谱，
[原盒低能计数 (73)](../../2026-12-12/physical-cooling85/RANK.md)
从第一式推出在同列充分大的原盒上、任意充分细的原格有至少 \(c_gR^3\)
个编号能量小于 \(g\)。特别第 \(h\) 个能量在各该盒的细化极限至多 \(g\)。
这与 (5) 第二式矛盾。此处固定 \(h,T\)，固定原盒后才走细化极限。
也可用 (74) 及概率外幂不超过未归一秩尾，得到弱些的 \(T\Delta_\xi\ge2048 h/(h-1)\)。

本页消除了 [原多项式条件](../physical-scale88/POLYNOMIAL.md) 中范围 \(8h\)
引入的三次因子。余下 \(K^3\) 来自半移热费中的 \(W^2\) 和秩 \(h\)。
它没有给出 (1) 左端在任何实际 \(s,T\) 上的成立性。
